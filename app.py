"""Streamlit front end for WHALES scaffold hopping.

Run:  streamlit run app.py
"""
from __future__ import annotations

import io

import streamlit as st
from rdkit import Chem
from rdkit.Chem import Descriptors, Draw, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Draw import rdMolDraw2D

from auth import require_password
from library_io import load_library
from pipeline import (
    TemplateError,
    murcko_scaffold_smiles,
    prepare_template,
    scaffold_table,
    screen,
)

LUTEOLIN = "Oc1cc(O)c2c(c1)oc(-c1ccc(O)c(O)c1)cc2=O"

st.set_page_config(page_title="WHALES scaffold hopping", page_icon="*", layout="wide")

require_password()   # must come before anything else renders


@st.cache_resource(show_spinner="Loading screening library...")
def get_library():
    return load_library()


@st.cache_data(show_spinner=False)
def run_screen(smiles: str, n_hits: int, optimise_3d: bool):
    """Cached end-to-end screen. Returns a plain DataFrame so it pickles cleanly."""
    template = prepare_template(smiles, optimise_3d=optimise_3d)
    hits = screen(template, get_library(), n_hits)
    return scaffold_table(hits, smiles)


def draw(smiles: str, size=(320, 260), highlight_scaffold: bool = False) -> bytes | None:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    match = ()
    if highlight_scaffold:
        core = Chem.MolFromSmiles(murcko_scaffold_smiles(smiles))
        if core is not None and core.GetNumAtoms():
            match = mol.GetSubstructMatch(core)
    drawer = rdMolDraw2D.MolDraw2DCairo(*size)
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol, highlightAtoms=list(match))
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def identify(smiles: str) -> dict:
    """Formula, weight and InChIKey for a SMILES, for naming an unknown input.

    InChI support is compiled into RDKit but not guaranteed on every build,
    so the key is optional.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {}
    out = {
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "weight": f"{Descriptors.MolWt(mol):.2f}",
        "canonical": Chem.MolToSmiles(mol),
    }
    try:
        out["inchikey"] = Chem.MolToInchiKey(mol)
    except Exception:
        pass
    out["key"] = match_key(mol)
    return out


def match_key(mol: Chem.Mol) -> str:
    """Canonical SMILES with charges neutralised, for comparing structures.

    Library SDFs often store drugs ionised at physiological pH (aspirin as
    the carboxylate), while a typed SMILES is usually neutral. Without this,
    the same compound compares as two different ones.
    """
    try:
        return Chem.MolToSmiles(rdMolStandardize.Uncharger().uncharge(Chem.Mol(mol)))
    except Exception:
        return Chem.MolToSmiles(mol)


@st.cache_resource(show_spinner=False)
def library_lookup() -> dict:
    """Neutralised structure -> library name, built once per session."""
    lib = get_library()
    table = {}
    for smiles, name in zip(lib.smiles, lib.names):
        mol = Chem.MolFromSmiles(smiles)
        if mol is not None and name:
            table.setdefault(match_key(mol), name)
    return table


st.title("Scaffold hopping with WHALES descriptors")
st.caption(
    "Finds library compounds whose 3D shape and charge distribution resemble a "
    "template molecule, while having a different core skeleton."
)

with st.sidebar:
    st.header("Template")
    smiles = st.text_area("SMILES", LUTEOLIN, height=120)
    if st.button("Reset to luteolin", use_container_width=True):
        smiles = LUTEOLIN
    n_hits = st.slider("Number of hits", 1, 50, 10)

    st.header("Method")
    optimise_3d = st.toggle(
        "Optimise template geometry in 3D", value=True,
        help=("On: the template is embedded and MMFF-optimised before descriptors "
              "are computed. Off: reproduces the original notebook, which feeds a "
              "flat 2D conformer. See the README."),
    )
    if not optimise_3d:
        st.warning("Notebook-compatibility mode: template is flat (z = 0).", icon="!")

    st.divider()
    st.caption(
        "Method: Grisoni et al., *Commun. Chem.* **1**, 44 (2018). "
        "Code adapted from [grisoniFr/scaffold_hopping_whales]"
        "(https://github.com/grisoniFr/scaffold_hopping_whales) (MIT)."
    )

library = get_library()

if not smiles.strip():
    st.info("Enter a SMILES string to begin.")
    st.stop()

try:
    with st.spinner("Computing descriptors and ranking..."):
        hits = run_screen(smiles.strip(), n_hits, optimise_3d)
except TemplateError as exc:
    st.error(str(exc))
    st.stop()

left, right = st.columns([1, 2])

with left:
    st.subheader("Template")
    png = draw(smiles.strip(), size=(360, 300), highlight_scaffold=True)
    if png:
        st.image(png, caption="core skeleton highlighted")
    info = identify(smiles.strip())
    if info:
        known = library_lookup().get(info.get("key", ""))
        if known:
            st.success(f"This is **{known}**, which is in the library.")
        st.caption(f"{info['formula']} · MW {info['weight']}")
        if "inchikey" in info:
            st.caption(f"InChIKey `{info['inchikey']}`")
            st.markdown(
                "[Look it up on PubChem]"
                f"(https://pubchem.ncbi.nlm.nih.gov/#query={info['inchikey']})"
            )

    st.metric("Library size", f"{len(library):,} compounds")
    st.metric("Different scaffold", f"{int(hits['is_hop'].sum())} of {len(hits)}")

with right:
    st.subheader("Ranked hits")
    st.dataframe(
        hits[["rank", "distance", "name", "smiles", "is_hop"]],
        hide_index=True,
        use_container_width=True,
        column_config={
            "distance": st.column_config.NumberColumn("distance", format="%.4f"),
            "is_hop": st.column_config.CheckboxColumn("different scaffold"),
        },
    )
    st.download_button(
        "Download results (CSV)",
        hits.to_csv(index=False).encode(),
        file_name="whales_hits.csv",
        mime="text/csv",
    )

st.subheader("Hit structures")
cols = st.columns(5)
for i, row in hits.iterrows():
    with cols[i % 5]:
        png = draw(row["smiles"], size=(260, 220), highlight_scaffold=True)
        if png:
            st.image(png)
        st.caption(f"#{row['rank']} · d = {row['distance']:.3f}"
                   + ("" if row["is_hop"] else " · same scaffold"))

with st.expander("What the distance means"):
    st.markdown(
        "Each molecule is reduced to 33 numbers describing how its partial charges "
        "are spread through 3D space. Descriptors are autoscaled against the "
        "library, then ranked by Euclidean distance to the template. "
        "**Smaller is more similar.** Distances are relative, not absolute: "
        "they rank compounds within this library and are not a probability of activity. "
        "Hits still need experimental testing."
    )
