"""
WHALES scaffold-hopping pipeline.

Port of virtual_screening_pipeline.ipynb from
https://github.com/grisoniFr/scaffold_hopping_whales (MIT).

Pure computation: no plotting, no printing, no file writes.
The descriptor code itself lives in whales_src/ -- the authors' modules,
vendored with minimal patches for numpy >= 2 (see whales_src/PATCHES.md).

Please cite:
  Grisoni et al., Commun. Chem. 1, 44 (2018)
  Grisoni & Schneider, Methods Mol. Biol. (2020)
"""
from __future__ import annotations

import os
import sys
from dataclasses import dataclass

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.metrics.pairwise import euclidean_distances

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "whales_src"))
import ChemTools as tools          # noqa: E402
import do_whales                    # noqa: E402

RDLogger.DisableLog("rdApp.*")

N_DESCRIPTORS = 33
MISSING = -999.0


class TemplateError(ValueError):
    """Raised when a template SMILES cannot be parsed or embedded."""


@dataclass
class Library:
    """Precomputed screening library: descriptors plus 2D structures."""
    descriptors: pd.DataFrame   # n_mols x 33
    smiles: list[str]
    names: list[str]

    def __len__(self) -> int:
        return len(self.smiles)


def prepare_template(smiles: str, optimise_3d: bool = True) -> Chem.Mol:
    """Parse a SMILES string and return a molecule ready for WHALES.

    optimise_3d=True  -> MMFF-optimised 3D conformer (correct; see README)
    optimise_3d=False -> flat 2D conformer, reproducing the original notebook
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise TemplateError(f"Could not parse SMILES: {smiles!r}")

    if not optimise_3d:
        AllChem.Compute2DCoords(mol)
        return mol

    prepared, err = tools.prepare_mol(mol)
    if err == 1 or prepared is None:
        raise TemplateError(
            "Could not generate a 3D conformer for this molecule. "
            "Try a simpler structure, or check the SMILES is chemically valid."
        )
    if prepared.GetNumConformers() == 0:
        raise TemplateError("3D embedding produced no conformer.")
    return prepared


def compute_whales(mol: Chem.Mol) -> tuple[np.ndarray, list[str]]:
    """WHALES descriptor vector (33 values) plus labels. Raises on failure."""
    x, labels = do_whales.whales_from_mol(mol)
    x = np.asarray(x, dtype=float)
    if x.shape[0] != N_DESCRIPTORS or np.all(x == MISSING):
        raise TemplateError("WHALES descriptor calculation failed for this molecule.")
    return x, list(labels)


def compute_whales_safe(mol: Chem.Mol) -> np.ndarray | None:
    """Same, but returns None instead of raising. For bulk library work.

    whales_from_mol() has a latent bug: on its failure paths it returns `lab`
    before assigning it, so a bad molecule raises UnboundLocalError rather
    than returning the -999 vector it intends to. Catching broadly is
    deliberate -- one unparseable library entry must not kill a whole run.
    """
    try:
        x, _ = compute_whales(mol)
        return x
    except Exception:
        return None


def read_smiles_file(path: str) -> list[tuple[Chem.Mol, str]]:
    """Read a .smi / .txt file: one molecule per line, SMILES then optional name.

    Whitespace- or tab-delimited, no header. Unparseable lines are skipped.
    """
    out = []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            mol = Chem.MolFromSmiles(parts[0])
            if mol is None:
                continue
            name = parts[1] if len(parts) > 1 else ""
            mol.SetProp("_Name", name)
            out.append((mol, name))
    return out


def load_library_molecules(path: str) -> list[tuple[Chem.Mol, str]]:
    """Read .sdf or .smi/.txt and return (molecule, name) pairs."""
    suffix = os.path.splitext(path)[1].lower()
    if suffix in (".smi", ".smiles", ".txt", ".csv"):
        return read_smiles_file(path)
    pairs = []
    for m in Chem.SDMolSupplier(path):
        if m is None:
            continue
        pairs.append((m, _best_name(m)))
    return pairs


def _best_name(mol: Chem.Mol) -> str:
    """Molecule title, or a common name/ID property if the title is empty.

    SDFs vary: some carry the name as the record title, others only in a
    property field such as <name> or <ID>.
    """
    title = mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""
    if title:
        return title
    props = mol.GetPropsAsDict()
    for key in ("name", "NAME", "Name", "generic_name", "ID", "id"):
        value = str(props.get(key, "")).strip()
        if value:
            return value
    return ""


def build_library(path: str, progress=None) -> Library:
    """Read a library file, embed 3D geometry, and compute WHALES for each molecule.

    Accepts .sdf or .smi. Slow (seconds to hours depending on library size) --
    run this once offline via precompute_library.py, not per web request.
    """
    pairs = load_library_molecules(path)
    mols_2d = [m for m, _ in pairs]
    mol_names = [n for _, n in pairs]
    mols_3d = []
    for m, _ in pairs:
        prepared, err = tools.prepare_mol(Chem.Mol(m))
        mols_3d.append(None if err == 1 else prepared)

    rows, smiles, names = [], [], []
    labels: list[str] = []
    for i, (m2d, m3d) in enumerate(zip(mols_2d, mols_3d)):
        if m2d is None or m3d is None:
            continue
        x = compute_whales_safe(m3d)
        if x is None:
            continue
        if not labels:
            _, labels = compute_whales(m3d)
        rows.append(x)
        smiles.append(Chem.MolToSmiles(m2d))
        names.append(mol_names[i])
        if progress is not None:
            progress(i + 1, len(mols_2d))

    return Library(pd.DataFrame(rows, columns=labels), smiles, names)


def screen(template: Chem.Mol, library: Library, n_hits: int = 10) -> pd.DataFrame:
    """Rank library molecules by WHALES distance to the template.

    Autoscaling uses the library's own mean and standard deviation, and the
    template is scaled with those same statistics -- matching the notebook.
    """
    x, labels = compute_whales(template)
    df_template = pd.DataFrame(x.reshape(1, -1), columns=labels)
    df_library = library.descriptors

    mean = df_library.mean()
    sdv = df_library.std().replace(0, np.nan)   # guard constant columns

    t_scaled = ((df_template - mean) / sdv).fillna(0.0)
    l_scaled = ((df_library - mean) / sdv).fillna(0.0)

    distances = euclidean_distances(t_scaled, l_scaled)[0]
    n_hits = max(1, min(int(n_hits), len(distances)))
    order = np.argsort(distances, kind="stable")[:n_hits]

    return pd.DataFrame({
        "rank": np.arange(1, len(order) + 1),
        "library_index": order.astype(int),
        "distance": distances[order],
        "name": [library.names[i] for i in order],
        "smiles": [library.smiles[i] for i in order],
    })


def murcko_scaffold_smiles(smiles: str) -> str:
    """Bare ring skeleton of a molecule, as SMILES. Empty if acyclic."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    return Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(mol))


def scaffold_table(hits: pd.DataFrame, template_smiles: str) -> pd.DataFrame:
    """Add each hit's Murcko scaffold and whether it differs from the template's."""
    template_scaffold = murcko_scaffold_smiles(template_smiles)
    out = hits.copy()
    out["scaffold"] = [murcko_scaffold_smiles(s) for s in out["smiles"]]
    out["is_hop"] = out["scaffold"] != template_scaffold
    return out
