# WHALES scaffold hopping — Streamlit app

Interactive front end for the virtual-screening pipeline in
[grisoniFr/scaffold_hopping_whales](https://github.com/grisoniFr/scaffold_hopping_whales).

Enter a template molecule as SMILES; the app ranks a compound library by
similarity of 3D shape and charge distribution (WHALES descriptors), and
flags which hits have a different core skeleton from the template.

## Setup

```
pip install -r requirements.txt
python precompute_library.py --library path/to/library.smi
streamlit run app.py
```

The bundled library is e-Drug3D: 2,136 FDA-approved drugs (2,162 records, 23
of which RDKit cannot parse and 3 more that fail descriptor calculation).
Rebuild it with `python precompute_library.py --library fda_drugs.sdf`, which
takes about 4 minutes.

The precompute step writes `library_cache.npz`. It accepts either an SDF or a
`.smi` file (one molecule per line: SMILES, then an optional name, whitespace
separated). Roughly 40 seconds per 1,000 molecules. It must be run before the app starts — 3D embedding for
a whole library is far too slow to do inside a web request. The app only
embeds the one template molecule the user types, which is instant.

## Files

| file | what it does |
|---|---|
| `app.py` | Streamlit UI |
| `pipeline.py` | the science: template prep, descriptors, ranking, scaffolds |
| `library_io.py` | loads the precomputed cache |
| `precompute_library.py` | builds the cache from an SDF or .smi |
| `whales_src/` | the authors' descriptor code, patched for numpy 2 (see PATCHES.md) |
| `test_against_baseline.py` | compares output to the original notebook |

## Password protection

The app is gated by a single shared password (`auth.py`). The password is
never in the repository -- it comes from Streamlit's secrets:

- **locally:** copy `.streamlit/secrets.toml.example` to
  `.streamlit/secrets.toml` and set a password. That file is git-ignored.
- **on Community Cloud:** App settings -> Secrets, paste
  `password = "your-password"`, save. The app restarts automatically.

If no password is configured the app refuses to start, rather than
silently running unprotected.

This is one password shared by everyone who has it. It keeps strangers off
a public URL; it does not create accounts or record who logged in, and the
session resets when the browser tab is closed. Two stronger options, both
on Community Cloud:

- **Private app** (no code): App settings -> Sharing, set the app private
  and invite viewers by email. They sign in with Google or a passwordless
  email link. Best when you know exactly who should have access.
- **`st.login()`** (OIDC): proper sign-in via Google or another identity
  provider, with `st.user` telling you who is logged in. More setup --
  you register an OAuth client and add its details to secrets.

## Two things that differ from the notebook

**1. The template is embedded in 3D.** The notebook computes 2D coordinates
for the template, separately builds a 3D-optimised copy, and then passes the
*2D* molecule to the descriptor function. All z-coordinates are zero, so the
template's "3D shape" is flat while every library molecule is properly
embedded. This looks like a bug: the prepared molecule is assigned to `mol`
and written to `out.sdf`, but never used for descriptors.

This app embeds the template in 3D by default. The sidebar toggle switches
back to the flat behaviour if you want to reproduce the original output.
The two give completely different hit lists — the correction is not cosmetic.

**2. Hit SMILES are taken from the hit.** The notebook's loop appends
`Chem.MolToSmiles(mol)` where `mol` is a leftover variable from an earlier
cell, so `smiles_hits` ends up as N copies of the same molecule. The hit
list itself (`hits`) is built correctly, so rankings and drawings were
unaffected.

## Reproducibility

`test_against_baseline.py` compares against hits captured from the original
notebook on its 2019 stack (RDKit 2019.03.4, numpy 1.18). In
notebook-compatibility mode the port recovers 8 of those 10 hits with
near-identical distances. The remaining difference is RDKit's conformer
generation, which has changed since 2019 — the library molecules get slightly
different 3D geometries, which shifts the descriptors slightly. Several
baseline distances sit within 0.001 of each other, so small numerical
differences reorder them.

Exact reproduction of 2019 numbers would require the 2019 RDKit.

## Citation

Grisoni, Merk, Consonni, Hiss, Giani Tagliabue, Todeschini & Schneider,
"Scaffold hopping from natural products to synthetic mimetics by holistic
molecular similarity", *Communications Chemistry* **1**, 44 (2018).

Grisoni & Schneider, *Methods in Molecular Biology* (2020).

Original code MIT licensed.
