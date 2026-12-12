"""Compare the ported pipeline against the baseline captured from the
original notebook (2019 stack). Run: python test_against_baseline.py
"""
import pandas as pd
from library_io import load_library
from pipeline import prepare_template, screen, scaffold_table

TEMPLATE = ('C[C@@H]1CC[C@@H]2[C@@H]1[C@@H]([C@@]3(C[C@H]([C@]2(O3)C)OC(=O)CO)'
            'C(C)C)OC(=O)/C=C/c4ccccc4')

# captured from the original notebook, RDKit 2019.03.4 / numpy 1.18
BASELINE = [710, 940, 869, 119, 569, 84, 241, 160, 87, 449]

lib = load_library()
print(f"library: {len(lib)} molecules\n")

for label, optimise_3d in [("notebook behaviour (flat 2D template)", False),
                           ("corrected (3D template)", True)]:
    tmpl = prepare_template(TEMPLATE, optimise_3d=optimise_3d)
    hits = scaffold_table(screen(tmpl, lib, 10), TEMPLATE)
    overlap = sorted(set(hits["library_index"]) & set(BASELINE))
    print(f"== {label}")
    print(hits[["rank", "library_index", "distance", "is_hop"]].to_string(index=False))
    print(f"   overlap with 2019 baseline: {len(overlap)}/10  {overlap}")
    print(f"   scaffold hops: {int(hits['is_hop'].sum())}/10\n")
