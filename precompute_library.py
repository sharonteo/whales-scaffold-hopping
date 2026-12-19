"""Build the screening library cache the Streamlit app loads at startup.

Run once, offline:
    python precompute_library.py --library path/to/library.smi

Accepts .sdf or .smi (one molecule per line: SMILES then optional name).

Writes library_cache.npz (descriptors + SMILES + names). The app never
touches the SDF -- 3D embedding for a thousand molecules is far too slow
to do inside a web request.
"""
import argparse
import time

import numpy as np

from pipeline import build_library


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--library", "--sdf", dest="library", required=True,
                    help="path to the screening library (.sdf or .smi)")
    ap.add_argument("--out", default="library_cache.npz")
    args = ap.parse_args()

    t0 = time.time()
    last = [0]

    def progress(done: int, total: int) -> None:
        if done - last[0] >= 100 or done == total:
            last[0] = done
            print(f"  {done}/{total} molecules  ({time.time() - t0:.0f}s)", flush=True)

    print(f"Reading {args.library}")
    library = build_library(args.library, progress=progress)

    np.savez_compressed(
        args.out,
        descriptors=library.descriptors.to_numpy(),
        labels=np.array(library.descriptors.columns, dtype=object),
        smiles=np.array(library.smiles, dtype=object),
        names=np.array(library.names, dtype=object),
    )
    print(f"Wrote {args.out}: {len(library)} molecules, "
          f"{library.descriptors.shape[1]} descriptors, {time.time() - t0:.0f}s total")


if __name__ == "__main__":
    main()
