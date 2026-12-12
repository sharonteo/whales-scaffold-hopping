"""Load the precomputed library cache."""
import numpy as np
import pandas as pd

from pipeline import Library


def load_library(path: str = "library_cache.npz") -> Library:
    data = np.load(path, allow_pickle=True)
    return Library(
        descriptors=pd.DataFrame(data["descriptors"], columns=list(data["labels"])),
        smiles=[str(s) for s in data["smiles"]],
        names=[str(n) for n in data["names"]],
    )
