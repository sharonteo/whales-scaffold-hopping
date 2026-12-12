# Vendored WHALES modules

`ChemTools.py`, `do_whales.py`, `lcm.py`, `mol_properties.py` are copied from
https://github.com/grisoniFr/scaffold_hopping_whales (MIT licence), with the
minimum changes needed to run on numpy >= 2 / Python >= 3.12. The descriptor
maths is untouched.

## lcm.py

1. `docov()` — `w_abs = abs(w)/den` kept the (n, 1) shape of the charge array,
   so `samp_v[j, k] = cvhere` tried to assign a one-element array into a scalar
   slot. numpy 1.x allowed this; numpy 2 raises. Added `.ravel()`.

2. `docov()` — `den = sum(abs(w))` produced a one-element array, and
   `if den is 0` was an identity test against an int that could never be true.
   Changed to `float(np.sum(np.abs(w)))` and `== 0`.

3. `lmahal()` — `dist[i, j] = d / p` had the same size-1-array problem;
   `d` comes back from `domahal()` with shape (1,). Added `.item()`.

4. `is_rem()` — replaced `np.matrix` (deprecated) with plain arrays and
   explicit `.reshape(-1, 1)`. Produces identical (n, 1) shapes.

## All four files

`is` / `is not` comparisons against int and str literals replaced with
`==` / `!=`. These were always wrong, emit SyntaxWarning on modern Python,
and happened to work only because CPython interns small values.

## Not patched

`do_whales.whales_from_mol()` returns `lab` on its two failure paths without
ever assigning it, so a molecule that fails raises `UnboundLocalError` instead
of returning the -999 vector. Left as-is to keep the diff minimal;
`pipeline.compute_whales_safe()` catches it.
