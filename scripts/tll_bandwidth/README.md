# Prototype of the new `tll` bandwidth for the torch fits

Work in progress, not for merging. It will replace the bandwidth search (ACE) of
`torch/_bicop_fit_tll.py` once vinecopulib#816 is merged and pinned. Until then
the torch fits have to match the `Bicop` of vinecopulib 1.0.1, which has the old
rule.

- `rule.py`: the rule at vinecopulib commit `55266f1d`, for the constant method
  without weights, over a batch of pairs. The definitions are in vinecopulib's
  `docs/tll/tll_and_interpolation.tex`, section "Bandwidth", and in
  `tools_stats::relative_curvature`.
- `check.py`: compares it with a direct evaluation of the definitions.
- `bench.py`: times it against the bandwidth search of this branch.

Both scripts read the package from this checkout and the extension from
`PYVINECOPULIB_EXT`, the path of a built `pyvinecopulib_ext` library:

    PYVINECOPULIB_EXT=... python -I -B scripts/tll_bandwidth/check.py cpu
    PYVINECOPULIB_EXT=... python -I -B scripts/tll_bandwidth/check.py cuda
    PYVINECOPULIB_EXT=... python -I -B scripts/tll_bandwidth/bench.py

Not covered yet: the other changes of vinecopulib#816 (the constant added to the
grid, a single observation) and a comparison with a build of it.
