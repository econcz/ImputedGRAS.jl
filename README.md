# ImputedGRAS.jl 1.0.0

Imputation-Initialized Generalized RAS (iGRAS) for Julia 1.10+. The first stage uses
the public [TMPinvi.jl](https://github.com/econcz/TMPinvi.jl) 1.x API.

```julia
using Pkg
Pkg.add(url="https://github.com/econcz/ImputedGRAS.jl")
Pkg.test("ImputedGRAS")
```

`TMPinvi`, `TMPinv` and `CLSPModels` must be available from the registry or
added by URL first. Changes between versions are listed in
[CHANGELOG.md](https://github.com/econcz/ImputedGRAS.jl/blob/main/CHANGELOG.md).
The same estimator is available for Python ([pyigras](https://github.com/econcz/pyigras)),
R ([rigras](https://github.com/econcz/rigras)), MATLAB and GNU Octave
([migras](https://github.com/econcz/migras)) and Stata
([igras](https://github.com/econcz/stata-igras)).

```julia
using ImputedGRAS
r, c = [8.9, -6.2], [5.4, -6, 3.3]
v = [2.59 -2.53 3.59; missing -4.91 missing]
f = igras(b_row=r, b_col=c, ival=v, alpha=1, r=1,
          gras_tolerance=1e-12, update=true)
f.x_seed  # [4 -1.21 5; 1.1 -5 -2]
f.x       # [4.4 -1 5.5; 1 -5 -2.2]
f.data    # [2.59 -2.53 3.59; 1 -4.91 -2.2]
g = gras(f.x_seed, r, c; tolerance=1e-12)
@assert f.x ≈ g.x
summary(f)
```

See `?igras`, `?gras`, `?IGRASResult` and `?GRASResult` for the keyword,
error and result contracts. For a reduced model use e.g. `reduced=(3,3)`
on a 4×4 table. `summary(f,1)` reports the first seed block and the single
whole-table balance. `f.fit` retains all original diagnostics.

**Pure GRAS.** To skip the imputation, pass `impute=false`:

```julia
h = igras(b_row=[13.75,-8.5], b_col=[8.5,-5.25,2], ival=[4 -1 3; 1 -5 -2], impute=false)
h.x  # [8 -0.25 6; 0.5 -5 -4]
```

The first stage is not run, so `ival` must be complete and its zeros are
structural. Bounds and an exact zero diagonal still apply. Solver options,
hooks, `update` and a soft zero diagonal are errors, and `fit` is `nothing`. `gras()` does the same
and returns only the balancing result.

**Precision.** A row or column is accepted when its absolute gap is at most
`tolerance` times its scale: the largest of 1, the absolute target and the
largest absolute free cell of that row or column (fixed cells do not count).
The tolerance is therefore relative to the size of the cells, not of the total.
**A small net total of large cells can be missed completely or have the
opposite sign, even when the supplied table is returned unchanged.** With cells
near 1e6 and a target near 0, the gap can reach about 1e-4 at the default
`1e-10` and about 1 at `1e-6`. A warning is logged when a nonzero
target is missed by at least its own size. Check `row_error` and `col_error`,
the largest absolute gaps, against the precision you need in your units, and
tighten the tolerance if necessary.

A looser tolerance such as `1e-6` needs fewer sweeps and suits tables in which
such gaps are immaterial. Tolerances below about `1e-14` may be unattainable in
double precision and end in a convergence error. Slowly converging, nearly
decomposable tables may need a looser tolerance or a higher sweep limit.
`error` is the maximum of the individually scaled gaps; `seed_error` is the
same for the supplied seed, before fixed values are installed. The comparison
uses unrounded gaps and cutoffs; reported errors are rounded.

The row and column checks apply to `f.x`. Restoring soft observations with
`update=true` can change the margins of `f.data`. Exact accounting margins
do not measure predictive accuracy. The native signed sweeps follow
[Temurshoev, Miller & Bouwmeester (2013)](https://doi.org/10.1080/09535314.2012.746645).
