# ImputedGRAS.jl — Imputation-Initialized Generalized RAS

**Imputation-Initialized Generalized RAS (iGRAS)** completes and balances tables with known row and column totals, such as input–output tables, supply and use tables, social accounting matrices and transaction matrices. It works in two stages: [TMPinvi.jl](https://github.com/econcz/TMPinvi.jl) first estimates the missing cells of a table (the *seed*), and the Generalized RAS method (GRAS) of Temurshoev, Miller and Bouwmeester (2013) then rescales the whole seed so that it meets the totals exactly within a tolerance, keeping its zeros and the signs of its cells ([How iGRAS Works](@ref how-igras-works)).

The second stage can be used on its own ("pure GRAS"): a complete table, e.g. last year's accounts, is rebalanced to new totals without the imputation (`gras` or `igras(; ..., impute = false)`, see [Pure GRAS](@ref pure-gras)).

Version 2.0 also works with uncertain data. The new totals may have standard errors and may disagree, sums of some cells (*subtotals*) may be known, and tables of earlier years show how much such tables change. iGRAS reconciles this information, updates the table and, if earlier tables are given, returns a standard error and an interval for every cell, total and subtotal ([Uncertain Totals, Subtotals and Standard Errors](@ref uncertain-totals-subtotals-and-standard-errors)). Version 2.1 adds the option `doubt` for subtotals that may be wrong. Calls written for version 1.0 return the same tables as before, up to rounding.

GRAS is described in Temurshoev, Miller and Bouwmeester (2013) and the first-stage estimator in Bolotov (2025), see [Bibliography](@ref bibliography). Version 2.2.0 of ImputedGRAS.jl implements the methodology of version 2.2.0 of the Python package [pyigras](https://github.com/econcz/pyigras); the [Julia-specific differences](@ref julia-specific-differences) are listed below. Changes between versions are listed in [CHANGELOG.md](https://github.com/econcz/ImputedGRAS.jl/blob/main/CHANGELOG.md).

The same estimator is available in Python ([pyigras](https://github.com/econcz/pyigras)), R ([rigras](https://github.com/econcz/rigras)), MATLAB and GNU Octave ([migras](https://github.com/econcz/migras)) and Stata ([`igras`](https://github.com/econcz/stata-igras)). They follow the same methodology and return the same tables up to rounding, and their READMEs and help files contain similar examples with their output.

## [Installation](@id installation)

```julia
using Pkg
Pkg.add(url="https://github.com/econcz/ImputedGRAS.jl.git", rev="v2.2.0")
```

The package requires Julia ≥ 1.10 and depends on [TMPinvi.jl](https://github.com/econcz/TMPinvi.jl), which brings TMPinv.jl and CLSPModels.jl. `Pkg.add` installs all of them from the General registry. The GRAS stage (`gras`) uses Base Julia only.

## [Quick Start](@id quick-start)

A 2 × 3 table with two unknown cells is completed by TMPinvi and balanced by GRAS:

```julia
using ImputedGRAS

# a 2 × 3 table: two cells unknown (NaN), the others observed
v     = [2.59 -2.53 3.59;
         NaN  -4.91 NaN]
b_row = [8.9, -6.2]                                    # row totals
b_col = [5.4, -6, 3.3]                                 # column totals

f = igras(; b_row, b_col, ival = v, r = 1, alpha = 1,
          gras_tolerance = 1e-12)

println("seed from TMPinvi (x_seed):"); display(round.(f.x_seed; digits = 4))
println("balanced table (x):");         display(round.(f.x; digits = 4))
println("row sums:    ", round.(vec(sum(f.x; dims = 2)); digits = 4))
println("column sums: ", round.(vec(sum(f.x; dims = 1)); digits = 4))
println("GRAS sweeps: ", f.gras.iterations, "  converged: ", f.gras.converged)
```

Output:

```text
seed from TMPinvi (x_seed):
2×3 Matrix{Float64}:
 4.0  -1.21   5.0
 1.1  -5.0   -2.0
balanced table (x):
2×3 Matrix{Float64}:
 4.4  -1.0   5.5
 1.0  -5.0  -2.2
row sums:    [8.9, -6.2]
column sums: [5.4, -6.0, 3.3]
GRAS sweeps: 22  converged: true
```

Look first at `f.x`, the balanced table, and at `f.gras.converged`. The seed `f.x_seed` is the TMPinvi estimate: it fills the two unknown cells and moves the observed ones (observations are soft in TMPinvi), but its totals are only approximately met. GRAS then rescales it until every row and column total holds.

- **The totals hold within the tolerance.** The row and column sums of `x` are the targets; `f.gras.row_error` and `f.gras.col_error` give the largest absolute gaps.
- **The structure of the seed is kept.** Zeros stay zero, positive cells stay positive and negative cells negative.
- **Failure is explicit.** A table that cannot be balanced throws an [`IGRASError`](@ref); it is never returned silently.

## Contents

```@contents
Pages = ["method.md", "uncertain.md", "examples.md", "reference.md", "troubleshooting.md", "versions.md", "citing.md", "api.md"]
Depth = 1
```
