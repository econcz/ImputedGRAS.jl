# Differences and Changes

## [Julia-Specific Differences](@id julia-specific-differences)

ImputedGRAS.jl follows the methodology of pyigras; the differences are in the interface only:

- **Keywords.** `igras` takes keywords only (`igras(; b_row, b_col, ival, ...)`); `gras` takes the seed and the totals as positional arguments and the controls as keywords.
- **Inputs.** Missing cells of the prior are `NaN`, `missing` or `nothing`; indices are 1-based. Bounds are tuples with `nothing` (or `NaN`) for an open end; a per-cell vector mixing `nothing` and numbers must be a `Vector{Any}`. `history` is a vector of matrices. The cells of `sub` are taken row by row, although Julia stores a matrix column by column: `reshape(permutedims(mask), 1, :)` turns a matrix of 0 and 1 of the size of the table into one row of `sub`.
- **In-place modification.** `preestimation` receives the processed prior and edits it in place; the caller's matrix is not changed. `gras` never modifies its seed.
- **Errors and warnings.** All errors of iGRAS are of one type, [`IGRASError`](@ref), with the message in `e.msg` (pyigras uses *IGRASInputError*, *FloatingPointError* and *RuntimeError*). The missed-total warning is a `@warn` log record and can be captured or redirected with the `Logging` standard library. Floating-point values in messages are printed the Julia way, e.g. `1.0e-10`.
- **Result object.** `show` of an `IGRASResult` prints the kind of seed and the GRAS line, without the table; the GRAS line uses full precision. With the arguments of version 2.0 it prints what was done with the older table, the totals and the subtotals instead; the figures are in the named tuples `rows`, `cols` and `subtotals` of `f.reconcile`. `summary(f, i)` returns the named tuple `(seed, gras)` instead of text. `f.sweeps` and `f.converged` belong to the TMPinvi fit; the GRAS diagnostics are in `f.gras`.

The test suite covers the stopping rule, signs, zeros, fixed cells, bounds, the rounding safeguards, pure GRAS and the integration with TMPinvi.jl. The same cases were run in all ports, which return the same tables up to rounding. Run it with

```julia
using Pkg; Pkg.test("ImputedGRAS")
```

## [What's New in 2.0.0](@id whats-new-in-200)

Version 2.0.0 adds uncertain data and standard errors. Calls written for version 1.0 return the same tables as before, up to rounding.

- **Standard errors of the totals** (`se_row`, `se_col`). The totals may disagree and are reconciled before the update.
- **Subtotals** (`b_sub`, `se_sub`, `sub`). Known sums of any cells, exact or with standard errors. With `reports = "huber"` (default) a subtotal that does not fit loses weight; with `reports = "gls"` the stated errors are taken literally.
- **Earlier tables** (`history`). Their updates show how large the errors are. Each cell, total and subtotal gets a standard error and an interval (`se`, `lower`, `upper`, `reconcile`, `level`).
- **Totals of the older table** (`a_row`, `a_col`). Together with earlier tables, the missing cells of the older table are completed to its own totals.
- **`conflict = "rescale"`** moves exact totals that disagree to their mean.
- **Bounds** are imposed, not only checked, if one of the new arguments is used.
- **Rounding noise of the first stage.** Values of at most `1e-12` times the largest cell of the first-stage table are now set to zero, also in calls written for version 1.0. Before, their sign could decide whether a call was solved or stopped with an error.
- **Documentation.** A chapter on the new method with formulas and advice, Example 9, new messages and limitations, and a longer bibliography.
