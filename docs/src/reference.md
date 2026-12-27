# [User Reference](@id user-reference)

```julia
igras(; b_row, b_col, ival = nothing, bounds = nothing, ibounds = nothing,
      preestimation = nothing, postestimation = nothing, update = false,
      zero_diagonal = false, gras_tolerance = 1e-10,
      gras_iterations = 1000, impute = true, a_row = nothing,
      a_col = nothing, se_row = nothing, se_col = nothing,
      b_sub = nothing, se_sub = nothing, sub = nothing,
      history = nothing, reports = "huber", conflict = "error",
      level = 0.95, doubt = false, kwargs...) -> IGRASResult

gras(seed, b_row, b_col; tolerance = 1e-10, iterations = 1000,
     bounds = nothing, zero_diagonal = false) -> GRASResult
```

All arguments of `igras` are keywords; `gras` takes the seed and the totals as positional arguments. The docstrings are collected in the [API](@ref api) page.

## [igras Keywords](@id igras-keywords)

`b_row`, `b_col` : *real vectors* (required) \
Row and column totals (ungrouped equality totals). Exact totals must have the same grand total; totals with standard errors may disagree.

`ival` : *real matrix* or `nothing`, default = `nothing` \
Prior table with `length(b_row)` rows and `length(b_col)` columns, with `NaN` (or `missing`, `nothing`) for missing cells, passed to TMPinvi. With `impute = false` it is the seed and must be complete and finite. With the arguments of version 2.0 it is the table of the older year.

`kwargs...` \
Keywords of `TMPinvi.tmpinvi` (e.g. `alpha = 1` for an L2 fit, `r`, `reduced = (3, 3)` for blocks), passed unchanged. Grouped totals (`i`, `j`, `S`), `Z` and `symmetric = true` are incompatible with balancing.

`ibounds`, `bounds` : default = `nothing` \
Cell bounds as in TMPinvi.jl: one `(low, high)` pair for all cells, or one pair per cell in row-major order (a vector of pairs or a two-column matrix), with `nothing` or `NaN` for an open end. `ibounds` may also be a function of the processed prior and overrides `bounds`. The same bounds are used by GRAS: equal ends fix a cell, and the balanced table must satisfy them. With the arguments of version 2.0, `bounds` and `ibounds` are imposed on the new table.

`preestimation`, `postestimation` : *functions* or `nothing`, default = `nothing` \
Hooks of TMPinvi.jl: `preestimation(ival)` may edit the processed prior in place; `postestimation(model)` receives the seed model (or `(model, i)` for each final block of a reduced model).

`update` : *Bool*, default = `false` \
If `true`, `data` takes the observed cells of the prior and the imputed cells of `x`.

`zero_diagonal` : *Bool* or `"exact"`, default = `false` \
`true` is a soft prior of TMPinvi only; `"exact"` fixes the diagonal at zero in both stages.

`gras_tolerance` : *Real*, default = `1e-10` \
Stopping tolerance of GRAS, in (0, 1); see [Stopping and Precision](@ref stopping-and-precision).

`gras_iterations` : *Integer*, default = `1000` \
Maximum number of GRAS sweeps.

`impute` : *Bool*, default = `true` \
If `false`, TMPinvi is not called and `ival` is balanced directly ([Pure GRAS](@ref pure-gras)).

The following arguments are new in version 2.0, `doubt` and `"bounded"` in version 2.1 ([The Four Steps](@ref the-four-steps), [Doubtful Subtotals](@ref doubtful-subtotals), [Which Setting to Use](@ref which-setting-to-use)).

`a_row`, `a_col` : *real vectors* or `nothing`, default = `nothing` \
Row and column totals of the older table `ival`. Give them if `ival` has missing cells and `history` is given: without them the cells are filled in as in version 1.0 and the earlier tables are not used. A complete `ival` has its own totals.

`se_row`, `se_col` : *real vectors*, *Real* or `nothing`, default = `nothing` \
Standard errors of the new totals, in the units of the table. `0` or `nothing` means exact.

`b_sub` : *real vector* or `nothing`, default = `nothing` \
Subtotals: known sums of some cells of the new table.

`se_sub` : *real vector*, *Real* or `nothing`, default = `nothing` \
Standard errors of the subtotals. `0` or `nothing` means exact.

`sub` : *real matrix* or `nothing`, default = `nothing` \
The cells of each subtotal: one row per subtotal and one column per cell (row by row, as in `bounds`), with 1 for the cells that belong to it and 0 for the others.

`history` : *vector of real matrices* or `nothing`, default = `nothing` \
Earlier complete tables with the same rows and columns, oldest first and equally spaced in time; the last one is one step before `ival`. The last three are used.

`reports` : `"huber"`, `"gls"` or `"bounded"`, default = `"huber"` \
Weights of the subtotals with standard errors. With `"huber"` a subtotal that is far from the rest of the information loses weight; with `"gls"` the stated standard errors are taken literally. `"bounded"` (version 2.1) also limits the pull of very precise subtotals.

`conflict` : `"error"` or `"rescale"`, default = `"error"` \
What to do if all totals are exact but their two sums differ: raise an error, or move both sums to their mean.

`level` : *Real*, default = `0.95` \
Level of the intervals, in (0, 1).

`doubt` : *Bool*, *Real*, or a vector or tuple of one or two numbers, default = `false` \
Switched on, the standard errors also cover the doubt whether a subtotal or the updated table is wrong where the two are far apart (version 2.1, [Doubtful Subtotals](@ref doubtful-subtotals)); the table does not change. true sets the prior probabilities of a wrong report and of a wrong sum of the table to 0.02 and 0.02. Two numbers from 0 to 0.5 replace them, one number replaces both; 0 means that this figure is never wrong.

## [gras Arguments](@id gras-arguments)

`seed` : *real matrix* \
Complete, real and finite table; its zeros are structural. It is not modified.

`b_row`, `b_col` : *real vectors* \
Row and column totals with the same grand total.

`tolerance` : *Real*, default = `1e-10` \
Stopping tolerance in (0, 1).

`iterations` : *Integer*, default = `1000` \
Maximum number of sweeps (a positive integer).

`bounds` : default = `nothing` \
One `(low, high)` pair or one pair per cell; equal ends fix a cell, and the result must satisfy all bounds.

`zero_diagonal` : `false` or `"exact"`, default = `false` \
`"exact"` fixes the diagonal at zero (the diagonal bounds must admit zero).

## [Returns](@id returns)

*[`IGRASResult`](@ref)* (from `igras`) with the fields

`x` : *Matrix{Float64}* \
Balanced table.

`x_seed` : *Matrix{Float64}* \
Seed passed to GRAS (the TMPinvi fit, or `ival` with `impute = false`).

`data` : *Matrix{Float64}* \
Completed data: a copy of `x`, or with `update = true` the observed cells restored.

`gras` : *[`GRASResult`](@ref)* \
Diagnostics of the balancing (below).

`fit`, `model`, `full`, `replaced`, `check`, `sweeps`, `converged` \
The TMPinvi result and its diagnostics (`nothing` if TMPinvi was not called).

With the arguments of version 2.0, `x_seed` is the complete older table (step 1), `gras` the balancing to the reconciled totals (step 3) and `x` the final table (step 4). The result then also has

`se`, `lower`, `upper` : *Matrix{Float64}* \
Standard errors and intervals of the cells; `NaN` for a cell at a limit and without earlier tables.

`reconcile` : *[`Reconciliation`](@ref)* \
What was done with the totals and subtotals, and what was learned from the earlier tables:

- `rows`, `cols`, `subtotals` : *NamedTuple* of vectors with the reported value (`given`), its stated standard error (`se_given`), the `estimate`, its `change` in stated standard errors, its new standard error (`se`) and its interval (`lower`, `upper`); `subtotals` also has the final `weight` (1 = as stated) and, with `doubt`, the probabilities `p_report` and `p_table` that the report or the sum of the table is wrong.
- `g`, `tau`, `phi`, `a`, `b` : *Float64* (`tau`: a vector of two): common growth of the totals, standard deviations of the growth of row and column totals, size of the update errors (`NaN` if it is unknown), and the variance law ``a \lvert x \rvert + b \lvert x \rvert^2`` of a cell.
- `factor` : *Float64*: the number by which the stated variances of the totals were multiplied (1 = not changed).
- `updates`, `held`, `rounds` : *Int*: earlier updates used, cells at a limit, rounds of the weights.
- `reports`, `level`, `doubt`, `route`, `notes`: the settings (`doubt`: the two prior probabilities, or `nothing` if it is off), the way the older table was completed (`"complete"`, `"history"` or `"tmpinvi"`), and a note for every fallback and for subtotals that do not fit.

*[`GRASResult`](@ref)* (from `gras`) with the fields

`x` : *Matrix{Float64}* \
Balanced table.

`converged` : *Bool* \
`true` for every returned result (failure throws an error).

`iterations` : *Int* \
Number of completed sweeps (0 if the seed already meets the totals).

`seed_error`, `error` : *Float64* \
Largest scaled gap of the seed and of the result.

`row_error`, `col_error` : *Float64* \
Largest absolute row and column gaps of the result.

## [Methods](@id methods)

`show(io, MIME("text/plain"), f)` \
An `IGRASResult` shows the kind of seed and the GRAS line, or, with the arguments of version 2.0, what was done with the older table, the totals and the subtotals, what was learned from the earlier tables, and the notes; a `GRASResult` shows one line with the sweeps, the scaled errors and the absolute gaps.

`summary(f::IGRASResult, i = nothing)` \
The named tuple `(seed, gras)`: the TMPinvi summary (block `i` of a reduced model; `nothing` with `impute = false`) and the `GRASResult`. With an argument of version 2.0 it also has `reconcile`, the `Reconciliation`.
