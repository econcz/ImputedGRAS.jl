# [User Reference](@id user-reference)

```julia
igras(; b_row, b_col, ival = nothing, bounds = nothing, ibounds = nothing,
      preestimation = nothing, postestimation = nothing, update = false,
      zero_diagonal = false, gras_tolerance = 1e-10,
      gras_iterations = 1000, impute = true, kwargs...) -> IGRASResult

gras(seed, b_row, b_col; tolerance = 1e-10, iterations = 1000,
     bounds = nothing, zero_diagonal = false) -> GRASResult
```

All arguments of `igras` are keywords; `gras` takes the seed and the totals as positional arguments. The docstrings are collected in the [API](@ref api) page.

## [igras Keywords](@id igras-keywords)

`b_row`, `b_col` : *real vectors* (required) \
Row and column totals (ungrouped equality totals with the same grand total).

`ival` : *real matrix* or `nothing`, default = `nothing` \
Prior table with `length(b_row)` rows and `length(b_col)` columns, with `NaN` (or `missing`, `nothing`) for missing cells, passed to TMPinvi. With `impute = false` it is the seed and must be complete and finite.

`kwargs...` \
Keywords of `TMPinvi.tmpinvi` (e.g. `alpha = 1` for an L2 fit, `r`, `reduced = (3, 3)` for blocks), passed unchanged. Grouped totals (`i`, `j`, `S`), `Z` and `symmetric = true` are incompatible with balancing.

`ibounds`, `bounds` : default = `nothing` \
Cell bounds as in TMPinvi.jl: one `(low, high)` pair for all cells, or one pair per cell in row-major order (a vector of pairs or a two-column matrix), with `nothing` or `NaN` for an open end. `ibounds` may also be a function of the processed prior and overrides `bounds`. The same bounds are used by GRAS: equal ends fix a cell, and the balanced table must satisfy them.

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
The TMPinvi result and its diagnostics (`nothing` with `impute = false`).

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
An `IGRASResult` shows the kind of seed and the GRAS line; a `GRASResult` shows one line with the sweeps, the scaled errors and the absolute gaps.

`summary(f::IGRASResult, i = nothing)` \
The named tuple `(seed, gras)`: the TMPinvi summary (block `i` of a reduced model; `nothing` with `impute = false`) and the `GRASResult`.
