"""
    ImputedGRAS

Imputation-Initialized Generalized RAS (iGRAS) for signed rectangular
tables: one stock `TMPinvi.tmpinvi` fit imputes the missing cells of a
table, and one generalized RAS (GRAS) balancing of the whole fitted table
makes every row and column add up to its total while keeping the signs,
the zeros and the fixed cells of the seed.

[`igras`](@ref) runs both stages; `igras(...; impute=false)` and
[`gras`](@ref) balance a complete table without the first stage (pure
GRAS). Since version 2.0 `igras` can also use totals of the older table,
uncertain new totals, subtotals and earlier tables, and then returns
standard errors. Version 2.3.0 implements the methodology of version 2.3.0
of the R package rigras and the Python package pyigras; the GRAS step
follows Temurshoev, Miller and Bouwmeester (2013).
"""
module ImputedGRAS

import TMPinvi
using LinearAlgebra: I, Symmetric, cholesky, diag, diagm, dot, logabsdet, qr,
                     svd
using Logging: NullLogger, with_logger
using SpecialFunctions: erfinv
export igras, gras, IGRASResult, GRASResult, Reconciliation, IGRASError

"""
    IGRASError(msg)

Exception type of the iGRAS routines, [`igras`](@ref) and
[`gras`](@ref): invalid inputs, infeasible signs or support, nonfinite
arithmetic, final bound violations and nonconvergence (the counterpart of
`IGRASInputError`, `FloatingPointError` and `RuntimeError` in the Python
package pyigras and of `stop()` in the R package rigras). `showerror`
prints the message alone. It can be caught selectively, e.g. with
`try … catch e; e isa IGRASError || rethrow(); … end`.

# Fields
- `msg::String`: the message.

Errors of the first stage (`TMPinviError`, `TMPinvError`, `CLSPError`) and
exceptions raised inside the hooks propagate unchanged.

# Messages and warnings

"…" stands for the variable part of a message.

**Inputs**
- `tolerance must be in (0, 1)` / `iterations must be a positive
  integer`: the stopping controls of `gras()` or the `gras_tolerance` and
  `gras_iterations` keywords of `igras()`.
- `b_row must be a nonempty real vector` / `b_row must be finite` (and
  the same for `b_col`): the totals.
- `inconsistent or nonfinite grand totals`: the row totals and the column
  totals must have the same sum (within the tolerance).
- `supply a complete real matrix matching the margins` / `nonfinite
  seed`: the seed of `gras()`.
- `invalid bounds` / `supply one (low, high) pair or one per cell` /
  `invalid lower or upper bounds` / `diagonal bounds must admit zero` /
  `standalone zero_diagonal must be false or "exact"`: the bounds and the
  diagonal.
- `impute must be true or false` / `impute=false accepts no solver
  options, hooks, update or soft zero_diagonal` / `with impute=false, ival
  must be complete, real and finite`: pure GRAS through `igras()`.
- `require ungrouped equality margins without Z or symmetric`: GRAS needs
  one row total per row and one column total per column.
- `cannot balance a fit with replaced cells`: the first stage replaced
  cells of its fit.

**Balancing**
- `infeasible signs or empty support`: a row or column whose free cells
  all have one sign cannot reach a total of the other sign, and a row or
  column without free cells must already meet its total.
- `invalid GRAS factor` / `GRAS lost a free-cell sign` / `nonfinite GRAS
  sum` / `nonfinite GRAS margin error` / `nonfinite residual targets`:
  arithmetic beyond the range of `Float64`.
- `balanced table violates bounds`: GRAS checks bounds but does not
  enforce them on free cells.
- `GRAS did not converge in … sweeps at tolerance … (error …); allow
  more sweeps or a looser tolerance`: the sweep limit was reached.

**Totals, subtotals and earlier tables**
- `… must hold … finite numbers` / `… must be a vector, not a matrix` /
  `… must not be negative` / `… must be 0 or between 1e-100 and 1e+100` /
  `… must be a complete finite numeric … x … matrix` / `sub must hold 0
  and 1, …` / `subtotals need b_sub (values) and sub (cells)` / `level must
  be a number between 0 and 1` / `doubt must be …` / `reports must be …` /
  `conflict must be …` / `update must be true or false`: the form of the
  new keywords.
- `doubt: more than 10 subtotals report the same sum of cells, or sums that
  exact totals and subtotals tie together`: combine some of these reports into
  one.
- `b_sub must be between -1e+200 and 1e+200`: check the reported values.
- `subtotal … is too far from the table …` or `doubt: the standard error of
  subtotal … is too large for the table …`: check that the subtotal and its
  standard error are in the same unit as the table.
- `inconsistent grand totals: …`: exact totals disagree; state their
  standard errors or use `conflict="rescale"`.
- `grand totals of different sign cannot be rescaled` / `the grand totals
  of the older table and of the new totals must have the same sign` / `the
  totals of a separate block of the table disagree` / `the exact totals of
  a separate block of the table disagree`: the totals cannot be reconciled.
- `… has no free cell but a nonzero exact total` / `… cannot reach the
  total … with cells of one sign`: a row or column cannot meet its total.
- `the total of … is lost in the rounding of much larger totals: …`: state a
  smaller standard error for it.
- `a_row and a_col have different sums` / `ival is complete, but its sums
  differ from a_row and a_col` / `a_row and a_col disagree with the known
  cells of ival`: the totals of the older table.
- `the last earlier table cannot be updated to the older totals: …` / `the
  missing cells cannot meet the totals a_row and a_col with the signs of
  the last earlier table; …`: a cell or a total changed its sign; supply
  the cell.
- `subtotals with standard errors, … need at least one earlier table in
  history: …` / `… need a known older cell or one more earlier table: …`:
  without it the size of the update errors is unknown.
- `no table meets the exact totals, exact subtotals and bounds` / `exact
  subtotal … contradicts …` / `bounds contradict the sign of a cell`: the
  exact information is contradictory.
- `TMPinvi is not used here: …` / `update=true needs missing cells in
  ival`: keywords of the first stage without that stage.
- `the weights of the subtotals did not settle`: more than 1,000 rounds; use
  `reports="gls"` and check the subtotals.

**Warning (`@warn` log record)**
- `GRAS: row … misses its target … by … (nonzero targets missed by at
  least their own size: …); tighten the tolerance if such totals matter`:
  the table was accepted under the scaled stopping rule, but a small
  nonzero total of large cells is missed by at least its own size.
"""
struct IGRASError <: Exception
    msg::String
end
Base.showerror(io::IO, err::IGRASError) = print(io, err.msg)
_fail(msg) = throw(IGRASError(msg))

include("balance.jl")
include("doubt.jl")
include("reconcile.jl")

"""
    IGRASResult

The result of [`igras`](@ref): the fitted table of the first stage, the
balanced table, the completed data and the diagnostics of both stages.
Printing a result shows the kind of seed and the GRAS diagnostics; with the
keywords of version 2.0 it shows the [`Reconciliation`](@ref).

# Fields
- `x_seed::Matrix{Float64}`: the seed, i.e. the complete table fitted by
  TMPinvi (or the supplied table after `impute=false`). With the keywords
  of version 2.0 it is the completed older table.
- `x::Matrix{Float64}`: the balanced table; its rows and columns add up
  to `b_row` and `b_col` within the tolerance. With the keywords of
  version 2.0 it is the final table, after the subtotals and bounds.
- `data::Matrix{Float64}`: the completed data, `x` with the observed cells
  of `ival` restored if `update=true` (its totals then need not hold);
  otherwise a copy of `x`.
- `fit::Union{Nothing,TMPinvi.TMPinviResult}`: the unchanged TMPinvi
  result.
- `gras::GRASResult`: the balancing of the whole table, see
  [`GRASResult`](@ref).
- `full::Union{Nothing,Bool}`, `model`, `replaced::Union{Nothing,
  Matrix{Bool}}`, `sweeps::Union{Nothing,Int}`,
  `converged::Union{Nothing,Bool}`, `check`: the fields of the same name
  of the TMPinvi result (one model or one model per block of a reduced
  fit). They refer to the first stage; the GRAS sweeps and convergence are
  in `gras`.
- `se`, `lower`, `upper::Union{Nothing,Matrix{Float64}}`: the standard
  errors and intervals of the cells; `NaN` for a cell at a limit and
  without earlier tables.
- `reconcile::Union{Nothing,Reconciliation}`: what was done to the totals
  and subtotals and what was learned from the earlier tables, see
  [`Reconciliation`](@ref).

After `impute=false` and without a call of TMPinvi, `fit`, `full`, `model`,
`replaced`, `sweeps`, `converged` and `check` are `nothing`. If no keyword
of version 2.0 was used, `se`, `lower`, `upper` and `reconcile` are
`nothing`.
"""
struct IGRASResult{M,C}
    x_seed::Matrix{Float64}
    x::Matrix{Float64}
    data::Matrix{Float64}
    fit::Union{Nothing,TMPinvi.TMPinviResult}
    gras::GRASResult
    full::Union{Nothing,Bool}
    model::M
    replaced::Union{Nothing,Matrix{Bool}}
    sweeps::Union{Nothing,Int}
    converged::Union{Nothing,Bool}
    check::C
    se::Union{Nothing,Matrix{Float64}}
    lower::Union{Nothing,Matrix{Float64}}
    upper::Union{Nothing,Matrix{Float64}}
    reconcile::Union{Nothing,Reconciliation}
end
IGRASResult(first_eleven::Vararg{Any,11}) =
    IGRASResult(first_eleven..., nothing, nothing, nothing, nothing)

function Base.show(io::IO, ::MIME"text/plain", f::IGRASResult)
    f.reconcile === nothing || return show(io, MIME"text/plain"(), f.reconcile)
    println(io, f.fit === nothing ? "iGRAS: supplied table (no imputation)" :
                f.full ? "iGRAS: TMPinvi full seed" :
                "iGRAS: TMPinvi reduced seed")
    show(io, MIME"text/plain"(), f.gras)
end

"""
    summary(f::IGRASResult, i=nothing)

Return a named tuple `(seed, gras)`: `seed` is the summary of the TMPinvi
fit (of the one-based block `i` of a reduced fit) and `gras` the
[`GRASResult`](@ref). After `impute=false`, `seed` is `nothing`. If a
keyword of version 2.0 was used, the tuple also has the
[`Reconciliation`](@ref) `reconcile`.
"""
function Base.summary(f::IGRASResult, i=nothing)
    s = (seed=f.fit === nothing ? nothing : summary(f.fit, i), gras=f.gras)
    f.reconcile === nothing ? s : (; s..., reconcile=f.reconcile)
end

# The first-stage fit without rounding noise: a cell of at most 1e-12 of the
# largest one gets its known value (prior), if the fit has not changed it, and
# is zero otherwise.
function _seed(fit, prior=nothing)
    any(fit.replaced) && _fail("cannot balance a fit with replaced cells")
    x = copy(fit.x)
    none = 1e-12*maximum(abs, x)
    noise = abs.(x) .<= none
    prior === nothing && (prior = zero(x))
    known = noise .& (abs.(x .- prior) .<= none)
    x[noise] .= 0
    x[known] = prior[known]
    x
end

function _ungrouped(options)
    S = get(options, :S, nothing)
    if get(options, :i, 1) != 1 || get(options, :j, 1) != 1 ||
       get(options, :symmetric, false) != false ||
       get(options, :Z, nothing) !== nothing ||
       (S !== nothing && !iszero(S))
        _fail("require ungrouped equality margins without Z or symmetric")
    end
end

"""
    igras(; b_row, b_col, ival=nothing, bounds=nothing, ibounds=nothing,
          preestimation=nothing, postestimation=nothing, update=false,
          zero_diagonal=false, gras_tolerance=1e-10, gras_iterations=1000,
          impute=true, a_row=nothing, a_col=nothing, se_row=nothing,
          se_col=nothing, b_sub=nothing, se_sub=nothing, sub=nothing,
          history=nothing, reports="huber", conflict="error", level=0.95,
          doubt=false, kwargs...) -> IGRASResult

Impute the missing cells of a table with TMPinvi and balance the whole
table by generalized RAS (GRAS).

Since version 2.0 the totals may also be estimates. Given the standard
errors of the totals, known sums of some cells (subtotals) and earlier
tables, `igras` reconciles these figures, updates the table and returns
standard errors and intervals. The extended help (`??igras`) has the
formulas and advice on the settings.

# In plain terms

A table has known row totals `b_row` and column totals `b_col`, some cells
observed and the others unknown. iGRAS fills it in two stages:

1. **Imputation.** One call of `TMPinvi.tmpinvi` fits a complete table,
   the seed `x_seed`, from the totals and the observed cells of `ival`.
   The fit treats the observed cells as soft information, so its totals
   are close to the targets but need not match them exactly.
2. **Balancing.** One call of [`gras`](@ref) rescales the whole seed until
   every row and column adds up to its total. In each row the positive
   cells are multiplied by one factor and the negative cells divided by
   it; then the same is done for the columns, and the sweeps repeat. Zeros
   stay zero, signs never change and fixed cells are not touched.
3. **Completed data.** With `update=true`, `data` is the balanced table
   with the observed cells put back; otherwise it equals `x`.

For example, with the observed cells `[2.59 -2.53 3.59; NaN -4.91 NaN]`,
row totals `[8.9, -6.2]` and column totals `[5.4, -6, 3.3]`, the TMPinvi
seed (with `r=1, alpha=1`) is `[4 -1.21 5; 1.1 -5 -2]`. Its first row adds
up to 7.79 instead of 8.9; GRAS returns `[4.4 -1 5.5; 1 -5 -2.2]`, which
meets every total.

# Applications

Typical applications are the updating of input-output tables and social
accounting matrices to new totals (pure GRAS with the base-year table as the
seed), the completion of partially observed supply and use tables, regional
tables and trade matrices, and the raking of contingency tables. For a
nonnegative seed GRAS is classical RAS, i.e. iterative proportional fitting.

# Keywords
- `b_row`, `b_col`: real vectors of the row and column totals (required).
  Exact totals must have the same sum; totals with standard errors may
  disagree.
- `ival`: a matrix of soft prior values, with `NaN`, `missing` or
  `nothing` for the unknown cells; `nothing` by default. With the keywords
  of version 2.0 it is the table of the older year.
- `bounds`: one `(low, high)` pair for all cells or one pair per cell in
  row-major order (a vector of pairs or a two-column matrix); `nothing` or
  `NaN` opens an endpoint. The bounds go to TMPinvi and are checked again
  after balancing; equal finite endpoints fix a cell. With the keywords of
  version 2.0 they are imposed on the final table.
- `ibounds`: bounds that override `bounds`; either a value like `bounds`
  or a function of the processed prior returning one.
- `preestimation`: a function called with the prior before the fit; it
  may edit the prior in place.
- `postestimation`: a function called with the fitted model, or with
  `(model, i)` for each block of the last sweep of a reduced fit.
- `update`: restore the observed cells of `ival` in `data` (`false` by
  default). The totals of `data` then need not hold.
- `zero_diagonal`: `true` passes a soft zero diagonal to TMPinvi only;
  `"exact"` fixes the diagonal at zero in both stages. `false` by default.
- `gras_tolerance`: the relative tolerance of the stopping rule, in
  `(0, 1)`; `1e-10` by default. See [`gras`](@ref).
- `gras_iterations`: the sweep limit of GRAS; `1000` by default.
- `impute`: `false` skips TMPinvi and balances `ival` itself (pure GRAS).
  `ival` must then be complete, real and finite, and its zeros are
  structural. `bounds`, `ibounds` (a function receives a copy of `ival`)
  and `zero_diagonal="exact"` still apply; solver options, hooks,
  `update` and the soft `zero_diagonal=true` belong to the first stage
  and are errors. `true` by default.
- `a_row`, `a_col`: the row and column totals of the older table `ival`.
  Give them if `ival` has unknown cells and `history` is given: without
  them the cells are filled in as in version 1.0 and the earlier tables are
  not used. A complete `ival` has its own totals.
- `se_row`, `se_col`: the standard errors of the new totals `b_row` and
  `b_col`, in the units of the table (one number for all is enough). `0` or
  `nothing` means exact.
- `b_sub`, `se_sub`: known sums of some cells of the new table (subtotals)
  and their standard errors (one number for all is enough). `0` or
  `nothing` means exact.
- `sub`: the cells of each subtotal, a matrix with one row per subtotal
  and one column per cell and 1 for the cells that belong to it. The cells
  are taken row by row, as in `bounds`.
- `history`: a vector of earlier complete tables with the same rows and
  columns, oldest first and equally spaced in time; the last one is one
  step before `ival`. The last three are used.
- `reports`: the weights of the uncertain subtotals. With `"huber"` (the
  default) a subtotal that is far from the rest of the information loses
  weight; with `"gls"` the stated standard errors are taken literally.
  `"bounded"` (version 2.1) also limits the pull of very precise subtotals.
- `conflict`: what to do if all totals are exact but their two sums differ:
  `"error"` (the default), or `"rescale"` to move both sums to their mean.
- `level`: the level of the intervals `lower` and `upper`, in `(0, 1)`;
  `0.95` by default.
- `doubt`: `true`, `false` (the default), or one or two numbers from 0 to
  0.5. If `true`, the standard errors also cover the doubt whether a
  subtotal or the updated table is wrong where the two are far apart
  (version 2.1, see the extended help); the table does not change. The prior
  probabilities of a wrong report and of a wrong sum of the table are 0.02
  and 0.02. Two numbers replace them, one number replaces both. `0` means
  that this figure is never wrong.
- `kwargs...`: other keywords go to TMPinvi, e.g. `r=1`, `alpha=1` (L2)
  or `reduced=(3,3)` (block sweeps).

Grouped or inequality controls (`i`, `j`, `S`), `Z`, `symmetric=true` and
fits with replaced seed cells throw [`IGRASError`](@ref). Exceptions of
TMPinvi and of the hooks propagate unchanged.

# Returns
An [`IGRASResult`](@ref).

# Examples
```julia
using ImputedGRAS
v = [2.59 -2.53 3.59; NaN -4.91 NaN]          # NaN = unknown
f = igras(b_row=[8.9, -6.2], b_col=[5.4, -6, 3.3], ival=v,
          r=1, alpha=1, gras_tolerance=1e-12)
round.(f.x; digits=4)                          # [4.4 -1 5.5; 1 -5 -2.2]

# pure GRAS: balance a complete table
igras(b_row=[13.75, -8.5], b_col=[8.5, -5.25, 2],
      ival=[4 -1 3; 1 -5 -2], impute=false).x  # [8 -0.25 6; 0.5 -5 -4]

# version 2.0: totals with standard errors that disagree (their sums are
# 411 and 405), one subtotal and three earlier tables
years = [[20 90 40; 10 45 100; -4 12 15],
         [21.3 93 41; 11.7 50.3 102.7; -4.3 12.3 16.3],
         [23 97.8 43; 11.6 52.4 110.5; -4.6 13.2 18.2]]
older = [23.8 100.2 48.1; 13 56.1 114; -5.3 15 19.4]
f = igras(b_row=[191, 189, 31], b_col=[34, 179, 192], ival=older,
          history=years, se_row=[4, 3, 1], se_col=[1, 2, 2],
          b_sub=[70], se_sub=[1], sub=[0 0 0 1 1 0 0 0 0])
round.(f.x; digits=1)   # [25.7 107.3 52.2; 13.3 57 119.4; -5.1 15.6 20.4]
round.(f.se; digits=1)  # [1.1 2 1.9; 0.9 1.2 2; 0.6 1 1]
```

# See also
Use `igras_reduced` to complete and balance the table in blocks,
`igras_bayes` to minimize posterior expected WAPE and `igras_dynamic`
to estimate changes and compare additional measurements.

# Extended help

## Uncertain totals and subtotals (version 2.0)

The totals of a new year are often estimates: they contain errors, and their
two sums differ. The sum of a few cells (a subtotal) may be known, for example
from a survey, and there may be tables of earlier years. The arguments from
`a_row` to `history` take all of this into account. A figure with a small
standard error counts for more than a figure with a large one, and a subtotal
that is far from all other information loses weight. The earlier tables show
how much such tables change in one step; with them, every cell gets a standard
error and an interval. This code runs only if one of these arguments is given,
or with `conflict="rescale"`. All other calls run the code of version 1.0 and
return the same tables up to rounding.

## The four steps

Tables are written as vectors of their cells, row by row. The matrix B adds up
the cells to the row and column totals, the matrix L (`sub`) to the subtotals.
A negative cell enters with its absolute value and with the opposite sign in B
and L; a zero stays zero. `M'` is the transpose and `M^+` the pseudoinverse of
a matrix M.

1. *Complete the older table.* GRAS updates the last earlier table to the
   totals of the older one (`a_row`, `a_col`); the result is q. The unknown
   cells of `ival` minimize the sum of `(z - q)^2 / |q|` subject to these
   totals; known cells and signs are kept. Without earlier tables or without
   these totals, TMPinvi fills in the cells as in version 1.0. The completed
   table is z (`x_seed`).

2. *Reconcile the new totals.* b holds the reported totals (rows, then
   columns), s their standard errors and the diagonal matrix S the squares of
   s. d is the difference of the two sums. If `d^2 / sum(s^2)` is larger than
   3.84 (1.96 squared), the stated errors are too small for this difference,
   and S is multiplied by this ratio (`factor`).

   w is `|z|` scaled to the mean of the two new sums, `m = B w` and
   `H = B diag(w) B'`. The last earlier table and the older one show the
   variances of the logarithmic growth of the row totals and of the column
   totals (the squares of `tau`, on the diagonal of T; only totals that are
   positive in both years count) and the size of the errors of an update
   (`phi`). With `V0 = H T H + phi H` and `Q = (V0 + S)^+` the common growth is
   `g = m'Q b / (m'Q m)` and the reconciled totals are
   `b^ = g m + V0 Q (b - g m)`: a compromise between the older totals times g
   and the reported ones.

   Exact totals that agree are not changed. Exact totals that disagree are an
   error, unless `conflict="rescale"` moves both sums to their mean. Without
   earlier tables the estimate only closes the gap, in proportion to the
   variances.

3. *Update the table.* [`gras`](@ref) balances z to `b^`. The result is y.

4. *Combine the table with the subtotals.* c holds the reported subtotals, the
   diagonal matrix U their squared standard errors (their errors are taken as
   independent) and V the covariance matrix of the errors of y (a cell changes
   with the variance `phi |y|`, the totals have the errors of step 2, and GRAS
   is replaced by its linear approximation). The final table is
   `x = y + K (c - L y)` with `K = V L' (L V L' + U)^+`. Every cell keeps its
   sign, and `bounds` are imposed.

   With `reports="huber"` the variance `u^2` of a subtotal at the distance e
   from the final table is replaced by `u^2 max(1, |e| / (k u))` with
   `k = 1.345` (Huber, 1964), so that its pull no longer grows with the
   distance. With `reports="bounded"` (version 2.1) a subtotal that is more
   precise than the updated table has the smaller constant
   `k = min(1.345, 1.96 u sqrt(p))`, where p is its diagonal element of
   `P = (L V L' + U)^+`. The pull of a single subtotal then grows only up to a
   distance of 1.96 joint standard errors of the report and the updated table.
   With `reports="gls"` the stated standard errors are taken literally. Exact
   subtotals are met exactly.

   If the subtotals contradict the updated table more than all standard errors
   allow, a note names the subtotal with the largest distance in standard
   errors, given all others. The limit is `d'P d > 3.84 r` with `d = c - L y`
   and r independent subtotals. The note cannot tell whether a subtotal or a
   total is wrong, whether standard errors are too small, or whether the cells
   have really changed.

## Standard errors and intervals

The error of an updated cell of size `|y|` has the variance `a |y| + b |y|^2`.
One pair a, b for all cells is fitted to up to three earlier updates: each
known table is updated from the one before it by GRAS with its true totals and
compared with the truth. The errors of the completed cells, of the totals and
of the common growth are added; the subtotals then reduce the variance by the
formulas of step 4. `lower` and `upper` are the estimate minus and plus 1.96
standard errors for `level=0.95`. The interval of a cell ends at zero or at a
bound if it would cross it, because the sign of the cell is known. A cell at a
limit has no standard error, and without earlier tables, or if no earlier
update can be judged, there are none at all.

## Doubtful subtotals (version 2.1)

If a subtotal is far from the updated table, one of the two figures is probably
wrong, and one report alone does not show which one. The standard errors of
step 4 do not cover this doubt. With `doubt` three explanations are weighed for
every sum: both figures are as good as their standard errors say; a report is
wrong; the updated table is wrong there, because the cells have really changed.
A wrong figure has one more error with the variance `99 (v + u^2)`, where v is
the variance of the updated sum and `u^2` the harmonic mean of the variances of
its reports. If the two figures are more than ten standard errors apart, this
error is as large as their distance, so that a wrong unit does not make correct
subtotals doubtful. The prior probability is 0.02 for a wrong report and 0.02
for a wrong sum of the table, as in a model of Taplin and Raftery (1994). If
`u^2` is larger than `100 v`, the prior odds of a wrong sum of the table are
multiplied by `(100 v / u^2)^2`: a report that says almost nothing changes
almost nothing, and if such a report is far from the table, it is more probably
the wrong one of the two figures. A report and its sum of the table are never
taken as wrong at the same time. All subtotals are judged together, so that two
reports of one sum can support each other. Sums that exact totals and exact
subtotals tie together count as one sum, with at most 10 reports. If a report
has a gross error, its sum of the table counts as right, because the two are
never taken as wrong at the same time; other reports of this sum that are far
from the table are then called wrong, too. Correct or leave out such a report,
and repeat the call.

The table does not change. The new variance is the variance of the average of
all explanations plus the squared distance of this average from the table.
`p_report` and `p_table` are the probabilities that the report or the sum of
the table is wrong. If nothing is unusual, the standard errors change little.
If a report is far away, they become much larger: this is a warning, and a
person should look at the report. Up to 1,594,323 combinations of explanations
are all calculated (13 sums with one report each have as many), of more only
the most probable ones; a note tells if the probabilities are then approximate.
In a simulation with subtotals wrong by 50%, the 95% intervals of these sums
contained the true sum in 83% of the cases (46% without `doubt`); if the cells
had really changed by 50%, in 82% (39%); if nothing was unusual, in 96% (94%).

## Which setting to use

- *Standard errors of the totals are known, at least roughly:* give `se_row`
  and `se_col` (one number for all rows or columns is enough) and, if possible,
  `history`.
- *Only past revisions of a figure are known:* the 90% quantile of the absolute
  revisions divided by 1.645 is a usable standard error. A revision is the
  distance between two editions and not from the truth, so this is a lower
  limit, and with few revisions it is uncertain.
- *Some subtotals are doubtful:* keep `reports="huber"`. The final `weight` and
  the notes show which subtotals do not fit; `doubt` also corrects the standard
  errors. `"bounded"` is a choice for precise subtotals if wrong reports are
  more likely than real changes of the cells. If all subtotals and their
  standard errors can be trusted, `"gls"` takes them literally.
- *The totals disagree and no standard errors are known:* `conflict="rescale"`
  is a convention, not an estimate. If one set of totals is better than the
  other, rough standard errors say so.
- *A new total is not known:* give a rough value with a very large standard
  error. The total then follows from the other figures.
- *There are no earlier tables:* totals with standard errors are still
  reconciled, but the results have no standard errors. Subtotals with standard
  errors need at least one earlier table.
- *Cells of the older table are missing:* give its own totals (`a_row`,
  `a_col`) and `history`.
- *The totals are exact, agree, and nothing else is known:* leave the new
  arguments out.

## Limits of the arguments of version 2.0

- **Stated errors.** The standard errors and intervals are valid only if the
  stated standard errors of the totals and subtotals are.
- **Approximation.** The standard errors come from a linear approximation of
  GRAS and from at most three earlier updates. The estimates of steps 2 and 4
  are optimal only for this linearized model with known variances.
- **Gross errors.** `reports="gls"` is sensitive to a wrong subtotal.
  `reports="huber"` is less sensitive but not immune, and its standard errors
  are approximate, because the final weights are treated as known.
  `reports="bounded"` limits the harm of a precise wrong subtotal further, but
  a right one that shows a real change of the cells loses weight in the same
  way, and it does not help where two subtotals contradict each other. A
  subtotal with the standard error 0 has no limit. These settings concern the
  subtotals only: a wrong total is noticed only if the two grand totals
  disagree or if the subtotals contradict the updated table.
- **Doubt.** `doubt` does not make the table more exact. It does not see a
  wrong subtotal near the updated table, it believes two subtotals with the
  same mistake, and its probabilities are rough.
- **Cells at a limit** have no standard error and no interval.
- **Earlier tables** must be complete, have the same rows and columns and be
  equally spaced in time. If none of the earlier updates has an error, *a* =
  *b* = 0, and the standard errors contain only the errors of the totals and
  subtotals.
- **Length of the update.** The standard errors are meant for a new table that
  is about as far from the older one as the earlier tables are from each other.
  In a test with yearly tables the 95% intervals of the cells held in 91% of
  the cases for a new table three years away and in 86% for five years. Earlier
  tables as far apart as the new one did not help: the intervals held in 97 to
  98% of the cases, but they were two to three times as wide, and the table did
  not become more exact.
- **Signs and zeros** are those of the older table and do not change.
- **Small units.** The tolerance of GRAS is relative to at least 1. Tables
  whose cells are far below 1 need larger units or a smaller `gras_tolerance`.

## Monte Carlo comparison of iGRAS 1.0 to 2.3

**Which method to use.** Use Huber (the default) if the accuracy of the
subtotals is uncertain. Use GLS if their stated standard errors are reliable,
and bounded weights if large reporting errors are likely. Use the Bayesian
method for prior information or dependent reports. Use the dynamic method to
compare plausible changes over time or to select a further measurement, given
complete past tables and exact current totals.

Mean weighted absolute percentage error (WAPE). On each draw, divide the sum of
the absolute cell errors by the sum of the absolute true cell values and
multiply by 100. Cases: (1) small errors as stated; (2) large errors as stated;
(3) threefold error scale for totals; (4) one total raised by 50%; (5)
threefold error scale for subtotals; (6) 30% of subtotals shifted by 50%; (7)
exact totals.

|iGRAS|(1)|(2)|(3)|(4)|(5)|(6)|(7)|
|:--|--:|--:|--:|--:|--:|--:|--:|
|1.0|32.59|34.80|39.99|36.59|33.70|33.69|32.48|
|2.0 Huber|8.63|9.96|11.18|10.96|10.00|10.50|8.45|
|2.0 GLS|8.60|9.95|11.10|10.94|10.28|12.86|8.41|
|2.1 Huber|8.63|9.96|11.18|10.96|10.00|10.50|8.45|
|2.1 bounded|8.64|9.97|11.20|10.97|9.93|9.93|8.46|
|2.2 Bayes|9.75|12.51|11.97|12.72|11.73|13.53|8.54|
|2.3 dynamic|9.41|11.06|12.62|12.10|10.55|10.30|9.24|

The same 10,240 simulated tables were used for all versions. The table for 1.0
is obtained in one call (CLSP-PI + pure GRAS). Version 2.3 retains the Huber
(default), GLS and bounded options of igras. They differ in the treatment of
outlying subtotals. Bayes uses the stated standard errors and one historical
regime. The dynamic method takes the completed older table and the working
totals from steps 1 to 3 of iGRAS, then uses the reported subtotals once. Mean
WAPE is calculated on the draws solved by all the methods in each case. The
numbers of common draws in cases 1 to 7 are 10,239, 10,239, 10,239, 10,230,
10,239, 10,234, 10,239. GLS gave the lowest mean WAPE in cases 1 to 4 and 7.
The bounded method gave the lowest mean in cases 5 and 6, where the errors in
the subtotals were larger than stated. The nominal 95% intervals of the dynamic
method covered 11.4% to 13.7% of the nonzero true values. They describe
uncertainty among the candidate tables with the working totals held fixed. Of
112,640 Bayesian fits in version 2.2, 26 stopped. A separate check of these 26
inputs in version 2.3 gave 20 estimates. In six cases the bounds left too
little probability for the approximation. The figures retain the original
results.

## Monte Carlo comparison

Mean WAPE (the sum of the absolute errors of all cells in percent of the sum of
the absolute true values; lower is better) in a simulation with 10,240 draws.
Cases: (1) errors as stated, small; (2) errors as stated, large; (3) all totals
3 times worse than stated; (4) one total 50% too high; (5) subtotals 3 times
worse than stated; (6) 30% of subtotals wrong by 50%; (7) exact totals.

|Method|(1)|(2)|(3)|(4)|(5)|(6)|(7)|
|:--|--:|--:|--:|--:|--:|--:|--:|
|iGRAS 2.0, huber|8.63|9.96|11.18|10.97|10.00|10.50|8.45|
|iGRAS 2.0, gls|8.60<|9.95<|11.10<|10.94<|10.29|12.86|8.42<|
|iGRAS 1.0 (CLSP-PI + pure GRAS)|32.58|34.80|39.97|36.60|33.69|33.69|32.48|
|GLS balancing|9.37|11.82|11.72|12.35|11.23|13.13|8.65|
|Entropy, 3 points|9.90|13.34|18.88|15.41|17.06|23.73|9.67|
|Entropy, learned|9.22|11.77|11.61|12.27|11.13|13.02|8.43<|
|Gen. cross-entropy|11.06|14.69|20.52|16.04|12.88|12.88|10.81|
|KRAS|9.84|13.78|19.72|15.69|17.08|23.87|9.56|
|MKRAS|9.03|12.20|17.38|13.32|10.61|10.61|8.82|
|MR-GRAS|9.48|12.62|17.91|13.80|12.28|15.08|9.28|

`=` marks a tie with iGRAS 2.0, huber (within 2 Monte Carlo standard errors),
`<` a method that is more accurate. iGRAS 1.0 fills in the missing cells by
convex least squares programming with prior information (CLSP-PI) and balances
the completed table by pure GRAS. It is used in one call: the missing cells are
filled in from the new totals. In a check with 640 draws of case 1 its WAPE
fell from 32.8 to 14.3 when the older table was first completed to its own
totals. A new table is estimated from an older table with missing cells, three
earlier tables, and totals and subtotals with errors; seed 62000000, December
26, 2026, rigras 2.0.0. Results on simulated tables need not hold for a given
real table. The manual has the design, the differences with their standard
errors and the coverage of the intervals.

## Relation to other methods

Steps 2 and 4 adjust accounts by the reliability of their entries, an idea of
Stone, Champernowne and Meade (1942). IGRAS of Huang, Kobayashi and Tanji
(2008) means "Improved GRAS" and is a different method. The manual has all
rules in detail, a worked example with its output, a Monte Carlo comparison
with other methods and the literature.
"""
function igras(; b_row, b_col, ival=nothing, bounds=nothing, ibounds=nothing,
               preestimation=nothing, postestimation=nothing, update=false,
               zero_diagonal=false, gras_tolerance=1e-10,
               gras_iterations=1000, impute=true, a_row=nothing,
               a_col=nothing, se_row=nothing, se_col=nothing, b_sub=nothing,
               se_sub=nothing, sub=nothing, history=nothing, reports="huber",
               conflict="error", level=0.95, doubt=false, kwargs...)
    reports in ("huber", "gls", "bounded") ||
        _fail("reports must be \"huber\", \"gls\" or \"bounded\"")
    conflict in ("error", "rescale") ||
        _fail("conflict must be \"error\" or \"rescale\"")
    level isa AbstractArray && length(level) == 1 && (level = only(level))
    _real(level) && 0 < level < 1 && 0 < Float64(level) < 1 ||
        _fail("level must be a number between 0 and 1")
    doubt = _shares(doubt)
    impute isa Bool || _fail("impute must be true or false")
    # Without a new keyword the code of version 1.0 runs.
    if conflict == "rescale" ||
       any(!isnothing, (a_row, a_col, se_row, se_col, b_sub, se_sub, sub,
                        history))
        _ungrouped(kwargs)
        update isa Integer && update in (0, 1) ||
            _fail("update must be true or false")
        fit(r, c, hook) =
            TMPinvi.tmpinvi(; b_row=r, b_col=c, ival, ibounds=hook,
                            preestimation, postestimation, update,
                            zero_diagonal, kwargs...)
        bounds_of(v) = ibounds === nothing ? bounds :
                       ibounds isa Function ? ibounds(v) : ibounds
        hooked = preestimation !== nothing
        solver = !isempty(kwargs) || hooked || postestimation !== nothing
        n = _reconcile(b_row, b_col, ival, fit, bounds_of, solver, hooked,
                       impute, Bool(update), zero_diagonal, gras_tolerance,
                       gras_iterations, a_row, a_col, se_row, se_col, b_sub,
                       se_sub, sub, history, reports, conflict, level, doubt)
        stage = n.fit === nothing ? ntuple(_ -> nothing, 6) :
                (n.fit.full, n.fit.model, n.fit.replaced, n.fit.sweeps,
                 n.fit.converged, n.fit.check)
        return IGRASResult(n.seed, n.x, n.data, n.fit, n.gras, stage...,
                           n.se, n.lower, n.upper, n.reconcile)
    end
    rows, cols = _controls(b_row, b_col, gras_tolerance, gras_iterations)
    if !impute
        if !isempty(kwargs) || preestimation !== nothing ||
           postestimation !== nothing || update != false ||
           !(zero_diagonal == false || zero_diagonal == "exact")
            _fail("impute=false accepts no solver options, hooks, " *
                  "update or soft zero_diagonal")
        end
        if !(ival isa AbstractMatrix) ||
           !all(v -> v isa Real && isfinite(v), ival)
            _fail("with impute=false, ival must be complete, real and finite")
        end
        seed = Matrix{Float64}(ival)
        limits = ibounds === nothing ? bounds :
                 ibounds isa Function ? ibounds(copy(seed)) : ibounds
        g = gras(seed, rows, cols; tolerance=gras_tolerance,
                 iterations=gras_iterations, bounds=limits, zero_diagonal)
        return IGRASResult(seed, g.x, copy(g.x), nothing, g, nothing,
                           nothing, nothing, nothing, nothing, nothing)
    end
    _ungrouped(kwargs)
    # Stock TMPinvi calls this once after validating and processing ival.
    prior = limits = nothing
    function resolve(v)
        effective = ibounds === nothing ? bounds :
                    ibounds isa Function ? ibounds(v) : ibounds
        prior = v === nothing ? nothing : copy(v)
        limits = deepcopy(effective)
        effective
    end
    fit = TMPinvi.tmpinvi(; b_row=rows, b_col=cols, ival, ibounds=resolve,
                          preestimation, postestimation, update, zero_diagonal,
                          kwargs...)
    seed = _seed(fit, prior)
    g = gras(seed, rows, cols; tolerance=gras_tolerance,
             iterations=gras_iterations, bounds=limits,
             zero_diagonal=zero_diagonal == "exact" ? "exact" : false)
    data = copy(g.x)
    if Bool(update) && prior !== nothing
        observed = .!isnan.(prior)
        data[observed] = prior[observed]
    end
    IGRASResult(seed, g.x, data, fit, g, fit.full, fit.model, fit.replaced,
                fit.sweeps, fit.converged, fit.check)
end

include("bayes/BayesianIGRAS.jl")
using .BayesianIGRAS: igras_bayes, igras_reduced
export igras_bayes, igras_reduced
include("DynamicIGRAS.jl")
using .DynamicIGRAS: igras_dynamic
export igras_dynamic

end # module ImputedGRAS
