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
standard errors. Version 2.0.0 implements the methodology of version 2.0.0
of the R package rigras and the Python package pyigras; the GRAS step
follows Temurshoev, Miller and Bouwmeester (2013).
"""
module ImputedGRAS

import TMPinvi
using LinearAlgebra: I, Symmetric, diag, diagm, dot, eigen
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
- `… must hold … finite numbers` / `… must not be negative` / `… must be a
  complete finite numeric … x … matrix` / `sub must hold 0 and 1, …` /
  `subtotals need b_sub (values) and sub (cells)` / `level must be a
  number between 0 and 1` / `reports must be …` / `conflict must be …`:
  the form of the new keywords.
- `inconsistent grand totals: …`: exact totals disagree; state their
  standard errors or use `conflict="rescale"`.
- `grand totals of different sign cannot be rescaled` / `the grand totals
  of the older table and of the new totals must have the same sign` / `the
  totals of a separate block of the table disagree` / `the exact totals of
  a separate block of the table disagree`: the totals cannot be reconciled.
- `… has no free cell but a nonzero exact total` / `… cannot reach the
  total … with cells of one sign`: a row or column cannot meet its total.
- `a_row and a_col have different sums` / `ival is complete, but its sums
  differ from a_row and a_col` / `a_row and a_col disagree with the known
  cells of ival`: the totals of the older table.
- `the last earlier table cannot be updated to the older totals: …` / `the
  missing cells cannot meet the totals a_row and a_col with the signs of
  the last earlier table; …`: a cell or a total changed its sign; supply
  the cell.
- `subtotals with standard errors, … need at least one earlier table in
  history: …`: without it the size of the update errors is unknown.
- `no table meets the exact totals, exact subtotals and bounds` / `exact
  subtotal … contradicts …` / `bounds contradict the sign of a cell`: the
  exact information is contradictory.
- `TMPinvi is not used here: …` / `update=true needs missing cells in
  ival`: keywords of the first stage without that stage.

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
include("reconcile.jl")

"""
    IGRASResult

The result of [`igras`](@ref): the fitted table of the first stage, the
balanced table, the completed data and the diagnostics of both stages.
Printing a result shows the kind of seed and the GRAS diagnostics.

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

function _seed(fit)
    any(fit.replaced) && _fail("cannot balance a fit with replaced cells")
    copy(fit.x)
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
          kwargs...) -> IGRASResult

Impute the missing cells of a table with TMPinvi and balance the whole
table by generalized RAS (GRAS).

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
  Their sums must agree.
- `ival`: a matrix of soft prior values, with `NaN`, `missing` or
  `nothing` for the unknown cells; `nothing` by default.
- `bounds`: one `(low, high)` pair for all cells or one pair per cell in
  row-major order (a vector of pairs or a two-column matrix); `nothing` or
  `NaN` opens an endpoint. The bounds go to TMPinvi and are checked again
  after balancing; equal finite endpoints fix a cell.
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
  They are needed if `ival` has unknown cells and `history` is given. A
  complete `ival` has its own totals.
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
- `conflict`: what to do if all totals are exact but their two sums differ:
  `"error"` (the default), or `"rescale"` to move both sums to their mean.
- `level`: the level of the intervals `lower` and `upper`, in `(0, 1)`;
  `0.95` by default.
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
```
"""
function igras(; b_row, b_col, ival=nothing, bounds=nothing, ibounds=nothing,
               preestimation=nothing, postestimation=nothing, update=false,
               zero_diagonal=false, gras_tolerance=1e-10,
               gras_iterations=1000, impute=true, a_row=nothing,
               a_col=nothing, se_row=nothing, se_col=nothing, b_sub=nothing,
               se_sub=nothing, sub=nothing, history=nothing, reports="huber",
               conflict="error", level=0.95, kwargs...)
    reports in ("huber", "gls") ||
        _fail("reports must be \"huber\" or \"gls\"")
    conflict in ("error", "rescale") ||
        _fail("conflict must be \"error\" or \"rescale\"")
    impute isa Bool || _fail("impute must be true or false")
    # Without a new keyword the code of version 1.0 runs unchanged.
    if conflict == "rescale" ||
       any(!isnothing, (a_row, a_col, se_row, se_col, b_sub, se_sub, sub,
                        history))
        _ungrouped(kwargs)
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
                       se_sub, sub, history, reports, conflict, level)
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
    seed = _seed(fit)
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

end # module ImputedGRAS
