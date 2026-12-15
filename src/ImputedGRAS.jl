"""Imputation-Initialized Generalized RAS for signed rectangular tables."""
module ImputedGRAS

import TMPinvi
export igras, gras, IGRASResult, GRASResult, IGRASError

"""Invalid iGRAS inputs, infeasible support, numerical failure or nonconvergence."""
struct IGRASError <: Exception
    msg::String
end
Base.showerror(io::IO, err::IGRASError) = print(io, err.msg)
_fail(msg) = throw(IGRASError(msg))

include("balance.jl")

"""
The fitted table `x_seed`, balanced table `x`, completed `data`, original
TMPinvi `fit` and separate whole-table `gras` result. `full`, `model`,
`replaced`, `sweeps`, `converged` and `check` refer to the first stage;
they and `fit` are `nothing` after `impute=false`.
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
end

function Base.show(io::IO, ::MIME"text/plain", f::IGRASResult)
    println(io, f.fit === nothing ? "iGRAS: supplied table (no imputation)" :
                f.full ? "iGRAS: TMPinvi full seed" : "iGRAS: TMPinvi reduced seed")
    show(io, MIME"text/plain"(), f.gras)
end

"""Report the original solver summary (one-based block `i` if reduced) and balance."""
Base.summary(f::IGRASResult, i=nothing) =
    (seed=f.fit === nothing ? nothing : summary(f.fit, i), gras=f.gras)

function _seed(fit)
    any(fit.replaced) && _fail("cannot balance a fit with replaced cells")
    copy(fit.x)
end

"""
    igras(; b_row, b_col, ival=nothing, bounds=nothing, ibounds=nothing,
          preestimation=nothing, postestimation=nothing, update=false,
          zero_diagonal=false, gras_tolerance=1e-10, gras_iterations=1000,
          impute=true, kwargs...) -> IGRASResult

Call `TMPinvi.tmpinvi` once, then [`gras`](@ref) on its entire fitted `x`.
`ival` is a matrix of soft priors (`missing`, `nothing` or `NaN` for unknowns).
`update=true` restores observed values only in `data`, which can disturb
its margins. `preestimation(ival)` may edit the prior in place. `ibounds`
overrides `bounds` and may be a function of the processed prior. `postestimation`
receives the fitted model or `(model, i)` per last-sweep block. A true
`zero_diagonal` is soft; `"exact"` fixes the diagonal in both stages.

Other keywords go to TMPinvi, e.g. `r=1`, `alpha=1` (L2), `reduced=(3,3)`.
Grouped or inequality controls, `Z`, symmetrization and replaced seed cells
raise [`IGRASError`](@ref). TMPinvi and hook exceptions propagate unchanged.

`impute=false` skips TMPinvi and balances `ival` itself (pure GRAS). `ival`
must then be complete, and its zeros are structural. Bounds and
`zero_diagonal="exact"` still apply. Solver options, hooks, `update` and the
soft `zero_diagonal=true` belong to the first stage and are errors.
"""
function igras(; b_row, b_col, ival=nothing, bounds=nothing, ibounds=nothing,
               preestimation=nothing, postestimation=nothing, update=false,
               zero_diagonal=false, gras_tolerance=1e-10, gras_iterations=1000,
               impute=true, kwargs...)
    rows, cols = _controls(b_row, b_col, gras_tolerance, gras_iterations)
    impute isa Bool || _fail("impute must be true or false")
    if !impute
        if !isempty(kwargs) || preestimation !== nothing || postestimation !== nothing ||
           update != false || !(zero_diagonal == false || zero_diagonal == "exact")
            _fail("impute=false accepts no solver options, hooks, update or soft zero_diagonal")
        end
        if !(ival isa AbstractMatrix) || !all(v -> v isa Real && isfinite(v), ival)
            _fail("with impute=false, ival must be complete, real and finite")
        end
        seed = Matrix{Float64}(ival)
        limits = ibounds === nothing ? bounds :
                 ibounds isa Function ? ibounds(copy(seed)) : ibounds
        g = gras(seed, rows, cols; tolerance=gras_tolerance, iterations=gras_iterations,
                 bounds=limits, zero_diagonal)
        return IGRASResult(seed, g.x, copy(g.x), nothing, g, nothing, nothing, nothing,
                           nothing, nothing, nothing)
    end
    S = get(kwargs, :S, nothing)
    if get(kwargs, :i, 1) != 1 || get(kwargs, :j, 1) != 1 ||
       get(kwargs, :symmetric, false) != false || get(kwargs, :Z, nothing) !== nothing ||
       (S !== nothing && !iszero(S))
        _fail("require ungrouped equality margins without Z or symmetric")
    end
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
    g = gras(seed, rows, cols; tolerance=gras_tolerance, iterations=gras_iterations,
             bounds=limits, zero_diagonal=zero_diagonal == "exact" ? "exact" : false)
    data = copy(g.x)
    if Bool(update) && prior !== nothing
        observed = .!isnan.(prior)
        data[observed] = prior[observed]
    end
    IGRASResult(seed, g.x, data, fit, g, fit.full, fit.model, fit.replaced,
                fit.sweeps, fit.converged, fit.check)
end

end # module ImputedGRAS
