"""
    GRASResult

Result of [`gras`](@ref): the balanced table and its diagnostics. A result
is returned only when every row and column total is met within the
requested tolerance; every failure throws [`IGRASError`](@ref) instead.

# Fields
- `x::Matrix{Float64}`: the balanced table, with the dimensions of the
  seed.
- `converged::Bool`: always `true` for a returned result.
- `iterations::Int`: the number of completed sweeps (one row pass and one
  column pass each); `0` when the seed already met every total.
- `seed_error::Float64`: the largest gap over all rows and columns of the
  seed, each divided by its scale (see [`gras`](@ref)).
- `error::Float64`: the same scaled gap for the balanced table; at most
  the tolerance.
- `row_error::Float64`, `col_error::Float64`: the largest absolute row
  and column gaps of the balanced table, in the units of the table.
"""
struct GRASResult
    x::Matrix{Float64}
    converged::Bool
    iterations::Int
    seed_error::Float64
    error::Float64
    row_error::Float64
    col_error::Float64
end

function Base.show(io::IO, ::MIME"text/plain", g::GRASResult)
    print(io, "GRAS: ", g.iterations, " sweeps, scaled error ",
          g.seed_error, " -> ", g.error, ", absolute row/column gaps ",
          g.row_error, ", ", g.col_error)
end

_real(x) = x isa Real && !(x isa Bool)
function _target(v, name)
    (v isa AbstractVector || (v isa AbstractMatrix && min(size(v)...) == 1)) &&
        !isempty(v) && all(_real, v) ||
        _fail("$name must be a nonempty real vector")
    a = Vector{Float64}(vec(v))
    all(isfinite, a) || _fail("$name must be finite")
    a
end

function _within(gap, values, target, scale, tol)
    # Rounded quantities preserve order except on ties. Resolve those
    # with exact dyadic rationals, including the product on the right.
    cutoff = Float64(tol) * scale
    abs(gap) == cutoff || return abs(gap) < cutoff
    exact = Rational{BigInt}
    abs(sum(exact, values) - exact(target)) <=
        exact(Float64(tol)) * exact(scale)
end

function _controls(b_row, b_col, tolerance, iterations)
    _real(tolerance) && 0 < Float64(tolerance) < 1 ||
        _fail("tolerance must be in (0, 1)")
    _real(iterations) && 1 <= iterations <= typemax(Int32) &&
        isinteger(iterations) ||
        _fail("iterations must be a positive integer")
    r, c = _target(b_row, "b_row"), _target(b_col, "b_col")
    totals = [r; -c]
    _within(_fsum(totals), totals, 0.0, max(1.0, maximum(abs, totals)),
            tolerance) ||
        _fail("inconsistent or nonfinite grand totals")
    r, c
end

function _limits(bounds, m, n, zero_diagonal)
    side(x) = x === nothing || _real(x)
    pair(v) = v isa Union{Tuple,AbstractVector} && length(v) == 2 &&
        all(side, v)
    endpoint(x, open) = x === nothing || isnan(x) ? open : Float64(x)
    pairs = if bounds === nothing
        [(nothing, nothing)]
    elseif bounds isa AbstractMatrix
        eachrow(bounds)
    elseif pair(bounds)
        [bounds]
    elseif bounds isa Union{Tuple,AbstractVector}
        bounds
    else
        _fail("invalid bounds")
    end
    length(pairs) in (1, m*n) && all(pair, pairs) ||
        _fail("supply one (low, high) pair or one per cell")
    lo, hi = Matrix{Float64}(undef, m, n), Matrix{Float64}(undef, m, n)
    for i in 1:m, j in 1:n
        a, b = pairs[length(pairs) == 1 ? 1 : (i-1)*n+j]
        l, h = endpoint(a, -Inf), endpoint(b, Inf)
        l <= h && l != Inf && h != -Inf ||
            _fail("invalid lower or upper bounds")
        lo[i,j], hi[i,j] = l, h
    end
    if isequal(zero_diagonal, "exact")
        for i in 1:min(m, n)
            lo[i,i] <= 0 <= hi[i,i] || _fail("diagonal bounds must admit zero")
            lo[i,i] = hi[i,i] = 0.0
        end
    elseif zero_diagonal !== false
        _fail("standalone zero_diagonal must be false or \"exact\"")
    end
    lo, hi
end

function _support(p, n, b, within)
    if (p && !n && b <= 0) || (n && !p && b >= 0) ||
       (!p && !n && !within)
        _fail("infeasible signs or empty support")
    end
end

# A single square root preserves exact products such as 300000*1200000.
# Split off the exponents so the product itself stays in range.
function _geomean(p, n)
    x, i = frexp(p)
    y, j = frexp(n)
    e = i + j
    ldexp(sqrt(ldexp(x*y, mod(e, 2))), fld(e, 2))
end

# Positive root for nonnegative b. Negative margins swap the two signs.
function _factor(p, n, b)
    iszero(n) && return b/p
    g = _geomean(p, n)
    s = max(g, b)
    t = b/s
    q = g/s
    h = (sqrt(t*t + 4*(q*q)) + t)/2
    # Form the positive mass first unless near the exponent limits.
    2.0^-900 <= s <= 2.0^900 ? (s*h)/p : (s/p)*h
end

function _mass(x)
    # Keep sum(x) = p*u², scaling each sign separately so that a tiny
    # opposing mass is not lost when the large mass needs headroom.
    u = maximum(x) > 2.0^900 ? 2.0^32 : 1.0
    _fsum(u == 1 ? x : x ./ (u*u)), u
end

function _project!(p, n, b, gap)
    iszero(gap) && return  # the exact root is one
    edges = count(!iszero, p) + count(!iszero, n)
    edges == 0 && return
    if edges == 1
        # Cancel the ratio before rounding (it can even exceed Float64).
        p .= ifelse.(p .> 0, b, 0.0)
        n .= ifelse.(n .> 0, -b, 0.0)
    elseif edges == 2 && iszero(b)
        # Opposite cells have a common magnitude. Round it just once.
        g = _geomean(maximum(p), maximum(n))
        p .= ifelse.(p .> 0, g, 0.0)
        n .= ifelse.(n .> 0, g, 0.0)
    else
        # Solve for the reciprocal when b < 0: a margin and its negative
        # then have exactly opposite rounded projections.
        if b < 0
            p, n, b = n, p, -b
        end
        while true
            pp, u = _mass(p)
            nn, v = _mass(n)
            # Substitution a = z*v/u gives pp*z - nn/z = b/(u*v).
            a = _factor(pp, nn, b/(u*v)) * (v/u)
            # Factor an extreme ratio into representable power-of-two
            # steps, recomputing the residual multiplier after each step.
            step = a > 2.0^1000 ? 2.0^512 : a < 2.0^-1000 ? 2.0^-512 : a
            isfinite(step) && step > 0 || _fail("invalid GRAS factor")
            p .*= step
            n ./= step
            step == a && break
            count(!iszero, p) + count(!iszero, n) == edges ||
                _fail("GRAS lost a free-cell sign")
        end
    end
end

# Grow a nonoverlapping expansion using FastTwoSum. Include -target before
# rounding: sum(row) - target may lose every significant bit of the residual.
function _fsum(values, target=0.0)
    parts = Vector{Float64}(undef, length(values) + 1)
    parts[1] = -target
    n = iszero(target) ? 0 : 1
    for x in values
        iszero(x) && continue
        j = 0
        for i in 1:n
            y = parts[i]
            if abs(x) < abs(y)
                x, y = y, x
            end
            hi = x + y
            if !isfinite(hi)
                # Retry an overflowing partial sum without sacrificing
                # small terms that survive cancellation of the large ones.
                exact = Rational{BigInt}
                total = Float64(sum(exact, values) - exact(target))
                isfinite(total) || _fail("nonfinite GRAS sum")
                return total
            end
            lo = y - (hi - x)
            if !iszero(lo)
                j += 1
                parts[j] = lo
            end
            x = hi
        end
        n = j
        if !iszero(x)
            n += 1
            parts[n] = x
        end
    end
    n == 0 && return 0.0
    hi = parts[n]
    while n > 1
        n -= 1
        x = hi
        hi = x + parts[n]
        lo = parts[n] - (hi - x)
        if !iszero(lo)
            # A lower part of the same sign can break a half-way tie.
            if n > 1 && sign(lo) == sign(parts[n-1]) && (hi + 2lo) - hi == 2lo
                hi += 2lo
            end
            break
        end
    end
    hi
end

_rows(x, r) = map(_fsum, eachrow(x), r)
_cols(x, c) = map(_fsum, eachcol(x), c)

# A terminal edge has a forced value. Its multiplier can be recovered
# in reverse order without affecting a cycle. Leave the core unchanged.
function _forced_projection(free, fixed, r, c)
    left = free .!= 0
    x = copy(fixed)
    while true
        changed = false
        for (mask, cells, targets) in ((left, x, r),
                                       (transpose(left), transpose(x), c))
            for i in eachindex(targets)
                row = view(mask, i, :)
                count(row) == 1 || continue
                j = findfirst(row)
                cells[i,j] = -_fsum(view(cells, i, :), targets[i])
                mask[i,j] = false
                changed = true
            end
        end
        changed || break
    end
    x[left] .= free[left]
    all(iszero, _rows(x, r)) && all(iszero, _cols(x, c)) || return nothing
    x .-= fixed
    all(sign.(x) .== sign.(free)) ? x : nothing
end

# The table is accepted, but a nonzero target is missed by its own size.
function _warn_missed(y, r, c)
    t = [r; c]
    gap = abs.([_rows(y, r); _cols(y, c)])
    missed = findall((t .!= 0) .& (gap .>= abs.(t)))
    isempty(missed) && return
    i = first(missed)
    name = i <= length(r) ? "row $i" : "column $(i - length(r))"
    @warn "GRAS: $name misses its target $(t[i]) by " *
          "$(round(gap[i]; sigdigits=6)) (nonzero targets missed by " *
          "at least their own size: $(length(missed))); " *
          "tighten the tolerance if such totals matter"
    nothing
end

"""
    gras(seed, b_row, b_col; tolerance=1e-10, iterations=1000,
         bounds=nothing, zero_diagonal=false) -> GRASResult

Balance a complete real table to row and column totals by generalized RAS
(GRAS; Temurshoev, Miller and Bouwmeester, 2013), without fitting a model
and without modifying `seed`.

# In plain terms

GRAS changes a table as little as possible, in relative terms, until its
rows and columns add up to the requested totals:

1. **Row pass.** For each row, find one multiplier ``z > 0``. Multiply the
   positive cells of the row by ``z`` and divide its negative cells by
   ``z``, so that the row adds up to its target. With ``p`` the sum of the
   positive cells and ``n`` the absolute sum of the negative cells, ``z``
   solves ``p z - n / z = t``.
2. **Column pass.** Do the same for every column. This usually disturbs
   the rows a little.
3. **Repeat.** A row pass and a column pass form one *sweep*. Sweeps are
   repeated until every row and column total is met within the tolerance.

Three properties follow. A zero stays zero, so no new entries appear. A
free cell keeps its sign. The answer is the same as multiplying the
positive cells of the seed by ``r_i s_j`` and dividing its negative cells
by ``r_i s_j``, for one factor per row and one per column.

For example, the seed `[4 -1 3; 1 -5 -2]` with row totals `[13.75, -8.5]`
and column totals `[8.5, -5.25, 2]` needs 28 sweeps at the default
tolerance. In the first row pass, row 1 has ``p = 7`` and ``n = 1``, so
``z = 2.0345`` and the row becomes `[8.138 -0.4915 6.1035]`. The result
is `[8 -0.25 6; 0.5 -5 -4]`, i.e. row factors `(4, 1)` and column factors
`(0.5, 1, 0.5)`: ``4 \\cdot 4 \\cdot 0.5 = 8`` and
``-1 / (4 \\cdot 1) = -0.25``.

# Formal statement

Let p_ij = max(a_ij, 0) and n_ij = max(-a_ij, 0) be the positive and
negative parts of the free cells of the seed, and let the row and column
targets be net of the fixed cells. GRAS returns x_ij = r_i s_j p_ij - n_ij /
(r_i s_j) with multipliers r_i, s_j > 0 such that every row and column meets
its target; this solution minimizes the information loss sum |a_ij| z_ij
ln(z_ij / e), z_ij = x_ij / a_ij (Temurshoev, Miller and Bouwmeester, 2013).
Each sweep solves P z - N / z = t for every row and then every column, with
P and N the current positive and negative masses of the line and t its
target: z = (t + sqrt(t^2 + 4 P N)) / (2 P), or z = -N / t if P = 0. For a
nonnegative seed the method reduces to classical RAS, i.e. iterative
proportional fitting (Deming and Stephan, 1940), which preserves every odds
ratio of the seed; GRAS extends it to tables with negative cells (Junius and
Oosterhaven, 2003).

# Stopping and precision

The seed is checked at sweep zero and after every full sweep. A row or
column is met when its absolute gap is at most `tolerance` times its
*scale*: the largest of 1, `abs(target)` and the largest absolute free
cell of that row or column (fixed cells do not count). The tolerance is
therefore relative to the size of the data, whatever its units.

**A small net total of large cells can be missed completely or have the
opposite sign**, even when the seed is returned unchanged: with cells
near ``10^6`` and a target near zero, the gap can reach about ``10^{-4}``
at the default `1e-10` and about 1 at `1e-6`. A warning is logged when a
nonzero target is missed by at least its own size. Check `row_error`
and `col_error` against the precision needed in your units and tighten
the tolerance if such totals matter. Looser values such as `1e-6` need
fewer sweeps; values below about `1e-14` may be unattainable in
`Float64`. Nearly decomposable tables converge slowly and may need more
sweeps or a looser tolerance. The comparison uses unrounded gaps and
cutoffs; reported errors are rounded.

# Rounding safeguards

An exactly balanced margin has multiplier one. A sole free nonzero cell
receives the residual target directly; two opposite cells at zero net
share one scaled geometric mean. Negative targets use the reciprocal
multiplier so that a margin and its negative round alike. For subnormal
cells or a stalled table, successive singletons may be resolved directly,
but only if every sign and both sets of margins then match exactly.

# Limitations

A balanced table meets its totals but is not thereby a better estimate of
the true table. Only fixed cells and an exact zero diagonal are imposed
during balancing; other bounds are checked on the result. A total that needs
a cell that is zero in the seed cannot be met. Small totals of large cells
are met only to the precision of the cells, and nearly decomposable tables
can need many thousands of sweeps.

# Arguments
- `seed`: a complete real matrix; the starting table. Zeros are
  structural and the signs of nonzero cells are kept.
- `b_row`, `b_col`: real vectors of row and column targets. Their grand
  totals must agree within the tolerance.

# Keywords
- `tolerance=1e-10`: a real number in (0, 1); the relative stopping
  tolerance described above.
- `iterations=1000`: a positive integer; the maximum number of sweeps.
- `bounds=nothing`: one `(low, high)` pair for every cell, or a vector or
  two-column matrix of pairs in row-major order. `nothing` or `NaN` opens
  an endpoint. Equal finite endpoints fix a cell; other bounds are
  checked on the result, not imposed during balancing.
- `zero_diagonal=false`: `"exact"` fixes the diagonal at zero (its
  bounds must admit zero); `false` leaves it free.

# Returns
A [`GRASResult`](@ref).

Invalid inputs, infeasible signs or empty support, nonfinite arithmetic,
final bound violations and exhaustion of `iterations` throw
[`IGRASError`](@ref).

In the Monte Carlo study of 10,240 tables, iGRAS 1.0 (CLSP-PI + pure GRAS) had
a mean weighted absolute percentage error (WAPE) of 32.59% with small reporting
errors and 34.80% with large ones, when the stated standard errors were
correct. These figures include imputation. The study did not test GRAS alone.
See the comparison of iGRAS 1.0 to 2.3 in the main iGRAS help.

# Examples
```julia
julia> g = gras([4 -1 3; 1 -5 -2], [13.75, -8.5], [8.5, -5.25, 2]);

julia> round.(g.x; digits=4)
2×3 Matrix{Float64}:
 8.0  -0.25   6.0
 0.5  -5.0   -4.0

julia> g.iterations
28
```
"""
function gras(seed, b_row, b_col; tolerance=1e-10, iterations=1000,
              bounds=nothing, zero_diagonal=false)
    r, c = _controls(b_row, b_col, tolerance, iterations)
    seed isa AbstractMatrix && size(seed) == (length(r), length(c)) &&
        all(_real, seed) ||
        _fail("supply a complete real matrix matching the margins")
    x = Matrix{Float64}(seed)
    all(isfinite, x) || _fail("nonfinite seed")
    lo, hi = _limits(bounds, length(r), length(c), zero_diagonal)
    # Tolerance is relative to the largest of one, the target and the
    # free cells of that margin: a zero-net row of large cells cannot be
    # resolved below their spacing. Fixed cells are constants, not scale.
    function scales(y)
        z = ifelse.(lo .== hi, 0.0, abs.(y))
        (max.(1, abs.(r), vec(maximum(z; dims=2))),
         max.(1, abs.(c), vec(maximum(z; dims=1))))
    end
    function errors(y)
        dr, dc = abs.(_rows(y, r)), abs.(_cols(y, c))
        rs, cs = scales(y)
        err = max(maximum(dr ./ rs), maximum(dc ./ cs))
        isfinite(err) || _fail("nonfinite GRAS margin error")
        within = all(_within.(dr, eachrow(y), r, rs, tolerance)) &&
                 all(_within.(dc, eachcol(y), c, cs, tolerance))
        err, maximum(dr), maximum(dc), within, dr
    end
    initial = first(errors(x))
    fixed = ifelse.(lo .== hi, lo, 0.0)
    free = ifelse.(lo .== hi, 0.0, x)
    u, v = -_rows(fixed, r), -_cols(fixed, c)
    all(isfinite, u) && all(isfinite, v) || _fail("nonfinite residual targets")
    p, n = max.(free, 0.0), max.(-free, 0.0)
    # Singleton columns cancel the preceding row factor. Process only rows
    # with a shared column, avoiding underflow of transient subnormals.
    nc = sum(!iszero, free; dims=1)
    shared = nc .> 1
    active_rows = findall(vec(any((free .!= 0) .& shared; dims=2)))
    fr, fc = scales(fixed)
    _support.(any.(!iszero, eachrow(p)), any.(!iszero, eachrow(n)), u,
              _within.(u, eachrow(fixed), r, fr, tolerance))
    _support.(any.(!iszero, eachcol(p)), any.(!iszero, eachcol(n)), v,
              _within.(v, eachcol(fixed), c, fc, tolerance))
    leaves = any(==(1), nc) ||
        any(row -> count(!iszero, row) == 1, eachrow(free))
    tiny = leaves && any(a -> any(issubnormal, a), (free, u, v))
    previous = nothing
    for sweep in 0:Int(iterations)
        y = p .- n .+ fixed
        err, re, ce, within, dr = errors(y)
        all(sign.(p .- n) .== sign.(free)) ||
            _fail("GRAS lost a free-cell sign")
        if within
            all(lo .<= y .<= hi) || _fail("balanced table violates bounds")
            _warn_missed(y, r, c)
            return GRASResult(y, true, sweep, initial, err, re, ce)
        end
        sweep == iterations &&
            _fail("GRAS did not converge in $sweep sweeps at tolerance " *
                  "$(Float64(tolerance)) (error $(round(err; sigdigits=6))); " *
                  "allow more sweeps or a looser tolerance")
        if leaves && (tiny || y == previous)
            leaves = false
            forced = _forced_projection(free, fixed, r, c)
            if forced !== nothing
                p .= max.(forced, 0.0)
                n .= max.(-forced, 0.0)
                continue
            end
        end
        leaves && (previous = y)
        for i in active_rows
            @views _project!(p[i, :], n[i, :], u[i], dr[i])
        end
        dc = _cols(p .- n .+ fixed, c)
        foreach(_project!, eachcol(p), eachcol(n), v, dc)
    end
end
