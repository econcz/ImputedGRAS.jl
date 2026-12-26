# iGRAS 2.0: older totals, uncertain new totals, subtotals, standard errors.
#
# igras() comes here only if one of the new keywords is used. The four steps
# are separate functions: _older, _totals, gras and _subtotals. All of them
# work on the whole table, one vector entry per cell (column by column). The
# weight of a cell is its size w = |y|; zero and fixed cells have weight 0
# and drop out, and the signs of the cells cancel.

"""
    Reconciliation

What [`igras`](@ref) did to the totals and subtotals: the field
`reconcile` of an [`IGRASResult`](@ref) if one of the keywords from
`a_row` to `history` or `conflict="rescale"` was used.

# Fields
- `rows`, `cols`, `subtotals`: named tuples of vectors with the `given`
  value, its stated standard error `se_given`, the `estimate`, its
  `change` in stated standard errors (`NaN` if exact), its new standard
  error `se` and its interval `lower`, `upper`. `subtotals` also has the
  final `weight` (1 = as stated).
- `g::Float64`: the common growth of the totals.
- `tau::Vector{Float64}`: the standard deviations of the growth of the row
  and column totals.
- `phi::Float64`: the size of the errors of an update.
- `a::Float64`, `b::Float64`: the variance law `a|x| + b x^2` of a cell.
- `factor::Float64`: the number by which the stated variances of the
  totals were multiplied (1 if their two sums agree well enough).
- `updates::Int`: the number of earlier updates used for the variance law.
- `held::Int`: the number of cells at a limit (no standard error there).
- `rounds::Int`: the rounds of the weights of the subtotals.
- `reports::String`: `"huber"` or `"gls"`.
- `level::Float64`: the level of the intervals.
- `route::String`: how the older table was completed: `"complete"`,
  `"history"` or `"tmpinvi"`.
- `notes::Vector{String}`: every fallback and correction, in words.

A number that needs earlier tables is `NaN` without them.
"""
struct Reconciliation
    rows::NamedTuple
    cols::NamedTuple
    subtotals::NamedTuple
    g::Float64
    tau::Vector{Float64}
    phi::Float64
    a::Float64
    b::Float64
    factor::Float64
    updates::Int
    held::Int
    rounds::Int
    reports::String
    level::Float64
    route::String
    notes::Vector{String}
end

_show(v) = join(string.(round.(v; sigdigits=3)), ", ")
_most(v) = maximum(abs, filter(!isnan, v); init=0.0)

function Base.show(io::IO, ::MIME"text/plain", r::Reconciliation)
    print(io, "iGRAS: ",
          r.route == "complete" ? "complete older table" :
          r.route == "history" ?
              "older table completed with an earlier table" :
              "older table filled in by TMPinvi")
    change = [r.rows.change; r.cols.change]
    print(io, "\nTotals: ", all(isnan, change) ? "exact" :
          "reconciled, largest change $(_show(_most(change))) " *
          "stated standard errors")
    n = length(r.subtotals.given)
    n > 0 && print(io, "\nSubtotals: $n ($(r.reports)), largest change ",
                   _show(_most(r.subtotals.change)),
                   " stated standard errors, smallest weight ",
                   _show(minimum(r.subtotals.weight)))
    r.updates > 0 && print(io, "\nLearned from $(r.updates) earlier update",
                           r.updates > 1 ? "s" : "", ": tau ", _show(r.tau),
                           "; phi ", _show(r.phi), "; variance ", _show(r.a),
                           "|x| + ", _show(r.b), " x^2")
    foreach(note -> print(io, "\nNote: ", note), r.notes)
end

# ---- Row and column sums --------------------------------------------------

# Size of the table; B is the matrix that gives its row and column sums.
struct _Sums
    nr::Int
    nc::Int
    n::Int
    cells::Int
end
_Sums(nr, nc) = _Sums(nr, nc, nr + nc, nr*nc)

# B x for every column of x: row sums, then column sums.
function _of(B::_Sums, x)
    a = reshape(x, B.nr, B.nc, :)
    s = [dropdims(sum(a; dims=2); dims=2); dropdims(sum(a; dims=1); dims=1)]
    x isa AbstractVector ? vec(s) : s
end

# B'm for every column of m: m[i] + m[nr+j] at cell (i, j).
function _back(B::_Sums, m)
    a = reshape(m, B.n, 1, :)
    z = a[1:B.nr, :, :] .+ permutedims(a[B.nr+1:end, :, :], (2, 1, 3))
    m isa AbstractVector ? vec(z) : reshape(z, B.cells, size(m, 2))
end

# B diag(v) B'.
function _gram(B::_Sums, v)
    V = reshape(v, B.nr, B.nc)
    [diagm(vec(sum(V; dims=2))) V; V' diagm(vec(sum(V; dims=1)))]
end

# b'Mb, where b is the column of B that belongs to the cell.
function _quad(B::_Sums, M)
    d, i, j = diag(M), 1:B.nr, B.nr+1:B.n
    vec(d[i] .+ d[j]' .+ M[i, j] .+ M[j, i]')
end

# Generalized inverse of a symmetric matrix. It is scaled to a unit diagonal
# first, so that lines of very different size are treated alike.
function _pinv(G, tol)
    d = sqrt.(max.(diag(G), 0))
    d[d .== 0] .= 1
    e, v = eigen(Symmetric((G .+ G') ./ (2 .* d .* d')))
    keep = e .> tol*max(maximum(e), 0)
    v = v[:, keep] ./ d ./ sqrt.(e[keep])'
    v*v'
end

# ---- Step 1: complete the older table and learn from earlier ones ---------

# GRAS update of an earlier table. A line of one sign whose new total is zero
# becomes zero, the limit of the GRAS factor.
function _update(x, r, c, tol, it)
    x = copy(x)
    none = 1e-12*max(maximum(abs, r), maximum(abs, c))
    one_sign(z) = any(!iszero, z) && !(any(>(0), z) && any(<(0), z))
    while true
        i = findall((abs.(r) .<= none) .& one_sign.(eachrow(x)))
        j = findall((abs.(c) .<= none) .& one_sign.(eachcol(x)))
        isempty(i) && isempty(j) && break
        x[i, :] .= 0
        x[:, j] .= 0
    end
    with_logger(NullLogger()) do
        gras(x, r, c; tolerance=tol, iterations=it).x
    end
end

# min sum (z - q)^2 / (2u) subject to B(sg z) = d and z >= 0: Newton steps on
# the multipliers of the row and column totals.
function _nonnegative(q, u, sg, d, B)
    on = u .> 0
    function at(m)
        z = ifelse.(on, max.(q .+ u .* sg .* _back(B, m), 0), 0.0)
        (m=m, z=z, f=sum(z[on].^2 ./ u[on])/2 - dot(d, m),
         g=_of(B, sg .* z) .- d)
    end
    top(v) = maximum(abs, v)
    size = max(top(d), maximum(_of(B, q)))
    best = a = at(zeros(B.n))
    for k in 1:500
        m, z, f, g = a
        gap = top(g)
        gap <= 1e-15*size && break
        # A cell at zero keeps a small weight, so a line can leave zero.
        step = -_pinv(_gram(B, u .* ifelse.(z .> 0, 1, 1e-6)), 1e-14)*g
        slope, s = dot(g, step), 1.0
        while true
            a = at(m .+ s .* step)
            (a.f <= f + 1e-4*s*slope || top(a.g) < gap/2 || s < 1e-12) && break
            s /= 2
        end
        if top(a.g) < top(best.g)
            best = a
        elseif k > 5 && top(best.g) <= 1e-11*size
            break
        end
    end
    top(best.g) > 1e-8*size &&
        _fail("the missing cells cannot meet the totals a_row and a_col " *
              "with the signs of the last earlier table; supply a cell " *
              "that changed its sign")
    best.z
end

# Missing cells of the older table A with totals r and c. G is the last
# earlier table, updated to these totals: it gives the signs and sizes.
function _complete(A, miss, G, r, c, B)
    big = max(maximum(abs, r), maximum(abs, c))
    least = 1e-9*sum(abs, G)
    sg = ifelse.(G .< 0, -1.0, 1.0)
    # A cell that is zero in the earlier table starts from a small value.
    small = 1e-4 .* max.(abs.(r .* c') ./
                         max(abs(sum(r)), 1e-9*sum(abs, r)), least)
    q = ifelse.(G .== 0, small, abs.(G))
    A, miss = ifelse.(miss, 0.0, A), copy(miss)
    local d, plus, minus
    while true
        d = [r; c] .- _of(B, vec(A))
        d[abs.(d) .<= 1e-10*big] .= 0
        # A cell that is alone in its row or column is given by the total,
        # and so is its sign.
        ni, nj = vec(sum(miss; dims=2)), vec(sum(miss; dims=1))
        k = findfirst(miss .& ((ni .== 1) .| (nj .== 1)'))
        if k !== nothing
            A[k] = ni[k[1]] == 1 ? d[k[1]] : d[B.nr+k[2]]
            miss[k] = false
            continue
        end
        # Cells of one sign that must add up to zero are zero.
        plus = _of(B, vec(1.0 .* (miss .& (sg .> 0))))
        minus = _of(B, vec(1.0 .* (miss .& (sg .< 0))))
        none = (d .== 0) .& ((plus .== 0) .!= (minus .== 0))
        any(none) || break
        miss .&= reshape(_back(B, 1.0 .* none) .== 0, size(miss))
    end
    any((plus .+ minus .== 0) .& (abs.(d) .> 1e-6*big)) &&
        _fail("a_row and a_col disagree with the known cells of ival")
    u = ifelse.(miss, max.(q, least), 0.0)
    if any(miss)
        z = _nonnegative(vec(ifelse.(miss, q, 0.0)), vec(u), vec(sg), d, B)
        A = A .+ sg .* reshape(z, size(A))
    end
    A, u, miss
end

# Size-weighted variance of the log growth of the totals.
function _growth(u, v)
    k = (u .> 0) .& (v .> 0)
    any(k) || return 0.0
    w, growth = u[k] ./ sum(u[k]), log.(v[k] ./ u[k])
    sum(w .* (growth .- sum(w .* growth)).^2)
end

# Errors of a GRAS update g of a table that is known (x): errors and sizes
# relative to the mean size, and leverages.
function _update_errors(g, x, skip, B)
    w = vec(abs.(g))
    m = sum(w)/count(>(0), w)
    h = w .* _quad(B, _pinv(_gram(B, w), 1e-10))
    k = (w .> 0) .& .!vec(skip) .& (h .< 1 - 1e-12)
    [vec(g .- x) ./ m w ./ m h][k, :]
end

# Variance law of these errors: a share c grows with the square of the size,
# the rest with the size. Most likely c on a grid.
function _law(d)
    u, r, h = eachcol(d)
    best, law = Inf, (0.0, 0.0)
    for c in (0:20) ./ 20
        v = ((1 - c) .* r .+ c .* r.^2) .* (1 .- h)
        s = sum(u.^2 ./ v)/length(v)
        f = length(v)*log(s) + sum(log, v)
        f < best && ((best, law) = (f, (s*(1 - c), s*c)))
    end
    law
end

# What earlier tables teach about growth and errors. tables: earlier tables,
# oldest first, then the older table A itself. G: update of the last earlier
# table to the totals of A.
function _learn(tables, G, miss, B, tol, it)
    n, A, O = length(tables), tables[end], tables[end-1]
    known, notes = .!miss .& (G .!= 0), String[]
    size = sum(abs, G)/count(!iszero, G)
    phi = sum((A .- G)[known].^2)/sum(abs, G[known])
    if !isfinite(phi) || phi < 1e-12*size
        phi = 1e-12*size
        push!(notes, "the last earlier table predicts the older table " *
                     "without error")
    end
    errors = [_update_errors(G, A, miss, B)]
    updates = Int(!isempty(errors[1]))
    for k in (n - 1, n - 2)
        k > 1 || break
        x = tables[k]
        g = try
            _update(tables[k-1], vec(sum(x; dims=2)), vec(sum(x; dims=1)),
                    tol, it)
        catch e
            e isa IGRASError || rethrow()
            push!(notes, "earlier table $(k-1) could not be updated to the " *
                         "next one and was left out")
            continue
        end
        push!(errors, _update_errors(g, x, falses(Base.size(x)), B))
        updates += 1
    end
    errors = reduce(vcat, errors)
    law = isempty(errors) ? nothing : _law(errors)
    0 < updates < 3 &&
        push!(notes, "standard errors rest on $updates earlier update" *
                     (updates > 1 ? "s" : "") * " instead of 3")
    law === nothing &&
        push!(notes, "no earlier update can be judged: no standard errors")
    tau2 = [_growth(vec(sum(O; dims=k)), vec(sum(A; dims=k))) for k in (2, 1)]
    (; tau2, phi, law, updates, size, notes)
end

# ---- Step 2: reconcile the new totals -------------------------------------

# Connected parts of the table: 1 for their rows, -1 for their columns.
# Within a part both sums of totals must agree.
function _parts(live)
    a = collect(1.0:size(live, 1))
    local b
    while true
        b = vec(minimum(ifelse.(live, a, Inf); dims=1))
        new = min.(a, vec(minimum(ifelse.(live, b', Inf); dims=2)))
        new == a && break
        a = new
    end
    a[.!vec(any(live; dims=2))] .= Inf
    ids = sort!(unique(filter(isfinite, a)))
    [1.0 .* (a .== ids'); -1.0 .* (b .== ids')]
end

_line(k, nr) = k <= nr ? "row $k" : "column $(k - nr)"

# Estimate of the totals as gain*b. z: older table without its fixed cells;
# b, s: new totals and standard errors, net of fixed cells. S: variances of
# the totals, grow: variance from the growth of the totals.
function _totals(z, b, s, tau2, phi, conflict, tol, B)
    nr, n = B.nr, B.n
    N = _parts(reshape(z .!= 0, nr, B.nc))
    b, s, notes = copy(b), copy(s), String[]
    empty = vec(all(iszero, N; dims=2))
    for k in findall(empty .& (abs.(b) .> tol*max(1, maximum(abs, b))))
        s[k] == 0 && _fail("$(_line(k, nr)) has no free cell but a " *
                           "nonzero exact total")
        push!(notes, "$(_line(k, nr)) has no free cell; its total was not " *
                     "used")
    end
    b[empty] .= 0
    s[empty] .= 0
    off(v) = abs.(N'*v) .> tol*max(1, maximum(abs, v))
    sums = [sum(b[1:nr]), sum(b[nr+1:n])]
    mean = sum(sums)/2
    gain, S, grow = Matrix(1.0I, n, n), s.^2, zeros(n, n)
    g, factor = NaN, 1.0
    if all(iszero, s)
        if any(off(b))
            conflict == "error" &&
                _fail("inconsistent grand totals: state the standard errors " *
                      "of the totals or use conflict=\"rescale\"")
            prod(sums) <= 0 &&
                _fail("grand totals of different sign cannot be rescaled")
            b .*= [fill(mean/sums[1], nr); fill(mean/sums[2], n - nr)]
            any(off(b)) &&
                _fail("the totals of a separate block of the table disagree")
            push!(notes, "both grand totals were rescaled to their mean")
        end
        return (; estimate=b, gain, S, grow, g, factor, notes)
    end
    ratio = (sums[1] - sums[2])^2/sum(S)
    if ratio > 3.84
        factor, S = ratio, ratio .* S
        times = round(sqrt(ratio); sigdigits=3)
        push!(notes, "the grand totals differ by $times of its standard " *
                     "errors: all stated standard errors of the totals " *
                     "were multiplied by $times")
    end
    # The remaining gap of a part is spread in proportion to the variances.
    v = vec(sum(N.^2 .* S; dims=1))
    any((v .== 0) .& off(b)) &&
        _fail("the exact totals of a separate block of the table disagree")
    close = I - (S .* N)*(N ./ ifelse.(v .> 0, v, Inf)')'
    if tau2 === nothing
        gain = close
        push!(notes, "no earlier table: the growth of the totals is taken " *
                     "as unknown")
    else
        scale = mean/sum(z)
        isfinite(scale) && scale > 0 ||
            _fail("the grand totals of the older table and of the new " *
                  "totals must have the same sign")
        m, H = _of(B, z) .* scale, _gram(B, abs.(z) .* scale)
        grow = H*([fill(tau2[1], nr); fill(tau2[2], n - nr)] .* H)
        Q = _pinv(grow .+ phi .* H .+ diagm(S), 1e-13)
        q = Q*m
        g = dot(q, b)/dot(q, m)
        gain = close*(I - S .* (Q .- q*q' ./ dot(q, m)))
    end
    (; estimate=close*(gain*b), gain, S, grow, g, factor, notes)
end

# ---- Covariance of the error of the balanced table ------------------------

# Three sources: errors of the update (cell variances om), growth of the
# totals (grow) and errors of the new totals (S).
struct _Covariance
    w::Vector{Float64}
    P::Matrix{Float64}
    J::Matrix{Float64}
    rest::Matrix{Float64}
    of::Matrix{Float64}
    R::Matrix{Float64}
    B::_Sums
end
function _Covariance(w, total, B)
    P, rest = _pinv(_gram(B, w), 1e-10), I - total.gain
    of = (total.gain .* total.S')*total.gain' .+ rest*total.grow*rest'
    _Covariance(w, P, P*total.gain, rest, of, P*of*P, B)
end

_variances(c::_Covariance, om) =
    om .- 2 .* c.w .* om .* _quad(c.B, c.J) .+
    c.w.^2 .* _quad(c.B, c.J*_gram(c.B, om)*c.J' .+ c.R)

function _times(c::_Covariance, om, x)
    bx = _of(c.B, c.w .* x)
    z = om .* (x .- _back(c.B, c.J'*bx))
    z .+ c.w .* _back(c.B, c.R*bx .- c.J*_of(c.B, z))
end

_line_covariance(c::_Covariance, om) =
    c.of .+ c.rest*_gram(c.B, om)*c.rest'

# Further errors from the completion of the older table. o: variances of the
# missing cells there, u: their weights, D: new over older size.
struct _Imputation
    w::Vector{Float64}
    P::Matrix{Float64}
    D::Vector{Float64}
    u::Vector{Float64}
    o::Vector{Float64}
    Q::Matrix{Float64}
    B::_Sums
end
_Imputation(w, P, D, u, o, B) =
    _Imputation(w, P, D, u, o, _pinv(_gram(B, u), 1e-10), B)

function _variances(c::_Imputation)
    w, P, D, u, o, Q, B = c.w, c.P, c.D, c.u, c.o, c.Q, c.B
    A, Go, Gd = _gram(B, D .* u)*Q, _gram(B, o), _gram(B, D .* o)
    N = _gram(B, D.^2 .* o) .- A*Gd .- Gd*A' .+ A*Go*A'
    w.^2 .* _quad(B, P*N*P) .+
        D.^2 .* (o .- 2 .* u .* o .* _quad(B, Q) .+
                 u.^2 .* _quad(B, Q*Go*Q)) .-
        2 .* D .* w .* (o .* (D .* _quad(B, P) .- _quad(B, P*A)) .-
                        u .* _quad(B, Q*(Gd .- Go*A')*P))
end

function _times(c::_Imputation, x)
    w, P, D, u, o, Q, B = c.w, c.P, c.D, c.u, c.o, c.Q, c.B
    a = D .* (x .- _back(B, P*_of(B, w .* x)))
    a = o .* (a .- _back(B, Q*_of(B, u .* a)))
    a = D .* (a .- u .* _back(B, Q*_of(B, a)))
    a .- w .* _back(B, P*_of(B, a))
end

# ---- Step 4: subtotals and limits of the cells ----------------------------

# Point nearest to start with lo <= x <= hi in the metric of a covariance
# matrix whose columns are column(p): dual active-set method of Goldfarb and
# Idnani (1983). The solution is unique.
function _limited(start, lo, hi, tol, column)
    x = copy(start)
    held, side, nu = Int[], Float64[], Float64[]
    A = zeros(length(x), 0)
    solve(A, side, rhs) = _pinv(side .* A[held, :], 1e-14)*(side .* rhs)
    for _ in 1:20*length(x)+100
        over = max.(lo .- x, x .- hi) .- tol
        over[held] .= -Inf
        p = argmax(over)
        if over[p] <= 0
            at = ifelse.(side .> 0, lo[held], hi[held])
            if !isempty(held)
                x = start .+ A*solve(A, side, at .- start[held])
            end
            x = min.(max.(x, lo), hi)
            x[held] = at
            return x, held
        end
        s = lo[p] > x[p] ? 1.0 : -1.0
        a, own = s .* column(p), 0.0
        while true
            r = isempty(held) ? Float64[] : solve(A, side, a[held])
            z = a .- A*r
            full = s*z[p] > 1e-12*s*a[p] ?
                   (s > 0 ? lo[p] - x[p] : x[p] - hi[p])/(s*z[p]) : Inf
            back = ifelse.(r .> 0, nu ./ r, Inf)
            step = min(full, minimum(back; init=Inf))
            isfinite(step) || _fail("no table meets the exact totals, exact " *
                                    "subtotals and bounds")
            isfinite(full) && (x = x .+ step .* z)
            nu, own = nu .- step .* r, own + step
            step == full && break
            j = argmin(back)
            foreach(v -> deleteat!(v, j), (held, side, nu))
            A = A[:, 1:end .!= j]
        end
        push!(held, p)
        push!(side, s)
        push!(nu, own)
        A = [A a]
    end
    _fail("the limits of the cells could not be met")
end

# Move the balanced table y to the subtotals b (standard errors s, cells L)
# and into its limits. om and times: cell variances and covariance. start:
# first variances of the subtotals; the result does not depend on it.
function _subtotals(y, om, times, L, b, s, lo, hi, reports, start=s.^2)
    w = abs.(y)
    tol = 1e-10 .* max.(w, 1e-4*maximum(w))
    gap = b .- L*y
    VL = isempty(b) ? zeros(length(y), 0) : times(permutedims(L))
    G = L*VL
    # A subtotal that the totals already determine cannot move the table.
    use = findall(diag(G) .+ s.^2 .> 1e-12 .* (L*om))
    cache = Dict{Int,Vector{Float64}}()
    column(p) = get!(cache, p) do
        vec(times(reshape(1.0 .* (eachindex(y) .== p), :, 1)))
    end
    function solution(s1)
        K = zeros(length(y), length(b))
        isempty(use) ||
            (K[:, use] = VL[:, use]*_pinv(G[use, use] + diagm(s1[use]), 1e-12))
        x, held = y .+ K*gap, Int[]
        if any((x .< lo .- tol) .| (x .> hi .+ tol))
            x, held = _limited(x, lo, hi, tol, p -> column(p) .- K*VL[p, :])
        end
        (; x, held, K)
    end
    own, s1, k = s .> 0, copy(start), 1
    now = solution(s1)
    while reports == "huber" && any(own)
        s2 = max.(s.^2, s .* abs.(b .- L*now.x) ./ 1.345)
        maximum(abs.(s2 .- s1)[own] ./ s[own].^2) <= 1e-6 && break
        k == 300 && _fail("the weights of the subtotals did not settle")
        s1 = k > 60 ? sqrt.(s1 .* s2) : s2
        now = solution(s1)
        k += 1
    end
    wrong = findfirst(.!own .& (abs.(b .- L*now.x) .>
                                1e-6 .* max.(abs.(b), L*abs.(now.x))))
    wrong === nothing ||
        _fail("exact subtotal $wrong contradicts the totals, the other " *
              "exact subtotals or the bounds")
    (; now..., s1, rounds=k)
end

# Limits of the free cells: signs are kept (at least 1e-4 of the size of a
# cell, or 1% of a tighter bound) and the bounds of the user hold.
function _cell_limits(y, lo, hi)
    up, down = y .> 0, y .< 0
    any((up .& (hi .<= 0)) .| (down .& (lo .>= 0)) .|
        ((y .== 0) .& ((lo .> 0) .| (hi .< 0)))) &&
        _fail("bounds contradict the sign of a cell")
    low = ifelse.(up, max.(lo, min.(1e-4 .* y, 1e-2 .* hi)), lo)
    high = ifelse.(down, min.(hi, max.(1e-4 .* y, 1e-2 .* lo)), hi)
    ifelse.(y .== 0, 0.0, low), ifelse.(y .== 0, 0.0, high)
end

# ---- Standard errors ------------------------------------------------------

# Standard errors of cells, totals and subtotals after step 4. K: gain of the
# subtotals, s1: their variances in the last round.
function _standard_errors(om, cov, extra, L, K, s1, S, B)
    more = extra === nothing ? zeros(length(om)) : _variances(extra)
    free, cell = om .+ more, _variances(cov, om) .+ more
    line, group = diag(_line_covariance(cov, om)), zeros(size(L, 1))
    if size(L, 1) > 0
        T = permutedims(L)
        V1 = _times(cov, om, T)
        extra === nothing || (V1 .+= _times(extra, T))
        KQ = K*(L*V1 + diagm(s1))
        after(d, k, v, kq) = d .- 2 .* vec(sum(k .* v; dims=2)) .+
                             vec(sum(kq .* k; dims=2))
        group = after(diag(L*V1), L*K, L*V1, L*KQ)
        line = after(line, _of(B, K), _of(B, V1), _of(B, KQ))
        cell = after(cell, K, V1, KQ)
    end
    root(v, free) = sqrt.(ifelse.(v .> 1e-10 .* free, v, 0.0))
    (cell=root(cell, free), line=root(line, diag(_gram(B, om)) .+ S),
     group=root(group, L*free))
end

# Interval of a given level around the estimates.
function _interval(x, se, level)
    z = sqrt(2)*erfinv(level)
    x .- z .* se, x .+ z .* se
end

# ---- Inputs, order of the steps and result --------------------------------

function _numbers(x, n, name)
    x isa AbstractVecOrMat && length(x) == n &&
        all(v -> _real(v) && isfinite(v), x) ||
        _fail("$name must hold $n finite numbers")
    Vector{Float64}(vec(x))
end

# Standard errors: none = exact, one number for all or one per entry.
function _stated(x, n, name)
    x === nothing && return zeros(n)
    x isa Real && (x = [x])
    x isa AbstractVecOrMat && length(x) == 1 && (x = fill(only(x), n))
    v = _numbers(x, n, name)
    any(<(0), v) && _fail("$name must not be negative")
    v
end

function _table(x, B, name; complete=true)
    open(v) = v === nothing || v === missing || (v isa Real && isnan(v))
    x === nothing && !complete && return fill(NaN, B.nr, B.nc)
    x isa AbstractMatrix && size(x) == (B.nr, B.nc) &&
        all(v -> open(v) ? !complete : _real(v) && isfinite(v), x) ||
        _fail("$name must be a$(complete ? " complete" : "") finite " *
              "numeric $(B.nr) x $(B.nc) matrix")
    Float64[open(v) ? NaN : v for v in x]
end

# Cells of the subtotals: row by row in sub, column by column in the result.
function _selection(sub, k, B)
    k == 0 && return zeros(0, B.cells)
    v = sub isa AbstractVector ? permutedims(sub) : sub
    v isa AbstractMatrix && size(v) == (k, B.cells) &&
        all(a -> a isa Real && (a == 0 || a == 1), v) &&
        all(any(!iszero, v; dims=2)) ||
        _fail("sub must hold 0 and 1, with one row per subtotal and one " *
              "column per cell ($k x $(B.cells))")
    Float64.(v[:, vec(permutedims(reshape(1:B.cells, B.nc, B.nr)))])
end

_differ(v, nr, tol) =
    abs(sum(v[1:nr]) - sum(v[nr+1:end])) > tol*max(1, maximum(abs, v))

# Step 1. seed_fit(r, c, hook) is the TMPinvi call of version 1.0.
function _older(ival, a_row, a_col, history, b, seed_fit, bounds_of, solver,
                hooked, impute, update, zero_diagonal, tol, it, B)
    nr, nc = B.nr, B.nc
    zero = isequal(zero_diagonal, "exact") ? "exact" : false
    prior = _table(ival, B, "ival"; complete=false)
    !impute && any(isnan, prior) &&
        _fail("with impute=false, ival must be complete, real and finite")
    limits = nothing
    if !hooked
        limits = _limits(bounds_of(copy(prior)), nr, nc, zero)
        prior[isnan.(prior) .& (limits[1] .== 0) .& (limits[2] .== 0)] .= 0
    end
    miss = isnan.(prior)
    given = a_row !== nothing || a_col !== nothing
    a = given ? [_numbers(a_row, nr, "a_row"); _numbers(a_col, nc, "a_col")] :
                Float64[]
    tables = history === nothing ? [] :
             history isa AbstractMatrix{<:Real} ? [history] :
             history isa Union{Tuple,AbstractVector} ? collect(history) :
             _fail("history must be a vector of matrices")
    tables = Matrix{Float64}[_table(x, B, "history[$k]")
                             for (k, x) in enumerate(tables)]
    route = !any(miss) ? "complete" :
            given && !isempty(tables) ? "history" : "tmpinvi"
    notes = String[]
    if route == "tmpinvi"
        r, rescaled = given ? a : b, false
        if !given && _differ(b, nr, tol)
            sums = [sum(b[1:nr]), sum(b[nr+1:end])]
            prod(sums) <= 0 &&
                _fail("grand totals of different sign cannot be rescaled")
            f = sum(sums)/2 ./ sums
            r, rescaled = b .* [fill(f[1], nr); fill(f[2], nc)], true
        elseif given && _differ(a, nr, tol)
            _fail("a_row and a_col have different sums")
        end
        function hook(v)
            v === nothing || (prior = _table(v, B, "ival"; complete=false))
            pairs = bounds_of(v)
            limits = _limits(pairs, nr, nc, zero)
            given || return pairs
            # The bounds belong to the new table; only its zeros hold in both.
            fixed = permutedims((limits[1] .== 0) .& (limits[2] .== 0))
            [k ? (0.0, 0.0) : (nothing, nothing) for k in vec(fixed)]
        end
        fit = seed_fit(r[1:nr], r[nr+1:end], hook)
        Z = _seed(fit)
        push!(notes, "the missing cells were filled in by TMPinvi from the " *
                     (given ? "older" : "new") * " totals " *
                     (rescaled ? "(rescaled to their mean) " : "") *
                     "without an earlier table: no standard errors")
        isempty(tables) ||
            push!(notes, "the earlier tables were not used: they need a_row " *
                         "and a_col")
        return (; route, prior, fit, notes, limits, Z, learned=nothing,
                u=nothing, open=nothing)
    end
    (solver || zero_diagonal !== false && zero === false) &&
        _fail("TMPinvi is not used here: remove its options, the hooks and " *
              "zero_diagonal=true")
    update && route == "complete" &&
        _fail("update=true needs missing cells in ival")
    Z, learned, u, open = copy(prior), nothing, nothing, nothing
    if route == "complete"
        sums = _of(B, vec(prior))
        given && any(abs.(a .- sums) .> 1e-6*max(1, maximum(abs, sums))) &&
            _fail("ival is complete, but its sums differ from a_row and a_col")
        a = sums
    end
    if !isempty(tables)
        r, c = a[1:nr], a[nr+1:end]
        G = try
            _update(tables[end], r, c, tol, it)
        catch e
            e isa IGRASError || rethrow()
            _fail("the last earlier table cannot be updated to the older " *
                  "totals: " * e.msg)
        end
        if route == "history"
            Z, u, open = _complete(prior, miss, G, r, c, B)
        end
        learned = _learn([tables; [Z]], G, miss, B, tol, it)
        append!(notes, learned.notes)
    end
    (; route, prior, fit=nothing, notes, limits, Z, learned, u, open)
end

# Report on some totals or subtotals.
function _lines(given, s, estimate, se, level)
    lower, upper = _interval(estimate, se, level)
    change = ifelse.(s .> 0, (estimate .- given) ./ s, NaN)
    (; given, se_given=s, estimate, change, se, lower, upper)
end

# Steps 2 to 4 and the standard errors. old: result of _older().
function _newer(old, b, s, b_sub, s_sub, L, reports, conflict, level, update,
                tol, it, B)
    nr, k, learned = B.nr, length(b_sub), old.learned
    lo, hi = vec.(old.limits)
    fixed = lo .== hi
    offset = ifelse.(fixed, lo, 0.0)
    z = ifelse.(fixed, 0.0, vec(old.Z))
    net = b .- _of(B, offset)
    total = _totals(z, net, s, learned === nothing ? nothing : learned.tau2,
                    learned === nothing ? nothing : learned.phi, conflict,
                    tol, B)
    target = b .+ (total.estimate .- net)
    plus = _of(B, 1.0 .* (z .> 0)) .> 0
    minus = _of(B, 1.0 .* (z .< 0)) .> 0
    bad = findfirst((plus .& .!minus .& (total.estimate .<= 0)) .|
                    (minus .& .!plus .& (total.estimate .>= 0)))
    bad === nothing ||
        _fail("$(_line(bad, nr)) cannot reach the total " *
              "$(round(target[bad]; sigdigits=6)) with cells of one sign")
    target = ifelse.(plus .| minus, target, _of(B, offset))
    pairs = vec(permutedims(reshape(ifelse.(fixed, lo, NaN), nr, B.nc)))
    g = gras(old.Z, target[1:nr], target[nr+1:end]; tolerance=tol,
             iterations=it, bounds=[pairs pairs])
    y = ifelse.(fixed, 0.0, vec(g.x))
    w, x, notes = abs.(y), y, copy(old.notes)
    held = old.open === nothing ? Int[] :
           findall(vec(old.open) .& (y .== 0) .& .!fixed)
    lo, hi = _cell_limits(y, ifelse.(fixed, 0.0, lo), ifelse.(fixed, 0.0, hi))
    cov = _Covariance(w, total, B)
    K, s1, rounds = zeros(length(y), k), s_sub.^2, 0
    if k > 0 || any((y .< lo) .| (y .> hi))
        learned === nothing && (any(>(0), s_sub) || any(>(0), s)) &&
            _fail("subtotals with standard errors, and subtotals or bounds " *
                  "together with uncertain totals, need at least one " *
                  "earlier table in history: without it the size of the " *
                  "update errors is unknown")
        om = learned === nothing ? w : learned.phi .* w
        now = _subtotals(y, om, v -> _times(cov, om, v), L, b_sub .- L*offset,
                         s_sub, lo, hi, reports)
        x, K, s1, rounds = now.x, now.K, now.s1, now.rounds
        append!(held, now.held)
    end
    isempty(held) ||
        push!(notes, "$(length(held)) cell" *
                     (length(held) > 1 ? "s are" : " is") *
                     " at a limit: no standard error there")
    size = any(>(0), w) ? sum(w)/count(>(0), w) : 0.0
    se = (cell=fill(NaN, B.cells), line=fill(NaN, B.n), group=fill(NaN, k))
    a_law = b_law = NaN
    if learned !== nothing && learned.law !== nothing
        one, two = learned.law
        a_law, b_law, extra = one*size, two, nothing
        if old.u !== nothing && any(>(0), old.u)
            u = vec(old.u)
            D = ifelse.((u .> 0) .& (z .!= 0), w ./ abs.(z), 0.0)
            extra = _Imputation(w, cov.P, D, u,
                                one*learned.size .* u .+ two .* u.^2, B)
        end
        se = _standard_errors(a_law .* w .+ b_law .* w.^2, cov, extra, L, K,
                              s1, total.S, B)
        se.cell[held] .= NaN
    end
    x = x .+ offset
    data = reshape(copy(x), nr, B.nc)
    if update
        observed = .!isnan.(old.prior)
        data[observed] = old.prior[observed]
    end
    sums, i, j = _of(B, x), 1:nr, nr+1:B.n
    weight = ifelse.(s_sub .> 0, s_sub.^2 ./ s1, 1.0)
    groups = (; _lines(b_sub, s_sub, L*x, se.group, level)..., weight)
    lower, upper = _interval(x, se.cell, level)
    report = Reconciliation(
        _lines(b[i], s[i], sums[i], se.line[i], level),
        _lines(b[j], s[j], sums[j], se.line[j], level), groups, total.g,
        learned === nothing ? [NaN, NaN] : sqrt.(learned.tau2),
        learned === nothing ? NaN : learned.phi, a_law, b_law, total.factor,
        learned === nothing ? 0 : learned.updates, length(held), rounds,
        reports, level, old.route, [notes; total.notes])
    table(v) = reshape(v, nr, B.nc)
    (; fit=old.fit, gras=g, data, seed=old.Z, x=table(x), se=table(se.cell),
     lower=table(lower), upper=table(upper), reconcile=report)
end

function _reconcile(b_row, b_col, ival, seed_fit, bounds_of, solver, hooked,
                    impute, update, zero_diagonal, tol, it, a_row, a_col,
                    se_row, se_col, b_sub, se_sub, sub, history, reports,
                    conflict, level)
    _controls([0.0], [0.0], tol, it)
    _real(level) && 0 < level < 1 ||
        _fail("level must be a number between 0 and 1")
    r, c = _target(b_row, "b_row"), _target(b_col, "b_col")
    B = _Sums(length(r), length(c))
    s = [_stated(se_row, B.nr, "se_row"); _stated(se_col, B.nc, "se_col")]
    if (b_sub === nothing) != (sub === nothing) ||
       (b_sub === nothing && se_sub !== nothing)
        _fail("subtotals need b_sub (values) and sub (cells)")
    end
    b_sub isa Real && (b_sub = [b_sub])
    k = b_sub === nothing ? 0 : length(b_sub)
    v = k == 0 ? Float64[] : _numbers(b_sub, k, "b_sub")
    s_sub, L = _stated(se_sub, k, "se_sub"), _selection(sub, k, B)
    old = _older(ival, a_row, a_col, history, [r; c], seed_fit, bounds_of,
                 solver, hooked, impute, update, zero_diagonal, tol, it, B)
    _newer(old, [r; c], s, v, s_sub, L, reports, conflict, Float64(level),
           update, tol, it, B)
end
