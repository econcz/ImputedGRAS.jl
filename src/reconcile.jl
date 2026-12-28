# iGRAS 2: older totals, uncertain new totals, subtotals, standard errors.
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
  final `weight` (1 = as stated) and, with `doubt`, the probabilities
  `p_report` and `p_table` that the report or the sum of the table is wrong.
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
- `reports::String`: `"huber"`, `"gls"` or `"bounded"`.
- `level::Float64`: the level of the intervals.
- `route::String`: how the older table was completed: `"complete"`,
  `"history"` or `"tmpinvi"`.
- `notes::Vector{String}`: every fallback and correction, and the subtotals
  that do not fit, in words.
- `doubt::Union{Nothing,Tuple{Float64,Float64}}`: the prior probabilities of
  a wrong report and of a wrong sum of the table (`nothing` if the keyword
  `doubt` is off).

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
    doubt::Union{Nothing,Tuple{Float64,Float64}}
end

_show(v) = join((string(round(x; sigdigits=3)) for x in v), ", ")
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
    r.doubt === nothing ||
        print(io, "\nDoubt: prior shares ", _show(r.doubt),
              "; largest probability of a wrong report ",
              _show(_most(r.subtotals.p_report)),
              ", of a wrong sum of the table ",
              _show(_most(r.subtotals.p_table)))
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

# Generalized inverse V V' of a symmetric matrix: _root is V, _pinv the
# product. The matrix is scaled to a unit diagonal first, so that lines of
# very different size are treated alike. svd and not eigen: the LAPACK routine
# of eigen(Symmetric(A)), dsyevr, loses accuracy in some builds of LAPACK.
function _root(G, tol)
    d = sqrt.(max.(diag(G), 0))
    d[d .== 0] .= 1
    e = svd((G .+ G') ./ (2 .* d .* d'))
    keep = e.S .> tol*maximum(e.S)
    e.V[:, keep] ./ d ./ sqrt.(e.S[keep])'
end

function _pinv(G, tol)
    V = _root(G, tol)
    V*V'
end

# Variances v, computed as the difference of variances of a given size: what
# is below 1e-10 of this size is rounding noise.
_clean(v, size) = ifelse.((size .> 0) .& (v .> 1e-10 .* size), v, 0.0)

# This size for b'P N P b (N: variances, not negative) at every cell. If it is
# itself zero but for rounding, the sum without signs gives the limit.
_size(P, N, B) =
    max.(_quad(B, P*N*P), 1e-4 .* _quad(B, abs.(P)*N*abs.(P)))

# ---- Step 1: complete the older table and learn from earlier ones ---------

# GRAS update of an earlier table. A line of one sign whose new total is zero
# becomes zero, the limit of the GRAS factor. Zero but for rounding is judged
# within the line: by its cells in x and by the known cells behind the new
# total (size: their sizes, added up by row and by column). A total of the
# other sign can only be rounding: there the largest total counts, too.
function _update(x, r, c, tol, it, size=0.0)
    y, total, nr = copy(x), [r; c], length(r)
    most = maximum(abs, total)
    lines(f) = [vec(sum(f, y; dims=2)); vec(sum(f, y; dims=1))]
    while true
        plus, minus = lines(>(0)) .> 0, lines(<(0)) .> 0
        other = ifelse.(total .* (plus .- minus) .> 0, 0.0, most)
        zero = (plus .!= minus) .&
               (abs.(total) .<= 1e-12 .* max.(size, lines(abs), other))
        any(zero) || break
        y[zero[1:nr], :] .= 0
        y[:, zero[nr+1:end]] .= 0
        total[zero] .= 0
    end
    with_logger(NullLogger()) do
        gras(y, total[1:nr], total[nr+1:end]; tolerance=tol, iterations=it).x
    end
end

# min sum (z - q)^2 / (2u) subject to B(sg z) = d and z >= 0. The cells are
# z = max(y, 0) with y - q = u sg (m[i] + m[j]), one multiplier m per line, and
# the function of m to be minimized consists of quadratic pieces: Newton steps,
# each to the exact minimum along its direction, end after a few steps. Kept
# is y and not m, which can be larger by many orders. N: separate blocks of
# missing cells, see _parts; in each of them the totals d of the rows and of
# the columns agree. The gap of a line is compared with its size: a small line
# must not be lost beside a large one. whole: size of the lines with their
# known cells; a line may miss 1e-6 of it, because its total or its known cells
# are rounded.
function _nonnegative(q, u, sg, d, N, B, whole)
    line = vec(any(!iszero, N; dims=2))
    size = max.(abs.(d), _of(B, q))
    limit = max.(1e-8*maximum(size), 1e-6 .* whole)
    # Takes the difference between the rows and the columns of each part (the
    # columns of M) out of v, most of it from the large lines.
    even(v, M) = v .- size .* (M*((M'*v) ./ (abs.(M)'*size)))
    # Parts of a block that are connected by free cells; a line without a free
    # cell is a part of its own.
    function parts(free)
        M = _parts(reshape(free, B.nr, B.nc))
        alone = line .& vec(all(iszero, M; dims=2))
        [M Matrix(1.0I, B.n, B.n)[:, alone]]
    end
    y = terms = best = q
    total, least, idle = d, Inf, 0
    for _ in 1:500
        z = max.(y, 0)
        sums = _of(B, z)
        # Gaps of the lines, without the rounding noise in the sums of a block
        # and of a part. Free cells cannot close a gap between parts (apart).
        M = parts(z .> 0)
        g = even(_of(B, sg .* z) .- total, N)
        e = M'*g
        apart = any(abs.(e) .> 1e-14 .* (abs.(M)'*max.(size, sums)))
        apart || (g = even(g, M))
        gap = maximum((abs.(g) ./ max.(size, 1e-4 .* sums))[line])
        if gap < least
            best, least, idle = z, gap, 0
        else
            idle += 1
        end
        (least <= 1e-15 || idle >= 5 && least <= 1e-10) && break
        # Newton step with the free cells, or the parts move against each other
        # until cells at zero open.
        use = (z .> 0) .!= apart
        G = _gram(B, u .* use)
        p = apart ? -(M*(_pinv(M'*G*M, 1e-14)*e)) : -(_pinv(G, 1e-14)*g)
        v, most = u .* sg .* _back(B, p), u .* _back(B, abs.(p))
        v[abs.(v) .<= 1e-14 .* most] .= 0
        # The slope along p rises with the curvature sum(v^2/u) of the free
        # cells.
        w = ifelse.(v .== 0, 0.0, v.^2 ./ u)
        start = -sum(w[use])
        start == 0 && break
        turn = findall((v .!= 0) .& ((y .> 0) .== (v .< 0)))
        turn = turn[sortperm(-y[turn] ./ v[turn])]
        at = [0.0; -y[turn] ./ v[turn]]
        opens = ifelse.(v[turn] .> 0, w[turn], 0.0)
        curve = sum(w[(y .> 0) .& (v .> 0)]) .+ cumsum([0.0; opens]) .+
                reverse(cumsum([0.0; reverse(w[turn] .- opens)]))
        slope = start .+ cumsum([0.0; curve[1:end-1] .* diff(at)])
        n = findlast(<(0), slope)
        if curve[n] > 0
            s = at[n] - slope[n]/curve[n]
        else
            # No cells with these signs have the totals: p proves it. If only
            # rounding is the cause, the smallest change of the totals helps.
            dot(p, d) > dot(abs.(p), limit) && break
            s = at[n]
            change = even(size .* p, N)
            total = total .+ slope[n] .* change ./ dot(change, p)
        end
        y = y .+ s .* v
        terms = max.(terms, abs.(y), s .* most)
    end
    any(abs.(_of(B, sg .* best) .- d) .> limit) &&
        _fail("the missing cells cannot meet the totals a_row and a_col " *
              "with the signs of the last earlier table; supply a cell " *
              "that changed its sign")
    # Rounding noise in cells that are zero: small beside both of their lines
    # (with the known cells) and beside the start value of the cell or the
    # values that it has passed through.
    whole = max.(whole, size)
    lines = vec(min.(whole[1:B.nr], whole[B.nr+1:end]'))
    none = min.(max.(1e-10 .* terms, 1e-6 .* q), 1e-12 .* lines)
    ifelse.(best .> none, best, 0.0)
end

# Missing cells of the older table A with totals r and c. G is the last
# earlier table, updated to these totals: it gives the signs and sizes.
function _complete(A, miss, G, r, c, B)
    big = max(maximum(abs, r), maximum(abs, c))
    least = 1e-9*sum(abs, G)
    sg = ifelse.(G .< 0, -1.0, 1.0)
    # A cell that is zero in the earlier table starts from a small value.
    whole = max(abs(sum(r)), 1e-9*sum(abs, r))
    small = 1e-4 .* max.(abs.(r .* c') ./ (whole > 0 ? whole : 1.0), least)
    q = ifelse.(G .== 0, small, abs.(G))
    A, miss = ifelse.(miss, 0.0, A), copy(miss)
    local size, d, plus, minus
    while true
        # What the known cells leave of the totals. Zero but for rounding is
        # judged by the total and the known cells of the line.
        size = max.(abs.([r; c]), _of(B, vec(abs.(A))))
        d = [r; c] .- _of(B, vec(A))
        d[abs.(d) .<= 1e-10 .* size] .= 0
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
        miss .&= reshape(_back(B, 1.0 .* none) .== 0, Base.size(miss))
    end
    # The totals may be rounded: a line without missing cells may miss its
    # total, and so the rests of a separate block of missing cells may
    # disagree. Their difference is spread in proportion to them; no sign
    # changes.
    full, N = plus .+ minus .== 0, _parts(miss)
    q = vec(ifelse.(miss, q, 0.0))
    u = ifelse.(vec(miss), max.(q, least), 0.0)
    gap, rest = N'*d, abs.(N)'*abs.(d)
    open = maximum(max.(abs.(d), _of(B, q))[.!full]; init=0.0)
    if any(full .& (abs.(d) .> 1e-6*big)) ||
       any(abs.(gap) .> max.(min.(1e-6*big, 1e-2 .* rest), 1e-8*open))
        _fail("a_row and a_col disagree with the known cells of ival")
    end
    if any(miss)
        d = d .- abs.(d) .* (N*(gap ./ ifelse.(rest .> 0, rest, 1.0)))
        z = _nonnegative(q, u, vec(sg), ifelse.(full, 0.0, d), N, B, size)
        A = A .+ sg .* reshape(z, Base.size(A))
    end
    A, reshape(u, Base.size(A)), miss
end

# Size-weighted variance of the log growth of the totals; below 1e-24 it is
# rounding noise.
function _growth(u, v)
    k = (u .> 0) .& (v .> 0)
    any(k) || return 0.0
    w, growth = u[k] ./ sum(u[k]), log.(v[k] ./ u[k])
    tau2 = sum(w .* (growth .- sum(w .* growth)).^2)
    tau2 > 1e-24 ? tau2 : 0.0
end

# Errors of a GRAS update g of a table that is known (x): errors and sizes
# relative to the mean size, and leverages. A cell that fills its row and its
# column almost alone follows from their totals (leverage 1 but for rounding):
# it says nothing about the errors.
function _update_errors(g, x, skip, B)
    w = vec(abs.(g))
    any(>(0), w) || return zeros(0, 3)
    m = sum(w)/count(>(0), w)
    h = w .* _quad(B, _pinv(_gram(B, w), 1e-10))
    k = (w .> 0) .& .!vec(skip) .& (h .< 1 - 1e-8)
    u = vec(g .- x)
    u[abs.(u) .<= 1e-12 .* w] .= 0
    [u ./ m w ./ m h][k, :]
end

# Variance law of these errors: a share c grows with the square of the size,
# the rest with the size. Most likely c on a grid; the smallest one if several
# are equally likely.
function _law(d)
    u, r, h = eachcol(d)
    all(iszero, u) && return (0.0, 0.0)
    best, law = Inf, (0.0, 0.0)
    for c in (0:20) ./ 20
        v = ((1 - c) .* r .+ c .* r.^2) .* (1 .- h)
        s = sum(u.^2 ./ v)/length(v)
        f = length(v)*log(s) + sum(log, v)
        f < best - 1e-6 && ((best, law) = (f, (s*(1 - c), s*c)))
    end
    law
end

# What earlier tables teach about growth and errors. tables: earlier tables,
# oldest first, then the older table A itself. G: update of the last earlier
# table to the totals of A.
function _learn(tables, G, miss, B, tol, it)
    n, A, O = length(tables), tables[end], tables[end-1]
    known, notes = .!miss .& (G .!= 0), String[]
    share(g, x, on) = sum((x .- g)[on].^2)/sum(abs, g[on])
    # Size of the errors, NaN if no cell of the older table is known. Then the
    # latest update of an earlier table tells it.
    phi = any(!iszero, G) ? share(G, A, known) : 0.0
    size = any(!iszero, G) ? sum(abs, G)/count(!iszero, G) : 0.0
    errors = [_update_errors(G, A, miss, B)]
    updates = Int(!isempty(errors[1]))
    for k in (n - 1, n - 2)
        k > 1 || break
        x = tables[k]
        g = try
            _update(tables[k-1], vec(sum(x; dims=2)), vec(sum(x; dims=1)),
                    tol, it, _of(B, vec(abs.(x))))
        catch e
            e isa IGRASError || rethrow()
            push!(notes, "earlier table $(k-1) could not be updated to the " *
                         "next one and was left out")
            continue
        end
        isnan(phi) && (phi = share(g, x, g .!= 0))
        push!(errors, _update_errors(g, x, falses(Base.size(x)), B))
        updates += Int(!isempty(errors[end]))
    end
    # Errors below 0.01% of a mean cell: a smaller phi would make step 4 almost
    # singular, so that rounding decides.
    if isnan(phi)
        pushfirst!(notes, "no known older cell and no earlier update tells " *
                          "the size of the update errors: phi is unknown")
    elseif phi < 1e-8*size
        phi = 1e-8*size
        pushfirst!(notes, (any(known) ?
                           "the last earlier table predicts the older table" :
                           "an earlier table predicts the next one") *
                          " without error: phi was set to its lower limit")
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
# b, s: new totals and standard errors, net of fixed cells; size: sizes of the
# totals with fixed cells. S: variances of the totals, grow*grow': covariance
# of the growth of the totals, rest: share of the prior estimate, I - gain
# before the gaps of the totals are closed.
function _totals(z, b, s, tau2, phi, conflict, tol, B, size=max.(1, abs.(b)))
    nr, n = B.nr, B.n
    N = _parts(reshape(z .!= 0, nr, B.nc))
    b, s, notes = copy(b), copy(s), String[]
    empty = vec(all(iszero, N; dims=2))
    limit = max.(tol .* size, 1e-14*maximum(abs, b))
    for k in findall(empty .& (abs.(b) .> limit))
        s[k] == 0 && _fail("$(_line(k, nr)) has no free cell but a " *
                           "nonzero exact total")
        push!(notes, "$(_line(k, nr)) has no free cell; its total was not " *
                     "used")
    end
    b[empty] .= 0
    s[empty] .= 0
    off(v) = abs.(N'*v) .> tol*max(1, maximum(abs, v))
    # Sums of cells of both signs can be zero but for rounding.
    whole(x) = abs(sum(x)) > 1e-12*sum(abs, x) ? sum(x) : 0.0
    sums = [whole(b[1:nr]), whole(b[nr+1:n])]
    mean = sum(sums)/2
    gain, S, grow = Matrix(1.0I, n, n), s.^2, zeros(n, n)
    rest = zeros(n, n)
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
        return (; estimate=b, gain, rest, S, grow, g, factor, notes)
    end
    # A difference that is only rounding says nothing about the errors.
    gap = sums[1] - sums[2]
    abs(gap) <= 1e-14*sum(abs, b) && (gap = 0.0)
    ratio = gap^2/sum(S)
    if ratio > 3.84
        factor, S = ratio, ratio .* S
        times = round(sqrt(ratio); sigdigits=3)
        push!(notes, "the grand totals differ by $times standard errors " *
                     "of their difference: all stated standard errors of " *
                     "the totals were multiplied by $times")
    end
    # The remaining gap of a part is spread in proportion to the variances.
    v = vec(sum(N.^2 .* S; dims=1))
    any((v .== 0) .& off(b)) &&
        _fail("the exact totals of a separate block of the table disagree")
    # x/x and not x*(1/x): what exact totals determine has exactly no share.
    close = I - (S .* N ./ ifelse.(v .> 0, v, Inf)')*N'
    if tau2 === nothing
        gain = close
        push!(notes, "no earlier table: the growth of the totals is taken " *
                     "as unknown")
    else
        mean*whole(z) <= 0 &&
            _fail("the grand totals of the older table and of the new " *
                  "totals must have the same sign")
        scale = mean/whole(z)
        m, H = _of(B, z) .* scale, _gram(B, abs.(z) .* scale)
        grow = H .* sqrt.([fill(tau2[1], nr); fill(tau2[2], n - nr)])'
        # The gap says nothing about the growth and is closed first: with it Q
        # is almost singular if the errors of the totals are small. The errors
        # that are left have the covariance closed. Its diagonal is the sum of
        # the other entries: a difference of variances would lose digits.
        closed = close .* S'
        closed[1:n+1:end] .= 0
        closed[1:n+1:end] .= vec(sum(abs, closed; dims=2))
        C = grow*grow' .+ phi .* H
        Q = _pinv(C .+ closed, 1e-13)
        q = Q*m
        g = dot(q, close*b)/dot(q, m)
        # Estimate: g*m + C*M*b or, the same in exact arithmetic,
        # b - closed*M*b. A line takes the form with the smaller variance: with
        # a stated error that is larger by many orders (an unknown total) the
        # other one has no digits.
        share = q ./ dot(q, m)
        M = Q .- q .* share'
        own = diag(closed) .<= diag(C)
        gain = m .* share' .+ C*M
        rest = ifelse.(own, closed*M, I - gain)
        gain = ifelse.(own, I - rest, gain)*close
    end
    estimate = close*(gain*b)
    # Zero but for rounding is judged by the terms of this total: others may
    # be larger by many orders.
    terms = abs.(close)*(abs.(gain)*abs.(b))
    none = (s .> 0) .& (abs.(estimate) .<= 1e-14 .* terms)
    lost = findfirst(none .& (abs.(b) .> max.(s, 1e-10 .* _of(B, abs.(z)))))
    lost === nothing ||
        _fail("the total of $(_line(lost, nr)) is lost in the rounding of " *
              "much larger totals: state a smaller standard error for it")
    estimate[none] .= 0
    (; estimate, gain, rest, S, grow, g, factor, notes)
end

# ---- Covariance of the error of the balanced table ------------------------

# The errors have up to three independent sources: the update of the table
# (cell variances om), the new totals (errors S, growth of the totals grow)
# and the completion of the older table. Every source has the variances of the
# cells and of the totals (line), the product of its covariance matrix with a
# matrix x, and the size that the variances of the sums f of cells have before
# their errors cancel. Rounding noise is removed source by source: an error
# that is known and small, such as that of a rounded total, must not vanish
# beside a large one.
function _covariance(w, total, B)
    square(M, G) = vec(sum((M*G) .* M; dims=2))
    P, gain = _pinv(_gram(B, w), 1e-10), total.gain
    # The inverse is block diagonal. Rounding between two independent parts
    # can otherwise move the smaller one by more than its own size.
    N = _parts(reshape(w .> 0, B.nr, B.nc))
    if Base.size(N, 2) > 1
        P[N*N' .== 0] .= 0
    end
    J, rest = P*gain, total.rest
    grow = _trim(rest*total.grow, abs.(rest)*abs.(total.grow))
    of = (gain .* total.S')*gain' .+ grow*grow'
    R = P*of*P
    size = w.^2 .* _size(P, diagm(diag(of)), B)
    totals = (cell=_clean(w.^2 .* _quad(B, R), size), line=diag(of),
              times=x -> w .* _back(B, R*_of(B, w .* x)),
              size=f -> f(sqrt.(size)).^2)
    function update(om)
        G = _gram(B, om)
        function times(x)
            z = om .* (x .- _back(B, J'*_of(B, w .* x)))
            z .- w .* _back(B, J*_of(B, z))
        end
        (; cell=_clean(om .- 2 .* w .* om .* _quad(B, J) .+
                       w.^2 .* _quad(B, J*G*J'), om),
         line=_clean(square(rest, G), square(abs.(rest), G)), times,
         size=f -> f(om))
    end
    # The same errors as sums of independent ones of variance 1: u of the
    # update, t of the totals. into(x): the sums x of cells as x + B'm, one
    # column (x, m) each, where x is 0 in the cells of the tree; of(a): what
    # these sums have of (u, t); size: size of the errors that an entry of a
    # brings; free: cells that can move; out(e): change of the cells by
    # e = (u, t). noise(a, size): rounding of the values of these sums, whose
    # terms have this size. What the table misses of its totals (miss) belongs
    # to it, because sums that the totals tie together differ by that much
    # without reason.
    function errors(om, miss)
        root, cells = sqrt.(om), 1:B.cells
        H = [gain .* sqrt.(total.S)' grow]
        # The totals of a part depend on each other: its least precise line
        # follows from the others, so that small errors stay apart.
        line = vec(sum(abs2, H; dims=2)) .+ square(rest, _gram(B, om))
        last = [argmax(ifelse.(n .!= 0, line, -1.0)) for n in eachcol(N)]
        side = [N[l, k] for (k, l) in enumerate(last)]
        tree = _tree(w, last, B)
        function into(x)
            m = zeros(B.n, Base.size(x, 2))
            for (l, start, cell) in tree
                m[l, :] = x[cell, :] .- m[start, :]
            end
            [(x .- _back(B, m)) .* (w .> 0); m]
        end
        function of(a)
            x = a[cells, :]
            m = P*_of(B, w .* x)
            m = m .+ P*_of(B, w .* (x .- _back(B, m)))
            x = x .- _back(B, m)
            m = a[B.cells+1:end, :] .+ m .- N*(side .* m[last, :])
            [root .* (x .+ _back(B, rest'*m)); H'*m]
        end
        # Cells that can move: not those that exact totals determine
        free = w .> 0
        alone = findall(free .& (1 .- w .* _quad(B, P) .<= 1e-8))
        free[alone] = vec(sum(abs2, of(into(1.0 .* (cells .== alone')));
                              dims=1)) .> 0
        noise(a, size) = 1e-13 .* size .+ abs.(a[B.cells+1:end, :])'*miss
        function out(e)
            z = root .* e[cells, :]
            sums = _of(B, z)
            more = rest*sums .+ H*e[B.cells+1:end, :]
            more[last, :] .-= side .* (N'*more)
            for _ in 1:2
                z = z .+ w .* _back(B, P*(more .- sums))
                sums = _of(B, z)
            end
            z
        end
        (; number=B.cells + 2*B.n, size=[root; sqrt.(line)], free, into, of,
         noise, out)
    end
    (; P, totals, update, errors)
end

# Errors from the completion of the older table. o: variances of the missing
# cells there, u: their weights, D: new over older size.
function _imputation(w, P, D, u, o, B)
    Q = _pinv(_gram(B, u), 1e-10)
    A, Go, Gd = _gram(B, D .* u)*Q, _gram(B, o), _gram(B, D .* o)
    N = _gram(B, D.^2 .* o)
    size = D.^2 .* o .+ w.^2 .* _size(P, N, B)
    N = N .- A*Gd .- Gd*A' .+ A*Go*A'
    cell = _clean(
        w.^2 .* _quad(B, P*N*P) .+
        D.^2 .* (o .- 2 .* u .* o .* _quad(B, Q) .+
                 u.^2 .* _quad(B, Q*Go*Q)) .-
        2 .* D .* w .* (o .* (D .* _quad(B, P) .- _quad(B, P*A)) .-
                        u .* _quad(B, Q*(Gd .- Go*A')*P)), size)
    function times(x)
        a = D .* (x .- _back(B, P*_of(B, w .* x)))
        a = o .* (a .- _back(B, Q*_of(B, u .* a)))
        a = D .* (a .- u .* _back(B, Q*_of(B, a)))
        a .- w .* _back(B, P*_of(B, a))
    end
    (; cell, line=zeros(B.n), times, size=f -> f(sqrt.(size)).^2)
end

# The same sources with their covariances of cells and subtotals (V = V L'),
# and of the subtotals (G = L V L', variances: group).
_sources(parts, L) = map(parts) do p
    V = isempty(L) ? zeros(size(L, 2), 0) : p.times(permutedims(L))
    G = L*V
    (; p..., V, G, group=_clean(diag(G), p.size(x -> L*x)))
end

# ---- Step 4: subtotals and limits of the cells ----------------------------

# Step 4 changes the table by conditions: its subtotals, whose own errors have
# the standard deviations s, and cells that are held at a limit (s = 0).
# Conditions can depend on each other but for errors that are smaller by many
# orders, such as those of precise subtotals and totals. These errors decide
# then, and must not be lost in the rounding of the larger ones. Which
# conditions depend on each other is therefore found with the sums of cells
# themselves: they consist of whole numbers, so that zero is easy to see. Every
# sum is written as x + B'm: m is the part that the totals determine.

# Tree of the largest cells of every connected part of the table, from the
# lines roots. Every step (line, start, cell) joins one more line to the line
# start by a cell.
function _tree(w, roots, B)
    W, tree = reshape(w, B.nr, B.nc), NTuple{3,Int}[]
    most, near, inside = zeros(B.n), zeros(Int, B.n), falses(B.n)
    for line in roots
        while true
            inside[line] = true
            v = line <= B.nr ? [zeros(B.nr); W[line, :]] :
                               [W[:, line-B.nr]; zeros(B.nc)]
            near[v .> most] .= line
            most = ifelse.(inside, 0.0, max.(most, v))
            line = argmax(most)
            most[line] == 0 && break
            i, j = minmax(line, near[line])
            push!(tree, (line, near[line], i + (j - B.nr - 1)*B.nr))
        end
    end
    tree
end

# x without the entries that are only rounding noise of their terms (size).
_trim(x, size, tol=1e-10) = ifelse.(abs.(x) .<= tol .* size, 0.0, x)

# Independent combinations Y of the conditions a (one column (x, m) each); the
# first ones have the own errors s. The combinations are uncorrelated errors of
# variance 1, with the coefficients Q on the independent errors of the table
# and on the own ones. So Y Y' is the inverse of the covariance matrix of the
# conditions. First elimination from the largest error down (steps S with the
# largest error in row): it keeps apart what differs by many orders. Then the
# combinations are made orthogonal from the smallest up.
function _settle(a, s, errors)
    n, k = size(a)
    of(x) = [errors.of(x[1:n, :]); s .* x[n+1:n+length(s), :]]
    width = [errors.size; s; zeros(k - length(s))]
    whole = [a; Matrix(1.0I, k, k)]
    A, S, row = whole, zeros(n + k, 0), Int[]
    while size(A, 2) > 0
        i, j = Tuple(argmax(abs.(A) .* width))
        A[i, j]*width[i] == 0 && break
        v, A = A[:, j], A[:, 1:end .!= j]
        S, row = [S v], [row; i]
        f = A[i:i, :] ./ v[i]
        A = _trim(A .- v .* f, abs.(A) .+ abs.(v) .* abs.(f))
        A[i, :] .= 0
    end
    E = of(S)
    Q, Y = zeros(size(E, 1), 0), zeros(k, 0)
    for j in reverse(eachindex(row))
        q, y = E[:, j], S[n+1:end, j]
        for _ in 1:2
            g = Q'*q
            q, y = q .- Q*g, y .- Y*g
        end
        unit = sqrt(sum(abs2, q))
        Q, Y = [Q q ./ unit], [Y y ./ unit]
    end
    if size(A, 2) > 0
        # Exact conditions that depend on each other: contradictions are only
        # rounding and are averaged.
        d = sqrt.(vec(sum(abs2, of(whole); dims=1)))
        D = A[n+1:end, :]
        # The projection removes every multiple of a column of D. Take out
        # large multiples first, so that a small exact sum keeps its digits.
        for j in axes(D, 2)
            i = argmax(abs.(D[:, j]) .* d)
            v = D[:, j] ./ D[i, j]
            Z = Y .- v .* Y[i:i, :]
            take = vec(maximum(abs.(Z) .* d; dims=1) .<
                       0.5 .* maximum(abs.(Y) .* d; dims=1))
            Y[:, take] = Z[:, take]
            D[:, j+1:end] .-= v .* D[i:i, j+1:end]
        end
        # As for Q above, start at the last column and orthogonalize twice.
        O = zeros(k, 0)
        for j in reverse(axes(D, 2))
            q = D[:, j] .* d
            for _ in 1:2
                q = q .- O*(O'*q)
            end
            O = [O q ./ sqrt(sum(abs2, q))]
        end
        Y = Y .- O*(O'*(Y .* d)) ./ d
    end
    (; of, size=width, S, row, Q, Y)
end

# Forces of 1 that pull at the sums a of cells: change e of the errors, and
# what the conditions lose of their own forces (share). First what the
# conditions leave of the sums (a), then the conditions give way by their own
# errors. With force, the sums are added up in between, the largest force first:
# forces that hold each other must leave nothing, because the forces of precise
# subtotals are so large that their rounding alone would move the table. each:
# share of every single force.
function _pulled(W, a, force=nothing)
    A = [a; zeros(size(W.Y, 1), size(a, 2))]
    R, f = W.S[W.row, :], A[W.row, :]
    for j in eachindex(W.row)
        f[j, :] ./= R[j, j]
        on = j+1:length(W.row)
        r, g = R[on, j], f[j:j, :]
        f[on, :] = _trim(f[on, :] .- r .* g, abs.(f[on, :]) .+ abs.(r .* g))
    end
    A = _trim(A .- W.S*f, abs.(A) .+ abs.(W.S)*abs.(f))
    A[W.row, :] .= 0
    function given(A)
        E = W.of(A)
        g, loss = W.Q'*E, A[size(a, 1)+1:end, :]
        share = _trim(W.Y*g .- loss, abs.(W.Y)*abs.(g) .+ abs.(loss), 1e-12)
        (; a=A, e=E .- W.Q*g, share)
    end
    force === nothing && return given(A)
    whole = zeros(size(A, 1), 1)
    for j in sortperm(-abs.(force))
        v = A[:, j] .* force[j]
        whole = _trim(whole .+ v, abs.(whole) .+ abs.(v), 1e-12)
    end
    (; e=given(whole).e, each=given(A).share .* force')
end

# Sums of the rows of v, the largest numbers first: numbers that cancel leave
# nothing, so that the small ones after them count.
function _total(v)
    whole = zeros(size(v, 1))
    for (i, row) in enumerate(eachrow(v)), x in row[sortperm(-abs.(row))]
        whole[i] = _trim(whole[i] + x, abs(whole[i]) + abs(x), 1e-12)
    end
    whole
end

# W with one more condition, for which r is the result of _pulled().
function _add(W, r)
    unit = sqrt(sum(abs2, r.e))
    more(M, v, one) = [M v; zeros(1, size(M, 2)) one]
    (; of=W.of, size=[W.size; 0.0],
     row=[W.row; argmax(abs.(vec(r.a)) .* W.size)], S=more(W.S, r.a, 1.0),
     Q=[W.Q r.e ./ unit], Y=more(W.Y, -r.share ./ unit, 1/unit))
end

const _NO_TABLE =
    "no table meets the exact totals, exact subtotals and bounds"

# Move the balanced table y to the subtotals b (standard errors s, cells L)
# and into its limits. lines: variances of the totals, errors: errors of the
# table as independent ones. A limit that is missed by at most tol counts as
# met; a cell that exact information determines may miss it by slack. size: size
# of the values in the gaps of the subtotals. A gap that is only their rounding
# is none, however precise the subtotals are. Returns also the gain K of the
# subtotals, their variances s1, the number of rounds, what exact information
# determines (exact), and the number of the subtotal that fits least (worst; 0
# if the table and the subtotals agree within their errors).
function _subtotals(y, lines, errors, L, b, s, lo, hi, reports, tol, slack,
                    size)
    w, k, A = abs.(y), length(b), errors.into(permutedims(L))
    # Subtotals and cells without errors are determined by exact information:
    # they cannot move the table and cannot move.
    g = vec(sum(abs2, errors.of(A); dims=1))
    use, largest = g .> 0, maximum(w)
    change(e) = errors.out(e[1:errors.number, :]) .* errors.free
    gap, whole = b .- L*y, max.(abs.(b), L*w)
    noise = errors.noise(A, size)
    absurd = (s .> 0) .& use .&
             (abs.(gap) .* g ./ (g .+ s.^2) .> 1e6*largest)
    # Such a near subtotal leaves no digits for all the others.
    function fail(text, far)
        p = findfirst(absurd .& (far .== 0))
        _fail(p === nothing ? text :
              "subtotal $p is too far from the table to be used: check its " *
              "value and its unit")
    end
    missed(x) = findfirst((s .== 0) .& (abs.(b .- L*x) .> 1e-6 .* whole))
    limit = fill(1.345, k)
    # Table for subtotals with the standard errors v. Those that are far pull
    # it up (far 1) or down (-1) with the constant force limit/s instead. The
    # limits follow by the dual active-set method of Goldfarb and Idnani
    # (1983): the cell that misses its limit most is pulled there; a cell at a
    # limit that loses its force on the way is let go.
    # W: _settle() of the near subtotals, if it is known already.
    function solution(v, far, W=nothing)
        near = findall(use .& (far .== 0))
        pulls = findall(use .& (far .!= 0))
        f, n = far[pulls] .* limit[pulls] ./ s[pulls], length(near)
        held, side, nu = Int[], Float64[], Float64[]
        cells = zeros(Base.size(A, 1), 0)
        settled() = _settle([A[:, near] cells], v[near], errors)
        ends() = ifelse.(side .> 0, lo[held], hi[held])
        # Table and forces from all conditions; parts: forces that hold the
        # gaps, and what every far one adds to them
        function state(W=settled())
            rough = [noise[near];
                     errors.noise(cells, abs.(ends()) .+ w[held])]
            h = _trim(W.Y'*[gap[near]; ends() .- y[held]], abs.(W.Y)'*rough, 1)
            e, parts = W.Q*h, reshape(W.Y*h, :, 1)
            if !isempty(pulls)
                q = _pulled(W, A[:, pulls], f)
                e, parts = e .+ q.e, hcat(parts, -q.each)
            end
            (; W, x=y .+ vec(change(e)), force=_total(parts), parts)
        end
        now = W === nothing ? state() : state(W)
        first = now.W
        # Whether exact information contradicts itself does not depend on the
        # pulls, which can move the table very far before they are settled.
        judge = isempty(pulls)
        lost = judge ? missed(now.x) : nothing
        lost === nothing ||
            fail("exact subtotal $lost contradicts the totals or the other " *
                 "exact subtotals", far)
        W, x = now.W, now.x
        # On the way table, forces and W are changed step by step (sure
        # false). Nothing is concluded from them before they are calculated
        # anew.
        sure, small, steps = true, copy(tol), 20*length(y) + 100
        function leave(j)
            foreach(q -> deleteat!(q, j), (held, side, nu))
            cells = cells[:, 1:end .!= j]
        end
        function again()
            while true
                now = state()
                nu = side .* now.force[n+1:end]
                # A cell that is pulled away from its limit is let go.
                off = .-nu ./ vec(sum(abs2, now.W.Y[n+1:end, :]; dims=2)) .-
                      small[held]
                off[isnan.(off)] .= -Inf
                maximum(off; init=-Inf) <= 0 && break
                leave(argmax(off))
            end
            nu, W, x, sure = max.(nu, 0), now.W, now.x, true
        end
        while true
            all(isfinite, x) || fail(_NO_TABLE, far)
            over = max.(lo .- x, x .- hi) .- small
            over[held] .= -Inf
            wide, p = maximum(abs, x) > 1e4*largest, argmax(over)
            if over[p] <= 0
                sure && break
                again()
                continue
            end
            steps -= 1
            steps == 0 && fail(_NO_TABLE, far)
            up, force = lo[p] > x[p] ? 1.0 : -1.0, 0.0
            cell = errors.into(reshape(1.0 .* (eachindex(y) .== p), :, 1))
            local step
            r = _pulled(W, cell)
            # If the held cells determine this one, use their limits directly.
            # Two large pulls can otherwise exchange the same limits.
            if sure && wide && n == 0 && !isempty(held) && all(iszero, r.e)
                at = y[p] + dot(vec(r.share), ends() .- y[held])
                if isfinite(at) && max(lo[p] - at, at - hi[p]) <= small[p]
                    x[p] = at
                    continue
                end
            end
            while true
                way = up .* vec(change(r.e))
                loss = up .* side .* r.share[n+1:end, 1]
                full = up*way[p] > 0 ?
                       max(lo[p] - x[p], x[p] - hi[p])/(up*way[p]) : Inf
                back = ifelse.(loss .> 0, nu ./ loss, Inf)
                step = min(full, minimum(back; init=Inf))
                step == Inf && break
                full < Inf && (x = x .+ step .* way)
                nu, force = nu .- step .* loss, force + step
                step == full && break
                leave(argmin(back))
                W, sure = settled(), false
                r = _pulled(W, cell)
            end
            if step == Inf
                if !sure
                    again()
                    continue
                end
                # Exact information determines this cell: it can only miss its
                # limit by rounding.
                judge && over[p] > slack[p] && fail(_NO_TABLE, far)
                small[p] = Inf
                continue
            end
            W, sure = _add(W, r), false
            push!(held, p)
            push!(side, up)
            push!(nu, force)
            cells = [cells cell]
            # Cells that come back from very far away have lost their digits.
            wide && again()
        end
        x = min.(max.(x, lo), hi)
        x[held] = ends()
        judge && missed(x) !== nothing && fail(_NO_TABLE, far)
        # A precise subtotal is missed by less than the rounding of its value.
        r, force = b .- L*x, now.force[1:n]
        r[near] = v[near].^2 .* force
        # What the near ones would miss if they pulled with the constant force:
        # what is left of their force beside it decides, also if they hold a
        # far one with the same large force.
        free, most = abs.(r), ifelse.(s .> 0, limit ./ s, 0.0)[near]
        rest = _total(hcat(-most, sign.(force) .* now.parts[1:n, :]))
        free[near] = (limit .* s)[near] .+
                     rest ./ vec(sum(abs2, now.W.Y[1:n, :]; dims=2))
        (; x, r, free, near, W=first, s1=v.^2)
    end
    # Y Y' is the inverse of the covariance matrix of the gaps. Do the subtotals
    # fit the table? The squares of their m independent combinations have the
    # sum Q, with the mean m. fit: gap of a subtotal, given all others, in
    # standard errors.
    on, alone = findall(use), (s .> 0) .& .!use
    start = _settle(A[:, on], s[on], errors)
    Y = start.Y
    root = sqrt.(vec(sum(abs2, Y; dims=2)))
    part = _trim(Y'*gap[on], abs.(Y)'*noise[on], 1)
    fit = ifelse.(alone, _trim(gap, noise, 1) ./ s, 0.0)
    Q, m = sum(abs2, part) + sum(abs2, fit), Base.size(Y, 2) + count(alone)
    # Divide first: the product with a very precise Y could be too large.
    fit[on] = (Y ./ max.(root, 1e-300))*part
    worst = Q > 3.84*m ? _first(abs.(fit), 1e-9*maximum(abs, fit)) : 0
    if reports == "bounded"
        # The pull of a subtotal is at most that of a gap of 1.96 standard
        # errors.
        limit[on] = min.(1.345, 1.96 .* s[on] .* root)
        limit[s .== 0] .= 1.345
    end
    # A subtotal that would move the table absurdly far starts as a far one.
    far = reports == "gls" ? zeros(k) : sign.(gap) .* absurd
    z = any(!iszero, far) ? solution(s, far) : solution(s, far, start)
    rounds = 1
    if reports != "gls" && any(>(0), s)
        # A subtotal further than limit standard errors from the table is far.
        # The right ones are found by exchange: all wrong ones at once as long
        # as their number falls (with three more tries), otherwise only the
        # last one, which always ends. At the edge a subtotal counts as far
        # first. A miss that is only rounding does not count.
        edge = limit .* s
        enter = edge .* (1 - 1e-9)
        fewest, tries, seen = typemax(Int), 0, Vector{Float64}[]
        while true
            wrong = findall(ifelse.(
                far .== 0, (s .> 0) .& (z.free .> max.(enter, noise)),
                far .* z.r .< max.(edge, noise) .* (1 - 1e-9)))
            isempty(wrong) && break
            rounds == 1000 &&
                _fail("the weights of the subtotals did not settle")
            if length(wrong) < fewest
                fewest, tries = length(wrong), 3
            elseif tries > 0
                tries -= 1
            else
                wrong = wrong[end:end]
                # A state can only come again if rounding decides at the edge:
                # then the table is the same on both sides of it.
                any(==(far), seen) &&
                    (edge[wrong] = 2 .* edge[wrong] .+ noise[wrong])
                push!(seen, copy(far))
            end
            back = wrong[far[wrong] .!= 0]
            far[wrong] = sign.(z.r[wrong])
            far[back] .= 0
            enter[back] = edge[back] .* (1 + 1e-9) .+ noise[back]
            z = solution(s, far)
            rounds += 1
        end
        # Their variances give the same table and the standard errors.
        any(!iszero, far) &&
            (z = solution(sqrt.(max.(s.^2, abs.(far) .* s .* abs.(z.r) ./
                                           limit)), zeros(k)))
    end
    K = zeros(length(y), k)
    isempty(z.near) || (K[:, z.near] = change(z.W.Q)*z.W.Y')
    exact = (cell=.!errors.free, line=lines .== 0,
             group=.!use .| (s .== 0))
    (; z.x, K, z.s1, rounds, exact, worst)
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

# Standard errors of cells, totals and subtotals after step 4. sources: result
# of _sources(), K: gain of the subtotals, s1: their variances in the last
# round. exact: what exact information determines, it has no error.
function _standard_errors(sources, L, K, s1, B, exact)
    function one(name, f)
        k = f(K)
        v = k.^2*s1
        for p in sources
            d = getfield(p, name)
            if !isempty(L)
                left = vec(sum(k .* (k*p.G .- 2 .* f(p.V)); dims=2))
                d = _clean(d .+ left, p.size(f))
            end
            v = v .+ d
        end
        ifelse.(getfield(exact, name), 0.0, sqrt.(v))
    end
    (cell=one(:cell, identity), line=one(:line, x -> _of(B, x)),
     group=one(:group, x -> L*x))
end

# Interval of a given level around the estimates.
function _interval(x, se, level)
    z = sqrt(2)*erfinv(level)
    x .- z .* se, x .+ z .* se
end

# ---- Doubtful subtotals ---------------------------------------------------

# Which figure is wrong where a subtotal and the table disagree? The subtotals
# b (standard errors s, cells L, size of the values size) and the balanced table
# y with its errors (as independent ones). share: prior probabilities, sources:
# result of _sources(), within: moves a table into the limits of the cells,
# given the standard errors of the subtotals. Returns the probabilities that a
# report or the value of the table is wrong, the mean x of all patterns (see
# doubt.jl), and what _doubt_errors() needs.
function _doubt(y, errors, L, b, s, share, sources, size, within)
    k, A = length(b), errors.into(permutedims(L))
    use = vec(sum(abs2, errors.of(A); dims=1)) .> 0
    gap = b .- L*y
    p = findfirst((s .> 0) .& (abs.(gap) .> 1e100))
    p === nothing ||
        _fail("doubt: subtotal $p is too far from the table, check its value " *
              "and its unit")
    noise = errors.noise(A, size)
    sure, open = findall(use .& (s .== 0)), findall(use .& (s .> 0))
    # Rounding of what cancels would be multiplied by the size of a wrong
    # figure.
    function change(W)
        e = errors.out(W.Q[1:errors.number, :]) .* errors.free
        _trim(e*W.Y', abs.(e)*abs.(W.Y)', 1e-12)
    end
    # What the exact subtotals leave of the others: errors E, variances g, gaps
    # d
    exact = _settle(A[:, sure], s[sure], errors)
    E = _pulled(exact, A[:, open]).e[1:errors.number, :]
    g = vec(sum(abs2, E; dims=1))
    pull = change(exact)
    d = (gap .- L*(pull*gap[sure]))[open]
    # Beyond this the numbers would leave the range of the computer.
    p = findfirst((g .> 0) .& (max.(abs.(d), s[open]).^3 .> 1e300 .* g))
    if p !== nothing
        text = abs(d[p]) >= s[open[p]] ?
               "subtotal $(open[p]) is too far from the table" :
               "the standard error of subtotal $(open[p]) is too large for " *
               "the table"
        _fail("doubt: $text, check its value and its unit")
    end
    # A report of a sum that exact information determines says nothing about the
    # other sums: far away, only its rounding would reach them.
    both = [sure; open[g .> 0]]
    # Smaller standard errors of the reports would only cost digits: the logs of
    # the weights grow with (d/f)^2, and what the other subtotals add to them
    # has to stay visible.
    f = copy(s)
    f[open] = max.(s[open], 1e-6 .* sqrt.(g), 1e-6 .* abs.(d) .* (g .> 0))
    # Independent combinations of the gaps for the standard errors f
    function settled(f)
        W = _settle(A[:, both], f[both], errors)
        local Y = zeros(k, Base.size(W.Y, 2))
        Y[both, :] = W.Y
        (; W.Q, Y, h=_trim(Y'*gap, abs.(Y)'*noise, 1))
    end
    now = settled(f)
    Y, K = now.Y, change(now)
    report, table, shift = zeros(k), zeros(k), zeros(k)
    # A sum that exact information determines: only its reports can be wrong.
    known = (s .> 0) .& .!use
    known[open[g .== 0]] .= true
    z = _trim(gap, noise, 1)
    z[open] = _trim(d, (noise .+ abs.(L)*(abs.(pull)*noise[sure]))[open], 1)
    z = z[known] ./ s[known]
    share[1] > 0 &&
        (report[known] = _logistic.(_logit(share[1]) .- log(10) .+
                                    0.495 .* z.^2))
    on, v = open[g .> 0], copy(s)
    T, row, coef = zeros(0, k), Int[], Float64[]
    q = (A=[zeros(0, 0) for _ in 0:length(sources)], near=false)
    if !isempty(on)
        E = E[:, g .> 0]
        G = _trim(E'*E, abs.(E)'*abs.(E), 1e-12)
        D = _doubt_model(G, f[on], Y[on, :], share, d[g .> 0], s[on])
        S = push!(Matrix{Float64}[p.G for p in sources], diagm(s.^2))
        N = [_trim(Y'*M*Y, abs.(Y)'*abs.(M)*abs.(Y), 1e-12) for M in S]
        q = _average(D, now.h, N, S) do
            least = copy(f)
            least[on] = max.(f[on], 1e-2 .* sqrt.(diag(G)))
            W = settled(least)
            _rough(D, G, least[on], W.Y, on, W.h)
        end
        T = q.T*Y' .+ q.more
        D.reports > 0 && (report[on] = q.p[1:length(on)])
        D.tables > 0 && (table[on] = q.p[D.reports .+ D.sum])
        row, coef = on[D.at], D.coef
        for (i, e) in zip(row, coef .* q.a)
            shift[i] += e
        end
        v[on] = 1 ./ sqrt.((1 .- report[on]) ./ f[on].^2 .+
                           report[on] ./ (f[on].^2 .+ D.more.^2))
    end
    (; report, table, q.near, x=within(y .+ K*(gap .+ shift), v), K, T, row,
     coef, q.A)
end

# Standard errors with doubt: variance of the mean of all patterns (sources of
# the errors, errors of the subtotals and of wrong figures, differences between
# the patterns) and the square of its distance from the final table x. q:
# result of _doubt(); the other arguments as in _standard_errors().
function _doubt_errors(sources, L, q, s, x, w, B, exact)
    rows(a) = vec(sum(a; dims=2))
    function one(name, f)
        k = _trim(f(q.K), f(abs.(q.K)), 1e-12)
        t = k[:, q.row] .* q.coef'
        mean = k .+ t*q.T
        # Variance that errors of the gaps with the covariance matrix N bring
        function brought(N, A)
            a = k*N
            rows(a .* k) .+ 2 .* rows((a*q.T') .* t) .+ rows((t*A) .* t)
        end
        v = max.(brought(diagm(s.^2), q.A[end]), 0)
        for (p, A) in zip(sources, q.A)
            v = v .+ _clean(getfield(p, name) .+ brought(p.G, A) .-
                            2 .* rows(mean .* f(p.V)), p.size(f))
        end
        d = f(q.x .- x)
        least = 1e-12 .* f(w) .+ 1e-14 .* f(abs.(q.x .- x))
        v = v .+ ifelse.(abs.(d) .> least, d.^2, 0.0)
        ifelse.(getfield(exact, name), 0.0, sqrt.(v))
    end
    (cell=one(:cell, identity), line=one(:line, a -> _of(B, a)),
     group=one(:group, a -> L*a))
end

# ---- Inputs, order of the steps and result --------------------------------

function _numbers(x, n, name)
    # In a matrix with several rows and columns the order would decide.
    x isa AbstractMatrix && minimum(size(x)) > 1 &&
        _fail("$name must be a vector, not a matrix")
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
    # Their squares have to be numbers.
    any(a -> a > 0 && !(1e-100 <= a <= 1e100), v) &&
        _fail("$name must be 0 or between 1e-100 and 1e+100")
    v
end

function _table(x, B, name; complete=true)
    open(v) = v === nothing || v === missing || (v isa Real && isnan(v))
    x === nothing && !complete && return fill(NaN, B.nr, B.nc)
    x isa AbstractMatrix && size(x) == (B.nr, B.nc) &&
        all(v -> open(v) ? !complete : v isa Real && isfinite(v), x) ||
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
    # The same values as in version 1.0.
    zero === false && !(zero_diagonal isa Integer && zero_diagonal in (0, 1)) &&
        _fail("zero_diagonal must be true, false or \"exact\"")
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
        Z = _seed(fit, prior)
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
    (solver || zero === false && zero_diagonal != false) &&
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
        known = _of(B, vec(abs.(ifelse.(miss, 0.0, prior))))
        G = try
            _update(tables[end], r, c, tol, it, known)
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
function _newer(old, b, s, b_sub, s_sub, L, reports, conflict, level, doubt,
                update, tol, it, B)
    nr, k, learned = B.nr, length(b_sub), old.learned
    lo, hi = vec.(old.limits)
    fixed = lo .== hi
    offset = ifelse.(fixed, lo, 0.0)
    z = ifelse.(fixed, 0.0, vec(old.Z))
    net = b .- _of(B, offset)
    phi = learned === nothing ? NaN : learned.phi
    total = _totals(z, net, s, learned === nothing ? nothing : learned.tau2,
                    learned !== nothing && isnan(phi) ? 1e-8*learned.size :
                    phi, conflict, tol, B,
                    max.(1, abs.(b), _of(B, abs.(offset))))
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
    w, notes = abs.(y), copy(old.notes)
    lo, hi = _cell_limits(y, ifelse.(fixed, 0.0, lo), ifelse.(fixed, 0.0, hi))
    x = min.(max.(y, lo), hi)
    # Smaller misses of a limit are cut off: 1e-10 of the cell or 1e-14 of the
    # largest cell in its row and in its column, the smaller one.
    table(v) = reshape(v, nr, B.nc)
    most = [vec(maximum(table(w); dims=2)); vec(maximum(table(w); dims=1))]
    both(v) = vec(min.(v[1:nr], v[nr+1:end]'))
    small = 1e-10 .* max.(w, 1e-4 .* both(most))
    off, law = abs.(y .- x), learned === nothing ? nothing : learned.law
    fine = k > 0 || any(off .> small)
    cov = fine || law !== nothing ? _covariance(w, total, B) : nothing
    K, s1, rounds = zeros(length(y), k), s_sub.^2, 0
    exact = (cell=false, line=false, group=false)
    doubts, wrong, sources = String[], nothing, []
    if fine
        judged = !isnan(phi)
        if !judged
            (any(>(0), s_sub) ||
             any(>(0), s) && (k > 0 || any(off .> 1e4 .* small))) &&
                _fail("subtotals with standard errors, and subtotals or " *
                      "bounds together with uncertain totals, need " *
                      (learned === nothing ?
                       "at least one earlier table in history" :
                       "a known older cell or one more earlier table") *
                      ": without it the size of the update errors is unknown")
            phi = 1.0
        end
        # A cell that exact information determines may miss its limit only as
        # far as GRAS may miss the exact total of its line.
        slack = ifelse.(s .> 0, Inf, 10*max(tol, 1e-10) .*
                                     max.(1, abs.(target), most))
        # GRAS misses the totals by its tolerance, which is absolute for sums
        # below 1: with cells far below 1 such a miss is no rounding.
        whole = _of(B, abs.(offset) .+ w)
        miss = min.(max.(abs.(target .- _of(B, offset .+ y)), 1e-15 .* whole),
                    1e-6 .* whole)
        errors, given = cov.errors(phi .* w, miss), b_sub .- L*offset
        large = abs.(given) .+ L*(abs.(offset) .+ w)
        own = cov.totals.line .+ cov.update(phi .* w).line
        step4 = (y, b, s, reports) ->
            _subtotals(y, own, errors, L, b, s, lo, hi, reports, small,
                       min.(1e4 .* small, both(slack)), large)
        now = step4(y, given, s_sub, reports)
        x, K, s1, rounds, exact = now.x, now.K, now.s1, now.rounds, now.exact
        judged && now.worst > 0 &&
            push!(doubts, "subtotals and updated table disagree more than " *
                          "the standard errors allow, most of all for " *
                          "subtotal $(now.worst): a subtotal or a total may " *
                          "be wrong, standard errors may be too small, or " *
                          "the cells have really changed")
    end
    # Cells at a limit, also those that the older table or the update put
    # there.
    held = (w .> 0) .& ((x .<= lo .+ 1e-6 .* w) .| (x .>= hi .- 1e-6 .* w))
    old.open === nothing || (held .|= vec(old.open) .& (y .== 0) .& .!fixed)
    n = count(held)
    n > 0 && push!(notes, "$n cell" * (n > 1 ? "s are" : " is") *
                          " at a limit: no standard error there")
    size = any(>(0), w) ? sum(w)/count(>(0), w) : 0.0
    se = (cell=fill(NaN, B.cells), line=fill(NaN, B.n), group=fill(NaN, k))
    a_law = b_law = NaN
    if law !== nothing
        one, two = law
        a_law, b_law = one*size, two
        parts = Any[cov.update(a_law .* w .+ b_law .* w.^2), cov.totals]
        if old.u !== nothing && any(>(0), old.u)
            u = vec(old.u)
            D = ifelse.((u .> 0) .& (z .!= 0), w ./ abs.(z), 0.0)
            o = one*learned.size .* u .+ two .* u.^2
            push!(parts, _imputation(w, cov.P, D, u, o, B))
        end
        sources = _sources(parts, L)
    end
    if maximum(doubt) > 0 && any(>(0), s_sub)
        # A table that fits the subtotals: the cells beyond a limit are moved
        # there, the others follow as in step 4. A table very far away leaves
        # no digits for the totals. But if x moves away from y in one
        # direction, its result moves along a straight line in the end, and two
        # points of this line are enough.
        into(x) = min.(max.(x, lo), hi)
        moved(x, s) = into(any(max.(lo .- x, x .- hi) .> small) ?
                           step4(x, L*x, s, "gls").x : x)
        function within(x, s)
            way, unit = maximum(abs, x .- y), 1e4*maximum(w)
            way <= 2*unit && return moved(x, s)
            steps = way/unit
            first = moved(y .+ (x .- y) ./ steps, s)
            second = moved(y .+ 2 .* (x .- y) ./ steps, s)
            into(first .+ (steps - 1) .*
                 _trim(second .- first, 2e4 .* w .+ abs.(x .- y) ./ steps .+
                                        abs.(first) .+ abs.(second)))
        end
        wrong = _doubt(y, errors, L, given, s_sub, doubt, sources, large,
                       within)
        wrong.near &&
            push!(doubts, "doubt: too many subtotals depend on each other to " *
                          "add up all patterns of wrong figures, the " *
                          "probabilities are approximate")
        far = findall(wrong.report .+ wrong.table .> 0.5)
        isempty(far) ||
            push!(doubts, "doubtful subtotals (report or table wrong with a " *
                          "probability above 50%): " * join(far, ", "))
    elseif maximum(doubt) > 0
        push!(doubts, "doubt: there is no subtotal with a standard error, " *
                      "nothing was changed")
    end
    if law !== nothing
        se = wrong === nothing ?
             _standard_errors(sources, L, K, s1, B, exact) :
             _doubt_errors(sources, L, wrong, s_sub, x, w, B, exact)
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
    maximum(doubt) > 0 &&
        (groups = (; groups...,
                   p_report=wrong === nothing ? zeros(k) : wrong.report,
                   p_table=wrong === nothing ? zeros(k) : wrong.table))
    lower, upper = _interval(x, se.cell, level)
    # The sign of a cell is known, and so are the bounds of the user.
    lo, hi = vec.(old.limits)
    lower = max.(lower, ifelse.(x .> 0, max.(lo, 0), lo))
    upper = min.(upper, ifelse.(x .< 0, min.(hi, 0), hi))
    report = Reconciliation(
        _lines(b[i], s[i], sums[i], se.line[i], level),
        _lines(b[j], s[j], sums[j], se.line[j], level), groups, total.g,
        learned === nothing ? [NaN, NaN] : sqrt.(learned.tau2),
        learned === nothing ? NaN : learned.phi, a_law, b_law, total.factor,
        learned === nothing ? 0 : learned.updates, n, rounds,
        reports, level, old.route, [notes; total.notes; doubts],
        maximum(doubt) > 0 ? doubt : nothing)
    (; fit=old.fit, gras=g, data, seed=old.Z, x=table(x), se=table(se.cell),
     lower=table(lower), upper=table(upper), reconcile=report)
end

function _reconcile(b_row, b_col, ival, seed_fit, bounds_of, solver, hooked,
                    impute, update, zero_diagonal, tol, it, a_row, a_col,
                    se_row, se_col, b_sub, se_sub, sub, history, reports,
                    conflict, level, doubt)
    _controls([0.0], [0.0], tol, it)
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
    # Also their distances in standard errors have to be numbers.
    any(a -> abs(a) > 1e200, v) &&
        _fail("b_sub must be between -1e+200 and 1e+200")
    s_sub, L = _stated(se_sub, k, "se_sub"), _selection(sub, k, B)
    old = _older(ival, a_row, a_col, history, [r; c], seed_fit, bounds_of,
                 solver, hooked, impute, update, zero_diagonal, tol, it, B)
    _newer(old, [r; c], s, v, s_sub, L, reports, conflict, Float64(level),
           doubt, update, tol, it, B)
end
