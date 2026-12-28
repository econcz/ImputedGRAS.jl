# Keyword doubt of igras(): which figure is wrong if a subtotal and the table
# disagree?
#
# A sum of cells with uncertain subtotals has several figures: its reports and
# the value of the table after step 3 (given the exact subtotals). Each of them
# can be wrong, with a small prior probability. A wrong figure has one more
# error. Its variance is 99 times that of the difference between report and
# table, g + s^2, so that a difference of ten standard errors is a usual one. If
# the difference is even larger, the error has its size.
#
# A report that says little cannot show that the table is wrong. If the standard
# error of the reports is more than ten times that of the table, sqrt(g), the
# prior odds of a wrong value of the table fall with the fourth power of this
# ratio. For several reports of a sum we use the harmonic mean of their
# variances, so even a very imprecise report can affect the ratio.
#
# Each figure has a flag, 1 if it is wrong. Reports of the same sum share the
# flag of the table. A report and the value of the table are not wrong at the
# same time, so a sum with one report has three states. A pattern is a state for
# every sum. It leads to a table as in step 4, and the result is the mean of
# these tables, weighted by the probabilities of the patterns.
#
# Y Y' is the inverse of the covariance matrix of the gaps of the subtotals if
# all figures are right, and K the gain. C shows what the errors of the flags
# (variance 1) add to the gaps. With h = Y'gap and the columns X of Y'C for the
# flags that are set, these errors have the covariance matrix
# O = (I + X'X)^-1 and the mean a = O X'h. The log weight of the pattern is
#     sum(log odds) - log|I + X'X|/2 - h'(I + X X')^-1 h/2,
# and the gaps change by coef*a: coef is minus the additional standard error
# for a report, and this standard error times s^2/g for the value of the table.
#
# This file has the patterns and their average; _doubt() in reconcile.jl joins
# them to step 4.

# Log weight l against the base, changed flags U, their mean b and covariance
# matrix N: see _changed().
struct _Pattern
    l::Float64
    U::Vector{Int}
    b::Vector{Float64}
    N::Matrix{Float64}
end

# Prior probabilities of a wrong report and of a wrong table value
function _shares(x)
    x === nothing && return (0.0, 0.0)
    x isa Bool && return x ? (0.02, 0.02) : (0.0, 0.0)
    x isa Real && (x = (x,))
    x isa Union{Tuple,AbstractVecOrMat} && length(x) in (1, 2) &&
        all(v -> _real(v) && 0 <= v <= 0.5, x) ||
        _fail("doubt must be true, false, or one or two numbers from 0 to 0.5")
    (Float64(first(x)), Float64(last(x)))
end

_logit(p) = log(p/(1 - p))
_logistic(x) = 1/(1 + exp(-x))

# The first one of the largest numbers: equal values that differ only by
# rounding must not lead to different results in different programs.
_first(x, step) = findfirst(>=(maximum(x) - step), x)

# The states at with other states of some sums
function _put(at, sums, states)
    at = copy(at)
    for (j, k) in zip(sums, states)
        at[j] = k
    end
    at
end

_logs(patterns) = [p.l for p in patterns]

# Probabilities of some patterns
function _chance(patterns)
    x = _logs(patterns)
    w = exp.(x .- maximum(x))
    w ./ sum(w)
end

# Flags and states. G: covariance matrix of the sums, f: standard errors of the
# reports in this calculation, Y: their rows of Y, d: their distances from the
# table, s: their stated standard errors.
function _doubt_model(G, f, Y, share, d, s)
    m, g = length(f), diag(G)
    # The same sum, or sums that exact information ties together
    same = abs.(G) .> (1 - 1e-9) .* (sqrt.(g) .* sqrt.(g)')
    lead = [argmax(same[i, :]) for i in 1:m]
    sums = sort(unique(lead))
    its = [searchsortedfirst(sums, i) for i in lead]
    number = [count(==(j), its) for j in eachindex(sums)]
    maximum(number) > 10 &&
        _fail("doubt: more than 10 subtotals report the same sum of cells, " *
              "or sums that exact totals and subtotals tie together")
    # Mean and maximum over the reports of the same sum
    mean(x) = [sum(x[its .== j])/number[j] for j in its]
    top(x) = [maximum(x[its .== j]) for j in its]
    # Additional standard errors of a wrong report (more) and of a wrong value
    # of the table (jump). h: mean variance of the reports of a sum, far: what a
    # distance of more than ten standard errors adds
    h = 1 ./ mean(1 ./ f.^2)
    far = max.(0, d.^2 .- 100 .* (g .+ f.^2))
    more = sqrt.(99 .* (g .+ h) .+ far)
    jump = sqrt.(99 .* (g .+ h) .+ top(far))
    # Logs of the factors of the prior odds for reports that say little
    less = 2 .* min.(0, max.(-500, log.(100 .* g .* mean(1 ./ s.^2))))
    reports = share[1] > 0 ? m : 0
    tables = share[2] > 0 ? length(sums) : 0
    own, sums = 1:reports, sums[1:tables]
    C = hcat(diagm(more)[:, own], G[:, sums] ./ g[sums]' .* jump[sums]')
    flags, states = Vector{Int}[], Matrix{Int}[]
    for j in eachindex(number)
        i = reports > 0 ? findall(==(j), its) : Int[]
        # The flag of the first report runs fastest.
        x = [k >> (l - 1) & 1 for k in 0:2^length(i)-1, l in eachindex(i)]
        if tables > 0
            x = [x zeros(Int, size(x, 1)); zeros(Int, 1, size(x, 2)) 1]
            push!(i, reports + j)
        end
        push!(flags, i)
        push!(states, x)
    end
    (; X=_trim(Y'*C, abs.(Y)'*abs.(C), 1e-12), C,
     odds=[fill(_logit(share[1]), reports); _logit(share[2]) .+ less[sums]],
     flags, states, size=size.(states, 1), at=[own; sums],
     coef=[-more[own]; (f.^2 .* jump ./ g)[sums]], more, jump, sum=its,
     reports, tables)
end

# Averages over the patterns of the states (one matrix for every sum): the
# probability p of every flag, its mean error a, the mean gains T of the errors
# for the combinations h, and for every covariance matrix N of h the mean A of
# T N T'. The last one of N is that of the own errors of the reports; its A also
# holds the errors of the flags themselves and the covariances of their errors a
# between the patterns. lost: see _patterns().
#
# The flags are set one by one, first those that are always set (of sums with
# one state). The vectors of gaps (one row for every combination) are the
# columns of the later flags, h, and the units, which give the gains.
function _weigh(D, h, N, states)
    flags, k, last = length(D.odds), length(h), length(N)
    p, a, T = zeros(flags), zeros(flags), zeros(flags, k)
    A = [zeros(flags, flags) for _ in 1:last]
    size = Base.size.(states, 1)
    fixed, other, open = Int[], Int[], findall(>(1), size)
    for j in findall(==(1), size)
        append!(fixed, D.flags[j][states[j][1, :] .== 1])
    end
    # Those that can change: sum by sum, the last flag of a sum first
    for j in open
        append!(other, reverse(D.flags[j]))
    end
    all, n, lost = [fixed; other], length(fixed), 0.0
    isempty(all) && return (; p, a, T, A, lost)
    V, N = [D.X[:, all] h Matrix(1.0I, k, k)], [N[1:end-1]; [N[end] - I]]
    x, set = _averages(length(all), k, last), Tuple{Float64,Vector{Float64}}[]
    for j in 1:n
        W, e = zero(V), zeros(Base.size(V, 2))
        push!(set, (_set!(W, e, V, j), e))
        V = W
    end
    if !isempty(other)
        y = _patterns(V[:, n+1:end], N, D.odds[other], size[open],
                      length.(D.flags[open]))
        on, lost = n+1:length(all), y.lost
        x.p[on], x.M[:, on], x.A[on, on, :] = y.p, y.M, y.A
    end
    work = zeros(k, last)
    for j in n:-1:1
        _behind!(x, j, set[j]..., N, work)
    end
    p[all], a[all], T[all, :] = x.p, x.M[1, :], x.M[2:end, :]'
    for q in 1:last
        A[q][all, all] = x.A[:, :, q]
    end
    (; p, a, T, A, lost)
end

# Averages for n flags and k units: probability p of every flag, its mean error
# and its mean gains (M, one column for every flag), and the means A of the
# products of the gains for every one of last covariance matrices
_averages(n, k, last) =
    (p=zeros(n), M=zeros(k + 1, n), A=zeros(n, n, last))

# Sets the flag j, whose column x of V (combinations x vectors) gives
# d = 1 + |x|^2. It finds the error a = x'v/d in every later vector v. Then the
# vectors up to keep are multiplied by (I + x x')^(-1/2): this is what the flag
# leaves of them (W). The gaps of precise subtotals are so large that
# differences of squares would lose all digits. So v is divided into the
# multiple r of x that meets the largest element of x, and the rest, which is
# exactly 0 there. Returns d.
function _set!(W, a, V, j, keep=length(a))
    m, i, size = Base.size(V, 1), 1, 0.0
    @inbounds for k in 1:m
        abs(V[k, j]) > abs(V[i, j]) && (i = k)
        size += V[k, j]^2
    end
    d = 1 + size
    root, top = sqrt(d), V[i, j]
    @inbounds for c in j+1:length(a)
        r, q = top == 0 ? 0.0 : V[i, c]/top, 0.0
        for k in 1:m
            u = k == i ? 0.0 : V[k, c] - V[k, j]*r
            q += V[k, j]*u
            W[k, c] = u
        end
        a[c] = (q + size*r)/d
        c > keep && continue
        f = r/root - q/(d + root)
        for k in 1:m
            W[k, c] += V[k, j]*f
        end
    end
    d
end

# A flag j that is set (d, a: results of _set!) with the averages x of the later
# ones: adds its error and its gains, the products of its gains with each other
# and with those of the later flags for every matrix of N to x. The vectors
# behind the n flags are h and the units.
function _behind!(x, j, d, a, N, work)
    (; p, M, A) = x
    n, m = length(p), size(work, 1)
    @inbounds for q in eachindex(N)
        C, own = N[q], 0.0
        for c in 1:m
            t = 0.0
            for r in 1:m
                t += a[n+1+r]*C[r, c]
            end
            work[c, q] = t
            own += t*a[n+1+c]
        end
        A[j, j, q] = q == length(N) ? own + 1/d : own
    end
    @inbounds for r in 1:m+1
        M[r, j] = a[n+r]
    end
    @inbounds for v in j+1:n
        for r in 1:m+1
            M[r, j] -= a[v]*M[r, v]
        end
        for q in eachindex(N)
            t = 0.0
            for c in 1:m
                t += work[c, q]*M[c+1, v]
            end
            A[v, j, q] = t
            A[j, j, q] -= a[v]*t
        end
    end
    @inbounds for q in eachindex(N)
        for v in j+1:n, u in j+1:n
            A[u, j, q] -= a[v]*A[u, v, q]
        end
        for v in j+1:n
            A[j, j, q] -= a[v]*A[v, j, q]
            A[j, v, q] = A[v, j, q]
        end
    end
    p[j] = 1
end

# The averages for the flags of the first columns of V. odds: their log odds,
# size: number of states of the sums, bits: number of their flags, N: covariance
# matrices of the units. The log weight of a pattern is the sum of
# odds - log(d)/2 over its flags minus |v|^2/2 for what they leave of the gaps
# h. The patterns form a tree with one level for every flag: a node has one way
# without the flag and one with it. The averages are calculated on the way back.
# The number of a pattern has one binary digit for each flag.
#
# Up to 3^13 patterns are all weighed, of more only the probable ones: see
# _probable(). At most the 3^11 patterns with the largest weights are averaged
# (more only if all of them are as good as the best one), and none with a log
# weight of 20 less than the best one. lost: share of the weight that is not
# averaged or not followed.
function _patterns(V, N, odds, size, bits)
    n, last = length(odds), length(N)
    # What no flag can change is the same in all patterns
    V = _compact(V, n)
    m, turn = Base.size(V, 1), V[:, n+2:end]
    # Places for one node of every level
    tree = (; odds, N=[turn*M*turn' for M in N], work=zeros(m, last),
            V=[zeros(m, n + 1 + m) for _ in 1:n], short=zeros(n + 1),
            a=[zeros(n + 1 + m) for _ in 1:n],
            x=[_averages(n, m, last) for _ in 1:n])
    V = [V[:, 1:n+1] Matrix(1.0I, m, m)]
    weights(no) = _scan!(zeros(length(no)), tree, no, V, 1, 1, length(no), 0.0)
    unit, lost = 2 .^ (sum(bits) .- cumsum(bits)), 0.0
    if prod(size) <= 3^13
        no = [0]
        for (k, u) in zip(size, unit)
            no = vec([i + s*u for s in 0:k-1, i in no])
        end
    end
    if prod(size) > 3^11
        no, logs, done = prod(size) > 3^13 ?
                         _probable(size, bits, unit, weights) :
                         (no, weights(no), trues(length(no)))
        least = maximum(logs) - 20
        count(>=(least), logs) > 3^11 &&
            (least = min(maximum(logs) - 1e-6,
                         partialsort(logs, 3^11 + 1; rev=true) + 1e-6))
        w = exp.(logs .- maximum(logs))
        lost = sum(w[(logs .< least) .| .!done])/sum(w)
        no = sort(no[logs .>= least])
    end
    x = _averages(n, m, last)
    _walk!(x, tree, no, V, 1, 1, length(no))
    (; x.p, M=[x.M[1:1, :]; turn'*x.M[2:end, :]], x.A, lost)
end

# The first one of the patterns no[from:to] with the flag of the binary digit
# bit: they have the same digits before it and are in ascending order.
_with(no, bit, from, to) =
    from - 1 + searchsortedfirst(view(no, from:to),
                                 (no[from] | bit) & ~(bit - 1))

# Log weight of what the flags leave of the gaps in the column c of V
function _left(V, c)
    size = 0.0
    @inbounds for k in axes(V, 1)
        size += V[k, c]^2
    end
    -size/2
end

# Log weights of the patterns no[from:to] after a node of the flag j, which has
# the log weight s before it and the vectors V
function _scan!(logs, tree, no, V, j, from, to, s)
    n = length(tree.odds)
    if j > n
        logs[from] = s + _left(V, n + 1)
        return logs
    end
    on = _with(no, 1 << (n - j), from, to)
    on > from && _scan!(logs, tree, no, V, j + 1, from, on - 1, s)
    if on <= to
        W = tree.V[j]
        d = _set!(W, tree.short, V, j)
        _scan!(logs, tree, no, W, j + 1, on, to, s + tree.odds[j] - log(d)/2)
    end
    logs
end

# Averages x for the flags from j on over the patterns no[from:to] after a node
# with the vectors V. Returns the log of the sum of their weights.
function _walk!(x, tree, no, V, j, from, to)
    n = length(tree.odds)
    j > n && return _left(V, n + 1)
    on = _with(no, 1 << (n - j), from, to)
    l, y = -Inf, x
    if on > from
        l = _walk!(x, tree, no, V, j + 1, from, on - 1)
        x.p[j] = 0
        x.M[:, j] .= 0
        x.A[j:n, j, :] .= 0
        x.A[j, j:n, :] .= 0
        on > to && return l
        y = tree.x[j]
    end
    W, a = tree.V[j], tree.a[j]
    d = _set!(W, a, V, j, j < n ? length(a) : n + 1)
    r = _walk!(y, tree, no, W, j + 1, on, to) + tree.odds[j] - log(d)/2
    _behind!(y, j, d, a, tree.N, tree.work)
    on > from || return r
    # Weights of the two ways
    top = max(l, r)
    u, w = exp(l - top), exp(r - top)
    total = u + w
    _join!(x, y, j, u/total, w/total)
    top + log(total)
end

# Averages x of both ways for the flags from j on: x without the flag j (weight
# u) and y with it (weight w). The last matrix also gets the covariances between
# them, from the difference of their errors.
function _join!(x, y, j, u, w)
    n, last = length(x.p), size(x.A, 3)
    both = u == 0 || w == 0 ? 0.0 : u*w
    @inbounds for q in 1:last, v in j:n
        e = q == last ? both*(y.M[1, v] - x.M[1, v]) : 0.0
        for i in j:n
            x.A[i, v, q] = u*x.A[i, v, q] + w*y.A[i, v, q] +
                           e*(y.M[1, i] - x.M[1, i])
        end
    end
    @inbounds for v in j:n
        x.p[v] = u*x.p[v] + w*y.p[v]
        for r in axes(x.M, 1)
            x.M[r, v] = u*x.M[r, v] + w*y.M[r, v]
        end
    end
end

# States that are near to a state of a sum with n states, a row for each state
# (see _doubt_model() for their order). Up to five: all other states. More:
# those that change the flag of one report, and the one in which the table is
# wrong, which has no reports wrong or all of them as near states.
function _near(n)
    n <= 5 && return [(k + i - 1) % n + 1 for k in 1:n, i in 1:n-1]
    r = ndigits(n; base=2) - 1
    x = [((k - 1) ⊻ (1 << (i - 1))) + 1 for k in 1:n, i in 1:r]
    n == 2^r && return x
    x = hcat(x, fill(n, n))
    x[n, :] = [1; fill(n - 1, r)]
    x
end

# The probable ones of too many patterns. size: number of states of the sums,
# bits: number of their flags, unit: what a state adds to the number of a
# pattern, weights: function with the log weights of patterns.
#
# A near pattern changes one sum to a near state. The search starts from the
# pattern without a wrong figure and follows good patterns: it weighs all that
# are near to them, first those of the best pattern, then of all patterns
# within 5, 10, 15 and 20 of the best one. A pattern that is better than all
# near ones is a peak. Other peaks can differ in many sums, and all patterns in
# between can be improbable. So the search also takes all states of one sum in
# every peak, and climbs: it changes one sum, and then others, as long as this
# makes the pattern better. At most 3^13 patterns are weighed, the best ones are
# followed first, and patterns with equal weights together: their order would
# depend on rounding. Returns the numbers of the patterns, their log weights,
# and which ones have been followed (done).
function _probable(size, bits, unit, weights)
    most, near = 3^13, _near.(size)
    # The sum that a near pattern changes, one column for each of them
    of = [j for j in eachindex(size) for _ in axes(near[j], 2)]
    state(no, j) = no ÷ unit[j] % 2^bits[j]
    function around(no)
        x, c = zeros(Int, length(no), length(of)), 0
        for j in eachindex(size), i in axes(near[j], 2)
            c += 1
            for (r, v) in enumerate(no)
                k = state(v, j)
                x[r, c] = v + (near[j][k+1, i] - 1 - k)*unit[j]
            end
        end
        x
    end
    step(l) = 1e-9*max(1, abs(l))
    # Patterns, the places of their numbers, and their log weights
    no, place, logs = Int[], Dict{Int,Int}(), Float64[]
    done, peak = Bool[], Bool[]
    known(x) = [logs[place[v]] for v in x]
    # Weighs new patterns if there is room for them
    function add(x)
        new = unique!(sort!([v for v in x if !haskey(place, v)]))
        length(no) + length(new) > most && return false
        for v in new
            push!(no, v)
            place[v] = length(no)
        end
        isempty(new) || append!(logs, weights(new))
        append!(done, falses(length(new)))
        append!(peak, falses(length(new)))
        true
    end
    # From the peaks at: false if there is no room
    function climb(at)
        x = around(at)
        all = copy(vec(x))
        for j in findall(>(5), size), v in at, k in 0:size[j]-1
            push!(all, v + (k - state(v, j))*unit[j])
        end
        add(all) || return false
        fixed, at = repeat(of; inner=length(at)), vec(x)
        l = known(at)
        while !isempty(at)
            x = around(at)
            for (c, j) in enumerate(of), r in eachindex(at)
                fixed[r] == j && (x[r, c] = at[r])
            end
            add(x) || return false
            y = known(x)
            top = vec(maximum(y; dims=2))
            on = findall(top .> l .+ step.(l))
            at = [x[r, findfirst(>=(top[r] - step(top[r])), y[r, :])]
                  for r in on]
            l, fixed = top[on], fixed[on]
        end
        true
    end
    add([0])
    for window in (1e-6, 5, 10, 15, 20)
        while true
            good = logs .>= maximum(logs) - window
            now = findall(good .& .!done)
            if !isempty(now)
                room = (most - length(no)) ÷ length(of)
                if length(now) > room
                    room < most/1000 && return no, logs, done
                    least = partialsort(logs[now], room + 1; rev=true)
                    now = now[logs[now] .> least + 1e-6]
                    isempty(now) && return no, logs, done
                end
                x = around(no[now])
                add(x)
                done[now] .= true
                l = logs[now]
                peak[now] = vec(maximum(known(x); dims=2)) .<= l .+ step.(l)
                continue
            end
            now = findall(good .& peak)
            isempty(now) && break
            portion = max(1, most ÷ length(of)^2)
            if length(now) > portion
                # Adding zero: -0.0 would come before 0.0.
                order = [(0.0 - round(1e6*logs[i]), no[i]) for i in now]
                now = now[sortperm(order)[1:portion]]
            end
            peak[now] .= false
            if !climb(no[now])
                done[now] .= false
                return no, logs, done
            end
        end
    end
    no, logs, done
end

# Orthogonal steps (Householder) after which only the rows that are returned
# have values in the first n columns of V. With the largest column and the
# largest element of it first, rows of very different size keep their digits. A
# power of two, which changes no digit, keeps the squares within the range of
# the computer.
function _compact(V, n)
    V, open, left, done = copy(V), collect(axes(V, 1)), collect(1:n), Int[]
    while !isempty(open) && !isempty(left)
        now = V[open, :]
        size = maximum(abs, now[:, left])
        size == 0 && break
        part = now[:, left] ./ 2.0^floor(log2(size))
        j = argmax(vec(sum(abs2, part; dims=1)))
        x = part[:, j]
        i = argmax(abs.(x))
        x[i] += sign(x[i])*sqrt(sum(abs2, x))
        size = 2/sum(abs2, x)
        whole = abs.(now) .+ abs.(x) .* (abs.(x)'*abs.(now)) .* size
        V[open, :] = _trim(now .- x .* (x'*now) .* size, whole)
        V[open[1:end .!= i], left[j]] .= 0
        push!(done, open[i])
        deleteat!(open, i)
        deleteat!(left, j)
    end
    V[done, :]
end

# ---- More patterns than can be added up -----------------------------------

# The search for the most probable pattern and the comparison of the sums with
# each other use M = X'X and v = X'h, which are quick to change but lose digits
# if subtotals are very precise. So here (f, Y, h) their standard errors are at
# least 1/100 of that of the table. on: rows of the reports in Y, effect: change
# of the sums by the errors of the flags, rest: variances of the sums if all
# figures are right. of, no: sum and number of every state of all sums, start:
# number of the states before those of a sum.
function _rough(D, G, f, Y, on, h)
    X, hat, n = Y[on, :]'*D.C, G*(Y[on, :]*Y[on, :]'), D.size
    coef, tables = copy(D.coef), D.reports+1:length(D.at)
    coef[tables] = (f.^2 .* D.jump ./ diag(G))[D.at[tables]]
    member = zeros(length(D.at), length(n))
    for (j, i) in enumerate(D.flags)
        member[i, j] .= 1
    end
    (; M=X'*X, v=X'*h, member, effect=hat[:, D.at] .* coef',
     rest=f.^2 .* diag(hat), R=X'*Y', D.odds, D.flags, D.states, size=n,
     start=cumsum(n) .- n, of=[j for j in eachindex(n) for _ in 1:n[j]],
     no=[k for i in n for k in 1:i])
end

# One pattern as the base (state at[j] of the sum j). The others are described
# by the flags U that they change. With O and a of the base, J is
# I + M - M O M for flags that are not set there, -O for those that are and O M
# between the two kinds, and w is v - M a or a: see _changed(). sets: the flags
# that every state of a sum changes; effect, rest: as in D, for changes of the
# base.
function _base(D, at)
    n = length(D.v)
    z = zeros(Int, n)
    for (i, states, k) in zip(D.flags, D.states, at)
        z[i] = states[k, :]
    end
    on, off = findall(==(1), z), findall(==(0), z)
    J, w, a = D.M + I, copy(D.v), zeros(n)
    O, back, x = zeros(n, n), Matrix(1.0I, n, n), 0.0
    if !isempty(on)
        root = cholesky(Symmetric(J[on, on]))
        P, part = inv(root), J[on, off]
        X = P*part
        a[on] = P*w[on]
        x = sum(D.odds[on]) - sum(log, diag(root.L)) + dot(a, w)/2
        J[off, off] -= part'*X
        J[on, off], J[off, on], J[on, on] = X, X', -P
        w[off] -= part'*a[on]
        w[on] = a[on]
        O[on, on], back[on, on], back[on, off] = P, P, -X
    end
    (; at, z, l=x, a, O, J, w, cost=ifelse.(z .== 1, .-D.odds, D.odds), back,
     sets=[i[states[k, :] .!= z[i]] for (i, states) in zip(D.flags, D.states)
           for k in axes(states, 1)],
     effect=D.effect*back,
     rest=D.rest .+ vec(sum((D.effect*O) .* D.effect; dims=2)))
end

# The pattern that changes the flags U of the base. The errors of all flags
# change by back N w (mean, b = N w) and by back N back' (covariance matrix).
function _changed(base, U)
    J, w = base.J[U, U], base.w[U]
    if isempty(U)
        N, size = J, 0.0
    elseif length(U) == 1
        N, size = fill(1/J[1], 1, 1), log(abs(J[1]))
    elseif length(U) == 2
        p, r, q, s = J
        d = p*s - r*q
        N, size = [s -q; -r p] ./ d, log(abs(d))
    else
        q = 1 ./ sqrt.(abs.(diag(J)))
        A = J .* q .* q'
        N = inv(A) .* q .* q'
        size = logabsdet(A)[1] - 2*sum(log, q)
    end
    b = N*w
    _Pattern(sum(base.cost[U]) - size/2 + dot(b, w)/2, U, b, N)
end

# The pattern with the states to of the sums on, the others as in the base
function _pattern(D, base, to, on=eachindex(D.size))
    U = Int[]
    for (j, k) in zip(on, to)
        append!(U, base.sets[D.start[j]+k])
    end
    _changed(base, U)
end

# Which sums are not independent of each other? The log weight of two flags
# that change together differs from the sum of the two by more than 0.001.
function _coupled(D, base)
    m = diag(base.J)
    a = base.w ./ m
    q, c = base.J.^2 ./ (m .* m'), base.w .* a
    r = max.(1 .- q, 0)
    more = ((c .+ c') .* q .- 2 .* a .* a' .* base.J) ./ r .- log.(r)
    far = .!(abs.(more) .<= 0.002)
    D.member'*((1.0 .* far)*D.member) .> 0
end

# Some patterns with the probabilities p: change of the mean of every sum and
# of its variance against the base
function _moved(base, patterns, p)
    n = size(base.effect, 1)
    mean, square = zeros(n), zeros(n)
    for (x, q) in zip(patterns, p)
        isempty(x.U) && continue
        W = base.effect[:, x.U]
        e = W*x.b
        mean .+= q .* e
        square .+= q .* (vec(sum((W*x.N) .* W; dims=2)) .+ e.^2)
    end
    hcat(mean, square .- mean.^2)
end

# From the pattern to one sum after the other, without the sum stay, goes to
# its best state as long as the weight grows.
function _climb(D, base, linked, step, to, stay)
    x = _pattern(D, base, to).l
    while true
        moved = to .!= base.at
        near = moved .| vec(any(linked[:, moved]; dims=2))
        new = fill(-Inf, length(D.of))
        for i in findall(near[D.of] .& (D.of .!= stay) .& (D.no .!= to[D.of]))
            new[i] = _pattern(D, base, _put(to, D.of[i], D.no[i])).l
        end
        i = _first(new, step)
        new[i] <= x + step && return to, x
        to, x = _put(to, D.of[i], D.no[i]), new[i]
    end
end

# Search for the most probable pattern, the base. The sum that gains most goes
# to its best state. If no single sum gains, two sums change together; if no
# two sums gain, every sum is put into each of its other states and the others
# follow it, one by one. The patterns where this ends are kept (ends). one,
# two: patterns that change one sum (all states of all sums) and two sums
# (pairs, the state of the first one runs faster).
function _search(D)
    size, of, no = D.size, D.of, D.no
    places(j) = D.start[j]+1:D.start[j]+size[j]
    joined(base, one, a, b) =
        isempty(base.sets[a]) ? one[b] : isempty(base.sets[b]) ? one[a] :
        _changed(base, [base.sets[a]; base.sets[b]])
    base = _base(D, ones(Int, length(size)))
    while true
        step = 1e-9*max(1, abs(base.l))
        one = [_changed(base, U) for U in base.sets]
        l1 = _logs(one)
        i = _first(l1, step)
        if l1[i] > step
            base = _base(D, _put(base.at, of[i], no[i]))
            continue
        end
        linked = _coupled(D, base)
        pairs = [(i, j) for i in eachindex(size)
                 for j in i+1:length(size) if linked[j, i]]
        two = [_Pattern[joined(base, one, a, b)
                        for b in places(j) for a in places(i)]
               for (i, j) in pairs]
        ends = Vector{Int}[]
        isempty(two) && return (; base, one, two, pairs, ends)
        top = [maximum(_logs(x)) for x in two]
        q = _first(top, step)
        if top[q] > step
            b, a = fldmod1(_first(_logs(two[q]), step), size[pairs[q][1]])
            base = _base(D, _put(base.at, pairs[q], (a, b)))
            continue
        end
        # Three or more sums. pair: log weights of all changes of two sums
        pair = fill(-Inf, length(of), length(of))
        for ((i, j), x) in zip(pairs, two)
            l2 = reshape(_logs(x), size[i], size[j])
            pair[places(i), places(j)] = l2
            pair[places(j), places(i)] = l2'
        end
        seen, higher = Set{Vector{Int}}(), nothing
        for i in findall(no .!= base.at[of])
            # Does another sum follow?
            maximum(pair[i, :]) <= l1[i] + step && continue
            both = [i, _first(pair[i, :], step)]
            to = _put(base.at, of[both], no[both])
            to in seen && continue
            push!(seen, to)
            to, x = _climb(D, base, linked, step, to, of[i])
            if x > step
                higher = to
                break
            end
            count(to .!= base.at) > 2 && push!(ends, to)
        end
        higher === nothing && return (; base, one, two, pairs, ends)
        base = _base(D, _climb(D, base, linked, step, higher, 0)[1])
    end
end

# Averages over the patterns as in _weigh(), which does all of it for up to 3^13
# patterns. With at most 50 flags (the number of a pattern has a binary digit
# for each) it takes the probable patterns if they hold all but 0.001 of the
# weight. Otherwise the sums are divided into groups. The link of two sums is
# the largest difference between their joint result, the others as in the base,
# and that of the two one by one: probability, mean of a sum (in standard
# errors), standard error (relative). Some patterns with two or more changed
# sums are more probable than their parts: their sums are linked by the
# probability of the pattern, and with every other sum by what the pattern
# changes for it. Links above 0.001 lead to one group, the largest ones first
# and equal ones together, as long as the group has at most 3^13 patterns. All
# patterns of a group are added up, the other sums as in the base. The changes
# that the groups bring are added; two sums of different groups add what they
# change together beyond the two one by one. The groups are not used if one of
# their probabilities differs from that of the probable patterns by more than
# twice the weight that these have lost. rough: function with the result of
# _rough(), S: covariance matrices of the gaps. Returns also the change (more)
# of the gains by the pairs of sums, and near: the averages are only
# approximate. More than 0.001 of the weight is lost then, or two groups have a
# link above 0.001 or sums that change the weights of each other (_coupled).
function _average(rough, D, h, N, S)
    most, size, more = 13*log(3) + 1e-9, D.size, 0.0
    whole = length(D.odds) <= 50 ? _weigh(D, h, N, D.states) : nothing
    if whole !== nothing && (whole.lost <= 0.001 || sum(log, size) <= most)
        return (; whole..., more, near=whole.lost > 0.001)
    end
    R = rough()
    found = _search(R)
    base, pairs, start = found.base, found.pairs, R.start
    one = [found.one[k-m+1:k] for (k, m) in zip(cumsum(size), size)]
    p1, p2 = map(_chance, one), map(_chance, found.two)
    e1 = [_moved(base, x, p) for (x, p) in zip(one, p1)]
    # Largest change e of a sum: v is its variance
    far(e, v) = max(maximum(abs.(e[:, 1]) ./ sqrt.(ifelse.(v .< 0, NaN, v))),
                    maximum(abs.(e[:, 2]) ./ (2 .* v)))
    n = length(size)
    link, joint = zeros(n, n), copy(found.ends)
    l1, step = _logs.(one), 1e-9*max(1, abs(base.l))
    for (q, (i, j)) in enumerate(pairs)
        e = _moved(base, found.two[q], p2[q])
        link[i, j] = max(sum(abs, p2[q] .- vec(p1[i] .* p1[j]'))/2,
                         far(e .- e1[i] .- e1[j], base.rest .+ e[:, 2]))
        l2 = _logs(found.two[q])
        for r in findall(>(log(0.001)), l2)
            b, a = fldmod1(r, size[i])
            l2[r] > max(l1[i][a], l1[j][b]) + step &&
                push!(joint, _put(base.at, (i, j), (a, b)))
        end
    end
    for to in joint
        x = _pattern(R, base, to)
        p = _logistic(x.l)
        p <= 0.001 && continue
        on, e = to .!= base.at, _moved(base, [x], [p])
        link[on, on] = max.(link[on, on], p, far(e, base.rest .+ e[:, 2]))
        there = _base(R, to)
        for k in findall(.!on)
            x = [_changed(there, U)
                 for U in there.sets[start[k]+1:start[k]+size[k]]]
            q = _chance(x)
            e = _moved(there, x, q) .- e1[k]
            link[k, on] = max.(link[k, on],
                               p*max(sum(abs, q .- p1[k])/2,
                                     far(e, base.rest .+ e1[k][:, 2])))
        end
    end
    link, group = max.(link, link'), collect(1:n)
    open = [(i, j) for j in 1:n for i in j+1:n if link[i, j] > 0.001]
    while !isempty(open)
        strong = [link[i, j] for (i, j) in open]
        now, new = strong .>= maximum(strong)*(1 - 1e-6), copy(group)
        for (i, j) in open[now]
            a, b = minmax(new[i], new[j])
            new[new .== b] .= a
        end
        for k in unique(new)
            on = new .== k
            sum(log, size[on]) <= most && (group[on] .= k)
        end
        open = open[.!now]
    end
    # The base, and what every group changes
    still = [x[i:i, :] for (x, i) in zip(D.states, base.at)]
    first = _weigh(D, h, N, still)
    all, apart = first, group .!= group'
    lost = maximum(link .* (1.0 .* apart))
    for k in unique(group)
        x = _weigh(D, h, N, [i == k ? a : b for (i, a, b) in
                             zip(group, D.states, still)])
        lost = max(lost, x.lost)
        all = (p=all.p .+ x.p .- first.p, a=all.a .+ x.a .- first.a,
               T=all.T .+ x.T .- first.T, A=all.A .+ x.A .- first.A)
    end
    # Patterns of two sums of different groups with their probabilities, and
    # those of the single sums, counted several times
    use = Tuple{Vector{_Pattern},Vector{Float64},Int}[]
    times = zeros(Int, n)
    for (q, (i, j)) in enumerate(pairs)
        if link[i, j] > 1e-6 && group[i] != group[j]
            push!(use, (found.two[q], p2[q], 1))
            times[[i, j]] .+= 1
        end
    end
    for j in findall(>(0), times)
        push!(use, (one[j], p1[j], -times[j]))
    end
    n = length(D.odds)
    p, mean, O, between = zeros(n), zeros(n), zeros(n, n), zeros(n, n)
    terms = Tuple{Vector{Int},Matrix{Float64},Float64}[]
    for (x, chance, times) in use
        its = zeros(n)
        for (c, q) in zip(x, chance)
            U, w = c.U, times*q
            (q <= 1e-12 || isempty(U)) && continue
            p[U] .+= w
            mean[U] .+= w .* c.b
            its[U] .+= q .* c.b
            O[U, U] .+= w .* c.N
            between[U, U] .+= w .* c.b .* c.b'
            push!(terms, (U, c.N, w))
        end
        U = findall(!iszero, its)
        between[U, U] .-= times .* its[U] .* its[U]'
    end
    back, last = base.back, length(N)
    A = map(1:last) do q
        H = R.R*S[q]*R.R'
        q == last && (H = H + I)
        near, a = back'*H*back, q == last ? copy(between) : zeros(n, n)
        for (U, M, w) in terms
            a[U, U] .+= w .* (M*near[U, U]*M)
        end
        side = base.O*H*back*O*back'
        all.A[q] .+ side .+ side' .+ back*a*back'
    end
    p = clamp.(all.p .+ ifelse.(base.z .== 1, .-p, p), 0, 1)
    whole !== nothing && maximum(abs, whole.p .- p) > 2*whole.lost &&
        return (; whole..., more, near=true)
    (; p, a=all.a .+ back*mean, all.T, A, more=back*O*back'*R.R,
     near=lost > 0.001 || any(_coupled(R, base) .& apart))
end
