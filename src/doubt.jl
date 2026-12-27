# Keyword doubt of igras(): which figure is wrong if a subtotal and the table
# disagree?
#
# A sum of cells with uncertain subtotals has several figures: its reports and
# the value of the table after step 3 (given the exact subtotals). Each of them
# can be wrong, with a small prior probability. A wrong figure has one more
# error; its variance is 99 times that of the difference between report and
# table, g + s^2. Each figure has a flag, 1 if it is wrong. Reports of the same
# sum share the flag of the table. A report and the value of the table are not
# wrong at the same time, so a sum with one report has three states. A pattern
# is a state for every sum. It leads to a table as in step 4, and the result is
# the mean of these tables, weighted by the probabilities of the patterns.
#
# Y Y' is the inverse of the covariance matrix of the gaps of the subtotals if
# all figures are right, and K the gain. C shows what the errors of the flags
# (variance 1) add to the gaps. With M = C'Y Y'C and v = C'Y Y'gap, rows and
# columns of the flags that are set, these errors have the covariance matrix
# O = (I + M)^-1 and the mean a = O v. The log weight of the pattern is
#     sum(log odds) - log|I + M|/2 + v'a/2,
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

# Flags and states. G: covariance matrix of the sums, s: standard errors of the
# reports, Y: their rows of Y, h = Y'gap. of, no: sum and number of every state
# of all sums, start: number of the states before those of a sum.
function _doubt_model(G, s, Y, h, share)
    m, g = length(s), diag(G)
    # The same sum, or sums that exact information ties together
    same = abs.(G) .> (1 - 1e-9) .* sqrt.(g .* g')
    lead = [findfirst(same[i, :]) for i in 1:m]
    sums = sort(unique(lead))
    its = [searchsortedfirst(sums, i) for i in lead]
    number = [count(==(j), its) for j in eachindex(sums)]
    maximum(number) > 10 &&
        _fail("doubt: more than 10 subtotals report the same sum of cells")
    # Additional standard error of a wrong figure: the same for the reports of
    # a sum and for its value in the table
    ratio = [sum((g ./ s.^2)[its .== j]) for j in eachindex(sums)]
    more = sqrt.(99 .* g .* (1 .+ (number ./ ratio)[its]))
    reports = share[1] > 0 ? m : 0
    tables = share[2] > 0 ? length(sums) : 0
    own, sums = 1:reports, sums[1:tables]
    at = [own; sums]
    coef = [-more[own]; (s.^2 .* more ./ g)[sums]]
    X = Y'*hcat(diagm(more)[:, own], G[:, sums] .* (more ./ g)[sums]')
    hat = G*(Y*Y')
    flags, states = Vector{Int}[], Matrix{Int}[]
    member = zeros(length(at), length(number))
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
        member[i, j] .= 1
    end
    n = size.(states, 1)
    # effect: change of the sums by the errors of the flags, rest: variances of
    # the sums if all figures are right
    (; M=X'*X, v=X'*h,
     odds=[fill(_logit(share[1]), reports); fill(_logit(share[2]), tables)],
     flags, states, size=n, start=cumsum(n) .- n,
     of=[j for j in eachindex(n) for _ in 1:n[j]],
     no=[k for i in n for k in 1:i],
     member, effect=hat[:, at] .* coef', rest=s.^2 .* diag(hat), X, at, coef,
     more, sum=its, reports, tables)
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
                 for j in i+1:length(size) if linked[i, j]]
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

# Patterns of the sums on that count, the other sums as in the base. From the
# known ones all changes of one sum are looked at, first from patterns with at
# least 1/10 of the largest weight, then 1/100 and so on, until there are 4096.
function _window(D, found, on)
    base, inside = found.base, [j in on for j in eachindex(D.size)]
    known = [base.at[on]]
    for to in found.ends
        all(inside[to .!= base.at]) && push!(known, to[on])
    end
    for ((i, j), x) in zip(found.pairs, found.two)
        inside[i] && inside[j] || continue
        at = (searchsortedfirst(on, i), searchsortedfirst(on, j))
        for r in findall(>=(log(1e-8)), _logs(x))
            push!(known, _put(known[1], at, reverse(fldmod1(r, D.size[i]))))
        end
    end
    known = unique(known)
    seen, out = Set(known), [_pattern(D, base, to, on) for to in known]
    x, new = _logs(out), trues(length(out))
    for cut in 1:8
        while true
            now = findall(new .& (x .>= maximum(x) + log(10.0^-cut)))
            isempty(now) && break
            new[now] .= false
            more = Vector{Int}[]
            for i in now, j in eachindex(on), k in 1:D.size[on[j]]
                to = _put(known[i], j, k)
                to in seen || push!(more, to)
            end
            more = unique(more)
            length(known) + length(more) > 4096 && return out
            append!(known, more)
            union!(seen, more)
            add = [_pattern(D, base, to, on) for to in more]
            append!(out, add)
            append!(x, _logs(add))
            append!(new, trues(length(more)))
        end
    end
    out
end

# Averages over the patterns: probability p and mean error a of every flag,
# mean O of the covariance matrices, and for every matrix h of H the mean A of
# O h O, to the last one of which the covariance matrix of a between the
# patterns is added.
#
# Up to 4096 patterns are all added up. Otherwise the sums are divided into
# groups. The link of two sums is the largest difference between their joint
# result, the others as in the base, and that of the two one by one:
# probability, mean of a sum (in standard errors), standard error (relative).
# Links above 0.01 lead to one group. Within a group the patterns are added up,
# all of them (up to 256) or those that count. The changes that the groups
# bring are added; two sums of different groups add what they change together
# beyond the two one by one.
function _average(D, H)
    n, size = length(D.v), D.size
    # The state of the first sum runs fastest.
    every(base, on) =
        _Pattern[_pattern(D, base, to, on)
                 for to in Iterators.product((1:size[j] for j in on)...)]
    # use: patterns with their probabilities, counted several times
    use = Tuple{Vector{_Pattern},Vector{Float64},Int}[]
    add(x, times=1) = push!(use, (vec(x), _chance(vec(x)), times))
    if sum(log, size) <= log(4096) + 1e-9
        base = _base(D, ones(Int, length(size)))
        add(every(base, eachindex(size)))
    else
        found = _search(D)
        base, pairs = found.base, found.pairs
        one = [found.one[k-m+1:k] for (k, m) in zip(cumsum(size), size)]
        p1, p2 = map(_chance, one), map(_chance, found.two)
        e1 = [_moved(base, x, p) for (x, p) in zip(one, p1)]
        # Largest change e of a sum: v is its variance
        most(e, v) = max(maximum(abs.(e[:, 1]) ./ sqrt.(v)),
                         maximum(abs.(e[:, 2]) ./ (2 .* v)))
        link = zeros(length(pairs))
        for (q, (i, j)) in enumerate(pairs)
            e = _moved(base, found.two[q], p2[q])
            link[q] = max(sum(abs, p2[q] .- vec(p1[i] .* p1[j]'))/2,
                          most(e .- e1[i] .- e1[j], base.rest .+ e[:, 2]))
        end
        for to in found.ends
            x = _pattern(D, base, to)
            p = _logistic(x.l)
            e, on = _moved(base, [x], [p]), to .!= base.at
            strong = max(p, most(e, base.rest .+ e[:, 2]))
            for (q, (i, j)) in enumerate(pairs)
                on[i] && on[j] && (link[q] = max(link[q], strong))
            end
        end
        group, room = collect(eachindex(size)), log.(size)
        for q in findall(>(0.01), link)
            i, j = minmax(group[pairs[q][1]], group[pairs[q][2]])
            if i != j
                group[group .== j] .= i
                room[i] += room[j]
            end
        end
        for k in sort(unique(group))
            on = findall(==(k), group)
            add(length(on) == 1 ? one[k] :
                room[k] <= log(256) + 1e-9 ? every(base, on) :
                _window(D, found, on))
        end
        times = zeros(Int, length(size))
        for (q, (i, j)) in enumerate(pairs)
            if link[q] > 1e-6 && group[i] != group[j]
                add(found.two[q])
                times[i] += 1
                times[j] += 1
            end
        end
        for j in findall(>(0), times)
            add(one[j], -times[j])
        end
    end
    p, mean, N, between = zeros(n), zeros(n), zeros(n, n), zeros(n, n)
    terms = Tuple{Vector{Int},Matrix{Float64},Float64}[]
    for (x, chance, times) in use
        its = zeros(n)
        for (c, q) in zip(x, chance)
            U, w = c.U, times*q
            (q <= 1e-12 || isempty(U)) && continue
            p[U] .+= w
            mean[U] .+= w .* c.b
            its[U] .+= q .* c.b
            N[U, U] .+= w .* c.N
            between[U, U] .+= w .* c.b .* c.b'
            push!(terms, (U, c.N, w))
        end
        U = findall(!iszero, its)
        between[U, U] .-= times .* its[U] .* its[U]'
    end
    O, back = base.O, base.back
    A = map(H) do h
        near, a = back'*h*back, zeros(n, n)
        for (U, M, w) in terms
            a[U, U] .+= w .* (M*near[U, U]*M)
        end
        side = O*h*back*N*back'
        O*h*O .+ side .+ side' .+ back*a*back'
    end
    A[end] = A[end] .+ back*between*back'
    (; p=clamp.(ifelse.(base.z .== 1, 1 .- p, p), 0, 1), a=base.a .+ back*mean,
     O=O .+ back*N*back', A)
end
