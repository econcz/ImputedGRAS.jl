function moments(T, w, level)
    m = T[argmax(w), :]
    m += (T .- m')'*w
    sd = sqrt.(((T .- m').^2)'*w)
    q = zeros(length(m), 2)
    tail = (1-level)/2
    tie = min(4e-15, tail/2)
    for (j, t) in enumerate(eachcol(T))
        i = sortperm(t)
        p = cumsum(w[i])
        p[end] = 1.
        q[j, :] = t[i[searchsortedfirst.(Ref(p), [tail-tie, 1-tail-tie])]]
    end
    [m sd q]
end

# Each cell contributes a convex polygon. Store just the two nonzero
# entries of each supporting line; form the active rows on demand.
function optimize(x, mu, C, lo, hi, lines=nothing)
    n = length(mu)
    lp = !isnothing(lines)
    k = lp ? 2n : n
    require(k<=4096, "Joint decision too large for the dense active set")
    cell = [1:n;1:n]
    slopes = [ones(n);-ones(n)]
    rhs = [hi;-lo]
    active = Int[]
    if lp
        x = [x;zeros(n)]
        for (i, L) in enumerate(lines)
            y = L.a*x[i]+L.b
            x[n+i] = maximum(y)
            push!(active, length(cell)+argmax(y))
            append!(cell, fill(i, length(y)))
            append!(slopes, L.a)
            append!(rhs, -L.b)
        end
    end
    # Preserve the span of all exact restrictions, including redundant totals.
    eq = isempty(C) ? zeros(0, n) : Matrix(orthrows(C))
    l = size(eq, 1)
    F = lp ? hcat(eq, zeros(l, n)) : eq
    function lhs(v)
        a = slopes.*v[cell]
        lp && (a[2n+1:end] .-= v[n.+cell[2n+1:end]])
        a
    end
    for _=1:20000
        M = [F;zeros(length(active), k)]
        for (j, i) in enumerate(active)
            M[l+j, cell[i]] = slopes[i]
            i>2n && (M[l+j, n+cell[i]]=-1)
        end
        down = lp ? [zeros(n);-ones(n)] : mu-x
        # Nearly parallel supporting lines may need large multipliers. Project
        # with the orthogonal factor itself, so their cancellation cannot add
        # an already implied constraint to the working set.
        Q = isempty(M) ? zeros(k, 0) : Matrix(qr(Matrix(M')).Q)
        d = down - Q*(Q'*down)
        d -= Q*(Q'*d)
        if norm(d, Inf)<1e-10
            mult = isempty(M) ? Float64[] : M' \ down
            a = findall(mult[l+1:end].< -1e-10)
            if isempty(a)
                require(maximum(lhs(x)-rhs)<=1e-8, "Decision is infeasible")
                return x[1:n], -eq'*mult[1:l], sum(x[n+1:end])
            end
            deleteat!(active, a[argmin(active[a])])
            continue
        end
        speed = lhs(d)
        speed[active] .= 0
        pos = findall(speed.>1e-11)
        ratio = (rhs[pos]-lhs(x)[pos])./speed[pos]
        step, j = isempty(pos) ? (Inf, 0) : findmin(ratio)
        if !lp && step>=1
            x += d
        else
            require(isfinite(step), "Unbounded decision")
            x += max(0., step)*d
            push!(active, pos[j])
        end
    end
    error("No active set convergence")
end
function orthrows(C)
    S = svd(C)
    S.Vt[S.S.>1e-11*S.S[1], :]
end
# Each table has its own sum of absolute cell values. Divide its
# probability by this sum before minimizing the absolute errors.
# Among tied estimates choose the one closest to the posterior mean.
function decide(T, w, mu, h)
    g = vec(sum(abs, T, dims=2))
    require(minimum(g)>0, "Zero gross")
    i = w.>0
    T, w = T[i, :], (w./g)[i]
    risk(x) = 100dot(w, vec(sum(abs, T.-x', dims=2)))
    lines = NamedTuple[]
    for t in eachcol(T)
        i = sortperm(t)
        z = [-Inf;t[i];Inf]
        p = w[i]/sum(w)
        a = 2 .* [0.;cumsum(p)] .- 1
        b = dot(p, t[i]) .- 2 .* [0.;cumsum(p.*t[i])]
        push!(lines, (;z, a, b))
    end
    function face(price)
        lo = [L.z[searchsortedfirst(L.a, r-1e-11)] for (r, L) in zip(price,
            lines)]
        hi = [L.z[1+searchsortedlast(L.a, r+1e-11)] for (r, L) in zip(price,
            lines)]
        clamp.(lo, h.lo, h.hi), clamp.(hi, h.lo, h.hi)
    end
    x = clamp.(mu, face(zeros(length(mu)))...)
    if !feasible(x, h, 1e-10)
        x, price, opt = optimize(mu, mu, h.C, h.lo, h.hi, lines)
        lo, hi = face(price)
        if any(hi.>lo)
            x, _, _ = optimize(x, mu, h.C, min.(lo, x), max.(hi, x))
        end
        require(abs(risk(x)/(100sum(w))-opt)<=1e-8max(1., opt), "WAPE gap")
    end
    x, [risk(x), risk(mu)]
end
