# Condition a standard normal vector on exact amounts, then choose the
# same axes for integration irrespective of the particular SVD routine.
function condition(m, D, h)
    fix = h.lo.==h.hi
    B = h.C*D
    B[abs.(B).<=1e-13*(abs.(h.C)*abs.(D))] .= 0
    B = [B;D[fix, :]]
    y = [h.b-h.C*m;h.lo[fix]-m[fix]]
    i = vec(any(!iszero, B, dims=2))
    if any(i)
        mag = vec(maximum(abs, B[i, :], dims=2))
        f = svd(B[i, :]./mag, full=true)
        r = count(f.S.>1e-12*f.S[1])
        m = m+D*(f.V[:, 1:r]*((f.U[:, 1:r]'*(y[i]./mag))./f.S[1:r]))
        N = f.V[:, r+1:end]
        Q = zeros(size(N, 1), 0)
        for a in eachcol(N*N')
            size(Q, 2)==size(N, 2) && break
            z = a-Q*(Q'*a)
            z -= Q*(Q'*z)
            norm(z)>1e-10 && (Q=hcat(Q, z/norm(z)))
        end
        require(size(Q)==size(N), "Unstable null space")
        D = D*Q
    end
    require(size(D, 2)<=4, "More than four dimensions")
    require(all(abs.(h.C*m-h.b) .<= 1e-9max.(1, abs.(h.b))) &&
            all(abs.(m[fix]-h.lo[fix]).<=1e-9),
                "Conflicting exact restrictions")
    m[fix] = h.lo[fix]
    D[fix, :] .= 0
    m, D
end

function regions(m, D, h)
    A, r = [D;-D], [h.hi-m;m-h.lo]
    i = isfinite.(r)
    A, r = A[i, :], r[i]
    out = Tuple{Matrix{Float64}, Matrix{Float64}}[]
    for j=size(D, 2):-1:1
        mag = vec(maximum(abs, A, dims=2))
        i = mag .> 1e-13maximum(abs, D)
        require(all(r[.!i].>=-1e-10), "Infeasible determined cell")
        A, r = A[i, :]./mag[i], r[i]./mag[i]
        v = A[:, j]
        lines(i) = [r[i] -A[i, 1:j-1]]./v[i]
        up, down = lines(v.>1e-13), lines(v.< -1e-13)
        pushfirst!(out, (up, down))
        if j>1
            n = size(up, 1)*size(down, 1)
            require(n<=10000, "Too many projected bounds")
            delta = zeros(n, j)
            k = 0
            for a in eachrow(up), b in eachrow(down)
                delta[k+=1, :] = a-b
            end
            i = abs.(v).<=1e-13
            A, r = [A[i, 1:j-1];-delta[:, 2:end]], [r[i];delta[:, 1]]
        end
    end
    out
end
logcdf(x) = SF.logerfc(-x/sqrt(2.))-log(2.)
function invlogcdf(p)
    p > -700 && return -sqrt(2.)*SF.erfcinv(2exp(p))
    z = -sqrt(-2p)
    for _=1:6
        z -= (logcdf(z)-p)*sqrt(pi/2)*SF.erfcx(-z/sqrt(2.))
    end
    z
end

function grid(m, D, h, rule)
    Z, w = zeros(1, 0), [0.]
    for (up, down) in regions(m, D, h)
        lo, hi = fill(-Inf, length(w)), fill(Inf, length(w))
        for row in eachrow(up)
            hi = min.(hi, row[1].+Z*row[2:end])
        end
        for row in eachrow(down)
            lo = max.(lo, row[1].+Z*row[2:end])
        end
        flip = lo.>0
        b = logcdf.(ifelse.(flip, -lo, hi))
        width = -expm1.(logcdf.(ifelse.(flip, -hi, lo))-b)
        require(all(isfinite, b) && all(width.>0), "Empty interval")
        w += b+log.(width)
        isnothing(rule) && return nothing, w
        u, logw = rule
        z = invlogcdf.(b .+ log1p.(-width*(1 .- u)')) .* ifelse.(flip, -1, 1)
        Z = hcat(repeat(Z, inner=(length(u), 1)), flat(z))
        w = flat(w .+ logw')
    end
    T = m' .+ Z*D'
    require(all(t->feasible(t, h), eachrow(T)), "Grid violates bounds")
    T, w
end

function orient(m, D, h, blocks)
    size(D, 2)<2 && return [D]
    v = sqrt.(vec(sum(abs2, D;dims=2)))
    i = v.>0
    Z = vcat(D, (b.A*D for b in blocks)...,
             (D[i, :]./hypot.(v[i], m[i]-e[i]) for e in (h.lo, h.hi))...)
    iszero(Z) && return [D]
    Z ./= maximum(abs, Z)
    E = eigen(Symmetric(Z'*Z))
    # Each tied eigenspace is resolved using projections of cell axes.
    # Average over ties; an axis and its negative give the same grid.
    groups = cumsum([1; -diff(reverse(E.values)).>1e-7*E.values[end]])
    bases = [D[:, 1:0]]
    for g=1:groups[end]
        B = D*E.vectors[:, end:-1:1][:, groups.==g]
        d = size(B, 2)
        if d==1
            bases = [hcat(U, B) for U in bases]
            continue
        end
        scale = norm.(eachrow(B))
        axeslist = [zeros(d, 0)]
        for _=1:d
            more = Matrix{Float64}[]
            for R in axeslist
                P = B-B*R*R'
                P -= P*R*R'
                len = norm.(eachrow(P))
                use = len.>=maximum(len)/4
                use .&= scale.<=minimum(scale[use])+1e-9*maximum(scale)
                rays = Vector{Float64}[]
                for i in findall(use .& (len.>=(1-1e-9)*maximum(len[use])))
                    u = P[i, :]/len[i]
                    any(v->abs(dot(u, v))>1-1e-12, rays) && continue
                    push!(rays, u)
                    push!(more, hcat(R, u))
                    require(length(more)*length(bases)<=64,
                        "Over 64 tied grids")
                end
            end
            axeslist = more
        end
        bases = [hcat(U, B*R) for U in bases for R in axeslist]
    end
    bases
end

function normalfit(p, m, D0, sd, shift, infl, h, blocks, order, compact)
    states = NamedTuple[]
    for c=0:1
        mass = c==1 ? p : 1-p
        iszero(mass) && continue
        center = m+c*shift
        scale = c==1 ? infl : ones(length(m))
        if hasproperty(h, :space)
            v, U = reduced_normal(center, sd.*scale, h.space)
        elseif isnothing(D0)
            fix = h.lo.==h.hi
            center[fix] = h.lo[fix]
            free = findall(.!fix)
            require(all(sd[free].>0) && length(free)<=4+length(h.b),
                "Check SD and dimension")
            D = zeros(length(m), length(free))
            for (j, i) in enumerate(free)
                D[i, j] = sd[i]*scale[i]
            end
            v, U = condition(center, D, h)
        else
            D = D0.*scale
            v, U = condition(center, D, h)
        end
        grids = orient(v, U, h, blocks)
        probs = Float64[b.p[c+1] for b in blocks]
        flags = findall(0 .< probs .< 1)
        require(length(flags)<=10, "Too many uncertain sources")
        for grid in grids
            push!(states, (;c, mass=mass/length(grids), v, U=grid, probs,
                flags))
        end
    end
    d = size(first(states).U, 2)
    require(all(s->size(s.U, 2)==d, states), "Unstable rank")
    o = something(order, (1, 121, 25, 11, 7)[d+1])
    require(d==0 || (3<=o<=301 && isinteger(o)), "Invalid order")
    compact = compact && d==1
    k = sum(1<<length(s.flags) for s in states)*(compact ? 1 : Int(o)^d)
    require(k<=250000 && k*(length(m)+length(blocks))<=3000000,
        "Quadrature too large")
    rule = nothing
    if d>0 && !compact
        t = 1:Int(o)-1
        E = eigen(SymTridiagonal(zeros(Int(o)), t./sqrt.(4t.^2 .- 1)))
        rule = ((1 .+ reverse(E.values))/2, log.(reverse(E.vectors[1, :]).^2))
    end
    T = compact ? nothing : zeros(k, length(m))
    lw = zeros(k)
    bad = zeros(k, length(blocks))
    c = zeros(Int, k)
    lines = Any[]
    last = 0
    for st in states
        (;mass, v, U, probs, flags) = st
        X, w = grid(v, U, h, rule)
        base = lse(w)
        design = [[b.y-b.A*v b.A*U] for b in blocks]
        for mask=0:(1<<length(flags))-1
            f = probs.==1
            f[flags] = isodd.(mask .>> (0:length(flags)-1))
            ll = log(mass)+sum(log.(ifelse.(f, probs, 1 .- probs)))
            z, G = v, U
            if !isempty(blocks)
                scales = [a ? b.scale : 1. for (a, b) in zip(f, blocks)]
                ll -= sum(b.n*log(t) for (b, t) in zip(blocks, scales))
                J = reduce(vcat, design./scales)
                y, W = J[:, 1], J[:, 2:end]
                if d>0
                    F = qr([W;eye(d)])
                    a = F \ [y;zeros(d)]
                    ll -= .5dot(a, a)+sum(log, abs.(diag(F.R)))
                    y -= W*a
                    z = v+U*a
                    G = U/UpperTriangular(F.R.*sign.(diag(F.R)))
                end
                ll -= .5dot(y, y)
                X, w = grid(z, G, h, rule)
            end
            d==1 && push!(lines, (z, G[:, 1], ll+lse(w)-base))
            i = last+1:last+length(w)
            last += length(w)
            compact || (T[i, :] = X)
            lw[i] = ll .+ w .- base
            bad[i, :] .= f'
            c[i] .= st.c
        end
    end
    (;T, w=normalize(lw), bad, c, prior=p, lines, scenarios=zeros(0, 5),
        approx=d>0)
end

# Direct posterior on one common line. Integrate in standard-normal
# coordinates when the absolute sum varies with the table.
function integral(f, l, r, depth=0)
    l>=r && return 0.
    mid = (l+r)/2
    x = (0.1834346424956498, 0.5255324099163290, 0.7966664774136267,
        0.9602898564975363)
    w = (0.3626837833783620, 0.3137066458778873, 0.2223810344533745,
        0.1012285362903763)
    function gauss(a, b)
        m, d = (a+b)/2, (b-a)/2
        d*sum(w[i]*(f(m-d*x[i])+f(m+d*x[i])) for i=1:4)
    end
    y = gauss(l, mid)+gauss(mid, r)
    abs(y-gauss(l, r))<=1e-11max(1e-16, abs(y)) && return y
    require(depth<30, "Inverse-gross integration failed")
    integral(f, l, mid, depth+1)+integral(f, mid, r, depth+1)
end
function oneline(lines, h, A, level)
    m, D, _ = first(lines)
    j = argmax(abs.(D))
    iszero(D[j]) && return
    v = D/D[j]
    b = m-v*m[j]
    any(u[j]==0 || maximum(abs, u/u[j]-v)>1e-11 || maximum(abs,
        a-v*a[j]-b)>1e-11
        for (a, u, _) in lines) && return
    signs = (h.lo.>0)-(h.hi.<0)
    g, s = dot(signs, b), dot(signs, v)
    i = v.!=0
    e, f = (h.lo[i]-b[i])./v[i], (h.hi[i]-b[i])./v[i]
    lo, hi = maximum(min.(e, f)), minimum(max.(e, f))
    mu, sd, p = [a[j] for (a, _, _) in lines], [abs(u[j]) for (_, u,
        _) in lines], normalize([w for (_, _, w) in lines])
    a, z = (lo.-mu)./sd, (hi.-mu)./sd
    cdf(t) = SF.erfc(-t/sqrt(2.))/2
    pdf(t) = exp(-t*t/2)/sqrt(2pi)
    tp(t) = isfinite(t) ? t*pdf(t) : 0.
    mass = cdf.(z)-cdf.(a)
    minimum(mass)<1e-5 && return
    F(t) = (cdf.((t.-mu)./sd)-cdf.(a))./mass
    r = (pdf.(a)-pdf.(z))./mass
    variance = 1 .+ (tp.(a)-tp.(z))./mass .- r.^2
    # Centering the density on a narrow box avoids loss of variance.
    for k in eachindex(a)
        z[k]-a[k] < .1 || continue
        mid, half = (a[k]+z[k])/2, (z[k]-a[k])/2
        prev, cur, m0, m1, m2 = 0., 1., 1., 0., 1/3
        for n=1:16
            prev, cur = cur, -half*(mid*cur+half*prev)/n
            if isodd(n)
                m1 += cur/(n+2)
            else
                m0 += cur/(n+1)
                m2 += cur/(n+3)
            end
        end
        r[k] = mid+half*m1/m0
        variance[k] = half^2*(m2/m0-(m1/m0)^2)
    end
    minimum(variance)<1e-8 && return
    avg = mu+sd.*r
    center = dot(p, avg)
    spread = sqrt(dot(p, (avg.-center).^2+sd.^2 .* variance))
    function root(fun)
        l, r = max(lo, minimum(mu-12sd)), min(hi, maximum(mu+12sd))
        for _=1:100
            mid = (l+r)/2
            fun(mid)<0 ? (l=mid) : (r=mid)
        end
        (l+r)/2
    end
    tail = (1-level)/2
    low = root(t->dot(p, F(t))-tail)
    high = root(t->tail-dot(p, (cdf.((mu.-t)./sd)-cdf.(-z))./mass))
    stats(x, y) = [x+y*center abs.(y)*spread min.(x+y*low, x+y*high) max.(x+y*
        low, x+y*high)]
    constant = isfinite(lo)&&isfinite(hi)&&abs(s)*max(abs(lo), abs(hi))<=1e-12g
    if constant
        med = root(t->dot(p, F(t))-.5)
        loss = function(t)
            below = (t.-mu).*F(t)+sd.*(pdf.((t.-mu)./sd)-pdf.(a))./mass
            # Avoid cancellation in the lower partial moment.
            for i in eachindex(a)
                z[i]-a[i] < .1 || continue
                width = (t-mu[i])/sd[i]-a[i]
                prev, cur, value = 0., 1., .5
                for k=1:16
                    prev, cur = cur, -width*(a[i]*cur+width*prev)/k
                    value += cur/((k+1)*(k+2))
                end
                below[i] = sd[i]*pdf(a[i])*width^2*value/mass[i]
            end
            dot(p, avg.-t.+2 .* below)/g
        end
    else
        function area(t, absolute=false)
            total = 0.
            for j in eachindex(p)
                l, u = max(-12., a[j]), min(12., z[j])
                k = clamp((t-mu[j])/sd[j], l, u)
                function integrand(x)
                    y = mu[j]+sd[j]*x
                    pdf(x)/(g+s*y)*(absolute ? abs(t-y) : 1.)
                end
                total += p[j]/mass[j]*(integral(integrand, l,
                    k)+(absolute ? integral(integrand, k, u) : 0.))
            end
            total
        end
        normalization = area(Inf)
        med = root(t->area(t)/normalization-.5)
        loss = t->area(t, true)
    end
    risk = 100sum(abs, v)*[loss(med), loss(center)]
    (minimum(risk)<0 || risk[1]>risk[2]+1e-9 || !feasible(b+v*med, h)) && return
    b+v*med, risk, stats(b, v), stats(A*b, A*v), !constant
end
