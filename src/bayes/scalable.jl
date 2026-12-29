# Work with independent rows of the exact equations and the noisy reports.
# The covariance of all pairs of cells is never formed.
function free_cells(h)
    fixed = h.lo .== h.hi
    v = ifelse.(fixed, h.lo, 0.)
    while true
        i = findall(.!fixed)
        C, b = h.C[:, i], h.b-h.C*v
        d = sqrt.(vec(sum(abs2, C, dims=2)))
        use = d .> 0
        B = C[use, :]./d[use]
        if any(use)
            eig, V = eigen(Symmetric(B*B'))
            k = eig .> 1e-12*last(eig)
            U = V[:, k]' ./ sqrt.(eig[k])
            E, y = U*B, U*(b[use]./d[use])
        else
            E, y = B, Float64[]
        end
        z = E'*y
        require(all(abs.(C*z-b).<=1e-9*max.(1., abs.(b))),
            "Inconsistent exact observations")
        pin = vec(sum(abs2, E, dims=1)) .>= 1-1e-12
        any(pin) || return (;i, v, E, y, lo=h.lo[i], hi=h.hi[i])
        v[i[pin]] = z[pin]
        fixed[i[pin]] .= true
        require(all(h.lo[fixed].-1e-10 .<= v[fixed] .<= h.hi[fixed].+1e-10),
                "An exact amount contradicts a bound")
    end
end

# A column of the null-space projector gives the one free direction.
function reduced_normal(m, sd, space)
    i, E = space.i, space.E
    v = copy(space.v)
    isempty(i) && return v, zeros(length(v), 0)
    require(all(sd[i].>0), "Nonpositive prior SD")
    j = argmax(1 .-vec(sum(abs2, E, dims=1)))
    ray = -(E'*E[:, j])
    ray[j] += 1
    ray ./= norm(ray./sd[i])
    a = E'*space.y
    v[i] = a+ray*dot(ray./sd[i], (m[i]-a)./sd[i])
    D = zeros(length(v), 1)
    D[i, 1] = ray
    v, D
end

epcdf(t) = SF.erfc(-t/sqrt(2.))/2
eppdf(t) = exp(-t*t/2)/sqrt(2pi)
epmoment(t) = isfinite(t) ? t*eppdf(t) : 0.
# Condition on the reported sums in the space of the reports.
# This avoids a full covariance matrix for all the cells.
function epfit(m, sd, space, A, b, noise, totals)
    i = space.i
    u, d = m[i], sd[i]
    require(all(d.>0), "Nonpositive prior SD")
    lo, hi = (space.lo-u)./d, (space.hi-u)./d
    B, r = A.*d', b-A*u
    tau, eta = zeros(length(i)), zeros(length(i))
    for iteration in 1:150
        v = 1 ./ (1 .+ tau)
        a = v.*eta
        D = B.*sqrt.(v)'
        if !isempty(b)
            L = cholesky(Symmetric(D*D'+Diagonal(noise))).L
            Z = L \ [r-B*a D]
            z, U = view(Z, :, 1), view(Z, :, 2:size(Z, 2))
            mu = a+sqrt.(v).*(U'*z)
            var = v.*(1 .-vec(sum(abs2, U, dims=1)))
            logZ = -sum(log, diag(L))-.5dot(z, z)
        else
            mu, var, logZ, U = a, v, 0., D
        end
        den = 1 .- tau.*var
        require(all(var.>0)&&all(den.>0), "Singular Gaussian conditioning")
        t, s = (mu-eta.*var)./den, sqrt.(var./den)
        l, h = (lo-t)./s, (hi-t)./s
        # Subtract survival probabilities in the right tail.
        side = 1 .- 2 .* (l .> 0)
        mass = side .* (epcdf.(side .* h)-epcdf.(-abs.(l)))
        require(all(mass.>1e-9), "EP encountered severe truncation")
        delta = (eppdf.(l)-eppdf.(h))./mass
        factor = 1 .+ (epmoment.(l)-epmoment.(h))./mass-delta.^2
        require(all(factor.>1e-7), "EP encountered a very narrow bound")
        if max(maximum(abs, (t+s.*delta-mu)./s), maximum(abs, factor-den))<1e-13
            c0 = log.(mass)-.5log.(factor)+.5*((t./s).^2-(t./s+delta).^2 ./
                factor)
            logZ += sum(c0+.5*(log.(v)+eta.*a))
            isnothing(totals) && return (;logZ)
            x = copy(space.v)
            x[i] = u+d.*mu
            X = totals[:, i].*(d.*sqrt.(v))'
            P = X*U'
            v0 = vec(sum(abs2, X, dims=2))
            vv = v0-vec(sum(abs2, P, dims=2))
            k = findall(vv .< 1e-7v0)
            if !isempty(k)
                Q = P[k, :]
                z = L' \ Q'
                vv[k] = vec(sum(abs2, X[k, :]-Q*U, dims=2))+(z.^2)'*noise
            end
            return (;logZ, x, sigma=d.*sqrt.(var), loc=u+d.*t, scale=d.*s, l,
                mass,
                    sums=totals*x, sumsd=sqrt.(max.(0., vv)))
        end
        prec = max.(0., 1 ./factor .-1)./s.^2
        tau .+= .65*(prec-tau)
        eta .+= .65*(prec.*t+delta./(s.*factor)-eta)
    end
    throw(ArgumentError("Bound approximation did not converge"))
end

function epquant(M, S, cdf, w, level)
    a, b = vec(minimum(M-14S, dims=2)), vec(maximum(M+14S, dims=2))
    function at(u)
        l, r = copy(a), copy(b)
        for _=1:52
            t = (l+r)/2
            left = cdf(t)*w .< u
            l[left], r[.!left] = t[left], t[.!left]
        end
        (l+r)/2
    end
    tail = (1-level)/2
    [at(tail) at(1-tail)]
end
function large_table(p, m, sd, shift, infl, h, blocks, A, level, space, soft)
    i, E = space.i, space.E
    if !isempty(soft)
        X = A[soft, i]
        res = X-X*E'*E
        soft = soft[vec(sum(abs2, res, dims=2).>1e-24 .*max.(1., sum(abs2, X,
            dims=2)))]
    end
    varying = A[soft, :]
    B = vcat(E, (b.A[:, i] for b in blocks)...)
    y = vcat(space.y, (b.y-b.A*space.v for b in blocks)...)
    states, logs, flags, change = NamedTuple[], Float64[], zeros(0,
        length(blocks)), Bool[]
    for (reg, pr) in enumerate((1-p, p))
        pr>0 || continue
        mean0, d = reg==1 ? (m, sd) : (m+shift, sd.*infl)
        prob = Float64[b.p[reg] for b in blocks]
        j = findall(z->0<z<1, prob)
        require(length(j)<=10, "Over ten uncertain sources")
        require((length(states)+2^length(j))*max(size(A)...)<=3000000,
            "Too many cells times source patterns")
        prior = epfit(mean0, d, space, E, space.y, zeros(length(space.y)),
            isempty(blocks) ? varying : nothing)
        for r in 0:2^length(j)-1
            bad = prob .== 1
            for (k, id) in enumerate(j)
                bad[id] = isodd(r>>(k-1))
            end
            noise = zeros(length(space.y))
            for (k, b) in enumerate(blocks)
                append!(noise, fill(bad[k] ? b.scale^2 : 1., b.n))
            end
            fit = isempty(blocks) ? prior : epfit(mean0, d, space, B, y, noise,
                varying)
            push!(logs, log(pr)+sum(log, ifelse.(bad, prob, 1 .-prob);init=0.)+
                (fit.logZ-prior.logZ))
            push!(states, fit)
            flags = [flags;bad']
            push!(change, reg==2)
        end
    end
    w = normalize(logs)
    mat(key) = hcat((getproperty(f, key) for f in states)...)
    X, sigma, loc, scale, l, mass = map(mat, (:x, :sigma, :loc, :scale, :l,
        :mass))
    side = 1 .- 2 .* (l .> 0)
    base = epcdf.(-abs.(l))
    center = X*w
    weight = w./vec(sum(abs, X, dims=1))
    q = weight/sum(weight)
    function mixture(v)
        part = side .* (epcdf.(side .* ((v.-loc)./scale))-base)
        clamp.(part./mass, 0., 1.)
    end
    function risk(v)
        dx = v.-loc
        loss = (X[i, :].-v)+2*(dx.*mixture(v)+scale.*(eppdf.(dx./scale)-
            eppdf.(l))./mass)
        100sum(loss*weight)
    end
    stats = [center zero(center) center center]
    stats[i, 2] = sqrt.((sigma.^2+(X[i, :].-center[i]).^2)*w)
    stats[i, 3:4] = epquant(loc, scale, mixture, w, level)
    known = A*center
    sums = [known zero(known) known known]
    if !isempty(soft)
        M, S = mat(:sums), mat(:sumsd)
        ybar = M*w
        totalcdf(v) = ifelse.(S.>0, epcdf.((v.-M)./ifelse.(S.>0, S, 1.)), v.>=M)
        sums[soft, :] = [ybar sqrt.((S.^2+(M.-ybar).^2)*w) epquant(M, S,
            totalcdf, w, level)]
    end
    x = center[i]
    initial = risk(x)
    for step in 1:70
        grad = mixture(x)*q .- .5
        w2 = 1 ./ max.((eppdf.((x.-loc)./scale)./scale./mass)*q, 1e-7)
        dir = -w2.*grad
        if !isempty(E)
            proj = E.*sqrt.(w2)'
            dir -= w2.*(E'*(cholesky(Symmetric(proj*proj'))\(E*dir)))
        end
        if maximum(abs, dir./w2)<1e-13
            action = copy(center)
            action[i] = x
            post = (;w, c=change, bad=flags, prior=p, scenarios=zeros(0, 5),
                approx=true)
            return post, (action, [risk(x), initial], stats, sums, true)
        end
        alpha = 1.
        for j in eachindex(dir)
            dir[j]==0 && continue
            cap = dir[j]>0 ? space.hi[j] : space.lo[j]
            alpha = min(alpha, .995*(cap-x[j])/dir[j])
        end
        slope = 200dot(grad, dir)*sum(weight)
        old = risk(x)
        while alpha>1e-12 && risk(x+alpha*dir)>old+.01alpha*slope+1e-13*max(1.,
            old)
            alpha /= 2
        end
        require(alpha>1e-12, "Unstable WAPE step")
        x += alpha*dir
    end
    throw(ArgumentError("WAPE approximation did not converge"))
end
