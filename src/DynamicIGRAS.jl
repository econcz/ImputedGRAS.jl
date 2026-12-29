module DynamicIGRAS
using ..BayesianIGRAS
using LinearAlgebra
export igras_dynamic

check(ok, msg) = ok || throw(ArgumentError(msg))
flat(x::AbstractMatrix) = vec(permutedims(x))
flat(x::Number) = [x]
flat(x::AbstractVector) = collect(x)

function num(x, n, rep=false)
    a = flat(x)
    check(all(y -> y isa Real && isfinite(y), a) &&
          (length(a)==n || (rep && length(a)==1)), "Invalid number or length")
    length(a)==1 ? fill(Float64(a[1]), n) : Float64.(a)
end
function rows(x, nr, nc)
    n = nr*nc
    isnothing(x) && return zeros(0, n)
    if x isa AbstractVector && !isempty(x) && all(a->a isa AbstractMatrix &&
        size(a)==(nr, nc), x)
        x = reduce(vcat, [flat(a)' for a in x])
    end
    check(x isa AbstractMatrix && size(x, 2)==n && size(x, 1)>0 && all(isfinite,
        x), "Invalid matrix")
    Matrix{Float64}(x)
end
function labels(x, n)
    a = num(x, n)
    check(all(y->y>=1 && isinteger(y), a), "Invalid group labels")
    a
end
function prior_sd(x, unit, positive=false)
    isnothing(x) && return nothing
    y = only(num(x, 1))/unit
    check(positive ? y>0 : y>=0, "Invalid prior scale")
    y
end

# Independent cell effects nested in a group. Within the group the
# predictive covariance is v*I + u*ones, with two distinct eigenvalues.
function learn(H, groups, discount, sigma, tau, kappa, fallback)
    D = diff(H, dims=1)
    t, n = size(D)
    ids = [findall(==(key), groups) for key in unique(groups)]
    m = length.(ids)
    w = discount .^ (t-1:-1:0)
    a = sum(w)
    d = t>0 ? (D'*w)/a : zeros(n)
    if isnothing(sigma)
        den = t>1 ? 2*dot(w[2:end], cumsum(w)[1:end-1])/a : 0.
        s = t>1 ? sqrt(sum(((D .- d').^2)'*w)/(n*den)) : 0.
        sigma = s>1e-10*fallback ? s : fallback
    end
    z = [sum(d[i])/length(i) for i in ids]
    e = t>0 ? sigma^2/a : 0.
    if isnothing(tau)
        ss = sum(sum(abs2, d[i].-v) for (i, v) in zip(ids, z))
        tau = sqrt(max(0., ss/max(1, n-length(ids))-e))
    end
    r = e+tau^2
    if isnothing(kappa)
        kappa = sqrt(max(0., sum(z.^2 .- r ./ m)/length(ids)))
    end
    alpha = t>0 ? tau^2/r : 0.
    beta = t>0 ? m*kappa^2 ./ (r .+ m*kappa^2) : zeros(length(ids))
    rest = t>0 ? e/r : 1.
    left = t>0 ? r ./ (r .+ m*kappa^2) : ones(length(ids))
    v = sigma^2+rest*tau^2
    u = rest^2*left*kappa^2
    drift = zeros(n)
    sd = zeros(n)
    for (j, i) in enumerate(ids)
        drift[i] = alpha*d[i] .+ rest*beta[j]*z[j]
        sd[i] .= sqrt(v+u[j])
    end
    function score(delta)
        R = delta .- drift'
        cost = zeros(size(R, 1))
        for (j, i) in enumerate(ids)
            X = R[:, i]
            avg = vec(sum(X, dims=2))/m[j]
            cost .+= vec(sum(abs2, X .- avg, dims=2))/v + m[j]*avg.^2/(v+m[j]*
                u[j])
        end
        -cost/2
    end
    (;drift, sd, hyper=[sigma, tau, kappa, a, alpha], score, last=t>0 ? D[end,
        :] : zeros(n))
end

# All reports from a source have the same error state. Take their
# joint density before averaging over the two states.
function update(T, p, S, b, se, ids, bad, scale, rho, lp, penalty)
    keys = unique(ids[se.>0])
    flag = zeros(length(p), length(keys))
    counts = zeros(length(keys))
    lost = zeros(length(p))
    for (j, key) in enumerate(keys)
        i = unique(t -> (S[t, :], b[t], se[t]), findall((se.>0).&(ids.==key)))
        m = counts[j] = length(i)
        r = rho[j]
        check(abs(r)<1 && 1+(m-1)*r>0, "Invalid source correlation")
        res = (b[i] .- S[i, :]*T')./se[i]
        avg = vec(sum(res, dims=1))/m
        q = (vec(sum(abs2, res .- avg', dims=1))/(1-r) + m*avg.^2/(1+(m-1)*r))/2
        small = bad[j]==0 ? q : q/scale[j]^2
        term = max.(0, small .- minimum(small[p.>0]))
        total = penalty+term
        check(all(isfinite, total), "Source outside numerical range")
        lost .+= (max.(penalty, term)-total)+min.(penalty, term)
        penalty = total
        g = log1p(-bad[j]) .- (q-small)
        h = log(bad[j])-m*log(scale[j])
        peak = max.(g, h)
        check(all(isfinite, peak), "Source outside numerical range")
        f = exp.(g-peak)+exp.(h .- peak)
        flag[:, j] = exp.(h .- peak)./f
        lp .+= (peak .- maximum(peak[p.>0]))+log.(f)
    end
    lp .-= (penalty .- minimum(penalty[p.>0]))+lost
    w = exp.(lp .- maximum(lp)); w /= sum(w)
    w, [keys counts bad flag'*w]
end

function candidates(r, c, v, unit, drift, last, reduced, moves)
    nr, nc = length(r), length(c)
    sizehint = isnothing(reduced) ? [33, 33] : reduced
    T = zeros(0, length(v))
    for d in (zeros(length(v)), drift, last)
        seed = sign.(v).*max.(abs.(v)*.05, sign.(v).*(v+d))
        z = igras_reduced(b_row=r, b_col=c, ival=permutedims(reshape(unit*seed,
            nc, nr)), reduced=sizehint)
        y = flat(z.x)
        all(x->maximum(abs, x-y)>1e-10*unit, eachrow(T)) && (T = [T;y'])
    end
    if !isnothing(moves)
        check(moves isa AbstractMatrix && size(moves, 2)==5 && size(moves,
            1)>0 &&
              all(isfinite, moves), "Invalid move")
        for row in eachrow(moves)
            b, z, q = row[1:2], row[3:4], Float64(row[5])
            check(all(isinteger, row[1:4]) && minimum(row[1:4])>=1 &&
                maximum(b)<=nr &&
                maximum(z)<=nc && b[1]!=b[2] && z[1]!=z[2] && q!=0,
                    "Invalid move")
            y = permutedims(reshape(T[1, :], nc, nr))
            block = y[Int.(b), Int.(z)]+[q -q;-q q]
            block[abs.(block).<1e-13*abs(q)] .= 0
            y[Int.(b), Int.(z)] = block
            T = [T;flat(y)']
        end
    end
    T
end

"""
    igras_dynamic(; b_row, b_col, ival, ...)

Estimate a table and rank possible additional measurements.

- `ival`, `b_row`, `b_col`: Latest complete table and exact current row and
  column totals.
- `history`, `groups`: Give earlier complete tables from oldest to newest, one
  per row in row order. Group labels identify cells whose changes share a
  common component.
- `tables`, `prob`: One balanced candidate per row in row order, with relative
  prior weights. Omit both for the historical forecasts.
- `sub`, `b_sub`, `se_sub`: One mask per row, the reported subtotals and their
  standard errors. Use zero for an exact subtotal.
- `query`, `cost`: One mask per proposed measurement and its cost. The
  calculation considers each measurement separately.

x is the estimate and weights gives the candidate weights. The columns of
acquisition are the number of outcomes, remaining risk, gain in percentage
points of WAPE, gain per unit of cost and rank. See DYNAMIC.md for the model.

# Example
```julia
using ImputedGRAS
s = [100, 100]
f = igras_dynamic(ival=[60 40; 40 60], b_row=s, b_col=s,
    tables=[60 40 40 60; 70 30 30 70], prob=[.6, .4],
    query=[1 0 0 0])
f.acquisition[1, 3]
```

Learning the first cell identifies the table. The expected gain is 8
percentage points.

## Monte Carlo comparison of iGRAS 1.0 to 2.3

**Which method to use.** Use Huber (the default) if the accuracy of the
subtotals is uncertain. Use GLS if their stated standard errors are reliable,
and bounded weights if large reporting errors are likely. Use the Bayesian
method for prior information or dependent reports. Use the dynamic method to
compare plausible changes over time or to select a further measurement, given
complete past tables and exact current totals.

Mean weighted absolute percentage error (WAPE). On each draw, divide the sum of
the absolute cell errors by the sum of the absolute true cell values and
multiply by 100. Cases: (1) small errors as stated; (2) large errors as stated;
(3) threefold error scale for totals; (4) one total raised by 50%; (5)
threefold error scale for subtotals; (6) 30% of subtotals shifted by 50%; (7)
exact totals.

|iGRAS|(1)|(2)|(3)|(4)|(5)|(6)|(7)|
|:--|--:|--:|--:|--:|--:|--:|--:|
|1.0|32.59|34.80|39.99|36.59|33.70|33.69|32.48|
|2.0 Huber|8.63|9.96|11.18|10.96|10.00|10.50|8.45|
|2.0 GLS|8.60|9.95|11.10|10.94|10.28|12.86|8.41|
|2.1 Huber|8.63|9.96|11.18|10.96|10.00|10.50|8.45|
|2.1 bounded|8.64|9.97|11.20|10.97|9.93|9.93|8.46|
|2.2 Bayes|9.75|12.51|11.97|12.72|11.73|13.53|8.54|
|2.3 dynamic|9.41|11.06|12.62|12.10|10.55|10.30|9.24|

The same 10,240 simulated tables were used for all versions. The table for 1.0
is obtained in one call (CLSP-PI + pure GRAS). Version 2.3 retains the Huber
(default), GLS and bounded options of igras. They differ in the treatment of
outlying subtotals. Bayes uses the stated standard errors and one historical
regime. The dynamic method takes the completed older table and the working
totals from steps 1 to 3 of iGRAS, then uses the reported subtotals once. Mean
WAPE is calculated on the draws solved by all the methods in each case. The
numbers of common draws in cases 1 to 7 are 10,239, 10,239, 10,239, 10,230,
10,239, 10,234, 10,239. GLS gave the lowest mean WAPE in cases 1 to 4 and 7.
The bounded method gave the lowest mean in cases 5 and 6, where the errors in
the subtotals were larger than stated. The nominal 95% intervals of the dynamic
method covered 11.4% to 13.7% of the nonzero true values. They describe
uncertainty among the candidate tables with the working totals held fixed. Of
112,640 Bayesian fits in version 2.2, 26 stopped. A separate check of these 26
inputs in version 2.3 gave 20 estimates. In six cases the bounds left too
little probability for the approximation. The figures retain the original
results.
"""
function igras_dynamic(; ival, b_row, b_col, history=nothing, groups=nothing,
                         discount=.9, innovation=nothing, individual=nothing,
                         pooled=nothing, robust=.05, reserve=0.,
                         tables=nothing, prob=nothing, mutable=nothing,
                         moves=nothing, sub=nothing, b_sub=nothing,
                         se_sub=nothing, source=nothing, p_bad=.02,
                         bad_scale=10., rho=0., query=nothing, resolution=0.,
                         mistake=0., cost=1., level=.95, reduced=nothing)
    check(ival isa AbstractMatrix && !isempty(ival), "Invalid table")
    nr, nc = size(ival)
    n = nr*nc
    matrixof(y) = permutedims(reshape(y, nc, nr))
    raw = num(ival, n)
    unit = maximum(abs, raw)
    check(unit>0, "Zero baseline")
    v = raw/unit
    discount, robust, level = (only(num(x, 1)) for x in (discount, robust,
        level))
    reserve = only(num(reserve, 1))
    check(0<discount<=1 && 0<=robust<=1 && 0<=reserve<=1 && 0<level<1,
        "Invalid controls")
    r, c = num(b_row, nr), num(b_col, nc)
    H = [rows(history, nr, nc)/unit;v']
    group = isnothing(groups) ? ones(n) : labels(groups, n)
    change = isnothing(mutable) ? zeros(n) : num(mutable, n)
    check(all(x->x==0 || x==1, change), "Invalid mutable mask")
    a = learn(H, group, discount, prior_sd(innovation, unit, true),
        prior_sd(individual, unit),
              prior_sd(pooled, unit), .1*sum(abs, v)/n)
    if isnothing(tables)
        T = candidates(r, c, v, unit, a.drift, a.last, reduced, moves)
    else
        check(isnothing(reduced) && isnothing(moves),
            "Moves and reduced require automatic tables")
        T = rows(tables, nr, nc)
    end
    k = size(T, 1)
    S = rows(sub, nr, nc)
    j = size(S, 1)
    check(k*n<=3000000 && (nr+nc+j)*n<=32000000, "Design too large")
    check(all(sum(abs, T, dims=2).>0), "Zero candidate")
    check(all((sign.(T).==sign.(v)').|(change'.==1)),
        "Undeclared structural change")
    check(all(x->x==0 || x==1, S) && all(sum(S, dims=2).>0),
        "Invalid report mask")
    b = j==0 && isnothing(b_sub) ? Float64[] : num(b_sub, j)
    se = isnothing(se_sub) ? zeros(j) : num(se_sub, j, true)
    check(all(se.>=0), "Invalid report error")
    ids = isnothing(source) ? collect(1.:j) : labels(source, j)
    l = length(unique(ids[se.>0]))
    bad, scale, rho = (num(x, l, true) for x in (p_bad, bad_scale, rho))
    check(all(0 .<= bad .<= 1) && all(scale.>=1), "Invalid reliability")
    Y = T/unit
    C = [kron(Matrix{Float64}(I, nr, nr), ones(1, nc));repeat(Matrix{Float64}(I,
        nc, nc), 1, nr)]
    check(maximum(abs, Y*C' .- ([r;c]/unit)')<=1e-10, "Inconsistent margins")
    exact = se.==0
    C = [C;S[exact, :]]
    target = [r;c;b[exact]]/unit
    ok = vec(maximum(abs, Y*C' .- target', dims=2)).<=1e-10
    p = isnothing(prob) ? ones(k) : num(prob, k)
    check(all(p.>=0) && any(ok .& (p.>0)), "No feasible prior")
    # Keep support and log weights separate from displayed probabilities.
    live = ok .& (p.>0)
    function standardize(x)
        z = x .- maximum(x[live])
        z .- log(sum(exp, z[live]))
    end
    lp = standardize(log.(p.*ok))
    p = exp.(lp)
    s = size(H, 1)>1 ? a.score((T .- raw')/unit) : zeros(k)
    check(all(isfinite, s), "History outside numerical range")
    penalty = max.(0., maximum(s[live]) .- s)
    model_log = standardize(lp-penalty)
    model = exp.(model_log)
    if robust==0 && reserve==0
        prior = model
    else
        for j in findall(live)
            terms = (log1p(-reserve)+log1p(-robust)+model_log[j],
                     log1p(-reserve)+log(robust)+lp[j],
                         log(reserve)-log(count(live)))
            top = maximum(terms)
            lp[j] = top+log(sum(t->exp(t-top), terms))
        end
        prior = exp.(lp)
        fill!(penalty, 0.)
    end
    w, sources = update(T, live, S, b, se, ids, bad, scale, rho, lp, penalty)
    h = (;C, b=target, lo=ifelse.((change.==0).&(v.>=0), 0., -Inf),
          hi=ifelse.((change.==0).&(v.<=0), 0., Inf))
    solve(q) = BayesianIGRAS.decide(Y, q, Y'*q, h)
    x, risk = solve(w)
    stats = BayesianIGRAS.moments(Y, w, level)
    event(z) = matrixof(z'*w)
    acquisition = zeros(0, 5)
    # For each possible reading, choose the table again. Weight the
    # resulting losses by the probabilities of the readings.
    Q = rows(query, nr, nc)
    m = size(Q, 1)
    if m>0
        check(all(x->x==0 || x==1, Q) && all(sum(Q, dims=2).>0),
            "Invalid query mask")
        width = num(resolution, m, true)/unit
        err, price = num(mistake, m, true), num(cost, m, true)
        check(all(width.>=0) && all(0 .<= err .<= 1) && all(price.>0),
            "Invalid query controls")
        acquisition = zeros(m, 5)
        for i in 1:m
            y = Y*Q[i, :]
            width[i]>0 && (y = floor.(y/width[i] .+ (.5+1e-12)))
            bins, g, anchor, loss = zeros(Int, k), 0, 0., 0.
            for j in sortperm(y)
                w[j]>0 || continue
                if g==0 || y[j]>anchor+1e-10
                    g+=1
                    anchor = y[j]
                end
                bins[j] = g
            end
            for j in 1:g
                q = w.*((1-err[i])*(bins.==j) .+ err[i]/g)
                loss += sum(q)*solve(q/sum(q))[2][1]
            end
            gain = max(0., risk[1]-loss)
            check(loss<=risk[1]+1e-8, "Negative information value")
            acquisition[i, 1:4] = [g, loss, gain, gain/price[i]]
        end
        acquisition[:, 5] = [1+count(>(x+1e-10), acquisition[:,
            4]) for x in acquisition[:, 4]]
    end
    (;x=matrixof(unit*x), mean=matrixof(unit*stats[:, 1]),
        sd=matrixof(unit*stats[:, 2]),
      lower=matrixof(unit*stats[:, 3]), upper=matrixof(unit*stats[:, 4]),
          expected_wape=risk,
      drift=matrixof(unit*a.drift), forecast_sd=matrixof(unit*a.sd),
      hyper=a.hyper.*[unit, unit, unit, 1., 1.], candidates=T,
          weights=[p model prior w], sources,
      opened=event((v'.==0).&(T.!=0)), closed=event((v'.!=0).&(T.==0)),
      flipped=event(sign.(v').*sign.(T).<0), acquisition)
end
end
