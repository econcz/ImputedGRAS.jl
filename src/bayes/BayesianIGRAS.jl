module BayesianIGRAS
using LinearAlgebra
import ..ImputedGRAS
export igras_bayes, igras_reduced
include("reduced.jl")

const SF = parentmodule(ImputedGRAS.erfinv)
require(ok, msg) = ok || throw(ArgumentError(msg))
flat(x) = vec(permutedims(x))
eye(n) = Matrix{Float64}(I, n, n)
function numbers(x, n, scalar=false)
    a = x isa Real ? [x] : vec(x)
    require(all(t->t isa Real && !(t isa Bool) && isfinite(t), a),
        "Invalid number")
    scalar && length(a)==1 && return fill(Float64(a[1]), n)
    require(length(a)==n, "Invalid vector length")
    Float64.(a)
end
function normalize(x)
    y = exp.(x .- maximum(x))
    require(all(isfinite, y), "Likelihood out of range")
    y/sum(y)
end
function lse(x)
    m = maximum(x)
    m + log(sum(exp.(x .- m)))
end
function feasible(t, h, tol=1e-9)
    all(h.lo .- tol .<= t .<= h.hi .+ tol) &&
    all((h.lo .<= 0) .| (t .> 0)) && all((h.hi .>= 0) .| (t .< 0)) &&
    all((h.lo .!= 0) .| (h.hi .!= 0) .| (t .== 0)) &&
    all(abs.(h.C*t-h.b) .<= tol .* max.(1, abs.(h.b)))
end

include("normal.jl")
include("decision.jl")
include("scalable.jl")

function observations(A, b, s, k, source, id, p, q, scale, rho, correlation, u)
    n = length(s)
    function labels(x)
        default = ["#$(i)" for i in 1:n]
        isnothing(x) && return default
        v = string.(vec(x))
        require(all(!isempty, v), "Empty label")
        if length(v)==k
            require(isdisjoint(default[1:n-k], v),
                "Give labels for all margins")
            return [default[1:n-k]; v]
        end
        require(length(v)==n, "Invalid label count")
        v
    end
    g, r = labels(source), labels(id)
    used = collect(1:n)
    for i=1:n, j=1:i-1
        (used[i]==i && g[i]==g[j] && (isnothing(id)||r[i]==r[j])) || continue
        same = b[i]==b[j] && s[i]==s[j] && A[i, :]==A[j, :]
        require(isnothing(id)||same, "Inconsistent copies")
        same && (used[i]=j)
    end
    ix = findall((s .> 0) .& (used .== (1:n)))
    keys0 = unique(g[ix])
    require(all(in(keys0), keys(correlation)), "Unknown source")
    P, Q, R, H = map(x->numbers(x, length(keys0), true), (p, q, scale, rho))
    require(all(0 .<= P .<= 1) && all(0 .<= Q .<= 1) && all(R .> 1) &&
        all(abs.(H).<1), "Invalid source prior")
    blocks = NamedTuple[]
    for (j, key) in enumerate(keys0)
        i = ix[g[ix].==key]
        m = length(i)
        C = H[j] .+ (1-H[j])*eye(m)
        if haskey(correlation, key)
            require(H[j]==0, "Give rho or correlation")
            C = correlation[key]
        end
        require(size(C)==(m, m) && maximum(abs, C-C')<1e-12 && maximum(abs,
            diag(C).-1)<1e-12, "Invalid correlation")
        factor = cholesky(Symmetric(C)).L
        Z = factor \ ([b[i]/u A[i, :]] ./ (s[i]/u))
        push!(blocks, (;n=m, p=[P[j], Q[j]], scale=R[j], y=Z[:, 1], A=Z[:,
            2:end],
                       factor, amount=b[i], se=s[i], mask=A[i, :]))
    end
    blocks, keys0, used, g
end

function discrete(raw, u, prob, changed, h, blocks)
    T = raw/u
    n = size(T, 1)
    p = numbers(prob, n)
    require(n>0 && minimum(p)>=0 && maximum(p)>0 && all(isfinite, T),
        "Invalid scenario prior")
    require(length(changed)==n && all(in((0, 1)), changed),
        "Invalid change flags")
    p ./= maximum(p)
    p ./= sum(p)
    ok = [feasible(t, h) for t in eachrow(T)]
    q = p .* ok
    require(sum(q)>0, "No possible scenario")
    q ./= sum(q)
    i = q .> 0
    c = Int.(vec(changed)[i])
    T = T[i, :]
    lw = log.(q[i])
    bad = zeros(length(c), length(blocks))
    for (j, b) in enumerate(blocks)
        e = b.factor \ ((b.amount .- b.mask*raw[i, :]')./b.se)
        z = b.p[c.+1]
        l = .5vec(sum(abs2, e, dims=1))
        r = .5vec(sum(abs2, e/b.scale, dims=1))
        shift = minimum([l[z.<1];r[z.>0]])
        a = log1p.(-z) - (l .- shift)
        d = log.(z) .- b.n*log(b.scale) .- (r .- shift)
        bmax = max.(a, d)
        v = bmax + log1p.(exp.(-abs.(a-d)))
        bad[:, j] = exp.(d-v)
        lw .+= v .- maximum(v)
    end
    w = normalize(lw)
    out = zeros(n)
    out[i] = w
    (;T, w, bad, c, prior=dot(q, vec(changed)), lines=Any[], approx=false,
      scenarios=[vec(changed) ok p q out])
end

"""
    igras_bayes(; b_row, b_col, ival, ...)

Estimate a balanced table by minimizing posterior expected WAPE.

- `b_row`, `b_col`: Current row and column totals. A zero standard error makes
  a total exact. Use se_row and se_col for uncertain totals.
- `ival`: Latest table. Supply its totals in a_row and a_col if it has missing
  cells and the current totals are uncertain.
- `sub`, `b_sub`, `se_sub`: One mask per row, reading the cells across rows.
  Give the reported sums and their standard errors.
- `source`, `report_id`: Source and report labels. Repeating the same report
  from one source adds no information.
- `mean`, `sd`, `p_change`: Center, cell standard deviations and probability
  of structural change. Alternatively, use tables, prob and changed for a
  finite set of possible tables.
- `scalable`: Use the joint approximation for a large normal model. Omit
  directions and order and leave keep off.
- `reduced`: Block dimensions for completion and GRAS. These do not split the
  posterior calculation.

x is the estimate. mean, sd, lower and upper describe the posterior of each
cell. expected_wape gives the risks of x and mean, in percent. See BAYES.md
for the assumptions and limits.

# Example
```julia
using ImputedGRAS
s = [100, 100]
f = igras_bayes(ival=[60 40; 40 60], b_row=s, b_col=s, sd=4,
    p_change=0, p_bad=0, sub=[1 0 0 0], b_sub=[70], se_sub=2)
f.x[1, 1]
```

The exact margins imply equal diagonal cells. Both are estimated at 65.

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
function igras_bayes(; b_row, b_col, ival, a_row=nothing, a_col=nothing,
    history=nothing,
    sub=nothing, b_sub=nothing, se_row=0, se_col=0, se_sub=nothing,
    bounds=nothing, zero_diagonal=false, source=nothing, report_id=nothing,
    p_bad=.02, p_bad_change=p_bad, rho=0, bad_scale=10, correlation=Dict(),
    mean=nothing, sd=nothing, directions=nothing, shift=0, inflation=10,
        p_change=.02,
    tables=nothing, prob=nothing, changed=nothing, order=nothing, level=.95,
        keep=false, scalable=false,
    reduced=nothing)
    require(scalable isa Bool, "Invalid scalable option")
    scalable && require(isnothing(tables)&&isnothing(directions)&&
        isnothing(order)&&!keep,
    "scalable requires cell SDs, no integration order and keep=false")
    nr, nc = size(ival)
    n = nr*nc
    require(n>0 && 0<level<1 && 0<=p_change<=1 && keep isa Bool,
        "Invalid table, level or prior")
    k = isnothing(b_sub) ? 0 : length(b_sub)
    rows = nr+nc+k
    (scalable || reduced!==nothing) && require(rows*max(n, rows)<=32000000,
        "Scalable design too large")
    require((k==0)==isnothing(sub) && (k>0 || isnothing(se_sub)),
        "Incomplete subtotals")
    L = k==0 ? zeros(0, n) : sub isa AbstractVector ? permutedims(sub) : sub
    require(size(L)==(k, n) && all(in((0, 1)), L) && all(sum(L, dims=2).>0),
        "Invalid mask")
    A = [kron(eye(nr), ones(1, nc)); repeat(eye(nc), 1, nr); L]
    r, c = numbers(b_row, nr), numbers(b_col, nc)
    b = [r;c;k>0 ? numbers(b_sub, k) : Float64[]]
    s = [numbers(se_row, nr, true);numbers(se_col, nc,
        true);numbers(something(se_sub, 0), k, true)]
    require(all(s.>=0), "Negative standard error")
    require(isnothing(a_row)==isnothing(a_col), "Supply both older totals")
    exact = s.==0
    fixed = all(exact[1:nr+nc])
    if !fixed
        require(!isnothing(a_row) || all(x->!ismissing(x)&&isfinite(x), ival),
                "Supply older totals for an incomplete table and noisy margins")
        r, c = isnothing(a_row) ? (vec(sum(ival, dims=2)), vec(sum(ival,
            dims=1))) : (a_row, a_col)
    end
    unflat(x) = permutedims(reshape(x, nc, nr))
    past = isnothing(history) ? nothing : [unflat(x) for x in eachrow(history)]
    reduction = nothing
    if isnothing(reduced)
        seed = ImputedGRAS.igras(;b_row=r, b_col=c, ival, a_row, a_col,
            history=past, se_row=0, zero_diagonal)
        prediction = fixed ? seed.gras.x : seed.x_seed
        phi = seed.reconcile.phi
    else
        require(zero_diagonal===false || zero_diagonal=="exact",
            "Invalid zero_diagonal")
        v, phi = ival, nothing
        if !isnothing(past)
            require(!isnothing(a_row)||all(x->!ismissing(x)&&isfinite(x), v),
                "Reduced history needs older totals")
            ar, ac = isnothing(a_row) ? (vec(sum(v, dims=2)), vec(sum(v,
                dims=1))) : (a_row, a_col)
            fit = ImputedGRAS.igras(;b_row=ar, b_col=ac, ival, a_row, a_col,
                history=past, se_row=0, zero_diagonal)
            v, phi = fit.x_seed, fit.reconcile.phi
        end
        seed = tile_fit(v, r, c, a_row, a_col, reduced, zero_diagonal=="exact",
            fixed)
        prediction, reduction = seed.x, seed.reduction
    end
    u = maximum(abs, prediction)
    require(isfinite(u)&&u>0, "Invalid gross")
    lo, hi = ImputedGRAS._cell_limits(prediction, ImputedGRAS._limits(bounds,
        nr, nc, zero_diagonal)...)
    h = (;C=A[exact, :], b=b[exact]/u, lo=flat(lo)/u, hi=flat(hi)/u)
    blocks, keys0, used, g = observations(A, b, s, k, source, report_id, p_bad,
        p_bad_change, bad_scale, rho, correlation, u)
    cell(x) = x isa Real ? numbers(x, n, true) :
        (require(size(x)==(nr, nc), "Invalid prior shape"); numbers(flat(x), n))
    line = nothing
    if !isnothing(tables)
        require(!isnothing(prob)&&!isnothing(changed)&&size(tables, 2)==n&&
            isnothing(order), "Invalid scenarios")
        post = discrete(tables, u, prob, changed, h, blocks)
    else
        require(isnothing(prob)&&isnothing(changed), "Missing tables")
        m = cell(something(mean, prediction))
        infl = cell(inflation)
        require(all(infl.>=1), "Invalid inflation")
        D = d = nothing
        if isnothing(directions)
            d = !isnothing(sd) ? cell(sd) : phi isa Real && phi>0 ? sqrt(phi)*
                sqrt.(abs.(m)) : .1abs.(m)
            require(all(d.>=0), "Negative prior SD")
            d /= u
        else
            require(isnothing(sd) && size(directions, 2)==n &&
                1<=size(directions, 1)<=4 &&
                    all(isfinite, directions) && all(any(!iszero, directions,
                        dims=2)), "Invalid directions or SD")
            D = permutedims(directions)/u
        end
        if scalable
            space = free_cells(h)
            if length(space.i)-length(space.y)<=1
                h = merge(h, (;space))
                scalable = false
            end
        end
        args = (p_change, m/u, D, d, cell(shift)/u, infl, h, blocks, order)
        if scalable
            post, line = large_table(p_change, m/u, d, cell(shift)/u, infl, h,
                blocks, A, level, space, findall(.!exact))
        else
            post = normalfit(args..., !keep)
        end
        if !scalable && !isempty(post.lines)
            line = oneline(post.lines, h, A, level)
            isnothing(line) && isnothing(post.T) && (post=normalfit(args...,
                false))
        end
    end
    w = post.w
    approx = post.approx
    if isnothing(line)
        stats = moments(post.T, w, level)
        sums = moments(post.T*A', w, level)
        x, risk = decide(post.T, w, stats[:, 1], h)
    else
        x, risk, stats, sums, approx = line
    end
    require(feasible(x, h, 1e-8) && all(isfinite, risk) && risk[1]<=risk[2]+
        1e-7*max(1, risk[2]), "WAPE decision failed")
    sums[exact, :] = h.b*[1. 0. 1. 1.]
    sources = zeros(length(blocks), 7)
    for (j, bx) in enumerate(blocks)
        z = post.bad[:, j]
        t = post.c
        sources[j, :] = [bx.n, dot(bx.p, [1-post.prior, post.prior]), dot(w, z),
          dot(w, (1 .- t).*(1 .- z)), dot(w, (1 .- t).*z), dot(w, t.*(1 .- z)),
              dot(w, t.*z)]
    end
    support = keep ? (;tables=post.T*u, probability=w, changed=post.c,
        p_bad=post.bad) : nothing
    (;x=unflat(x*u), mean=unflat(stats[:, 1]*u), sd=unflat(stats[:, 2]*u),
      lower=unflat(stats[:, 3]*u), upper=unflat(stats[:, 4]*u), level,
          x_seed=seed.x_seed,
      prediction, expected_wape=risk, p_change=dot(w, post.c),
          prior_change=post.prior,
      sources, source_keys=keys0, counted_as=used, source=g,
          copies=count(used.!=eachindex(used)),
      approximate=approx, totals=[A*x sums]*u, scenarios=post.scenarios,
          support, reduction)
end
end
