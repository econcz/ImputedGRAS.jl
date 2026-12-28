module BayesianIGRAS
using LinearAlgebra
import ..ImputedGRAS
export igras_bayes, igras_reduced
include("reduced.jl")

const SF = parentmodule(ImputedGRAS.erfinv)
require(ok,msg) = ok || throw(ArgumentError(msg))
flat(x) = vec(permutedims(x))
eye(n) = Matrix{Float64}(I,n,n)
function numbers(x,n,scalar=false)
    a = x isa Real ? [x] : vec(x)
    require(all(t->t isa Real && !(t isa Bool) && isfinite(t),a),"Invalid number")
    scalar && length(a)==1 && return fill(Float64(a[1]),n)
    require(length(a)==n,"Invalid vector length")
    Float64.(a)
end
function normalize(x)
    y = exp.(x .- maximum(x))
    require(all(isfinite,y),"Likelihood out of range")
    y/sum(y)
end
function lse(x)
    m = maximum(x)
    m + log(sum(exp.(x .- m)))
end
function feasible(t,h,tol=1e-9)
    all(h.lo .- tol .<= t .<= h.hi .+ tol) &&
    all((h.lo .<= 0) .| (t .> 0)) && all((h.hi .>= 0) .| (t .< 0)) &&
    all((h.lo .!= 0) .| (h.hi .!= 0) .| (t .== 0)) &&
    all(abs.(h.C*t-h.b) .<= tol .* max.(1,abs.(h.b)))
end

include("normal.jl")
include("decision.jl")
include("scalable.jl")

function observations(A,b,s,k,source,id,p,q,scale,rho,correlation,u)
    n = length(s)
    function labels(x)
        default = ["#$(i)" for i in 1:n]
        isnothing(x) && return default
        v = string.(vec(x))
        require(all(!isempty,v),"Empty label")
        if length(v)==k
            require(isdisjoint(default[1:n-k],v),"Give labels for all margins")
            return [default[1:n-k]; v]
        end
        require(length(v)==n,"Invalid label count")
        v
    end
    g,r = labels(source),labels(id)
    used = collect(1:n)
    for i=1:n, j=1:i-1
        (used[i]==i && g[i]==g[j] && (isnothing(id)||r[i]==r[j])) || continue
        same = b[i]==b[j] && s[i]==s[j] && A[i,:]==A[j,:]
        require(isnothing(id)||same,"Inconsistent copies")
        same && (used[i]=j)
    end
    ix = findall((s .> 0) .& (used .== (1:n)))
    keys0 = unique(g[ix])
    require(all(in(keys0),keys(correlation)),"Unknown source")
    P,Q,R,H = map(x->numbers(x,length(keys0),true),(p,q,scale,rho))
    require(all(0 .<= P .<= 1) && all(0 .<= Q .<= 1) && all(R .> 1) && all(abs.(H).<1),"Invalid source prior")
    blocks = NamedTuple[]
    for (j,key) in enumerate(keys0)
        i = ix[g[ix].==key]
        m = length(i)
        C = H[j] .+ (1-H[j])*eye(m)
        if haskey(correlation,key)
            require(H[j]==0,"Give rho or correlation")
            C = correlation[key]
        end
        require(size(C)==(m,m) && maximum(abs,C-C')<1e-12 && maximum(abs,diag(C).-1)<1e-12,"Invalid correlation")
        factor = cholesky(Symmetric(C)).L
        Z = factor \ ([b[i]/u A[i,:]] ./ (s[i]/u))
        push!(blocks,(;n=m,p=[P[j],Q[j]],scale=R[j],y=Z[:,1],A=Z[:,2:end],
                       factor,amount=b[i],se=s[i],mask=A[i,:]))
    end
    blocks,keys0,used,g
end

function discrete(raw,u,prob,changed,h,blocks)
    T = raw/u
    n = size(T,1)
    p = numbers(prob,n)
    require(n>0 && minimum(p)>=0 && maximum(p)>0 && all(isfinite,T),"Invalid scenario prior")
    require(length(changed)==n && all(in((0,1)),changed),"Invalid change flags")
    p ./= maximum(p)
    p ./= sum(p)
    ok = [feasible(t,h) for t in eachrow(T)]
    q = p .* ok
    require(sum(q)>0,"No possible scenario")
    q ./= sum(q)
    i = q .> 0
    c = Int.(vec(changed)[i])
    T = T[i,:]
    lw = log.(q[i])
    bad = zeros(length(c),length(blocks))
    for (j,b) in enumerate(blocks)
        e = b.factor \ ((b.amount .- b.mask*raw[i,:]')./b.se)
        z = b.p[c.+1]
        l = .5vec(sum(abs2,e,dims=1))
        r = .5vec(sum(abs2,e/b.scale,dims=1))
        shift = minimum([l[z.<1];r[z.>0]])
        a = log1p.(-z) - (l .- shift)
        d = log.(z) .- b.n*log(b.scale) .- (r .- shift)
        bmax = max.(a,d)
        v = bmax + log1p.(exp.(-abs.(a-d)))
        bad[:,j] = exp.(d-v)
        lw .+= v .- maximum(v)
    end
    w = normalize(lw)
    out = zeros(n)
    out[i] = w
    (;T,w,bad,c,prior=dot(q,vec(changed)),lines=Any[],approx=false,
      scenarios=[vec(changed) ok p q out])
end

"""
    igras_bayes(; b_row, b_col, ival, ...)

Posterior expected WAPE decision. Give `tables`, `directions` and `history`
as matrices with one flattened table per row (cells in row order).
Source parameters follow the first appearance of each distinct noisy source.
"""
function igras_bayes(; b_row,b_col,ival,a_row=nothing,a_col=nothing,history=nothing,
    sub=nothing,b_sub=nothing,se_row=0,se_col=0,se_sub=nothing,
    bounds=nothing,zero_diagonal=false,source=nothing,report_id=nothing,
    p_bad=.02,p_bad_change=p_bad,rho=0,bad_scale=10,correlation=Dict(),
    mean=nothing,sd=nothing,directions=nothing,shift=0,inflation=10,p_change=.02,
    tables=nothing,prob=nothing,changed=nothing,order=nothing,level=.95,keep=false,scalable=false,
    reduced=nothing)
    require(scalable isa Bool,"Invalid scalable option")
    scalable && require(isnothing(tables)&&isnothing(directions)&&isnothing(order)&&!keep,
                       "scalable requires cell SDs, no integration order and keep=false")
    nr,nc = size(ival)
    n = nr*nc
    require(n>0 && 0<level<1 && 0<=p_change<=1 && keep isa Bool,"Invalid table, level or prior")
    k = isnothing(b_sub) ? 0 : length(b_sub)
    rows = nr+nc+k
    (scalable || reduced!==nothing) && require(rows*max(n,rows)<=32000000,"Scalable design too large")
    require((k==0)==isnothing(sub) && (k>0 || isnothing(se_sub)),"Incomplete subtotals")
    L = k==0 ? zeros(0,n) : sub isa AbstractVector ? permutedims(sub) : sub
    require(size(L)==(k,n) && all(in((0,1)),L) && all(sum(L,dims=2).>0),"Invalid mask")
    A = [kron(eye(nr),ones(1,nc)); repeat(eye(nc),1,nr); L]
    r,c = numbers(b_row,nr),numbers(b_col,nc)
    b = [r;c;k>0 ? numbers(b_sub,k) : Float64[]]
    s = [numbers(se_row,nr,true);numbers(se_col,nc,true);numbers(something(se_sub,0),k,true)]
    require(all(s.>=0),"Negative standard error")
    require(isnothing(a_row)==isnothing(a_col),"Supply both older totals")
    exact = s.==0
    fixed = all(exact[1:nr+nc])
    if !fixed
        require(!isnothing(a_row) || all(x->!ismissing(x)&&isfinite(x),ival),
                "Supply older totals for an incomplete table and noisy margins")
        r,c = isnothing(a_row) ? (vec(sum(ival,dims=2)),vec(sum(ival,dims=1))) : (a_row,a_col)
    end
    unflat(x) = permutedims(reshape(x,nc,nr))
    past = isnothing(history) ? nothing : [unflat(x) for x in eachrow(history)]
    reduction = nothing
    if isnothing(reduced)
        seed = ImputedGRAS.igras(;b_row=r,b_col=c,ival,a_row,a_col,history=past,se_row=0,zero_diagonal)
        prediction = fixed ? seed.gras.x : seed.x_seed
        phi = seed.reconcile.phi
    else
        require(zero_diagonal===false || zero_diagonal=="exact","Invalid zero_diagonal")
        v,phi = ival,nothing
        if !isnothing(past)
            require(!isnothing(a_row)||all(x->!ismissing(x)&&isfinite(x),v),"Reduced history needs older totals")
            ar,ac = isnothing(a_row) ? (vec(sum(v,dims=2)),vec(sum(v,dims=1))) : (a_row,a_col)
            fit = ImputedGRAS.igras(;b_row=ar,b_col=ac,ival,a_row,a_col,history=past,se_row=0,zero_diagonal)
            v,phi = fit.x_seed,fit.reconcile.phi
        end
        seed = tile_fit(v,r,c,a_row,a_col,reduced,zero_diagonal=="exact",fixed)
        prediction,reduction = seed.x,seed.reduction
    end
    u = maximum(abs,prediction)
    require(isfinite(u)&&u>0,"Invalid gross")
    lo,hi = ImputedGRAS._cell_limits(prediction,ImputedGRAS._limits(bounds,nr,nc,zero_diagonal)...)
    h = (;C=A[exact,:],b=b[exact]/u,lo=flat(lo)/u,hi=flat(hi)/u)
    blocks,keys0,used,g = observations(A,b,s,k,source,report_id,p_bad,p_bad_change,bad_scale,rho,correlation,u)
    cell(x) = x isa Real ? numbers(x,n,true) :
        (require(size(x)==(nr,nc),"Invalid prior shape"); numbers(flat(x),n))
    line = nothing
    if !isnothing(tables)
        require(!isnothing(prob)&&!isnothing(changed)&&size(tables,2)==n&&isnothing(order),"Invalid scenarios")
        post = discrete(tables,u,prob,changed,h,blocks)
    else
        require(isnothing(prob)&&isnothing(changed),"Missing tables")
        m = cell(something(mean,prediction))
        infl = cell(inflation)
        require(all(infl.>=1),"Invalid inflation")
        D = d = nothing
        if isnothing(directions)
            d = !isnothing(sd) ? cell(sd) : phi isa Real && phi>0 ? sqrt(phi)*sqrt.(abs.(m)) : .1abs.(m)
            require(all(d.>=0),"Negative prior SD")
            d /= u
        else
            require(isnothing(sd) && size(directions,2)==n && 1<=size(directions,1)<=4 &&
                    all(isfinite,directions) && all(any(!iszero,directions,dims=2)),"Invalid directions or SD")
            D = permutedims(directions)/u
        end
        if scalable
            space = free_cells(h)
            if length(space.i)-length(space.y)<=1
                h = merge(h,(;space))
                scalable = false
            end
        end
        args = (p_change,m/u,D,d,cell(shift)/u,infl,h,blocks,order)
        if scalable
            post,line = large_table(p_change,m/u,d,cell(shift)/u,infl,h,blocks,A,level,space,findall(.!exact))
        else
            post = normalfit(args...,!keep)
        end
        if !scalable && !isempty(post.lines)
            line = oneline(post.lines,h,A,level)
            isnothing(line) && isnothing(post.T) && (post=normalfit(args...,false))
        end
    end
    w = post.w
    approx = post.approx
    if isnothing(line)
        stats = moments(post.T,w,level)
        sums = moments(post.T*A',w,level)
        x,risk = decide(post.T,w,stats[:,1],h)
    else
        x,risk,stats,sums,approx = line
    end
    require(feasible(x,h,1e-8) && all(isfinite,risk) && risk[1]<=risk[2]+1e-7*max(1,risk[2]),"WAPE decision failed")
    sums[exact,:] = h.b*[1. 0. 1. 1.]
    sources = zeros(length(blocks),7)
    for (j,bx) in enumerate(blocks)
        z = post.bad[:,j]
        t = post.c
        sources[j,:] = [bx.n,dot(bx.p,[1-post.prior,post.prior]),dot(w,z),
          dot(w,(1 .- t).*(1 .- z)),dot(w,(1 .- t).*z),dot(w,t.*(1 .- z)),dot(w,t.*z)]
    end
    support = keep ? (;tables=post.T*u,probability=w,changed=post.c,p_bad=post.bad) : nothing
    (;x=unflat(x*u),mean=unflat(stats[:,1]*u),sd=unflat(stats[:,2]*u),
      lower=unflat(stats[:,3]*u),upper=unflat(stats[:,4]*u),level,x_seed=seed.x_seed,
      prediction,expected_wape=risk,p_change=dot(w,post.c),prior_change=post.prior,
      sources,source_keys=keys0,counted_as=used,source=g,copies=count(used.!=eachindex(used)),
      approximate=approx,totals=[A*x sums]*u,scenarios=post.scenarios,support,reduction)
end
end
