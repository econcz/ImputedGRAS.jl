# Matrix-free least squares and signed GRAS use one partition and shared totals.
function tile_axis(n,cap,shifted)
    m = shifted ? max(1,min(cap,n)÷2) : min(cap,n)
    ranges = [1:m]
    for i=m+1:cap:n
        push!(ranges,i:min(i+cap-1,n))
    end
    ranges
end

function tile_sums(x,plan)
    a,b = zeros(size(x,1)),zeros(size(x,2))
    for I in plan[1], J in plan[2], j in J, i in I
        a[i]+=x[i,j]
        b[j]+=x[i,j]
    end
    a,b
end

function tile_fill(v,r,c,plan,diag0)
    given = .!isnan.(v)
    all(given) && return copy(v),0.
    v = ifelse.(given,v,0.)
    u = max(maximum(abs,v),maximum(abs,r)/size(v,2),maximum(abs,c)/size(v,1))
    iszero(u) && return v,0.
    r = (r-vec(sum(v,dims=2)))/u
    c = (c-vec(sum(v,dims=1)))/u
    x = zeros(size(v))
    p = copy(x)
    old = 1.
    for k=0:4000
        a,b = tile_sums(x,plan)
        g = -x.*given
        for I in plan[1], J in plan[2], j in J, i in I
            g[i,j]+=(r[i]-a[i])+(c[j]-b[j])
        end
        diag0 && (g[diagind(g)].=0)
        err = maximum(abs,g)/max(1.,maximum(abs,x),maximum(abs,r),maximum(abs,c))
        if err<=2e-14
            x = v+u*x
            tol = 1e-12*maximum(abs,x)
            for i in eachindex(x)
                abs(x[i])<=tol && (x[i]=abs(v[i])<=tol ? v[i] : 0.)
            end
            return x,err
        end
        sq = sum(abs2,g)
        p .= g .+ (sq/old).*p
        a,b = tile_sums(p,plan)
        den = dot(a,a)+dot(b,b)+sum(abs2,p[given])
        require(isfinite(den)&&den>0,"Reduced completion breakdown")
        x .+= (sq/den).*p
        old = sq
    end
    throw(ArgumentError("Reduced completion did not converge"))
end

function tile_factor(p,n,b)
    if p==0 && n==0 && b==0
        return 1.
    end
    require((p>0||b<0)&&(n>0||b>0),"Reduced GRAS: incompatible signs")
    root = abs(b)/2+sqrt((b/2)^2+p*n)
    f = b>=0 ? root/p : n/root
    require(isfinite(f)&&f>0,"Reduced GRAS: invalid factor")
    f
end

function tile_gras(x,r,c,plan)
    u = max(maximum(abs,x),maximum(abs,r),maximum(abs,c))
    require(isfinite(u)&&u>0,"Invalid reduced table")
    r,c,z = r/u,c/u,x/u
    mass() = (tile_sums(max.(z,0.),plan),tile_sums(max.(-z,0.),plan))
    for k=0:1000
        (pr,pc),(nr,nc) = mass()
        err = max(maximum(abs,pr-nr-r),maximum(abs,pc-nc-c))
        if err<=2e-14
            y = z*u
            require(all(isfinite,y)&&sign.(y)==sign.(x),"Reduced GRAS lost a sign")
            return y,err
        end
        row = tile_factor.(pr,nr,r)
        for I in plan[1], J in plan[2], j in J, i in I
            v = z[i,j]
            z[i,j] = v>=0 ? v*row[i] : v/row[i]
        end
        (_,pc),(_,nc) = mass()
        col = tile_factor.(pc,nc,c)
        for I in plan[1], J in plan[2], j in J, i in I
            v = z[i,j]
            z[i,j] = v>=0 ? v*col[j] : v/col[j]
        end
    end
    throw(ArgumentError("Reduced GRAS did not converge or lost a sign"))
end

function tile_fit(V,r,c,ar,ac,d,diag0,fixed)
    require(length(d)==2 && all(t->t isa Real && isinteger(t) && t>=3,d),
            "Reduced size needs two integers >= 3")
    require(V isa AbstractMatrix && !isempty(V) &&
            all(t->ismissing(t)||(t isa Real && !isinf(t)),V),"Invalid table")
    nr,nc = size(V)
    v = Float64.(coalesce.(V,NaN))
    r,c = numbers(r,nr),numbers(c,nc)
    require(isnothing(ar)==isnothing(ac),"Supply both older totals")
    if diag0
        require(all(t->isnan(t)||iszero(t),diag(v)),"Reduced diagonal must be zero")
        v[diagind(v)].=0
    end
    if isnothing(ar)
        ar,ac = r,c
    else
        ar,ac = numbers(ar,nr),numbers(ac,nc)
        if !any(isnan,v)
            require(max(maximum(abs,vec(sum(v,dims=2))-ar),maximum(abs,vec(sum(v,dims=1))-ac))<=
                    1e-6*max(1.,maximum(abs,ar),maximum(abs,ac)),"Older totals differ from the table")
        end
    end
    same(a,b) = abs(sum(a)-sum(b))<=1e-12*max(maximum(abs,a),maximum(abs,b))
    require(same(ar,ac)&&(!fixed||same(r,c)),"Reduced margins have different sums")
    function solve(shifted)
        plan = (tile_axis(nr,Int(min(nr,d[1]-1)),shifted),tile_axis(nc,Int(min(nc,d[2]-1)),shifted))
        a,loss = tile_fill(v,ar,ac,plan,diag0)
        b,err = fixed ? tile_gras(a,r,c,plan) : (a,0.)
        a,b,[d[1],d[2],length(plan[1]),length(plan[2]),loss,err]
    end
    seed,x,info = solve(false)
    alt,y,_ = solve(true)
    gap(a,b) = maximum(abs,a-b)/max(1e-300,maximum(abs,a),maximum(abs,b))
    gaps = [gap(seed,alt),gap(x,y)]
    require(maximum(gaps)<=1e-9,"Reduced estimates depend on partition")
    (;x_seed=seed,x,reduction=[info;gaps])
end

"""Complete and balance a table in blocks. Block sizes include the margins."""
function igras_reduced(;b_row,b_col,ival,reduced,a_row=nothing,a_col=nothing,zero_diagonal=false)
    require(zero_diagonal===false || zero_diagonal=="exact","Invalid zero_diagonal")
    tile_fit(ival,b_row,b_col,a_row,a_col,reduced,zero_diagonal=="exact",true)
end
