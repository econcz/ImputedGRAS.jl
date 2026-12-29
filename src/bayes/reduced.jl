# Matrix-free least squares and signed GRAS use one partition and shared totals.
function tile_axis(n, cap, shifted)
    m = shifted ? max(1, min(cap, n)÷2) : min(cap, n)
    ranges = [1:m]
    for i=m+1:cap:n
        push!(ranges, i:min(i+cap-1, n))
    end
    ranges
end

function tile_sums(x, plan)
    a, b = zeros(size(x, 1)), zeros(size(x, 2))
    for I in plan[1], J in plan[2], j in J, i in I
        a[i]+=x[i, j]
        b[j]+=x[i, j]
    end
    a, b
end

# Every block contributes to the same row and column residuals.
# A separate fit in each block would require extra totals.
function tile_fill(v, r, c, plan, diag0)
    given = .!isnan.(v)
    all(given) && return copy(v), 0.
    v = ifelse.(given, v, 0.)
    u = max(maximum(abs, v), maximum(abs, r)/size(v, 2), maximum(abs, c)/size(v,
        1))
    iszero(u) && return v, 0.
    r = (r-vec(sum(v, dims=2)))/u
    c = (c-vec(sum(v, dims=1)))/u
    x = zeros(size(v))
    p = copy(x)
    old = 1.
    for k=0:4000
        a, b = tile_sums(x, plan)
        g = -x.*given
        for I in plan[1], J in plan[2], j in J, i in I
            g[i, j]+=(r[i]-a[i])+(c[j]-b[j])
        end
        diag0 && (g[diagind(g)].=0)
        err = maximum(abs, g)/max(1., maximum(abs, x), maximum(abs, r),
            maximum(abs, c))
        if err<=2e-14
            x = v+u*x
            tol = 1e-12*maximum(abs, x)
            for i in eachindex(x)
                abs(x[i])<=tol && (x[i]=abs(v[i])<=tol ? v[i] : 0.)
            end
            return x, err
        end
        sq = sum(abs2, g)
        p .= g .+ (sq/old).*p
        a, b = tile_sums(p, plan)
        den = dot(a, a)+dot(b, b)+sum(abs2, p[given])
        require(isfinite(den)&&den>0, "Reduced completion breakdown")
        x .+= (sq/den).*p
        old = sq
    end
    throw(ArgumentError("Reduced completion did not converge"))
end

function tile_factor(p, n, b)
    if p==0 && n==0 && b==0
        return 1.
    end
    require((p>0||b<0)&&(n>0||b>0), "Reduced GRAS: incompatible signs")
    root = abs(b)/2+sqrt((b/2)^2+p*n)
    f = b>=0 ? root/p : n/root
    require(isfinite(f)&&f>0, "Reduced GRAS: invalid factor")
    f
end

# Use one multiplier per row and one per column, including rows
# and columns that cross a block boundary.
function tile_gras(x, r, c, plan)
    u = max(maximum(abs, x), maximum(abs, r), maximum(abs, c))
    require(isfinite(u)&&u>0, "Invalid reduced table")
    r, c, z = r/u, c/u, x/u
    mass() = (tile_sums(max.(z, 0.), plan), tile_sums(max.(-z, 0.), plan))
    for k=0:1000
        (pr, pc), (nr, nc) = mass()
        err = max(maximum(abs, pr-nr-r), maximum(abs, pc-nc-c))
        if err<=2e-14
            y = z*u
            require(all(isfinite, y)&&sign.(y)==sign.(x),
                "Reduced GRAS lost a sign")
            return y, err
        end
        row = tile_factor.(pr, nr, r)
        for I in plan[1], J in plan[2], j in J, i in I
            v = z[i, j]
            z[i, j] = v>=0 ? v*row[i] : v/row[i]
        end
        (_, pc), (_, nc) = mass()
        col = tile_factor.(pc, nc, c)
        for I in plan[1], J in plan[2], j in J, i in I
            v = z[i, j]
            z[i, j] = v>=0 ? v*col[j] : v/col[j]
        end
    end
    throw(ArgumentError("Reduced GRAS did not converge or lost a sign"))
end

function tile_fit(V, r, c, ar, ac, d, diag0, fixed)
    require(length(d)==2 && all(t->t isa Real && isinteger(t) && t>=3, d),
            "Reduced size needs two integers >= 3")
    require(V isa AbstractMatrix && !isempty(V) &&
            all(t->ismissing(t)||(t isa Real && !isinf(t)), V), "Invalid table")
    nr, nc = size(V)
    v = Float64.(coalesce.(V, NaN))
    r, c = numbers(r, nr), numbers(c, nc)
    require(isnothing(ar)==isnothing(ac), "Supply both older totals")
    if diag0
        require(all(t->isnan(t)||iszero(t), diag(v)),
            "Reduced diagonal must be zero")
        v[diagind(v)].=0
    end
    if isnothing(ar)
        ar, ac = r, c
    else
        ar, ac = numbers(ar, nr), numbers(ac, nc)
        if !any(isnan, v)
            require(max(maximum(abs, vec(sum(v, dims=2))-ar), maximum(abs,
                vec(sum(v, dims=1))-ac))<=
                    1e-6*max(1., maximum(abs, ar), maximum(abs, ac)),
                        "Older totals differ from the table")
        end
    end
    same(a, b) = abs(sum(a)-sum(b))<=1e-12*max(maximum(abs, a), maximum(abs, b))
    require(same(ar, ac)&&(!fixed||same(r, c)),
        "Reduced margins have different sums")
    function solve(shifted)
        plan = (tile_axis(nr, Int(min(nr, d[1]-1)), shifted), tile_axis(nc,
            Int(min(nc, d[2]-1)), shifted))
        a, loss = tile_fill(v, ar, ac, plan, diag0)
        b, err = fixed ? tile_gras(a, r, c, plan) : (a, 0.)
        a, b, [d[1], d[2], length(plan[1]), length(plan[2]), loss, err]
    end
    seed, x, info = solve(false)
    alt, y, _ = solve(true)
    gap(a, b) = maximum(abs, a-b)/max(1e-300, maximum(abs, a), maximum(abs, b))
    gaps = [gap(seed, alt), gap(x, y)]
    require(maximum(gaps)<=1e-9, "Reduced estimates depend on partition")
    (;x_seed=seed, x, reduction=[info;gaps])
end

"""
    igras_reduced(; b_row, b_col, ival, reduced, ...)

Complete and balance a table using the same blocks.

- `b_row`, `b_col`: Current row and column totals.
- `ival`: Earlier table. Leave unobserved cells missing.
- `reduced`: Two integers, each at least 3. Count the row and column for
  totals. A block of size (4, 5) contains at most 3 by 4 cells.
- `a_row`, `a_col`: Totals of the earlier table. Omit both to use the current
  totals for completion.

x_seed is the completed table and x the GRAS prediction. reduction gives the
dimensions, block counts, residuals and changes in the two tables after
shifting the boundaries. See BAYES.md for the whole-table checks.

# Example
```julia
using ImputedGRAS
s = [100, 100]
f = igras_reduced(ival=[60 40; 40 NaN], b_row=s, b_col=s, reduced=[3, 3])
f.x[2, 2]
```

Both column totals are 100. The missing cell is 60.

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
results. The study did not compare block sizes. Each error refers to the whole
table and includes the effect of completing the older table.
"""
function igras_reduced(; b_row, b_col, ival, reduced, a_row=nothing,
                         a_col=nothing, zero_diagonal=false)
    require(zero_diagonal===false || zero_diagonal=="exact",
        "Invalid zero_diagonal")
    tile_fit(ival, b_row, b_col, a_row, a_col, reduced, zero_diagonal=="exact",
        true)
end
