# [Examples](@id examples)

Each example below (and the [Quick Start](@ref quick-start)) is self-contained; the output shown was produced by running it with ImputedGRAS.jl 2.1.0 and TMPinvi.jl 1.0.0 (Julia 1.13.5, macOS arm64).

## [1. Pure GRAS: Rebalancing a Complete Table](@id 1-pure-gras-rebalancing-a-complete-table)

A complete signed table is rebalanced to new totals, with and without `igras`.

```julia
using ImputedGRAS

seed  = [4.0 -1 3;
         1   -5 -2]
b_row = [13.75, -8.5]
b_col = [8.5, -5.25, 2]

g = gras(seed, b_row, b_col)                           # balancing only
h = igras(; b_row, b_col, ival = seed, impute = false) # the same via igras

println("balanced table:"); display(g.x)
println("sweeps: ", g.iterations, "  converged: ", g.converged)
println("same table from igras(impute = false): ", g.x == h.x,
        "  fit: ", h.fit)

# the answer is r_i s_j a_ij for positive and a_ij / (r_i s_j) for
# negative cells, with row factors r = (4, 1) and s = (0.5, 1, 0.5)
k = [4, 1] * [0.5, 1, 0.5]'
println("check of the factors: ",
        isapprox(g.x, ifelse.(seed .> 0, seed .* k, seed ./ k)))
```

Output:

```text
balanced table:
2×3 Matrix{Float64}:
 8.0  -0.25   6.0
 0.5  -5.0   -4.0
sweeps: 28  converged: true
same table from igras(impute = false): true  fit: nothing
check of the factors: true
```

- The worked example in [A Worked Example](@ref a-worked-example) follows the first sweep of this table.
- `igras(; ..., impute = false)` returns the same table; its `fit` is `nothing` because TMPinvi is not called.

## [2. Fixed Cells, an Exact Zero Diagonal and Bounds](@id 2-fixed-cells-an-exact-zero-diagonal-and-bounds)

A 3 × 3 table is balanced with all cells free, with one fixed cell, with an exact zero diagonal and with bounds that the result violates.

```julia
using ImputedGRAS

seed  = [1.0 2 3;
         4   1 1;
         2   5 1]
b_row = [7, 6, 9]
b_col = [8, 9, 5]

free  = gras(seed, b_row, b_col)
fixed = Any[(nothing, nothing) for _ in 1:9]
fixed[3] = (3, 3)                       # x[1, 3] = 3 (row-major position 3)
held  = gras(seed, b_row, b_col; bounds = fixed)
zero  = gras(seed, b_row, b_col; zero_diagonal = "exact")

println("all cells free:");       display(round.(free.x; digits = 4))
println("x[1, 3] fixed at 3:");   display(round.(held.x; digits = 4))
println("exact zero diagonal:");  display(round.(zero.x; digits = 4))
try
    gras(seed, b_row, b_col; bounds = (0, 5))       # every cell in [0, 5]
catch e
    println(typeof(e), ": ", e.msg)
end
```

Output:

```text
all cells free:
3×3 Matrix{Float64}:
 1.3458  2.4565  3.1978
 4.207   0.9599  0.8331
 2.4472  5.5836  0.9692
x[1, 3] fixed at 3:
3×3 Matrix{Float64}:
 1.4252  2.5748  3.0
 4.1439  0.9358  0.9203
 2.4309  5.4894  1.0797
exact zero diagonal:
3×3 Matrix{Float64}:
 0.0     2.9491  4.0509
 5.0509  0.0     0.9491
 2.9491  6.0509  0.0
IGRASError: balanced table violates bounds
```

- Bounds are given as one `(low, high)` pair for all cells or a vector with one pair per cell in row-major order, with `nothing` (or `NaN`) for an open end; equal ends fix a cell. A vector that mixes `nothing` and numbers must be a `Vector{Any}`.
- The bounds `(0, 5)` are not imposed during balancing: the balanced cell x[3, 2] = 5.58 exceeds 5, so an `IGRASError` is thrown instead of returning a table.

## [3. Precision: Small Totals of Large Cells](@id 3-precision-small-totals-of-large-cells)

Row 1 nets two cells of about 1e6 to a total of 1. The tolerance is relative to the cells, so a loose tolerance accepts the seed, whose row total is 0.

```julia
using ImputedGRAS, Logging

seed  = [1e6 -1e6;
         2    3]
b_row = [1, 5]
b_col = [1000003, -999997]

# print warnings on standard output, without the source location
logger = ConsoleLogger(stdout; meta_formatter = (level, args...) ->
                       (:yellow, string(level, ":"), ""))
for tol in (1e-10, 1e-4)
    g = with_logger(logger) do
        gras(seed, b_row, b_col; tolerance = tol)
    end
    println("tolerance $tol: sweeps $(g.iterations), row sums ",
            round.(vec(sum(g.x; dims = 2)); digits = 6),
            ", row_error ", round(g.row_error; sigdigits = 3))
end
```

Output:

```text
tolerance 1.0e-10: sweeps 2, row sums [1.0, 5.0], row_error 4.88e-14
[ Warn: GRAS: row 1 misses its target 1.0 by 1.0 (nonzero targets missed by at least their own size: 1); tighten the tolerance if such totals matter
tolerance 0.0001: sweeps 0, row sums [0.0, 5.0], row_error 1.0
```

- At `1e-4`, a gap of 1 is within 1e-4 × 1e6 = 100, so the seed is accepted at sweep 0 and a warning reports the missed total. The warning is an ordinary log record (`@warn`); the example sends it to standard output, so it appears before the result line.
- At the default tolerance the total is met. Always compare `row_error` and `col_error` with the precision your totals need.

## [4. Convergence and the Sweep Limit](@id 4-convergence-and-the-sweep-limit)

Too few sweeps for a tight tolerance throw an error; a looser tolerance or more sweeps succeed.

```julia
using ImputedGRAS, Printf

seed  = [4.0 -1 3;
         1   -5 -2]
b_row = [13.75, -8.5]
b_col = [8.5, -5.25, 2]

try
    gras(seed, b_row, b_col; tolerance = 1e-12, iterations = 5)
catch e
    println(typeof(e), ": ", e.msg)
end
for (tol, its) in ((1e-4, 1000), (1e-12, 1000))
    g = gras(seed, b_row, b_col; tolerance = tol, iterations = its)
    @printf("tolerance %g: %d sweeps, error %.2e\n", tol, g.iterations,
            g.error)
end
```

Output:

```text
IGRASError: GRAS did not converge in 5 sweeps at tolerance 1.0e-12 (error 0.00624029); allow more sweeps or a looser tolerance
tolerance 0.0001: 11 sweeps, error 5.52e-05
tolerance 1e-12: 34 sweeps, error 7.38e-13
```

- The error message gives the scaled error reached; if it keeps shrinking with more sweeps, the table converges slowly rather than not at all.

## [5. `update`: Restoring the Observed Cells](@id 5-update-restoring-the-observed-cells)

With `update = true` the completed data keep the observed cells as reported.

```julia
using ImputedGRAS

# observed cells (ival) are soft in TMPinvi: x_seed and x move them,
# while update = true restores them in data (whose totals then no
# longer hold)
v = [2.59 -2.53 3.59;
     NaN  -4.91 NaN]
f = igras(; b_row = [8.9, -6.2], b_col = [5.4, -6, 3.3], ival = v,
          r = 1, alpha = 1, gras_tolerance = 1e-12, update = true)

println("x (balanced):"); display(round.(f.x; digits = 4))
println("data (observed cells restored, imputed cells from x):")
display(round.(f.data; digits = 4))
println("row sums of x:    ", round.(vec(sum(f.x; dims = 2)); digits = 4))
println("row sums of data: ", round.(vec(sum(f.data; dims = 2)); digits = 4))
```

Output:

```text
x (balanced):
2×3 Matrix{Float64}:
 4.4  -1.0   5.5
 1.0  -5.0  -2.2
data (observed cells restored, imputed cells from x):
2×3 Matrix{Float64}:
 2.59  -2.53   3.59
 1.0   -4.91  -2.2
row sums of x:    [8.9, -6.2]
row sums of data: [3.65, -6.11]
```

- Use `x` when the totals matter and `data` when the observed cells must be kept as reported.

## [6. Hooks and Callable Bounds](@id 6-hooks-and-callable-bounds)

`preestimation` completes the prior from outside information, a function `ibounds` derives sign restrictions from it, and `postestimation` reports the TMPinvi fit.

```julia
using ImputedGRAS, Printf

function prior!(v)                      # fill the unknown cells with guesses
    v[2, 1], v[2, 3] = 1.0, -2.0        # in place
end
signs(v) = [x > 0 ? (0, nothing) : (nothing, 0) for x in vec(permutedims(v))]
report(model) = @printf("TMPinvi fit: %s residual %.1e\n",
                        model.status["step1"], model.residual)

v = [2.59 -2.53 3.59;
     NaN  -4.91 NaN]
f = igras(; b_row = [8.9, -6.2], b_col = [5.4, -6, 3.3], ival = v,
          r = 1, alpha = 1, preestimation = prior!, ibounds = signs,
          postestimation = report)

println("x_seed:"); display(round.(f.x_seed; digits = 4))
println("x:");      display(round.(f.x; digits = 4))
prior!(v)                               # the same guesses, for the check
println("signs kept: ", all(sign.(f.x) .== sign.(v)))
```

Output:

```text
TMPinvi fit: converged residual 2.7e+00
x_seed:
2×3 Matrix{Float64}:
 4.0236  -1.2197   4.9903
 1.0486  -4.9847  -1.9847
x:
2×3 Matrix{Float64}:
 4.4384  -1.0142   5.4758
 0.9616  -4.9858  -2.1758
signs kept: true
```

- The hooks are those of TMPinvi.jl and run once, around the single TMPinvi fit; `ibounds` replaces `bounds` in both stages. Bounds are listed in row-major order, hence `permutedims(v)`.
- `preestimation` edits the processed prior in place; the caller's `v` is not changed, so the example applies `prior!` again for the sign check.

## [7. Reading the Diagnostics](@id 7-reading-the-diagnostics)

The result shows the kind of seed and one GRAS line; the fields give the details.

```julia
using ImputedGRAS, Printf

v = [2.59 -2.53 3.59;
     NaN  -4.91 NaN]
f = igras(; b_row = [8.9, -6.2], b_col = [5.4, -6, 3.3], ival = v,
          r = 1, alpha = 1)                    # default tolerance 1e-10
show(stdout, MIME("text/plain"), f); println()

g = f.gras
println("converged: ", g.converged, "  sweeps: ", g.iterations)
@printf("scaled error: seed %.3g, result %.3g\n", g.seed_error, g.error)
@printf("largest absolute gaps: rows %.1e, columns %.1e\n",
        g.row_error, g.col_error)
println("TMPinvi: full ", f.full, "  replaced cells ", count(f.replaced))
```

Output:

```text
iGRAS: TMPinvi full seed
GRAS: 18 sweeps, scaled error 0.12471910112359554 -> 6.432270486854004e-11, absolute row/column gaps 3.988007701849483e-10, 6.661338147750939e-16
converged: true  sweeps: 18
scaled error: seed 0.125, result 6.43e-11
largest absolute gaps: rows 4.0e-10, columns 6.7e-16
TMPinvi: full true  replaced cells 0
```

- `summary(f)` returns the named tuple `(seed, gras)`: the TMPinvi summary and the GRAS result; for a reduced model use `summary(f, i)` for block `i`.
- At the default tolerance the largest row gap is 4e-10, against a tolerance of 1e-10 × 5.5 (the largest cell of row 1).
- `f.sweeps` and `f.converged` describe the TMPinvi fit (they are `nothing` for a full fit); the GRAS sweeps are in `f.gras`.

## [8. A Larger Table: Occupational Mobility](@id 8-a-larger-table-occupational-mobility)

The 8 × 8 table of father's (origin) by son's (destination) occupational status in a British sample (Glass, 1954; Goodman, 1979), entered from R's `occupationalStatus` dataset, is used in two ways. In (a), the table is standardized to uniform margins (Mosteller, 1968): every row and column is rescaled to the same total, so that the result displays the association between origin and destination free of the marginal distributions. Since no cell is negative, GRAS coincides here with classical RAS (iterative proportional fitting). In (b), the four cells of classes 1 and 2 on the diagonal block are treated as unknown and estimated from the totals and the remaining cells, with nonnegativity bounds.

```julia
using ImputedGRAS

# intergenerational occupational mobility in Britain: father's status
# (origin, rows) by son's status (destination, columns), 8 classes
# (Glass, 1954; Goodman, 1979); R's occupationalStatus
a = [50.0 19  26   8  7  11   6   2;
     16   40  34  18 11  20   8   3;
     12   35  65  66 35  88  23  21;
     11   20  58 110 40 183  64  32;
      2    8  12  23 25  46  28  12;
     12   28 102 162 90 554 230 177;
      0    6  19  40 21 158 143  71;
      0    3  14  32 15 126  91 106]
rows(x) = vec(sum(x; dims = 2))
cols(x) = vec(sum(x; dims = 1))

# (a) pure GRAS (here classical RAS): standardize the table to uniform
# margins (Mosteller, 1968), so that only its association structure
# remains
u = fill(sum(a) / 8, 8)
g = gras(a, u, u)
println("table standardized to uniform margins:")
display(round.(g.x; digits = 1))
println("sweeps: ", g.iterations)

# RAS keeps every odds ratio of the seed
odds(x) = x[2, 2] * x[7, 7] / (x[2, 7] * x[7, 2])
println("odds ratio of classes 2 and 7: seed ", round(odds(a); digits = 4),
        "  standardized ", round(odds(g.x); digits = 4))

# (b) imputation: the cells of classes 1 and 2 on the diagonal block
# are unknown; the counts are bounded below by zero
v = copy(a)
v[1:2, 1:2] .= NaN
f = igras(; b_row = rows(a), b_col = cols(a), ival = v, r = 1, alpha = 1,
          bounds = (0, nothing))
println("unknown cells, estimated vs. observed:")
display([round.(f.x[isnan.(v)]; digits = 2) a[isnan.(v)]])
println("GRAS sweeps: ", f.gras.iterations)
```

Output:

```text
table standardized to uniform margins:
8×8 Matrix{Float64}:
 253.7   69.6  57.8  14.2   21.2   8.4    8.3    4.0
  88.5  159.8  82.4  34.9   36.3  16.7   12.0    6.6
  38.1   80.3  90.5  73.6   66.3  42.3   19.8   26.3
  28.1   36.9  65.0  98.7   61.0  70.7   44.4   32.3
  15.8   45.7  41.6  63.8  117.9  55.0   60.0   37.5
  13.0   21.9  48.4  61.6   58.2  90.7   67.6   75.7
   0.0   14.6  28.0  47.2   42.1  80.4  130.5   94.4
   0.0    8.3  23.5  43.1   34.3  73.0   94.6  160.5
sweeps: 28
odds ratio of classes 2 and 7: seed 119.1667  standardized 119.1667
unknown cells, estimated vs. observed:
4×2 Matrix{Float64}:
 36.25  50.0
 29.75  16.0
 32.75  19.0
 26.25  40.0
GRAS sweeps: 0
```

- The standardized table has uniform totals and the odds ratios of the original table: the odds ratio of classes 2 and 7 is 119.1667 in both. RAS imposes the totals and retains the association structure of the seed ([Relation to RAS and Iterative Proportional Fitting](@ref relation-to-ras-and-iterative-proportional-fitting)); the two zero cells of the seed remain zero.
- In (b), the TMPinvi seed already meets the totals, so GRAS stops at sweep 0. The estimates reproduce the totals of the block but not its strong diagonal (36.25 and 26.25 against the observed 50 and 40): the totals alone do not identify the interaction within the block, and the seed spreads it evenly.

## [9. Uncertain Totals That Disagree, and One Subtotal](@id 9-uncertain-totals-that-disagree-and-one-subtotal)

A small use table (inputs in rows, sectors in columns) is updated to a new year. The tables of four earlier years are known. The new totals come from different sources: the rows add up to 411 and the columns to 405, and each total has a standard error. A survey also reports the labor costs of farming and industry together: 70, with a standard error of 1. The numbers are invented.

```julia
using ImputedGRAS
using Printf

# rows: materials, labor, taxes; columns: farming, industry, services
year1 = [20.0 90.0 40.0; 10.0 45.0 100.0; -4.0 12.0 15.0]
year2 = [21.3 93.0 41.0; 11.7 50.3 102.7; -4.3 12.3 16.3]
year3 = [23.0 97.8 43.0; 11.6 52.4 110.5; -4.6 13.2 18.2]
year4 = [23.8 100.2 48.1; 13.0 56.1 114.0; -5.3 15.0 19.4]

# the table of year 5 from its totals, their standard errors and the
# survey figure for labor in farming and industry
year5(survey, reports = "huber") =
    igras(; b_row = [191, 189, 31], se_row = [4, 3, 1],  # sum 411
          b_col = [34, 179, 192], se_col = [1, 2, 2],    # sum 405
          ival = year4, history = [year1, year2, year3],
          b_sub = [survey], se_sub = 1,
          sub = [0 0 0  1 1 0  0 0 0], reports)

# (a) the survey reports 70
f = year5(70)
display(f)
println("\n            given  (se)  estimate    (se)")
for (name, t) in (("row", f.reconcile.rows), ("column", f.reconcile.cols),
                  ("subtotal", f.reconcile.subtotals))
    for k in eachindex(t.given)
        @printf("%-8s %d  %5.0f  (%.0f)   %8.1f  (%.2f)\n", name, k,
                t.given[k], t.se_given[k], t.estimate[k], t.se[k])
    end
end
println("\ntable of year 5:")
display(round.(f.x; digits = 2))
println("\n95% intervals of the cells:")
for i in axes(f.x, 1)
    println(join([@sprintf("%5.1f to %5.1f", f.lower[i, j], f.upper[i, j])
                  for j in axes(f.x, 2)], "  "))
end

# (b) the survey figure is wrong
println()
for wrong in (80, 90), how in ("huber", "gls")
    s = year5(wrong, how).reconcile.subtotals
    @printf("%d instead of 70, %-5s: estimate %.1f, weight %.2f\n",
            wrong, how, s.estimate[1], s.weight[1])
end
```

Output:

```text
iGRAS: complete older table
Totals: reconciled, largest change 1.47 stated standard errors
Subtotals: 1 (huber), largest change 0.294 stated standard errors, smallest weight 1.0
Learned from 3 earlier updates: tau 0.00878, 0.00404; phi 0.059; variance 0.0819|x| + 0.000443 x^2

            given  (se)  estimate    (se)
row      1    191  (4)      185.1  (2.46)
row      2    189  (3)      189.7  (2.03)
row      3     31  (1)       30.9  (0.89)
column   1     34  (1)       33.9  (0.90)
column   2    179  (2)      179.8  (1.77)
column   3    192  (2)      192.0  (1.80)
subtotal 1     70  (1)       70.3  (0.92)

table of year 5:
3×3 Matrix{Float64}:
 25.66  107.28   52.19
 13.3    56.99  119.43
 -5.07   15.56   20.39

95% intervals of the cells:
 23.5 to  27.8  103.3 to 111.2   48.5 to  55.8
 11.6 to  15.0   54.7 to  59.3  115.5 to 123.4
 -6.2 to  -3.9   13.7 to  17.4   18.4 to  22.4

80 instead of 70, huber: estimate 74.6, weight 0.25
80 instead of 70, gls  : estimate 77.5, weight 1.00
90 instead of 70, huber: estimate 74.6, weight 0.09
90 instead of 70, gls  : estimate 84.8, weight 1.00
```

- **The totals are reconciled.** The gap of 6 is no larger than the stated errors suggest: its standard error is ``\sqrt{4^2 + 3^2 + 1^2 + 1^2 + 2^2 + 2^2} = 5.9``. The total of materials has the largest standard error and takes most of the gap (191 becomes 185.1). Every other total changes by less than half a standard error, and both sets of totals now add up to 405.7.
- **The subtotal fits.** The estimate is 70.3, within 1.345 standard errors of the reported 70, so it keeps its full weight of 1.
- **Every estimate has its own uncertainty.** The last column shows the new standard errors (`se`). For the subtotal it is 0.92 instead of the 1 of the survey, because the totals and the older table also say something about these cells.
- **A wrong figure does less harm with `"huber"`.** If the survey reports 80 or 90 instead of 70, the estimate is 74.6 in both cases: the pull of a subtotal that is far away no longer grows with its distance. It is not zero either, so the estimate is still 4.3 higher than with the correct figure. `"gls"` follows the wrong figure to 77.5 and 84.8. A weight far below 1 is a sign to check the source.
