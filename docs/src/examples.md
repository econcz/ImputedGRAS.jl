# [Examples](@id examples)

Each example below (and the [Quick Start](@ref quick-start)) is self-contained; the output shown was produced by running it with ImputedGRAS.jl 1.0.2 and TMPinvi.jl 1.0.0 (Julia 1.13.5, macOS arm64).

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

## [8. A Larger Table: Hair and Eye Color](@id 8-a-larger-table-hair-and-eye-color)

The classical contingency table of hair and eye color of 592 statistics students (Snee, 1974), entered from R's `HairEyeColor` dataset, is used in two ways. In (a), the table of the male students serves as the seed and is rebalanced to the hair and eye totals of the female students; since every cell is positive, GRAS coincides here with classical RAS (iterative proportional fitting). In (b), four cells of the female table are treated as unknown and estimated from the totals and the remaining cells.

```julia
using ImputedGRAS

# Hair (rows: Black, Brown, Red, Blond) and eye color (columns: Brown,
# Blue, Hazel, Green) of 592 statistics students (Snee, 1974); the same
# data as R's HairEyeColor
male   = [32.0 11 10  3; 53 50 25 15; 10 10 7 7;  3 30 5 8]
female = [36.0  9  5  2; 66 34 29 14; 16  7 7 7;  4 64 5 8]
rows(x) = vec(sum(x; dims = 2))
cols(x) = vec(sum(x; dims = 1))

# (a) pure GRAS (here classical RAS): the male table is rebalanced to
# the hair and eye totals of the female students
g = gras(male, rows(female), cols(female))
println("male table rebalanced to the female totals:")
display(round.(g.x; digits = 2))
println("sweeps: ", g.iterations)

# RAS keeps every odds ratio of the seed
odds(x) = x[1, 1] * x[2, 2] / (x[1, 2] * x[2, 1])
println("odds ratio Black/Brown x Brown/Blue: seed ",
        round(odds(male); digits = 4), "  balanced ",
        round(odds(g.x); digits = 4))

# (b) imputation: four cells of the female table are unknown
v = copy(female)
v[[1, 4], [3, 4]] .= NaN
f = igras(; b_row = rows(female), b_col = cols(female), ival = v,
          r = 1, alpha = 1)
println("imputed and balanced female table:")
display(round.(f.x; digits = 2))
println("unknown cells, estimated vs. observed:")
display([round.(f.x[isnan.(v)]; digits = 2) female[isnan.(v)]])
```

Output:

```text
male table rebalanced to the female totals:
4×4 Matrix{Float64}:
 34.23   8.2    7.65   1.92
 66.09  43.45  22.29  11.17
 14.15   9.86   7.08   5.91
  7.53  52.49   8.98  12.0
sweeps: 14
odds ratio Black/Brown x Brown/Blue: seed 2.7444  balanced 2.7444
imputed and balanced female table:
4×4 Matrix{Float64}:
 36.0   9.0   3.5   3.5
 66.0  34.0  29.0  14.0
 16.0   7.0   7.0   7.0
  4.0  64.0   6.5   6.5
unknown cells, estimated vs. observed:
4×2 Matrix{Float64}:
 3.5  5.0
 6.5  5.0
 3.5  2.0
 6.5  8.0
```

- The balanced table in (a) has the female totals and the odds ratios of the male table: the odds ratio of black versus brown hair and brown versus blue eyes is 2.7444 in both. RAS imposes the totals and retains the association structure of the seed ([Relation to RAS and Iterative Proportional Fitting](@ref relation-to-ras-and-iterative-proportional-fitting)).
- In (b), the four unknown cells form a 2 × 2 block whose row and column totals are implied by the totals and the observed cells. TMPinvi distributes them evenly (3.5 and 6.5), since the available information does not identify the interaction within the block; the observed values are 5, 2, 5 and 8. The totals and the observed cells are reproduced, but no method can recover such an interaction from the totals alone.
