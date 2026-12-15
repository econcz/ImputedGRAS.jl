# [How iGRAS Works](@id how-igras-works)

## [In Plain Terms](@id in-plain-terms)

- You have a table whose row and column totals are known, but some cells are missing or out of date.
- **Stage 1 (imputation)** guesses the missing cells from the totals and the cells you know: TMPinvi finds the table that comes closest to the totals and to your known cells at the same time. The result, the *seed*, is a complete table, but its totals are usually not exactly right.
- **Stage 2 (GRAS)** makes the totals exact. It goes through the rows one by one and stretches or shrinks each row so that it adds up to its total: the positive cells are multiplied by one factor and the negative cells are divided by the same factor. Then it does the same for the columns. Fixing the columns spoils the rows a little, so it repeats rows and columns (one round is a *sweep*) until every row and column is within the tolerance.

Three properties matter most in practice:

- **The pattern of the seed is preserved.** GRAS only rescales cells: an empty cell stays empty, and no cell changes its sign. Large cells absorb larger changes than small ones.
- **Every cell moves in proportion.** The balanced table can be written as a row factor times a column factor times the seed cell (divided by them for negative cells), so the relative structure within each row and column is kept as far as the totals allow.
- **The totals are met, the seed is not reproduced.** If the seed and the totals disagree a lot, the balanced cells may be far from the seed; GRAS does not say which of them is right.

## [A Worked Example](@id a-worked-example)

Take the complete seed and new totals of [Example 1](@ref 1-pure-gras-rebalancing-a-complete-table):

| | col 1 | col 2 | col 3 | row sum | target |
|---|---:|---:|---:|---:|---:|
| row 1 | 4 | −1 | 3 | 6 | 13.75 |
| row 2 | 1 | −5 | −2 | −6 | −8.5 |
| column sum | 5 | −6 | 1 | | |
| target | 8.5 | −5.25 | 2 | | |

1. **Row pass.** Row 1 has positive mass *p* = 4 + 3 = 7 and negative mass *n* = 1. GRAS looks for a factor *z* with *p*·*z* − *n*/*z* = 13.75, i.e. *z* = 2.0345: the positive cells are multiplied by 2.0345 and the negative cell is divided by it, giving 8.138, −0.4915 and 6.1035, which add up to 13.75. Row 2 (*p* = 1, *n* = 7, target −8.5) gives *z* = 0.7562 and the cells 0.7562, −6.6116 and −2.6446.
2. **Column pass.** The columns now add up to 8.8943, −7.1031 and 3.4589. The same rule gives the column factors 0.9557, 1.353 and 0.8422, and the table becomes

   ```text
   2×3 Matrix{Float64}:
    7.7773  -0.3633   5.1402
    0.7227  -4.8867  -3.1402
   ```

   whose columns are right, but whose rows add up to 12.5542 and −7.3042.
3. **Repeat.** Each further sweep reduces the gaps. After 28 sweeps all gaps are below the default tolerance and the result is

   ```text
   2×3 Matrix{Float64}:
    8.0  -0.25   6.0
    0.5  -5.0   -4.0
   ```

   It equals the seed with the row factors *r* = (4, 1) and the column factors *s* = (0.5, 1, 0.5) applied: positive cells are *r*ᵢ·*s*ⱼ·*a*ᵢⱼ (4·0.5·4 = 8, 4·0.5·3 = 6, 1·0.5·1 = 0.5) and negative cells *a*ᵢⱼ/(*r*ᵢ·*s*ⱼ) (−1/4 = −0.25, −5/1 = −5, −2/0.5 = −4).

With imputation, the same balancing is applied to the seed estimated by TMPinvi (the [Quick Start](@ref quick-start)).

## [The Two Stages](@id the-two-stages)

1. **Imputation.** `igras` calls `TMPinvi.tmpinvi` exactly once, with the totals, the prior `ival` (`NaN` for missing cells) and all solver keywords passed through unchanged (`alpha`, `r`, `reduced`, bounds, hooks, …). Its fitted table becomes the seed `x_seed`; its diagnostics are kept in `fit`, `model`, `check`, `sweeps` and `converged`.
2. **Balancing.** The whole fitted table, observed and imputed cells alike, is balanced by `gras` to the same totals. The result is `x`, and the balancing diagnostics are in `gras`.

The first stage requires ungrouped equality totals: grouped totals (`i`, `j` > 1, `S`), `Z` and `symmetric = true` are rejected, and a fit with replaced cells (cells that TMPinvi set to `replace_value`) cannot be balanced.

## [The GRAS Step](@id the-gras-step)

For each row in turn, let *p* be the sum of its positive free cells and *n* the absolute sum of its negative free cells, and *t* the target after subtracting the fixed cells. The row factor *z* > 0 solves

*p*·*z* − *n*/*z* = *t*,

and the positive cells are multiplied by *z* and the negative cells divided by *z*. The columns are treated in the same way. A row and a column pass form one sweep. If a line has only positive (only negative) cells, *z* is simply the target divided by the positive (negative) mass. The method and its properties are given by Temurshoev, Miller and Bouwmeester (2013).

## [Stopping and Precision](@id stopping-and-precision)

The test is made at the start (sweep 0) and after every completed sweep, on unrounded values. A row or column is accepted when its absolute gap is at most `tolerance` times its *scale*: the largest of 1, the absolute target and the largest absolute free cell of that row or column (fixed cells do not count). The tolerance is therefore relative to the size of the data, whatever their units.

**A small net total of large cells can be missed completely or have the opposite sign, even when the supplied table is returned unchanged.** With cells near 1e6 and a target near 0, the gap can reach about 1e-4 at the default `1e-10` and about 1 at `1e-6` ([Example 3](@ref 3-precision-small-totals-of-large-cells)). A warning is logged when a nonzero target is missed by at least its own size. Check `row_error` and `col_error`, the largest absolute gaps, against the precision you need in your units, and tighten the tolerance if necessary.

- **Looser tolerances.** A tolerance such as `1e-6` needs fewer sweeps and suits tables in which such gaps are immaterial.
- **Tighter tolerances.** Double precision holds 15–16 significant digits, so tolerances below about `1e-14` may be unattainable and end in a convergence error.
- **Slow tables.** Nearly decomposable tables (blocks joined by a few small cells) converge slowly and may need a looser tolerance or a higher sweep limit ([Example 4](@ref 4-convergence-and-the-sweep-limit)).
- **Reported errors.** `error` is the maximum of the individually scaled gaps of the result and `seed_error` the same for the supplied seed (before fixed values are installed); `row_error` and `col_error` are absolute.

## [Zeros, Signs, Fixed Cells and Bounds](@id zeros-signs-fixed-cells-and-bounds)

- **Zeros are structural.** A zero cell of the seed stays zero; a line without nonzero free cells can only meet a total equal to its fixed cells.
- **Signs are kept.** Positive free cells stay positive and negative ones negative.
- **Fixed cells.** A cell whose lower and upper bounds are equal is fixed at that value and excluded from the balancing; `zero_diagonal = "exact"` fixes the diagonal at zero.
- **Bounds are checked, not imposed.** GRAS cannot enforce general bounds while rescaling: a result that violates them throws an error ([Example 2](@ref 2-fixed-cells-an-exact-zero-diagonal-and-bounds)).

## [Rounding Safeguards](@id rounding-safeguards)

An exactly balanced line keeps the factor one. A sole free nonzero cell receives the residual target directly, and two opposite cells at zero net share one scaled geometric mean. Negative targets use the reciprocal factor so that opposite totals are treated alike. For subnormal cells or a stalled table, GRAS can resolve successive single-cell lines directly; this shortcut is accepted only if all signs and both sets of totals match exactly. Large sums and ratios use scaled arithmetic.

## [Pure GRAS](@id pure-gras)

`gras(seed, b_row, b_col)` balances a complete table without the first stage. `igras(; b_row, b_col, ival, impute = false)` does the same and returns an `IGRASResult`: `ival` must then be complete and finite (its zeros are structural), `bounds`, `ibounds` and an exact zero diagonal still apply, while `i`, `j`, solver keywords, hooks, `update` and a soft zero diagonal (`zero_diagonal = true`) are errors; `fit` and the other first-stage fields are `nothing`.

## [Fitted Table and Completed Data (`update`)](@id fitted-table-and-completed-data)

`x` is the balanced table and meets the totals. By default `data` is a copy of `x`. With `update = true`, `data` takes the observed (non-`NaN`) cells of the prior and the imputed cells of `x`; its totals then generally no longer hold ([Example 5](@ref 5-update-restoring-the-observed-cells)). The table passed to GRAS is always the full fit.
