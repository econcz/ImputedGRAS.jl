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

## [Formal Statement](@id formal-statement)

**Notation.** Let **A** = (*a*ᵢⱼ) ∈ ℝᵐˣⁿ be the seed, **u** ∈ ℝᵐ the row totals and **v** ∈ ℝⁿ the column totals, with Σᵢ *u*ᵢ = Σⱼ *v*ⱼ. A cell is *fixed* if its lower and upper bounds coincide, *l*ᵢⱼ = *h*ᵢⱼ = *c*ᵢⱼ (an exact zero diagonal sets *c*ᵢᵢ = 0); the remaining cells form the free set 𝓕. Split the free cells into their positive and negative parts, *p*ᵢⱼ = max(*a*ᵢⱼ, 0) and *n*ᵢⱼ = max(−*a*ᵢⱼ, 0), and write the residual targets as *ũ*ᵢ = *u*ᵢ − Σⱼ∉𝓕 *c*ᵢⱼ and *ṽ*ⱼ = *v*ⱼ − Σᵢ∉𝓕 *c*ᵢⱼ.

**Problem.** GRAS (Temurshoev, Miller and Bouwmeester, 2013) seeks row multipliers **r** > 0 and column multipliers **s** > 0 such that the table

*x*ᵢⱼ = *r*ᵢ *s*ⱼ *p*ᵢⱼ − *n*ᵢⱼ / (*r*ᵢ *s*ⱼ) for (*i*, *j*) ∈ 𝓕, *x*ᵢⱼ = *c*ᵢⱼ otherwise,

satisfies Σⱼ *x*ᵢⱼ = *u*ᵢ for every row and Σᵢ *x*ᵢⱼ = *v*ⱼ for every column. Its solution minimizes the information loss Σ |*a*ᵢⱼ| *z*ᵢⱼ ln(*z*ᵢⱼ / e) over the ratios *z*ᵢⱼ = *x*ᵢⱼ / *a*ᵢⱼ subject to the totals; consequently *x*ᵢⱼ = 0 whenever *a*ᵢⱼ = 0 and sign(*x*ᵢⱼ) = sign(*a*ᵢⱼ) for every free cell.

**Algorithm.** Starting from *P*⁽⁰⁾ = (*p*ᵢⱼ) and *N*⁽⁰⁾ = (*n*ᵢⱼ), sweep *k* = 1, 2, … consists of

1. a **row step**: for each row *i*, with *P*ᵢ = Σⱼ *p*ᵢⱼ and *N*ᵢ = Σⱼ *n*ᵢⱼ, the factor ρᵢ > 0 is the positive root of *P*ᵢ ρ − *N*ᵢ / ρ = *ũ*ᵢ,

   ρᵢ = (*ũ*ᵢ + √(*ũ*ᵢ² + 4 *P*ᵢ *N*ᵢ)) / (2 *P*ᵢ) if *P*ᵢ > 0, and ρᵢ = −*N*ᵢ / *ũ*ᵢ if *P*ᵢ = 0,

   and the cells are updated as *p*ᵢⱼ ← ρᵢ *p*ᵢⱼ and *n*ᵢⱼ ← *n*ᵢⱼ / ρᵢ;
2. a **column step**: the same with the column sums of the updated cells, the targets *ṽ*ⱼ and the factors σⱼ.

A row (column) is feasible only if its free cells can reach the residual target with their signs: *ũ*ᵢ > 0 requires *P*ᵢ > 0, *ũ*ᵢ < 0 requires *N*ᵢ > 0, and a line without free nonzero cells requires a zero residual target. Otherwise the problem is rejected before the first sweep.

**Stopping rule.** For each row define the gap *e*ᵢ = |Σⱼ *x*ᵢⱼ − *u*ᵢ| and the scale ωᵢ = max(1, |*u*ᵢ|, maxⱼ∈𝓕 |*x*ᵢⱼ|), and likewise for each column. The iterate is accepted when *e* ≤ τ ω holds for every row and every column, where τ is the tolerance. The test is made on the seed (sweep 0) and after every completed sweep, in unrounded double precision; the reported error is maxᵢ,ⱼ *e*/ω, and a run that has not met the test after the sweep limit *K* is an error. The returned table therefore satisfies |Σⱼ *x*ᵢⱼ − *u*ᵢ| ≤ τ ωᵢ and |Σᵢ *x*ᵢⱼ − *v*ⱼ| ≤ τ ωⱼ, not exact equality.

**Imputation.** With imputation, **A** is the fitted table **X̂** of one TMPinvi estimation: the allocation problem with the row and column totals as constraint rows and the observed cells of the prior as model rows, solved by the two-step CLSP estimator of Bolotov (2025). GRAS is then applied to the whole of **X̂**, observed and imputed cells alike.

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
- **Bounds are checked, not imposed.** GRAS cannot enforce general bounds while rescaling: a result that violates them throws an error ([Example 2](@ref 2-fixed-cells-an-exact-zero-diagonal-and-bounds)). With the arguments of version 2.0 they are imposed in [step 4](@ref the-four-steps).

## [Rounding Safeguards](@id rounding-safeguards)

An exactly balanced line keeps the factor one. A sole free nonzero cell receives the residual target directly, and two opposite cells at zero net share one scaled geometric mean. Negative targets use the reciprocal factor so that opposite totals are treated alike. For subnormal cells or a stalled table, GRAS can resolve successive single-cell lines directly; this shortcut is accepted only if all signs and both sets of totals match exactly. Large sums and ratios use scaled arithmetic. Values of the first stage of at most `1e-12` times its largest cell are rounding noise and are set to zero before the second stage, because their sign could otherwise decide whether a call is solved. A known cell that is itself that small is kept.

## [Pure GRAS](@id pure-gras)

`gras(seed, b_row, b_col)` balances a complete table without the first stage. `igras(; b_row, b_col, ival, impute = false)` does the same and returns an `IGRASResult`: `ival` must then be complete and finite (its zeros are structural), `bounds`, `ibounds` and an exact zero diagonal still apply, while `i`, `j`, solver keywords, hooks, `update` and a soft zero diagonal (`zero_diagonal = true`) are errors; `fit` and the other first-stage fields are `nothing`.

## [Fitted Table and Completed Data (`update`)](@id fitted-table-and-completed-data)

`x` is the balanced table and meets the totals. By default `data` is a copy of `x`. With `update = true`, `data` takes the observed (non-`NaN`) cells of the prior and the imputed cells of `x`; its totals then generally no longer hold ([Example 5](@ref 5-update-restoring-the-observed-cells)). The table passed to GRAS is always the full fit.

## [Relation to RAS and Iterative Proportional Fitting](@id relation-to-ras-and-iterative-proportional-fitting)

For a nonnegative seed, GRAS reduces to the classical RAS method of input–output analysis (Stone, 1961; Bacharach, 1970), which is the same algorithm as iterative proportional fitting (IPF) in statistics (Deming and Stephan, 1940) and as the Sinkhorn–Knopp scaling of matrices. Each row step then multiplies a row by the ratio of its target to its current sum, each column step does the same for a column, and the solution is the biproportional table **X** = diag(**r**) **A** diag(**s**). This solution is unique, and the iteration reaches it if and only if the grand totals agree and no block of zero cells makes the totals unattainable (Bacharach, 1965). It minimizes the Kullback–Leibler divergence from the seed subject to the totals, and it preserves every cross-product (odds) ratio *x*ᵢⱼ *x*ₖₗ / (*x*ᵢₗ *x*ₖⱼ) of the seed: the totals are imposed, while the interaction structure of the seed is retained ([Example 8](@ref 8-a-larger-table-occupational-mobility)).

Classical RAS fails for tables with negative entries, which occur in practice as changes in inventories, net taxes on products, subsidies, net exports and the balancing items of social accounting matrices. Junius and Oosterhaven (2003) generalized the method by treating the positive and negative parts of the table separately, and Temurshoev, Miller and Bouwmeester (2013) gave the closed-form multipliers and the information-loss objective used here. The algorithm is therefore applicable to signed tables, preserves the sign of every cell and coincides with RAS when no cell is negative.

iGRAS adds a first stage to this scheme. Classical RAS and GRAS require a complete seed; a missing cell is either set to zero, in which case it remains zero, or filled in by an ad hoc rule. iGRAS estimates the missing cells by TMPinvi from the totals and the observed cells, so that the seed is consistent with the available information before it is balanced.

## [Applications](@id applications)

Typical applications are the following:

- **Updating input–output tables and social accounting matrices.** A table for a base year is rebalanced to the row and column totals of a later year (pure GRAS), with the base-year structure serving as the seed. This is the standard use of RAS and GRAS in national accounting.
- **Completing partially observed tables.** Supply and use tables, regional input–output tables and bilateral trade matrices are often observed only in part. iGRAS imputes the unobserved cells from the totals and the observed cells and then balances the complete table.
- **Regionalization and disaggregation.** A national table, or a table at a coarser level of detail, provides the seed for a regional or more detailed table whose totals are known from other sources.
- **Contingency tables.** Two-way frequency tables are adjusted to known marginal distributions (raking, post-stratification), as in survey weighting; this is the IPF case without negative cells.

Pure GRAS is appropriate when a complete and trusted seed is available and only the totals have changed. The imputation stage is appropriate when cells are missing, or when a seed must be constructed from the totals and partial observations alone. In either case, the balanced table reproduces the totals; it is not a substitute for direct observation of the cells, and its quality depends on the quality of the seed.

