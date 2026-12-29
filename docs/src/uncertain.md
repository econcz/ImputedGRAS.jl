# [Uncertain Totals, Subtotals and Standard Errors](@id uncertain-totals-subtotals-and-standard-errors)

This section describes the additions of versions 2.0 and 2.1. They start only if one of the arguments `a_row`, `a_col`, `se_row`, `se_col`, `b_sub`, `se_sub`, `sub` or `history` is given, or with `conflict = "rescale"`; `reports`, `level` and `doubt` alone do not start them. All other calls run the code of version 1.0 and return the same tables up to rounding.

## [What Is New in Plain Terms](@id what-is-new-in-plain-terms)

- You have a table of an older year and want the table of a new year. The new row and column totals are themselves estimates: they contain errors, and the two sets of totals may not even have the same sum. You may also know the sum of a few cells (a *subtotal*), for example from a survey, and you may have tables of the years before.
- Version 1.0 needs exact totals. Version 2.0 takes totals and subtotals with their standard errors and finds one table that takes all of them into account: a figure with a small standard error counts for more than a figure with a large one.
- It works in four steps: it completes the older table, reconciles the new totals, updates the table by GRAS and combines the result with the subtotals.
- A subtotal that is far from all other information loses weight, so that a wrong figure does less harm.
- If a subtotal and the updated table are far apart, the numbers alone cannot show which of the two is wrong. The option `doubt` (version 2.1) then makes the standard errors larger and returns the probabilities of both explanations.
- The earlier tables show how much such tables change from one year to the next. With them, each cell, total and subtotal gets a standard error and an interval.
- Use the new arguments if your totals are uncertain or disagree, if you know subtotals, or if you want to know how uncertain the cells are. If your totals are exact and you know nothing else, leave them out.

[Example 9](@ref 9-uncertain-totals-that-disagree-and-one-subtotal) shows all of this for a small table.

## [The Four Steps](@id the-four-steps)

**Notation.** Tables are written as vectors of their cells, row by row: ``\mathbf{a}`` is the older table (`ival`) and ``\mathbf{x}`` the unknown new one. The matrix ``\mathbf{B}`` adds up the cells to the row and column totals, the matrix ``\mathbf{L}`` (`sub`) adds them up to the subtotals. A cell with a negative older value enters with its absolute value and with the opposite sign in ``\mathbf{B}`` and ``\mathbf{L}``; a zero cell stays zero and takes no part. ``{}^{\prime}`` is the transpose, ``{}^{+}`` the pseudoinverse, ``\operatorname{diag}(\cdot)`` a diagonal matrix and ``\lvert \cdot \rvert`` the absolute value of each cell. The symbols are independent of those in the [Formal Statement](@ref formal-statement).

**Step 1: complete the older table.** If cells of the older table are missing, they are estimated first, so that the table meets its own totals (`a_row`, `a_col`). GRAS updates the last earlier table to these totals; its cells are the start values ``q_e``. The estimates of the missing cells minimize ``\sum_e (z_e - q_e)^2 / \lvert q_e \rvert`` subject to the older totals, while the known cells and the signs of the last earlier table are kept. A missing cell that is alone in its row or column follows directly from the total. Without earlier tables or without older totals, TMPinvi fills in the missing cells as in version 1.0. The result is the complete older table ``\mathbf{z}`` (`x_seed`).

**Step 2: reconcile the new totals.** ``\mathbf{b}`` holds the reported totals (`b_row`, then `b_col`), ``s_k`` is the standard error of total ``k`` (`se_row`, `se_col`; 0 means exact) and ``\mathbf{S} = \operatorname{diag}(s_k^2)``.

- *Check.* ``d`` is the sum of the row totals minus the sum of the column totals. If ``d^2 / \sum_k s_k^2`` is larger than ``3.84 \; (= 1.96^2)``, the stated errors are too small for this gap. All ``s_k^2`` are then multiplied by this ratio (`factor`), and a note says so.
- *What the last two tables show.* ``\tau_1^2`` and ``\tau_2^2`` are the variances of the logarithmic growth of the row totals and of the column totals from the last earlier table to the older one, weighted by size (`tau` holds ``\tau_1`` and ``\tau_2``); only totals that are positive in both years count. ``\varphi = \sum_e (a_e - f_e)^2 / \sum_e \lvert f_e \rvert`` (`phi`) is the size of the update errors: ``\mathbf{f}`` is the GRAS update of the last earlier table to the older totals, and the sums run over the known cells.
- *Estimate.* ``\mathbf{w}`` is ``\lvert \mathbf{z} \rvert`` scaled to the mean of the two new grand totals, ``\mathbf{m} = \mathbf{B} \mathbf{w}``, ``\mathbf{H} = \mathbf{B} \operatorname{diag}(\mathbf{w}) \mathbf{B}^{\prime}``, ``\mathbf{T}`` is the diagonal matrix with ``\tau_1^2`` for rows and ``\tau_2^2`` for columns, ``\mathbf{V}_0 = \mathbf{H} \mathbf{T} \mathbf{H} + \varphi \mathbf{H}`` and ``\mathbf{Q} = (\mathbf{V}_0 + \mathbf{S})^{+}``. The common growth ``g`` and the reconciled totals ``\hat{\mathbf{b}}`` are

  ```math
  g = \frac{\mathbf{m}^{\prime} \mathbf{Q} \mathbf{b}}{\mathbf{m}^{\prime} \mathbf{Q} \mathbf{m}}, \qquad
  \hat{\mathbf{b}} = g \, \mathbf{m} + \mathbf{V}_0 \mathbf{Q} (\mathbf{b} - g \, \mathbf{m}).
  ```

  In words: the new totals are expected to be the older ones times a common growth factor, with deviations as large as those seen before. The estimate lies between this expectation and the reported totals; the smaller the standard error of a total, the closer it stays to its reported value.
- *Special cases.* Exact totals that agree are not changed. Exact totals that disagree are an error, unless `conflict = "rescale"` moves both grand totals to their mean. Without earlier tables nothing is known about growth (``\tau \to \infty``): the estimate then only closes the gap and spreads it over the totals in proportion to their variances.

**Step 3: update the table.** ``\mathbf{y} = \operatorname{GRAS}(\mathbf{z}, \hat{\mathbf{b}})``, with the balancing algorithm and the safeguards of version 1.0. Without subtotals and violated bounds this is the result.

**Step 4: combine the table with the subtotals.** ``\mathbf{c}`` holds the reported subtotals (`b_sub`), ``u_m`` is the standard error of subtotal ``m`` (`se_sub`) and ``\mathbf{U} = \operatorname{diag}(u_m^2)``. ``\mathbf{V}`` is the covariance matrix of the errors of ``\mathbf{y}``, if a cell of size ``\lvert y_e \rvert`` changes with the variance ``\varphi \lvert y_e \rvert``, the totals have the errors of step 2 and GRAS is replaced by its linear approximation. The final table is

```math
\mathbf{x} = \mathbf{y} + \mathbf{K} (\mathbf{c} - \mathbf{L} \mathbf{y}), \qquad
\mathbf{K} = \mathbf{V} \mathbf{L}^{\prime} (\mathbf{L} \mathbf{V} \mathbf{L}^{\prime} + \mathbf{U})^{+}.
```

- *Limits.* Every cell keeps its sign: ``\lvert x_e \rvert \geq 10^{-4} \lvert y_e \rvert``. Bounds given by the user are further limits. They are imposed here, while version 1.0 only checks them. If a limit is violated, the result is the closest table within all limits, with distances measured by the covariance matrix.
- `reports = "huber"` (default). ``e_m = c_m - (\mathbf{L} \mathbf{x})_m`` is the distance of subtotal ``m`` from the final table. Its variance ``u_m^2`` is replaced by ``u_m^2 \max(1, \lvert e_m \rvert / (1.345 \, u_m))``, the weights of Huber (1964). A subtotal within 1.345 standard errors counts as stated; one that is farther away loses weight, and its pull on the table no longer grows with the distance. The errors of the subtotals must be independent. Exact subtotals are met exactly.
- `reports = "gls"`. The stated standard errors are taken literally (generalized least squares).
- `reports = "bounded"` (version 2.1). As with `reports = "huber"`, but a subtotal that is more precise than the updated table has a smaller constant than 1.345: ``k_m = \min(1.345, \, 1.96 \, u_m \sqrt{p_m})``, where ``p_m`` is its diagonal element of ``\mathbf{P} = (\mathbf{L} \mathbf{V} \mathbf{L}^{\prime} + \mathbf{U})^{+}``. The pull of a single subtotal then grows only up to a distance of 1.96 joint standard errors of the report and the updated table. This limits the harm of a wrong figure with a very small standard error; a right one that shows a real change of the cells loses weight in the same way.
- *Subtotals that do not fit.* If ``\mathbf{d}^{\prime} \mathbf{P} \mathbf{d}`` is larger than ``3.84 \, r``, with ``\mathbf{d} = \mathbf{c} - \mathbf{L} \mathbf{y}`` and ``r`` independent subtotals, the subtotals contradict the updated table more than all standard errors allow. A note then names the subtotal with the largest distance in standard errors, given all other subtotals. It cannot tell whether a subtotal or a total is wrong, whether standard errors are too small, or whether the cells have really changed.

## [Standard Errors and Intervals](@id standard-errors-and-intervals)

- **Variance of a cell.** The error of an updated cell of size ``\lvert y \rvert`` has the variance ``a \lvert y \rvert + b \lvert y \rvert^2``: large cells have larger errors, but smaller ones relative to their size. One pair ``a, b \geq 0`` holds for all cells. It is fitted to up to three earlier updates: each known table is updated from the one before by GRAS with its true totals and compared with the truth.
- **Sources of error.** The variance of an estimate contains the error of this update, the error of the cells completed in step 1, and the errors of the totals and of the common growth. The subtotals then reduce it by the formulas of step 4.
- **Intervals.** `lower` and `upper` are the estimate ± 1.96 standard errors for `level` = 0.95. The interval of a cell ends at zero or at a bound if it would cross it, because the sign of the cell is known. The intervals of totals and subtotals are not cut.
- **No standard error.** A cell held at a limit has none (`NaN`). Without earlier tables, or if no earlier update can be judged, there are no standard errors at all; with fewer than three earlier updates a note says so. Structural zeros, fixed cells, exact totals and all cells and sums that exact figures determine have the standard error 0.
- **Two variance laws.** Step 4 takes its weights from ``\varphi \lvert y \rvert``, the standard errors use ``a \lvert y \rvert + b \lvert y \rvert^2``. More information never increases a standard error under `reports = "gls"` if both laws agree; otherwise small increases are possible. With `doubt` a subtotal that does not fit enlarges them on purpose.

## [Doubtful Subtotals](@id doubtful-subtotals)

If a subtotal is far from the updated table, one of the two figures is probably wrong, and one report alone does not show which one. The standard errors of step 4 do not cover this doubt. The option `doubt` (version 2.1) adds it to them. It is off by default.

- **Three explanations** are weighed for every sum with a subtotal: both figures are as good as their standard errors say; the report is wrong; the updated table is wrong there, because the cells have really changed. A wrong figure has one more error with the variance ``99 \, (v + u^2)``, where ``v`` is the variance of the updated sum in step 4 and ``u^2`` the variance of the report; a distance of ten standard errors between the two figures is then a usual one. The prior probability is 0.02 for a wrong report and 0.02 for a wrong sum of the table, as in a model of Taplin and Raftery (1994). You can set other values, for example if your reports are wrong more often. A report and its sum of the table are never taken as wrong at the same time; the stated values are the probabilities before this case is left out.
- **Gross errors.** If the two figures are more than ten standard errors apart, the possible error of the wrong one is as large as their distance. A subtotal in a wrong unit can still affect the assessment of other reports of the same sum.
- **Subtotals that say little.** If the standard error of a report is more than ten times that of the updated sum, the report can hardly show that the table is wrong. The prior odds of a wrong sum of the table are then smaller, and a subtotal that says almost nothing changes almost nothing. If such a subtotal is far from the table, it is more probably the wrong one of the two figures. A table also counts as that precise if the earlier tables hardly changed.
- **All subtotals together.** The explanations of all sums are judged together. Two reports of one sum can therefore support each other. Sums that exact totals and exact subtotals tie together count as one sum. At most 10 reports of one sum are allowed.
- **A gross error beside other reports of the same sum.** If a report has a gross error, its sum of the table counts as right, because the two are never taken as wrong at the same time. Other reports of this sum that are far from the table are then called wrong, too, even if they agree with each other. Correct or leave out the report with the gross error, and repeat the call.
- **Many subtotals.** Up to 1,594,323 combinations of explanations are all calculated; 13 sums with one report each have as many. Of more combinations the most probable ones are searched for. If they do not hold practically all of the probability, a note says that the probabilities are approximate. Such calls can take a minute or longer.
- **The table does not change.** It stays that of `reports`. The new variance of a cell or a sum is the variance of the average of all explanations plus the squared distance of this average from the table.
- **Two probabilities.** `p_report` is the probability that the report is wrong, `p_table` the probability that the updated table is wrong in this sum. A note names the subtotals for which the two add up to more than 50%.

**Example.** In the updated table a block of cells adds up to 400; the standard error of this sum in step 4 is 8.5. The reports of the sum have a stated standard error of 4. The table shows the results with `reports = "huber"`; `doubt` changes the standard error, but not the estimate.

| Report | Estimate | Standard error | With `doubt` | Report wrong | Table wrong |
|:---|---:|---:|---:|---:|---:|
| 410 | 408.2 | 3.9 | 4.0 | 0% | 0% |
| 420 | 416.4 | 3.9 | 4.7 | 2% | 2% |
| 430 | 424.2 | 4.0 | 12.5 | 20% | 20% |
| 440 | 424.2 | 6.1 | 21.7 | 49% | 49% |
| 500 | 424.2 | 9.4 | 56.6 | 50% | 50% |
| 440 and 440 | 436.0 | 2.8 | 5.0 | 0% and 0% | 97% |
| 440 and 400 | 404.4 | 3.6 | 5.8 | 100% and 0% | 0% |
| 440 and 360 | 400.0 | 6.7 | 14.5 | 96% and 96% | 0% |

- **Near the updated table** (410 and 420) the option changes little.
- **One report far from the table** (440 and 500). Both explanations are about equally probable, and the interval now contains both figures. Without `doubt` it goes from 412 to 436 for the report 440 and contains neither 400 nor 440.
- **A second report decides.** If both reports are 440, the table is wrong there with a probability of 97%. If the second report is 400, the first one is wrong. If the two are far from the table on opposite sides, both are probably wrong.

In a simulation with subtotals wrong by 50%, the 95% intervals of these sums contained the true sum in 83% of the cases (46% without `doubt`). If the cells had really changed by 50%, it was 82% (39%), and if nothing was unusual, 96% (94%). The option does not make the table more exact: it is a warning, and a person should look at the report.

## [Which Setting to Use](@id which-setting-to-use)

| Situation | Setting |
|:---|:---|
| Standard errors of the totals are known, at least roughly | Give `se_row` and `se_col` (one number for all rows or columns is enough) and, if you have earlier tables, `history`. |
| Only past revisions of a figure are known | The 90% quantile of the absolute revisions divided by 1.645 is a usable standard error. A revision is the distance between two editions and not from the truth, so this is a lower limit, and with few revisions it is uncertain. |
| A new total is not known | Give a rough value with a very large standard error. The total then follows from the other totals and, with `history`, from their common growth. |
| Some subtotals are doubtful | Keep `reports = "huber"`, the default. The final `weight` and the notes show which subtotals do not fit; `doubt` also corrects the standard errors. `reports = "bounded"` is a choice for precise subtotals if wrong reports are more likely than real changes of the cells. |
| All subtotals and their standard errors can be trusted | `reports = "gls"` takes them literally. If every subtotal lies within 1.345 standard errors of the table, both settings give the same result. |
| The totals disagree and no standard errors are known | `conflict = "rescale"` moves both grand totals to their mean. This is a convention, not an estimate. If one set of totals is better than the other, rough standard errors say so. |
| There are no earlier tables | Totals with standard errors are still reconciled, but there are no standard errors of the results. Subtotals with standard errors need at least one earlier table; without it they are an error. |
| Cells of the older table are missing | Give its own totals (`a_row`, `a_col`) and `history`. The missing cells are then completed by least squares, and their error is part of the standard errors. Otherwise TMPinvi fills them in as in version 1.0, without standard errors. |
| The totals are exact, agree, and nothing else is known | Leave the new arguments out: this is version 1.0. With a complete older table, `history` alone adds standard errors to the result of pure GRAS. |

## [Rules in Detail](@id rules-in-detail)

The four steps leave some details open. All five packages follow the same rules:

- **Growth of the totals.** The growth of a row or column is the logarithm of a ratio: its older total divided by its total in the last earlier table. Only rows and columns whose two totals are positive count. ``\tau_1^2`` is the variance of the growth of the rows and ``\tau_2^2`` that of the columns, both weighted by the totals of the last earlier table.
- **Smallest update errors.** ``\varphi`` is at least `1e-8` times the mean size of the nonzero cells of ``\mathbf{f}``. This limit matters only if the last earlier table predicts the older one almost without error; a note then says so.
- **Older table without known cells.** If only the totals of the older table are known, ``\varphi`` comes from the latest update between two earlier tables. With only one earlier table it is unknown. Then subtotals with standard errors stop the call with an error, and so do subtotals or bounds that change cells if the totals are uncertain.
- **Fit of the variance law.** The errors of each update are measured in units of the mean size of its nonzero cells. ``\rho_e`` is the size of the updated cell in these units, and ``h_e`` is its leverage: the share of its error variance that the true totals remove. The variance of an error is taken as ``\sigma^2 [(1 - \kappa) \rho_e + \kappa \rho_e^2] (1 - h_e)``. For each ``\kappa = 0, 0.05, 0.1, \ldots, 1``, ``\sigma^2`` is the mean of the squared standardized errors. The ``\kappa`` with the largest normal likelihood is used, and the smallest one if several are equally good. This is a working likelihood: it treats the errors of the cells as independent, although the totals connect them. Then ``a`` is ``\sigma^2 (1 - \kappa)`` times the mean size of the nonzero cells of ``\mathbf{y}``, and ``b`` is ``\sigma^2 \kappa``.
- **Cells that do not count in this fit.** Cells that were completed in step 1 are left out, and so are cells that fill their row and their column almost alone (``1 - h_e`` below `1e-8`), because the totals determine them. An earlier table that GRAS cannot update to the next one is left out, too; a note says so.
- **Missing cells that were zero.** A missing cell that is zero in the last earlier table counts as positive. Its start value ``q_e`` is small: `1e-4` times its row total times its column total, divided by the grand total (absolute values of the older totals). If you know that the cell is negative, supply an estimate of it.
- **Separate parts of the table.** Zeros can divide a table into parts that share no row and no column. In each part, the row totals and the column totals must have the same sum. The gap is therefore closed in every part on its own, in proportion to the variances ``s_k^2`` of its totals. The ratio that is compared with 3.84 uses all totals.
- **Smallest size of a cell.** A positive cell of ``\mathbf{x}`` is at least ``10^{-4} \lvert y_e \rvert`` or 1% of its upper bound, whichever is smaller. For a negative cell, the lower bound takes the place of the upper one.
- **Cells at a limit.** A cell counts as held at a limit if its distance from the limit is at most `1e-6` of its size.
- **Bounds and exact figures.** Exact totals and subtotals can leave a cell only one value. If this value misses a bound by no more than the rounding of the totals (ten times the tolerance of GRAS), the cell is set to the bound; otherwise the call stops with an error.
- **Subtotals that do not fit.** The number ``r`` in the limit ``3.84 \, r`` of step 4 is the rank of ``\mathbf{P}``; exact subtotals count, too. The note names the subtotal with the largest ``\lvert (\mathbf{P} \mathbf{d})_m \rvert / \sqrt{p_m}``: its distance, in standard errors, from what the updated table and the other subtotals say about it. If ``\varphi`` is unknown, there is no such note.
- **Doubt.** Subtotals with standard errors that add up the same cells, or sums that the exact figures tie together, are reports of one sum. ``u^2`` is then the harmonic mean of their variances, and at most 10 such reports are possible. A report and the sum of the table are not taken as wrong at the same time. If the exact figures determine a sum, only its reports can be wrong. If the squared distance ``d_m^2`` of a report from the updated sum is larger than ``100 \, (v + u_m^2)``, the excess is added to the variance of its additional error; for the sum of the table, the largest excess of its reports counts. If ``u^2`` is larger than ``100 \, v``, the prior odds of a wrong sum of the table are multiplied by ``(100 \, v / u^2)^2``. A standard error counts in this calculation as at least one millionth of the standard error of the updated sum and one millionth of the distance.
- **Combinations of explanations.** Up to 1,594,323 combinations are all weighed. If there are more than 177,147, the averages usually include at most the 177,147 most probable ones. Combinations with less than about `2e-9` of the largest probability are then left out. Ties at the largest probability are kept, even if they exceed the limit. If there are more than 1,594,323 combinations and at most 50 figures can be wrong, a search starts from the combination without a wrong figure and follows good combinations, again up to 1,594,323 of them. If more than 50 figures can be wrong, or if the search loses more than 0.001 of the probability, the sums are divided into groups with at most 1,594,323 combinations each. Sums that influence each other stay in one group if there is room. A note says that the probabilities are approximate if more than 0.001 is still lost or if sums of different groups influence each other.
- **Units and stated standard errors.** Give the table, the totals, the subtotals and their standard errors in the same unit. A standard error is 0 (exact) or between `1e-100` and `1e100`, because its square is needed. The absolute value of a reported subtotal cannot exceed `1e200`.
- **Rounding.** Whether a very small number is only rounding noise is judged by the size of its own cell, row or column, not by the largest number of the table. Errors that differ by many orders of size are kept apart in the calculation, so that very precise figures keep their weight. A standard error below about one millionth of its cell or total can be reported as 0.

## [Monte Carlo Comparison](@id monte-carlo-comparison)

### Monte Carlo comparison of iGRAS 1.0 to 2.3

The comparison covers 10,240 simulated tables, with 11 sets of reports on each table. For draw *j* the seed in R was 62000000 + *j*. The results for 1.0 and 2.0 come from the original run. The later methods were run on the same inputs in R. The 2.1 and 2.2 rows use the corresponding calculations from those versions.

The first three tables are complete. In the fourth, 10% or 30% of the cells are missing. The fifth table is estimated from these four tables and its reported totals and subtotals. The tables have 12 or 30 rows and 12 columns. Half of the draws allow negative cells. Zeros and signs do not change. The random disturbances in the reports are independent. The subtotals cover 25% or 60% of the blocks of 3 × 3 cells. The stated standard errors of the totals are 0.2% or 2% for small errors and 1% or 10% for large errors. Those of the subtotals are 5%. Each percentage refers to the reported sum of absolute cell values, so a figure that is too low can look too precise. In cases 3 and 5 the standard deviation of the log error is three times the stated rate. Case 4 adds 50% to one reported gross total. Case 6 raises or lowers about 30% of the reported gross subtotals by 50%, with at least one such change per table. In a signed table the error in the gross sum is added to the true net amount. Thus a 50% error in the gross amount need not correspond to a 50% error in the net amount.

- **1.0 (CLSP-PI + pure GRAS).** In one call the missing cells are filled in from the new totals, rescaled to a common sum. This version cannot use the older totals in the same call and does not use subtotals.
- **2.0 and 2.1.** Both use the totals of the fourth table in completing it. The Huber and GLS estimates of 2.0 are the original benchmarks. The bounded option of 2.1 limits the influence of a discrepant subtotal more strongly. All three options remain available in `igras` in version 2.3. Huber is the default. Use `gls` for the GLS calculation of 2.0 and `bounded` for the bounded calculation of 2.1.
- **2.2.** The scalable Bayesian calculation uses a single historical regime and takes the stated standard errors as given. The prior probabilities of a structural change and of an additional source error are both zero. This specification avoids estimating a separate error state for each of the many independent reports.
- **2.3.** Steps 1 to 3 of iGRAS complete the fourth table and give working totals for the fifth. The dynamic calculation treats the imputed cells as observed and the working totals as exact. Based on these figures, the first three tables and the reported subtotals, it minimizes posterior expected WAPE. Exact totals are used as reported. No subtotal enters the calculation of the working totals.

**Which method to use.** Use Huber (the default) if the accuracy of the subtotals is uncertain. Use GLS if their stated standard errors are reliable, and bounded weights if large reporting errors are likely. Use the Bayesian method for prior information or dependent reports. Use the dynamic method to compare plausible changes over time or to select a further measurement, given complete past tables and exact current totals.

Of 112,640 Bayesian fits in version 2.2, 26 stopped. A separate check of these 26 inputs in version 2.3 gave 20 estimates. In six cases the bounds left too little probability for the approximation. The figures below retain the original results.

**Mean WAPE in percent (lower is better)**

| Case | 1.0 (CLSP-PI + pure GRAS) | 2.0 Huber | 2.0 GLS | 2.1 Huber | 2.1 bounded | 2.2 Bayes | 2.3 dynamic |
|:---|---:|---:|---:|---:|---:|---:|---:|
| 1. Small errors as stated | 32.59 | 8.63 | 8.60 | 8.63 | 8.64 | 9.75 | 9.41 |
| 2. Large errors as stated | 34.80 | 9.96 | 9.95 | 9.96 | 9.97 | 12.51 | 11.06 |
| 3. Threefold error scale for totals | 39.99 | 11.18 | 11.10 | 11.18 | 11.20 | 11.97 | 12.62 |
| 4. One total raised by 50% | 36.59 | 10.96 | 10.94 | 10.96 | 10.97 | 12.72 | 12.10 |
| 5. Threefold error scale for subtotals | 33.70 | 10.00 | 10.28 | 10.00 | 9.93 | 11.73 | 10.55 |
| 6. 30% of subtotals shifted by 50% | 33.69 | 10.50 | 12.86 | 10.50 | 9.93 | 13.53 | 10.30 |
| 7. Exact totals | 32.48 | 8.45 | 8.41 | 8.45 | 8.46 | 8.54 | 9.24 |

Weighted absolute percentage error (WAPE) is the sum of the absolute cell errors in percent of the sum of the absolute true cell values. Each draw has the same weight within its setting, and each of the 64 settings has the same weight. Cases 3 to 6 average the two error levels within a draw and require both fits. Mean WAPE is calculated on the draws solved by all the methods in each case. The numbers of common draws in cases 1 to 7 are 10,239, 10,239, 10,239, 10,230, 10,239, 10,234, 10,239.

GLS gave the lowest mean WAPE in cases 1 to 4 and 7. The bounded method gave the lowest mean in cases 5 and 6, where the errors in the subtotals were larger than stated. In case 6 the reduction relative to 2.0 Huber was 0.569 percentage points for the bounded method and 0.197 for the dynamic method. In the other six cases the dynamic estimate had a higher mean WAPE than 2.0 Huber. The Huber estimates of 2.0 and 2.1 agreed to rounding. The nominal 95% intervals of the dynamic method covered 11.4% to 13.7% of the nonzero true values. They describe uncertainty among the candidate tables with the working totals held fixed.

**Difference from 2.0 Huber in percentage points (Monte Carlo standard error in parentheses)**

| Case | 1.0 (CLSP-PI + pure GRAS) | 2.0 GLS | 2.1 Huber | 2.1 bounded | 2.2 Bayes | 2.3 dynamic |
|:---|---:|---:|---:|---:|---:|---:|
| 1. Small errors as stated | +23.956 (0.108) | -0.030 (0.001) | 0.000 (0.000) | +0.006 (0.001) | +1.116 (0.016) | +0.782 (0.011) |
| 2. Large errors as stated | +24.837 (0.109) | -0.019 (0.001) | 0.000 (0.000) | +0.006 (0.001) | +2.549 (0.026) | +1.094 (0.014) |
| 3. Threefold error scale for totals | +28.804 (0.116) | -0.082 (0.002) | 0.000 (0.000) | +0.025 (0.001) | +0.790 (0.021) | +1.441 (0.014) |
| 4. One total raised by 50% | +25.637 (0.118) | -0.026 (0.003) | 0.000 (0.000) | +0.004 (0.001) | +1.753 (0.024) | +1.138 (0.015) |
| 5. Threefold error scale for subtotals | +23.696 (0.108) | +0.286 (0.005) | 0.000 (0.000) | -0.071 (0.002) | +1.732 (0.020) | +0.550 (0.016) |
| 6. 30% of subtotals shifted by 50% | +23.192 (0.109) | +2.358 (0.022) | 0.000 (0.000) | -0.569 (0.007) | +3.031 (0.024) | -0.197 (0.016) |
| 7. Exact totals | +24.031 (0.108) | -0.035 (0.001) | 0.000 (0.000) | +0.006 (0.001) | +0.089 (0.005) | +0.789 (0.011) |

Each difference uses the draws solved by both methods. A negative value favors the method in the heading. A difference within two Monte Carlo standard errors of zero counts as a tie, using the unrounded values. Rounding can hide small differences. The paired and common samples can differ.

**Solved draws, signs and computing time**

| iGRAS | Solved, % | Wrong signs | 12 × 12, s | 30 × 12, s |
|:---|---:|---:|---:|---:|
| 1.0 | 100 | 14.27 | 0.0775 | 0.819 |
| 2.0 Huber | 100 | 0.00 | 0.0469 | 0.0915 |
| 2.0 GLS | 100 | 0.00 | 0.0481 | 0.0897 |
| 2.1 Huber | 100 | 0.00 | 0.0183 | 0.0312 |
| 2.1 bounded | 100 | 0.00 | 0.0177 | 0.031 |
| 2.2 Bayes | 99.90 | 0.00 | 0.0219 | 0.0403 |
| 2.3 dynamic | 100 | 0.00 | 0.037 | 0.0475 |

Solved draws: lowest percentage in the seven cases. Wrong signs: mean number per table over the seven cases in draws with negative cells. Seconds: median per table on one core over the first 64 draws, including the preparation of the inputs for the dynamic estimate. The times for 1.0 and 2.0 are from the original run. Computer load can differ between runs.

**Coverage and width of the intervals, in percent**

| Case | 2.0 Huber | 2.0 GLS | 2.1 Huber | 2.1 bounded | 2.2 Bayes | 2.3 dynamic |
|:---|---:|---:|---:|---:|---:|---:|
| 1. Small errors as stated | 95.4 / 47.4 | 95.4 / 47.3 | 95.4 / 47.1 | 95.4 / 47.1 | 86.5 / 37.9 | 11.9 / 2.7 |
| 2. Large errors as stated | 95.3 / 53.8 | 95.3 / 53.8 | 95.3 / 53.5 | 95.3 / 53.5 | 84.6 / 40.2 | 11.6 / 2.8 |
| 3. Threefold error scale for totals | 93.2 / 53.5 | 93.2 / 53.4 | 93.2 / 53.2 | 93.2 / 53.2 | 84.3 / 38.9 | 11.4 / 3.0 |
| 4. One total raised by 50% | 94.1 / 54.1 | 94.0 / 54.0 | 94.1 / 53.7 | 94.1 / 53.8 | 83.5 / 39.0 | 11.6 / 3.0 |
| 5. Threefold error scale for subtotals | 94.5 / 50.8 | 94.0 / 50.5 | 94.5 / 50.5 | 94.7 / 50.6 | 84.7 / 39.0 | 13.7 / 3.6 |
| 6. 30% of subtotals shifted by 50% | 93.4 / 51.0 | 89.8 / 50.5 | 93.4 / 50.6 | 94.6 / 50.8 | 81.9 / 38.8 | 12.9 / 3.2 |
| 7. Exact totals | 95.3 / 46.4 | 95.3 / 46.4 | 95.3 / 46.1 | 95.3 / 46.1 | 88.0 / 38.0 | 11.9 / 2.7 |

The first figure is the percentage of nonzero true cells covered by the available nominal 95% intervals. The second is the sum of their widths in percent of the sum of the absolute true values. Each method uses its solved draws. The largest mean percentage of nonzero cells without an interval was 0.107%. Version 1.0 gives no intervals. The original 2.0 results use uncut normal intervals. In the dynamic method the limits are quantiles over at most three candidate tables. The limits coincided for 36.4%, 35.9%, 35.1%, 36.0%, 32.6%, 33.2%, 36.8% of the available intervals in cases 1 to 7, respectively. These intervals of zero width count as available.

**Comparison with entropy and other methods. Mean WAPE in percent**

The seven cases are the same as above. Each case now includes only the draws solved by all 14 methods. This accounts for small differences from the preceding means. The last seven methods start from the older table completed by iGRAS 2.0. Generalized cross-entropy and MKRAS do not use the subtotals. MR-GRAS takes them as exact. Entropy with a weight estimated from the last update was devised for this comparison.

| Method | (1) | (2) | (3) | (4) | (5) | (6) | (7) | Mean |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| iGRAS 1.0 | 32.585 | 34.798 | 39.972 | 36.582 | 33.688 | 33.689 | 32.481 | 34.828 |
| iGRAS 2.0 Huber | 8.632 | 9.965 | 11.181 | 10.965 | 9.999 | 10.500 | 8.450 | 9.956 |
| iGRAS 2.0 GLS | 8.602 | 9.946 | 11.099 | 10.939 | 10.285 | 12.856 | 8.416 | 10.306 |
| iGRAS 2.1 Huber | 8.632 | 9.965 | 11.181 | 10.965 | 9.999 | 10.500 | 8.450 | 9.956 |
| iGRAS 2.1 bounded | 8.639 | 9.971 | 11.206 | 10.969 | 9.927 | 9.932 | 8.457 | 9.871 |
| iGRAS 2.2 Bayes | 9.747 | 12.511 | 11.969 | 12.717 | 11.730 | 13.529 | 8.540 | 11.535 |
| iGRAS 2.3 dynamic | 9.414 | 11.058 | 12.621 | 12.101 | 10.548 | 10.304 | 9.240 | 10.755 |
| GLS balancing | 9.369 | 11.824 | 11.724 | 12.338 | 11.235 | 13.130 | 8.645 | 11.181 |
| Entropy, three points | 9.899 | 13.337 | 18.879 | 15.384 | 17.062 | 23.727 | 9.667 | 15.422 |
| Entropy, learned weight | 9.221 | 11.772 | 11.609 | 12.263 | 11.135 | 13.016 | 8.428 | 11.063 |
| Generalized cross-entropy | 11.060 | 14.694 | 20.525 | 16.024 | 12.877 | 12.877 | 10.811 | 14.124 |
| KRAS | 9.843 | 13.779 | 19.715 | 15.666 | 17.079 | 23.873 | 9.556 | 15.644 |
| MKRAS | 9.027 | 12.197 | 17.381 | 13.310 | 10.611 | 10.610 | 8.815 | 11.707 |
| MR-GRAS | 9.477 | 12.618 | 17.911 | 13.787 | 12.282 | 15.074 | 9.280 | 12.918 |
| Draws | 10,235 | 10,227 | 10,210 | 10,220 | 10,223 | 10,213 | 10,229 |  |

The last column gives the seven cases equal weight. The lowest mean was 9.871% for iGRAS with the bounded option. Among the seven methods outside iGRAS the lowest mean was 11.063% for entropy with the estimated weight. The relative frequency of errors in the subtotals matters for this ranking.

As a check, we used only the 10,160 draws solved by all 14 methods in all seven cases. Relative to entropy with the estimated weight, the reduction in mean WAPE was 1.191 percentage points for the bounded option and 0.308 for the dynamic method. The paired Monte Carlo standard errors were 0.015 and 0.017 percentage points, respectively.

In cases 2, 4, 5 and 6 the dynamic estimate had a lower mean WAPE than each of the seven methods outside iGRAS. In cases 1, 3 and 7 entropy with the estimated weight was more accurate than the dynamic estimate. With exact totals, its mean WAPE was 8.428%, compared with 8.416% for iGRAS 2.0 GLS.

**Choice of weights for subtotals.** With correctly stated subtotal errors (cases 1 to 4 and 7), GLS gave the lowest mean WAPE. On the 10,160 common draws its average advantage over Huber in those five cases was 0.038 percentage points. In cases 5 and 6 its mean WAPE exceeded that of Huber by 1.32 percentage points on average. Use GLS when the reported precision of the subtotals is reliable. Consider the bounded option if large reporting errors are likely.

The results concern these simulated tables. The design does not test changes in the signs of cells, overlapping reports or errors shared by several sources.

### Original comparison of iGRAS 2.0 with other methods

How far are the estimated tables from the true ones if iGRAS 2.0, iGRAS 1.0 (CLSP-PI + pure GRAS) and other methods get the same information? The following simulation is a test for users, not a proof: its tables are simulated, and the results need not hold for a given real table. The design, the cases and the rule for ties were fixed before the final run; the number of draws was fixed during it, before any mean or difference was looked at.

- **Tables.** Every draw has five tables that follow each other in time: three earlier ones, the older one, in which 10% or 30% of the cells are missing, and the new one, which is to be estimated. They have 12 × 12 or 30 × 12 cells. About 15% of the cells are zero, and in half of the draws about 15% of the others are negative. From one table to the next every cell grows by 5%, times a random factor of its row and one of its column. The spread of these factors ranges from none to large, so that the mean growth is 5% to 12%. The cells also change at random: in half of the draws with a variance proportional to the cell, as iGRAS assumes in steps 2 and 4, in the other half with heavier tails.
- **Reported figures.** The totals of the new table and the sums of 25% or 60% of its blocks of 3 × 3 cells (the subtotals) are reported with random errors. The size of a figure is the sum of the absolute values of its cells. The stated standard errors of the totals are 0.2% or 2% (small errors) or 1% or 10% (large errors) of the reported size, those of the subtotals 5%. The reported size contains the error, as if an office states the error in percent of its own figure; a figure that is too low therefore looks more precise than it is.
- **Cases.** (1) The errors are as stated and small; (2) they are as stated and large; (3) the errors of all totals are 3 times larger than stated; (4) one total is too high by 50% of its size; (5) the errors of the subtotals are 3 times larger than stated; (6) 30% of the subtotals are too high or too low by 50% of their size; (7) the totals are exact. Cases 3 to 6 are the mean of small and large errors.
- **Measure.** WAPE, the sum of the absolute errors of all cells in percent of the sum of the absolute true values. Lower is better.
- **iGRAS 1.0 (CLSP-PI + pure GRAS).** Convex least squares programming with prior information (CLSP-PI) fills in the missing cells, and pure GRAS balances the completed table. It is used in one call: the missing cells are filled in from the new totals, because version 1.0 has no argument for the totals of the older table; their signs are taken from the last earlier table. Its use in two calls, first to complete the older table to its own totals and then to update it by pure GRAS, is not in the tables.
- **Other methods.** GLS balancing (Stone, Champernowne and Meade, 1942; Byron, 1978; van der Ploeg, 1984); entropy with errors in the totals and three support points (Golan, Judge and Robinson, 1994; Robinson, Cattaneo and El-Said, 2001), applied to the cells instead of the column coefficients; entropy with a quadratic cost of the errors and a weight learned from the last update, which is a variant made for this comparison and not a published method; generalized cross-entropy (Fernandez-Vazquez, 2026); KRAS (Lenzen, Gallego and Wood, 2009); MKRAS (de la Torre Cuevas, Pereira López and López Iglesias, 2024); MR-GRAS (Temursho, Oosterhaven and Cardenete, 2021).
- **Information.** Every method gets the same figures, as far as it can use them. iGRAS 1.0, generalized cross-entropy and MKRAS do not use subtotals, and MR-GRAS takes them as exact; these four methods need totals with equal sums and get them rescaled to their mean. The papers of the other methods do not say how to fill in missing cells, so these methods start from the older table completed by step 1 of iGRAS 2.0; the comparison with them is one of steps 2 to 4 only. GLS balancing and entropy with a learned weight also get the ``\varphi`` of step 2, but not the variances of the growth. Choices that were open for another method were made by a pilot in its favor. iGRAS runs with its defaults, with two exceptions: GRAS may use up to 20,000 sweeps, and the first stage of iGRAS 1.0 uses the solver CLARABEL, which gives the same tables as the default solver in much less time.
- **What the design leaves out.** Zeros and signs stay the same, the earlier tables are complete and equally spaced, cells are missing at random, and the reporting errors are independent of each other. There are no overlapping subtotals, no bounds, no revisions that concern several figures at once, and no tables larger than 30 × 12 or with very many zeros. For such data the results say nothing.

**Table 1. Mean WAPE in percent (lower is better)**

| Case | iGRAS 2.0, huber | iGRAS 2.0, gls | iGRAS 1.0 (CLSP-PI + pure GRAS) | GLS balancing | Entropy, three points | Entropy, learned weight | Generalized cross-entropy | KRAS | MKRAS | MR-GRAS |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1. Errors as stated, small | 8.63 | **8.60** | 32.58 | 9.37 | 9.90 | 9.22 | 11.06 | 9.84 | 9.03 | 9.48 |
| 2. Errors as stated, large | 9.96 | **9.95** | 34.80 | 11.82 | 13.34 | 11.77 | 14.69 | 13.78 | 12.20 | 12.62 |
| 3. All totals 3 times worse than stated | 11.18 | **11.10** | 39.97 | 11.72 | 18.88 | 11.61 | 20.52 | 19.72 | 17.38 | 17.91 |
| 4. One total 50% too high | 10.97 | **10.94** | 36.60 | 12.35 | 15.41 | 12.27 | 16.04 | 15.69 | 13.32 | 13.80 |
| 5. Subtotals 3 times worse than stated | 10.00 | 10.29 | 33.69 | 11.23 | 17.06 | 11.13 | 12.88 | 17.08 | 10.61 | 12.28 |
| 6. 30% of subtotals wrong by 50% | 10.50 | 12.86 | 33.69 | 13.13 | 23.73 | 13.02 | 12.88 | 23.87 | 10.61 | 15.08 |
| 7. Exact totals | 8.45 | **8.42** | 32.48 | 8.65 | 9.67 | **8.43** | 10.81 | 9.56 | 8.82 | 9.28 |
| Draws solved, % (lowest of the cases) | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 99.9 | 100 | 99.7 |
| Cells with a wrong sign, per table | 0 | 0 | 14.27 | 0.16 | 0 | 0 | 0.04 | 0 | 0 | 0 |
| Seconds per table, 12 × 12 | 0.047 | 0.048 | 0.078 | 0.00021 | 0.00084 | 0.00062 | 0.00061 | 0.0026 | 0.00056 | 0.0064 |
| Seconds per table, 30 × 12 | 0.092 | 0.090 | 0.82 | 0.00052 | 0.0022 | 0.0016 | 0.0014 | 0.0027 | 0.00059 | 0.010 |

*Note.* Mean WAPE over the draws that all methods solved; lower is better. `=` marks a tie (the difference from iGRAS 2.0 with `reports = "huber"` is within 2 Monte Carlo standard errors), **bold type** a method that is more accurate than iGRAS 2.0 with `reports = "huber"`. Wrong signs are counted in the tables with negative cells. Seconds: median on one core (Apple M5 Max); for iGRAS 2.0 they include the completion of the older table and the learning from the earlier ones, for the methods after iGRAS 1.0 they do not. Design: a new table is estimated from an older table with missing cells, three earlier tables, and totals and subtotals with errors; 10,240 draws, seed 62000000, December 26, 2026, rigras 2.0.0 on R 4.5.3. Results on simulated tables need not hold for a given real table.

**Table 2. Difference in WAPE from iGRAS 2.0, huber (standard error)**

| Case | iGRAS 2.0, gls | iGRAS 1.0 (CLSP-PI + pure GRAS) | GLS balancing | Entropy, three points | Entropy, learned weight | Generalized cross-entropy | KRAS | MKRAS | MR-GRAS |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1. Errors as stated, small | −0.030 (0.001) | 23.96 (0.11) | 0.74 (0.01) | 1.27 (0.02) | 0.59 (0.01) | 2.43 (0.02) | 1.21 (0.02) | 0.394 (0.005) | 0.85 (0.01) |
| 2. Errors as stated, large | −0.019 (0.001) | 24.84 (0.11) | 1.86 (0.02) | 3.37 (0.03) | 1.81 (0.02) | 4.73 (0.03) | 3.82 (0.04) | 2.23 (0.02) | 2.65 (0.02) |
| 3. All totals 3 times worse than stated | −0.082 (0.002) | 28.80 (0.12) | 0.54 (0.02) | 7.70 (0.05) | 0.43 (0.02) | 9.35 (0.05) | 8.54 (0.06) | 6.21 (0.04) | 6.73 (0.04) |
| 4. One total 50% too high | −0.026 (0.003) | 25.64 (0.12) | 1.38 (0.02) | 4.44 (0.05) | 1.31 (0.02) | 5.07 (0.04) | 4.72 (0.06) | 2.35 (0.03) | 2.83 (0.03) |
| 5. Subtotals 3 times worse than stated | 0.286 (0.005) | 23.70 (0.11) | 1.24 (0.02) | 7.07 (0.06) | 1.14 (0.02) | 2.88 (0.02) | 7.08 (0.06) | 0.61 (0.01) | 2.28 (0.02) |
| 6. 30% of subtotals wrong by 50% | 2.36 (0.02) | 23.19 (0.11) | 2.63 (0.02) | 13.22 (0.11) | 2.52 (0.02) | 2.38 (0.02) | 13.37 (0.11) | 0.11 (0.01) | 4.57 (0.03) |
| 7. Exact totals | −0.035 (0.001) | 24.03 (0.11) | 0.195 (0.010) | 1.22 (0.02) | −0.022 (0.009) | 2.36 (0.02) | 1.11 (0.02) | 0.365 (0.005) | 0.83 (0.01) |

*Note.* Percentage points. A positive value means that iGRAS 2.0 with `reports = "huber"` is more accurate. The differences are paired: they use the draws that both methods solved, so they can deviate slightly from the differences of the means in Table 1. In parentheses: the Monte Carlo standard error.

**Table 3. Coverage of the nominal 95% intervals in percent (width)**

| Case | iGRAS 2.0, huber | iGRAS 2.0, gls | GLS balancing | Generalized cross-entropy |
|:---|---:|---:|---:|---:|
| 1. Errors as stated, small | 95.4 (47.4) | 95.4 (47.3) | 90.3 (41.2) | 98.5 (4329) |
| 2. Errors as stated, large | 95.3 (53.8) | 95.3 (53.8) | 88.5 (43.4) | 98.5 (4337) |
| 3. All totals 3 times worse than stated | 93.2 (53.5) | 93.2 (53.4) | 88.0 (42.3) | 98.4 (4442) |
| 4. One total 50% too high | 94.1 (54.1) | 94.0 (54.0) | 87.5 (42.7) | 98.4 (4494) |
| 5. Subtotals 3 times worse than stated | 94.5 (50.8) | 94.0 (50.5) | 88.6 (42.3) | 98.5 (4333) |
| 6. 30% of subtotals wrong by 50% | 93.4 (51.0) | 89.8 (50.5) | 85.8 (42.3) | 98.5 (4333) |
| 7. Exact totals | 95.3 (46.4) | 95.3 (46.4) | 90.8 (40.4) | 98.5 (4329) |

*Note.* Coverage: share of the cells that lie inside their interval, among the cells that are not zero and have an interval. In parentheses: the sum of the widths in percent of the sum of the absolute true values. The intervals of generalized cross-entropy follow from Chebyshev's inequality, as in its paper, and become wider with the range of its support points. This range was chosen in every draw as the one that predicts the older table best; in 21% of the draws it was the widest one, 25 times the value of the cell on both sides, as in the application of that paper. These draws make the mean width so large.

What the tables show:

- **Accuracy.** In this simulation iGRAS 2.0 with `reports = "huber"` has the lower WAPE in 55 of the 56 comparisons with other methods (8 methods, 7 cases). The other method is more accurate in 1 of them, and there are no ties.
- **Where another method is more accurate** (difference in percentage points). In case 7 entropy with a learned weight (by 0.022).
- **Parts of the design.** The means can hide losses. If the draws are split by one setting at a time (growth rates, number of rows, negative cells, share of missing cells, kind of change, share of blocks with a subtotal: 14 parts), another method is more accurate than iGRAS 2.0 with `reports = "huber"` in 17 of the 784 comparisons, and 11 are ties. The largest difference of each method in each case: if all rows and columns grow at the same rate, in case 1 GLS balancing (by 0.030) and entropy with a learned weight (by 0.046), in case 7 GLS balancing (by 0.075), entropy with a learned weight (by 0.096) and generalized cross-entropy (by 0.05); if the growth rates differ little, in case 3 entropy with a learned weight (by 0.08); if the growth rates differ most, in case 6 MKRAS (by 0.57). If cases 3 to 6 are split into small and large errors of the totals, another method is more accurate in 2 of the 64 comparisons: with small errors, in case 5 MKRAS (by 0.069), in case 6 MKRAS (by 0.39). MKRAS does not use the subtotals, which are worse than stated in cases 5 and 6.
- **Choices for other methods.** For GLS balancing and for entropy with a learned weight the pilot chose between two estimates of ``\varphi`` by the mean WAPE over the seven cases. In the final run the chosen estimate has the lower mean, too, but the other one is more accurate in cases 1, 2 and 4 (by up to 1.3 and 1.4). With the other estimate both methods are less accurate than iGRAS 2.0 with `reports = "huber"` in all seven cases.
- **The two settings of iGRAS 2.0.** With `reports = "gls"` the WAPE is lower in case 1 (by 0.030), case 2 (by 0.019), case 3 (by 0.082), case 4 (by 0.026) and case 7 (by 0.035). With `reports = "huber"` the WAPE is lower in case 5 (by 0.286) and case 6 (by 2.36).
- **iGRAS 1.0 (CLSP-PI + pure GRAS).** Its WAPE is high because of the missing cells: in one call they are filled in from the new totals, and the first stage also changes the known cells (by 10% of their sum). A check made after the run, with its first 640 draws in case 1, gives a mean WAPE of 32.8 in one call, 14.3 in two calls (the older table is completed to its own totals and then updated by pure GRAS) and 8.9 if no cell is missing; the standard errors are at most 0.45. In one call 16.5 cells per table get a wrong sign, in the other two uses none.
- **Intervals.** The nominal 95% intervals of iGRAS 2.0 contain 95.3 to 95.4% of the true cells with `reports = "huber"` and 95.3 to 95.4% with `reports = "gls"` if the errors are as stated or the totals exact (cases 1, 2 and 7), and 93.2 to 94.5% and 89.8 to 94.0% if some errors are larger than stated (cases 3 to 6).

The simulation was run in R. The packages for Python, Julia, MATLAB/Octave and Stata reproduce the results of iGRAS 2.0 for three of the draws up to rounding.

## [Relation to Other Methods](@id relation-to-other-methods)

Adjusting accounts by the reliability of their entries goes back to Stone, Champernowne and Meade (1942) and was extended to large systems by Byron (1978) and van der Ploeg (1984); McNeil and Hendrickson (1985) obtained intervals for the cells of a table from such a regression. Steps 2 and 4 of iGRAS belong to this family, with GRAS between them. Other methods for the same problem are entropy methods with errors in the totals (Golan, Judge and Robinson, 1994; Robinson, Cattaneo and El-Said, 2001) and their extension to signed tables with intervals (Fernandez-Vazquez, 2026), KRAS for conflicting information (Lenzen, Gallego and Wood, 2009) and its modification MKRAS (de la Torre Cuevas, Pereira López and López Iglesias, 2024), GRAS with exact subtotals (MR-GRAS; Temursho, Oosterhaven and Cardenete, 2021), and CRAS, which corrects RAS by the errors of past updates, cell by cell (Mínguez, Oosterhaven and Escobedo, 2009).

The option `doubt` weighs a wrong figure against a real change. Models with both explanations exist in forecasting (Harrison and Stevens, 1976) and for field trials (Taplin and Raftery, 1994).

To the author's knowledge, one variance law ``a \lvert x \rvert + b \lvert x \rvert^2`` for all cells, estimated from the errors of earlier updates, with the coverage of the intervals checked over many cells and tables, has not been used before for this purpose.

The name was used earlier: IGRAS of Huang, Kobayashi and Tanji (2008) means "Improved GRAS" and is a different method.
