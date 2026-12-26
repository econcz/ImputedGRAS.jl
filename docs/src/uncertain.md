# [Uncertain Totals, Subtotals and Standard Errors](@id uncertain-totals-subtotals-and-standard-errors)

This section describes the additions of version 2.0. They start only if one of the arguments `a_row`, `a_col`, `se_row`, `se_col`, `b_sub`, `se_sub`, `sub` or `history` is given, or with `conflict = "rescale"`. All other calls run the code of version 1.0 and return the same tables up to rounding.

## [What Is New in Plain Terms](@id what-is-new-in-plain-terms)

- You have a table of an older year and want the table of a new year. The new row and column totals are themselves estimates: they contain errors, and the two sets of totals may not even have the same sum. You may also know the sum of a few cells (a *subtotal*), for example from a survey, and you may have tables of the years before.
- Version 1.0 needs exact totals. Version 2.0 takes totals and subtotals with their standard errors and finds one table that takes all of them into account: a figure with a small standard error counts for more than a figure with a large one.
- It works in four steps: it completes the older table, reconciles the new totals, updates the table by GRAS and combines the result with the subtotals.
- A subtotal that is far from all other information loses weight, so that a wrong figure does less harm.
- The earlier tables show how much such tables change from one year to the next. With them, each cell, total and subtotal gets a standard error and an interval.
- Use the new arguments if your totals are uncertain or disagree, if you know subtotals, or if you want to know how uncertain the cells are. If your totals are exact and you know nothing else, leave them out.

[Example 9](@ref 9-uncertain-totals-that-disagree-and-one-subtotal) shows all of this for a small table.

## [The Four Steps](@id the-four-steps)

**Notation.** Tables are written as vectors of their cells, row by row: ``\mathbf{a}`` is the older table (`ival`) and ``\mathbf{x}`` the unknown new one. The matrix ``\mathbf{B}`` adds up the cells to the row and column totals, the matrix ``\mathbf{L}`` (`sub`) adds them up to the subtotals. A cell with a negative older value enters with its absolute value and with the opposite sign in ``\mathbf{B}`` and ``\mathbf{L}``; a zero cell stays zero and takes no part. ``{}^{\prime}`` is the transpose, ``{}^{+}`` the pseudoinverse, ``\operatorname{diag}(\cdot)`` a diagonal matrix and ``\lvert \cdot \rvert`` the absolute value of each cell. The symbols are independent of those in the [Formal Statement](@ref formal-statement).

**Step 1: complete the older table.** If cells of the older table are missing, they are estimated first, so that the table meets its own totals (`a_row`, `a_col`). GRAS updates the last earlier table to these totals; its cells are the start values ``q_e``. The estimates of the missing cells minimize ``\sum_e (z_e - q_e)^2 / \lvert q_e \rvert`` subject to the older totals, while the known cells and the signs of the last earlier table are kept. A missing cell that is alone in its row or column follows directly from the total. Without earlier tables or without older totals, TMPinvi fills in the missing cells as in version 1.0. The result is the complete older table ``\mathbf{z}`` (`x_seed`).

**Step 2: reconcile the new totals.** ``\mathbf{b}`` holds the reported totals (`b_row`, then `b_col`), ``s_k`` is the standard error of total ``k`` (`se_row`, `se_col`; 0 means exact) and ``\mathbf{S} = \operatorname{diag}(s_k^2)``.

- *Check.* ``d`` is the sum of the row totals minus the sum of the column totals. If ``d^2 / \sum_k s_k^2`` is larger than ``3.84 \; (= 1.96^2)``, the stated errors are too small for this gap. All ``s_k^2`` are then multiplied by this ratio (`factor`), and a note says so.
- *What the last two tables show.* ``\tau_1^2`` and ``\tau_2^2`` are the variances of the logarithmic growth of the row totals and of the column totals from the last earlier table to the older one, weighted by size (`tau` holds ``\tau_1`` and ``\tau_2``). ``\varphi = \sum_e (a_e - f_e)^2 / \sum_e \lvert f_e \rvert`` (`phi`) is the size of the update errors: ``\mathbf{f}`` is the GRAS update of the last earlier table to the older totals, and the sums run over the known cells.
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

## [Standard Errors and Intervals](@id standard-errors-and-intervals)

- **Variance of a cell.** The error of an updated cell of size ``\lvert y \rvert`` has the variance ``a \lvert y \rvert + b \lvert y \rvert^2``: large cells have larger errors, but smaller ones relative to their size. One pair ``a, b \geq 0`` holds for all cells. It is fitted to up to three earlier updates: each known table is updated from the one before by GRAS with its true totals and compared with the truth.
- **Sources of error.** The variance of an estimate contains the error of this update, the error of the cells completed in step 1, and the errors of the totals and of the common growth. The subtotals then reduce it by the formulas of step 4.
- **Intervals.** `lower` and `upper` are the estimate ± 1.96 standard errors for `level` = 0.95. They are not cut at zero.
- **No standard error.** A cell held at a limit has none (`NaN`). Without earlier tables there are no standard errors at all; with fewer than three earlier updates a note says so. Structural zeros, fixed cells and exact totals have the standard error 0.
- **Two variance laws.** Step 4 takes its weights from ``\varphi \lvert y \rvert``, the standard errors use ``a \lvert y \rvert + b \lvert y \rvert^2``. More information never increases a standard error under `reports = "gls"` if both laws agree; otherwise small increases are possible.

## [Which Setting to Use](@id which-setting-to-use)

| Situation | Setting |
|:---|:---|
| Standard errors of the totals are known, at least roughly | Give `se_row` and `se_col` (one number for all rows or columns is enough) and, if you have earlier tables, `history`. |
| Some subtotals are doubtful | Keep `reports = "huber"`, the default. The final `weight` shows which subtotals do not fit. |
| All subtotals and their standard errors can be trusted | `reports = "gls"` takes them literally. If every subtotal lies within 1.345 standard errors of the table, both settings give the same result. |
| The totals disagree and no standard errors are known | `conflict = "rescale"` moves both grand totals to their mean. This is a convention, not an estimate. If one set of totals is better than the other, rough standard errors say so. |
| There are no earlier tables | Totals with standard errors are still reconciled, but there are no standard errors of the results. Subtotals with standard errors need at least one earlier table; without it they are an error. |
| Cells of the older table are missing | Give its own totals (`a_row`, `a_col`) and `history`. The missing cells are then completed by least squares, and their error is part of the standard errors. Otherwise TMPinvi fills them in as in version 1.0, without standard errors. |
| The totals are exact, agree, and nothing else is known | Leave the new arguments out: this is version 1.0. With a complete older table, `history` alone adds standard errors to the result of pure GRAS. |

## [Relation to Other Methods](@id relation-to-other-methods)

Adjusting accounts by the reliability of their entries goes back to Stone, Champernowne and Meade (1942) and was extended to large systems by Byron (1978) and van der Ploeg (1984); McNeil and Hendrickson (1985) obtained intervals for the cells of a table from such a regression. Steps 2 and 4 of iGRAS belong to this family, with GRAS between them. Other methods for the same problem are entropy methods with errors in the totals (Golan, Judge and Robinson, 1994; Robinson, Cattaneo and El-Said, 2001) and their extension to signed tables with intervals (Fernandez-Vazquez, 2026), KRAS for conflicting information (Lenzen, Gallego and Wood, 2009) and its modification MKRAS (de la Torre Cuevas, Pereira López and López Iglesias, 2024), GRAS with exact subtotals (MR-GRAS; Temursho, Oosterhaven and Cardenete, 2021), and CRAS, which corrects RAS by the errors of past updates, cell by cell (Mínguez, Oosterhaven and Escobedo, 2009).

To the author's knowledge, one variance law ``a \lvert x \rvert + b \lvert x \rvert^2`` for all cells, estimated from the errors of earlier updates, with the coverage of the intervals checked over many cells and tables, has not been used before for this purpose.

The name was used earlier: IGRAS of Huang, Kobayashi and Tanji (2008) means "Improved GRAS" and is a different method.
