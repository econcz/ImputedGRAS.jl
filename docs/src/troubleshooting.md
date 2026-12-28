# Troubleshooting and Limitations

## [Warnings and Troubleshooting](@id warnings-and-troubleshooting)

Errors and warnings come from the two stages:

- **Input errors** and **numerical failures** of `igras` and `gras` throw an [`IGRASError`](@ref); no table is returned.
- **Exhausting the sweep limit** is an error with the scaled error reached.
- **A missed small total** logs a warning (`@warn`) and the table is returned ([Example 3](@ref 3-precision-small-totals-of-large-cells)).
- **Errors and warnings of the first stage** (TMPinvi.jl, TMPinv.jl, CLSPModels.jl) and exceptions of the hooks are passed on unchanged; see the TMPinvi.jl documentation.

| Message | Cause and remedy |
|:---|:---|
| *IGRASError*: b_row must be a nonempty real vector / b_row must be finite (or b_col) / supply a complete real matrix matching the margins / nonfinite seed / with impute=false, ival must be complete, real and finite | A seed or total with `NaN`, `Inf` or non-real values, or of the wrong size. |
| *IGRASError*: tolerance must be in (0, 1) / iterations must be a positive integer | Invalid `tolerance` (`gras_tolerance`) or `iterations` (`gras_iterations`). |
| *IGRASError*: inconsistent or nonfinite grand totals | The row and column totals must have the same sum (within the tolerance). If they are uncertain, give their standard errors (`se_row`, `se_col`) or use `conflict = "rescale"`. |
| *IGRASError*: invalid bounds / supply one (low, high) pair or one per cell / invalid lower or upper bounds | Malformed bounds or low > high. |
| *IGRASError*: standalone zero_diagonal must be false or "exact" / diagonal bounds must admit zero | `zero_diagonal = true` is a soft TMPinvi prior; GRAS needs `"exact"`, and the diagonal bounds must contain zero. |
| *IGRASError*: infeasible signs or empty support | A row or column cannot reach its target with the signs and zeros of the seed (e.g. a positive target with only negative or zero cells). Check the seed or the totals. |
| *IGRASError*: balanced table violates bounds | The balanced table breaks a bound that is not fixed; GRAS cannot impose such bounds. Widen them or fix the cells concerned. |
| *IGRASError*: require ungrouped equality margins without Z or symmetric / cannot balance a fit with replaced cells | Unsupported first-stage keywords, or a TMPinvi fit with cells set to `replace_value`. |
| *IGRASError*: impute must be true or false / impute=false accepts no solver options, hooks, update or soft zero_diagonal | Keywords that require the first stage, used without it. |
| *IGRASError*: nonfinite GRAS sum / nonfinite GRAS margin error / nonfinite residual targets / invalid GRAS factor / GRAS lost a free-cell sign | The arithmetic left the range of `Float64` or a cell lost its sign; usually a table with extreme cell ranges. Rescale the data. |
| *IGRASError*: GRAS did not converge in N sweeps at tolerance T (error E); allow more sweeps or a looser tolerance | Increase `iterations` (`gras_iterations`) or loosen the tolerance; very small tolerances may be unattainable ([Example 4](@ref 4-convergence-and-the-sweep-limit)). |
| Warning: GRAS: row/column i misses its target t by g (…); tighten the tolerance if such totals matter | A nonzero total missed by at least its own size, accepted because the cells of that line are large. Tighten the tolerance. |

The arguments of version 2.0 add the following messages. All errors are of type [`IGRASError`](@ref). Fallbacks that do not stop the calculation are collected in `reconcile.notes` and shown with the result as `Note: …`.

| Message | Cause and remedy |
|:---|:---|
| … must hold n finite numbers / … must be a vector, not a matrix / … must not be negative / … must be 0 or between 1e-100 and 1e+100 / b_sub must be between -1e+200 and 1e+200 / … must be a (complete) finite numeric r x c matrix / sub must hold 0 and 1, … / subtotals need b_sub (values) and sub (cells) / b_row and b_col must not be empty / level must be a number between 0 and 1 / doubt must be true, false, or one or two numbers from 0 to 0.5 / update must be true or false | Check the size and values of the argument. A standard error is 0 (exact) or between 1e-100 and 1e+100, because its square is needed. The absolute value of a subtotal cannot exceed 1e+200. |
| subtotals with standard errors, and subtotals or bounds together with uncertain totals, need at least one earlier table in history / a known older cell or one more earlier table: … | The size of the update errors is unknown, so their weight against the other errors is, too. It is learned from `history`; if no cell of the older table is known, this takes two earlier tables. Give them, or state the subtotals (and totals) as exact. |
| exact subtotal m contradicts the totals or the other exact subtotals / no table meets the exact totals, exact subtotals and bounds | Give a standard error to the figures that may be wrong, or widen the bounds. |
| grand totals of different sign cannot be rescaled / the grand totals of the older table and of the new totals must have the same sign | The growth of the totals must be a positive factor. Check the totals. |
| the (exact) totals of a separate block of the table disagree | The zeros divide the table into blocks without common cells, and the totals of one block do not agree. Check them or give them standard errors. |
| row/column i has no free cell but a nonzero exact total / row/column i cannot reach the total t with cells of one sign | The zeros and signs of the older table do not allow this total. Check the table and the total. |
| the total of row/column i is lost in the rounding of much larger totals: state a smaller standard error for it | The other totals are larger by so many orders that the estimate of this total has no correct digit. With a smaller standard error it stays close to its reported value. |
| bounds contradict the sign of a cell | Cells keep their sign, so a bound must leave room for it. |
| a_row and a_col have different sums / a_row and a_col disagree with the known cells of ival / ival is complete, but its sums differ from a_row and a_col | The totals of the older table are exact and must agree with each other and with its known cells. For a complete `ival` leave them out. |
| the missing cells cannot meet the totals a_row and a_col with the signs of the last earlier table; supply a cell that changed its sign | The signs of missing cells come from the last earlier table. Give the value of a cell that changed its sign. |
| the last earlier table cannot be updated to the older totals: … | GRAS failed for the reason given. Check the zeros and signs of this table. |
| TMPinvi is not used here: remove its options, the hooks and zero_diagonal=true / update=true needs missing cells in ival | The older table is complete, or it is completed from an earlier table, so the first stage of version 1.0 is not called. |
| the weights of the subtotals did not settle | More than 1,000 rounds. Use `reports = "gls"` and check the subtotals. |
| subtotal m is too far from the table to be used: check its value and its unit / doubt: subtotal m is too far from the table, check its value and its unit / doubt: the standard error of subtotal m is too large for the table, check its value and its unit | The distance or the standard error is too large for the calculation. Check that the subtotal and its standard error are in the same unit as the table. |
| doubt: more than 10 subtotals report the same sum of cells, or sums that exact totals and subtotals tie together | The number of explanations doubles with every further report of the same sum. Combine some of these reports into one before the call. |
| Note: the grand totals differ by … standard errors of their difference: all stated standard errors of the totals were multiplied by … | The two sums differ by more than the stated errors allow. The stated errors are too small, or a total is wrong. |
| Note: standard errors rest on n earlier updates instead of 3 / no earlier update can be judged: no standard errors / earlier table k could not be updated to the next one and was left out | Less history than the method can use. The standard errors are less certain or missing. |
| Note: the last earlier table predicts the older table without error / an earlier table predicts the next one without error: phi was set to its lower limit | There are no update errors to learn from, for example because one table was computed from the other. |
| Note: no known older cell and no earlier update tells the size of the update errors: phi is unknown | All cells of the older table are missing, and there is only one earlier table. Give a second one if you have it. |
| Note: the missing cells were filled in by TMPinvi …: no standard errors / the earlier tables were not used: they need a_row and a_col | Give the totals of the older table (`a_row`, `a_col`) and `history`. |
| Note: subtotals and updated table disagree more than the standard errors allow, most of all for subtotal m: … | The subtotals contradict the updated table. A subtotal or a total may be wrong, standard errors may be too small, or the cells have really changed. Check the source of the named subtotal first. `doubt` enlarges the standard errors where the answer is open. |
| Note: doubtful subtotals (report or table wrong with a probability above 50%): … | Only with `doubt`. Either the report or the updated table is probably wrong there; `p_report` and `p_table` say how probable each is. A person should look at these figures. |
| Note: doubt: there is no subtotal with a standard error, nothing was changed | `doubt` judges only subtotals with a standard error. Totals and exact subtotals are taken as right. |
| Note: doubt: too many subtotals depend on each other to add up all patterns of wrong figures, the probabilities are approximate | Only the most probable combinations of wrong figures were used. `p_report`, `p_table` and the standard errors are approximate; the table is not affected. |

## [Limitations](@id limitations)

- **Totals, not accuracy.** A balanced table meets its totals; it is not therefore a better estimate of the true table. The result depends on the seed.
- **Ungrouped equality totals.** The first stage must use ungrouped totals without `Z` or `symmetric`; inequality totals are not supported.
- **Bounds are checked only.** Only fixed cells and an exact zero diagonal are imposed during balancing; other bounds are verified on the result, unless an argument of version 2.0 is used.
- **Zeros cannot become nonzero.** A total that needs a cell that is zero in the seed cannot be met (`infeasible signs or empty support`).
- **Relative tolerance.** Small totals of large cells are met only to the precision of the cells ([Stopping and Precision](@ref stopping-and-precision)).
- **Slow convergence.** Nearly decomposable tables can need many thousands of sweeps.
- **Dense matrices.** All tables are dense `Matrix{Float64}`; the first stage inherits the size limits of TMPinvi.jl.

With the arguments of version 2.0:

- **Stated errors.** The standard errors and intervals are valid only if the stated standard errors of the totals and subtotals are. Byron (1978) doubted the meaning of such standard errors if the reliabilities are guesses.
- **Approximation.** The standard errors come from a linear approximation of GRAS and from at most three earlier updates. The estimates of steps 2 and 4 are optimal only for this linearized model with known variances.
- **Gross errors.** `reports = "gls"` is sensitive to a wrong subtotal. `reports = "huber"` is less sensitive but not immune, and its standard errors are approximate, because the final weights are treated as known. `reports = "bounded"` limits the harm of a precise wrong subtotal further, but a right one that shows a real change of the cells loses weight in the same way, and it does not help where two subtotals contradict each other. A subtotal with the standard error 0 has no limit. These settings concern the subtotals only: a wrong total is noticed only if the two grand totals disagree or if the subtotals contradict the updated table.
- **Doubt.** `doubt` does not make the table more exact. It does not see a wrong subtotal near the updated table, it believes two subtotals with the same mistake, and its probabilities are rough.
- **Cells at a limit** have no standard error and no interval.
- **Earlier tables** must be complete, have the same rows and columns and be equally spaced in time. If none of the earlier updates has an error, ``a = b = 0``, and the standard errors contain only the errors of the totals and subtotals.
- **Length of the update.** The standard errors are meant for a new table that is about as far from the older one as the earlier tables are from each other. In a test with yearly tables the 95% intervals of the cells held in 91% of the cases for a new table three years away and in 86% for five years. Earlier tables as far apart as the new one did not help: the intervals held in 97 to 98% of the cases, but they were two to three times as wide, and the table did not become more exact.
- **Signs and zeros** are those of the older table and do not change.
- **Small units.** The tolerance of GRAS is relative to at least 1. Tables whose cells are far below 1 need larger units or a smaller `gras_tolerance`.
