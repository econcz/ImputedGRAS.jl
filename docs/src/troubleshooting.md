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
| *IGRASError*: inconsistent or nonfinite grand totals | The row and column totals must have the same sum (within the tolerance). |
| *IGRASError*: invalid bounds / supply one (low, high) pair or one per cell / invalid lower or upper bounds | Malformed bounds or low > high. |
| *IGRASError*: standalone zero_diagonal must be false or "exact" / diagonal bounds must admit zero | `zero_diagonal = true` is a soft TMPinvi prior; GRAS needs `"exact"`, and the diagonal bounds must contain zero. |
| *IGRASError*: infeasible signs or empty support | A row or column cannot reach its target with the signs and zeros of the seed (e.g. a positive target with only negative or zero cells). Check the seed or the totals. |
| *IGRASError*: balanced table violates bounds | The balanced table breaks a bound that is not fixed; GRAS cannot impose such bounds. Widen them or fix the cells concerned. |
| *IGRASError*: require ungrouped equality margins without Z or symmetric / cannot balance a fit with replaced cells | Unsupported first-stage keywords, or a TMPinvi fit with cells set to `replace_value`. |
| *IGRASError*: impute must be true or false / impute=false accepts no solver options, hooks, update or soft zero_diagonal | Keywords that require the first stage, used without it. |
| *IGRASError*: nonfinite GRAS sum / nonfinite GRAS margin error / nonfinite residual targets / invalid GRAS factor / GRAS lost a free-cell sign | The arithmetic left the range of `Float64` or a cell lost its sign; usually a table with extreme cell ranges. Rescale the data. |
| *IGRASError*: GRAS did not converge in N sweeps at tolerance T (error E); allow more sweeps or a looser tolerance | Increase `iterations` (`gras_iterations`) or loosen the tolerance; very small tolerances may be unattainable ([Example 4](@ref 4-convergence-and-the-sweep-limit)). |
| Warning: GRAS: row/column i misses its target t by g (…); tighten the tolerance if such totals matter | A nonzero total missed by at least its own size, accepted because the cells of that line are large. Tighten the tolerance. |

## [Limitations](@id limitations)

- **Totals, not accuracy.** A balanced table meets its totals; it is not therefore a better estimate of the true table. The result depends on the seed.
- **Ungrouped equality totals.** The first stage must use ungrouped totals without `Z` or `symmetric`; inequality totals are not supported.
- **Bounds are checked only.** Only fixed cells and an exact zero diagonal are imposed during balancing; other bounds are verified on the result.
- **Zeros cannot become nonzero.** A total that needs a cell that is zero in the seed cannot be met (`infeasible signs or empty support`).
- **Relative tolerance.** Small totals of large cells are met only to the precision of the cells ([Stopping and Precision](@ref stopping-and-precision)).
- **Slow convergence.** Nearly decomposable tables can need many thousands of sweeps.
- **Dense matrices.** All tables are dense `Matrix{Float64}`; the first stage inherits the size limits of TMPinvi.jl.
