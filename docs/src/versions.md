# Differences and Changes

## [Julia-Specific Differences](@id julia-specific-differences)

ImputedGRAS.jl follows the methodology of pyigras; the differences are in the interface only:

- **Keywords.** `igras` takes keywords only (`igras(; b_row, b_col, ival, ...)`); `gras` takes the seed and the totals as positional arguments and the controls as keywords.
- **Inputs.** Missing cells of the prior are `NaN`, `missing` or `nothing`; indices are 1-based. Bounds are tuples with `nothing` (or `NaN`) for an open end; a per-cell vector mixing `nothing` and numbers must be a `Vector{Any}`. `history` is a vector of matrices. The cells of `sub` are taken row by row, although Julia stores a matrix column by column: `reshape(permutedims(mask), 1, :)` turns a matrix of 0 and 1 of the size of the table into one row of `sub`.
- **In-place modification.** `preestimation` receives the processed prior and edits it in place; the caller's matrix is not changed. `gras` never modifies its seed.
- **Errors and warnings.** All errors of iGRAS are of one type, [`IGRASError`](@ref), with the message in `e.msg` (pyigras uses *IGRASInputError*, *FloatingPointError* and *RuntimeError*). The missed-total warning is a `@warn` log record and can be captured or redirected with the `Logging` standard library. Floating-point values in messages are printed the Julia way, e.g. `1.0e-10`.
- **Result object.** `show` of an `IGRASResult` prints the kind of seed and the GRAS line, without the table; the GRAS line uses full precision. With the arguments of version 2.0 it prints what was done with the older table, the totals and the subtotals instead; the figures are in the named tuples `rows`, `cols` and `subtotals` of `f.reconcile`. `summary(f, i)` returns the named tuple `(seed, gras)` instead of text. `f.sweeps` and `f.converged` belong to the TMPinvi fit; the GRAS diagnostics are in `f.gras`.

The test suite covers the stopping rule, signs, zeros, fixed cells, bounds, the rounding safeguards, pure GRAS and the integration with TMPinvi.jl. The same cases were run in all ports, which return the same tables up to rounding. Run it with

```julia
using Pkg; Pkg.test("ImputedGRAS")
```

## [What's New in 2.1.0](@id whats-new-in-210)

Version 2.1.0 adds two options for subtotals that may be wrong. The default settings are the same: calls without the new options return the same tables and the same standard errors as version 2.0.2. Only some intervals are shorter, because they now end at zero or at a bound, and an error with very precise subtotals that contradict each other is corrected.

- **Doubtful subtotals** (`doubt`). If a subtotal and the updated table are far apart, one of the two is probably wrong. With this option the standard errors also cover the doubt which one it is, and every subtotal gets two probabilities: that the report is wrong and that the table is wrong there. The table does not change. The option is off by default.
- **`reports = "bounded"`.** This third setting for the weights of the subtotals limits the pull of a subtotal that is more precise than the updated table more strictly than `reports = "huber"`.
- **A new note.** If the subtotals contradict the updated table more than all standard errors allow, a note names the subtotal with the largest distance in standard errors, given all others.
- **Intervals.** The interval of a cell no longer crosses zero or a bound, because the sign of the cell is known. The standard errors are the same.
- **Very precise subtotals.** If subtotals with very small standard errors contradict each other, their large forces hold each other. The rounding of these numbers moved the table, or the call stopped because the weights did not settle. Both are corrected.
- **Units and exact sums.** With `reports = "huber"` a subtotal in a wrong unit could give a misleading message about the exact totals. The call now names the subtotal if its distance or standard error is too large for the calculation. The absolute value of a subtotal cannot exceed 1e+200. Exact subtotals of very different sizes keep their values and have zero standard errors.
- **Documentation.** The new section "Doubtful Subtotals", how to get standard errors from past revisions, and what the standard errors mean if the new table is several years away.

## [What's New in 2.0.2](@id whats-new-in-202)

Version 2.0.2 corrects errors that further tests of version 2.0.0 have found. The method and the arguments are the same, and calls that version 2.0.0 solved correctly return the same results up to rounding. The errors concerned rare tables, most of them with very small numbers beside very large ones or with very precise figures beside uncertain ones. There is no version 2.0.1.

- **Very small numbers beside very large ones.** Small known cells, small uncertain totals and small totals of earlier tables could be taken for rounding noise: they were set to zero, or the call stopped with an error. Now every number is judged by the size of its own cell, row or column. For known cells this also concerns calls written for version 1.0.
- **Very precise figures.** If subtotals or totals with very small standard errors depended on each other, or if a bound lay beside such a subtotal, the weights could be wrong, or the call stopped although there was a solution. Step 4 now keeps errors apart that differ by many orders of size.
- **Bounds and exact totals.** If a bound contradicted exact totals by less than about one millionth of the cell, the cell was moved to the bound, and the total was missed without a message. Now the call stops, unless the difference is only rounding.
- **Missing cells of the older table.** In rare cases the search for them stopped although there was a solution. A new algorithm finds it. Small rounding differences between the totals of the older table and separate groups of missing cells no longer stop the call. If no cell of the older table is known, the size of the update errors comes from the update before; version 2.0.0 took the last update as almost free of errors, so that uncertain subtotals had hardly any weight.
- **Unknown totals.** If several totals have a very large standard error, their estimates no longer lose digits.
- **Standard errors.** A cell that fills its row and its column almost alone no longer counts for the variance law: its update error is only rounding noise. If totals differ by many orders of size, small shares are no longer cut off. A `level` next to 1 no longer gives infinite intervals.
- **Inputs.** A matrix in place of a vector of totals, empty totals and standard errors that cannot be squared give a clear message.
- **Zeros and ones.** A table of `true` and `false` is now accepted with the new keywords, too.
- **Documentation.** The new section "Rules in Detail" has all rules of the method, among them those that were missing: which totals count for their growth, how the variance law is fitted, and the smallest size of a cell.

## [What's New in 2.0.0](@id whats-new-in-200)

Version 2.0.0 adds uncertain data and standard errors. Calls written for version 1.0 return the same tables as before, up to rounding.

- **Standard errors of the totals** (`se_row`, `se_col`). The totals may disagree and are reconciled before the update.
- **Subtotals** (`b_sub`, `se_sub`, `sub`). Known sums of any cells, exact or with standard errors. With `reports = "huber"` (default) a subtotal that does not fit loses weight; with `reports = "gls"` the stated errors are taken literally.
- **Earlier tables** (`history`). Their updates show how large the errors are. Each cell, total and subtotal gets a standard error and an interval (`se`, `lower`, `upper`, `reconcile`, `level`).
- **Totals of the older table** (`a_row`, `a_col`). Together with earlier tables, the missing cells of the older table are completed to its own totals.
- **`conflict = "rescale"`** moves exact totals that disagree to their mean.
- **Bounds** are imposed, not only checked, if one of the new arguments is used.
- **Rounding noise of the first stage.** Values of at most `1e-12` times the largest cell of the first-stage table are now set to zero, also in calls written for version 1.0. Before, their sign could decide whether a call was solved or stopped with an error.
- **Documentation.** A chapter on the new method with formulas and advice, Example 9, new messages and limitations, and a longer bibliography.
