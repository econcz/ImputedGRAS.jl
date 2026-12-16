# Differences and Changes

## [Julia-Specific Differences](@id julia-specific-differences)

ImputedGRAS.jl follows the methodology of pyigras; the differences are in the interface only:

- **Keywords.** `igras` takes keywords only (`igras(; b_row, b_col, ival, ...)`); `gras` takes the seed and the totals as positional arguments and the controls as keywords.
- **Inputs.** Missing cells of the prior are `NaN`, `missing` or `nothing`; indices are 1-based. Bounds are tuples with `nothing` (or `NaN`) for an open end; a per-cell vector mixing `nothing` and numbers must be a `Vector{Any}`.
- **In-place modification.** `preestimation` receives the processed prior and edits it in place; the caller's matrix is not changed. `gras` never modifies its seed.
- **Errors and warnings.** All errors of iGRAS are of one type, [`IGRASError`](@ref), with the message in `e.msg` (pyigras uses *IGRASInputError*, *FloatingPointError* and *RuntimeError*). The missed-total warning is a `@warn` log record and can be captured or redirected with the `Logging` standard library. Floating-point values in messages are printed the Julia way, e.g. `1.0e-10`.
- **Result object.** `show` of an `IGRASResult` prints the kind of seed and the GRAS line, without the table; the GRAS line uses full precision. `summary(f, i)` returns the named tuple `(seed, gras)` instead of text. `f.sweeps` and `f.converged` belong to the TMPinvi fit; the GRAS diagnostics are in `f.gras`.

The test suite covers the stopping rule, signs, zeros, fixed cells, bounds, the rounding safeguards, pure GRAS and the integration with TMPinvi.jl. The same cases were run in all ports, which return the same tables up to rounding. Run it with

```julia
using Pkg; Pkg.test("ImputedGRAS")
```

## [What's New in 1.0.2](@id whats-new-in-102)

Documentation and layout only; numerical results are unchanged.

- This documentation site in the layout of the sibling packages, with a plain-language account of imputation and GRAS, a worked example and runnable examples with their output.
- Detailed docstrings for `igras`, `gras`, the result types and `IGRASError`, with the full list of messages.
- Sections on the relation of GRAS to RAS and iterative proportional fitting and on its applications, and Example 8 with the occupational mobility table of Glass (1954).
- Code wrapped at 80 columns; comments in US English.
