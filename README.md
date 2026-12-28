# ImputedGRAS.jl — Imputation-Initialized Generalized RAS

## 2.2.0 — Bayesian estimation and reduced models

`igras_bayes` chooses a balanced table by minimizing posterior expected WAPE. It allows for structural change and correlated reporting errors. Use `scalable` for large posterior calculations. `igras_reduced` completes and balances a table in blocks without computing a posterior.

[Bayesian estimation and reduced models](BAYES.md). Existing calls to `igras` are unchanged.

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://econcz.github.io/ImputedGRAS.jl/dev/)
[![CI](https://github.com/econcz/ImputedGRAS.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/econcz/ImputedGRAS.jl/actions/workflows/CI.yml?query=branch%3Amain)

**Imputation-Initialized Generalized RAS (iGRAS)** completes and balances tables with known row and column totals, such as input–output tables, supply and use tables, social accounting matrices and transaction matrices. It works in two stages: [TMPinvi.jl](https://github.com/econcz/TMPinvi.jl) first estimates the missing cells of a table (the *seed*), and the Generalized RAS method (GRAS) of Temurshoev, Miller and Bouwmeester (2013) then rescales the whole seed so that it meets the totals exactly within a tolerance, keeping its zeros and the signs of its cells ([How iGRAS Works](https://econcz.github.io/ImputedGRAS.jl/dev/method/#how-igras-works)).

The second stage can be used on its own ("pure GRAS"): a complete table, e.g. last year's accounts, is rebalanced to new totals without the imputation (`gras` or `igras(; ..., impute = false)`).

Version 2.0 also works with uncertain data. The new totals may have standard errors and may disagree, sums of some cells (*subtotals*) may be known, and tables of earlier years show how much such tables change. iGRAS reconciles this information, updates the table and, if earlier tables are given, returns a standard error and an interval for every cell, total and subtotal ([Uncertain Totals, Subtotals and Standard Errors](https://econcz.github.io/ImputedGRAS.jl/dev/uncertain/)). Version 2.1 adds the option `doubt` for subtotals that may be wrong. Calls written for version 1.0 return the same tables as before, up to rounding.

GRAS is described in Temurshoev, Miller and Bouwmeester (2013) and the first-stage estimator in Bolotov (2025), see [Bibliography](https://econcz.github.io/ImputedGRAS.jl/dev/citing/#bibliography). Version 2.2.0 of ImputedGRAS.jl implements the methodology of version 2.2.0 of the Python package [pyigras](https://github.com/econcz/pyigras); the [Julia-specific differences](https://econcz.github.io/ImputedGRAS.jl/dev/versions/#julia-specific-differences) are listed in the documentation. Changes between versions are listed in [CHANGELOG.md](CHANGELOG.md).

The same estimator is available in Python ([pyigras](https://github.com/econcz/pyigras)), R ([rigras](https://github.com/econcz/rigras)), MATLAB and GNU Octave ([migras](https://github.com/econcz/migras)) and Stata ([`igras`](https://github.com/econcz/stata-igras)). They follow the same methodology and return the same tables up to rounding.

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/econcz/ImputedGRAS.jl.git", rev="v2.2.0")
```

The package requires Julia ≥ 1.10 and depends on [TMPinvi.jl](https://github.com/econcz/TMPinvi.jl), which brings TMPinv.jl and CLSPModels.jl. `Pkg.add` installs all of them from the General registry. The GRAS stage (`gras`) uses Base Julia only. Run the tests with `Pkg.test("ImputedGRAS")`.

```julia
using ImputedGRAS

v = [2.59 -2.53 3.59;                    # NaN = unknown cell
     NaN  -4.91 NaN]
f = igras(; b_row = [8.9, -6.2], b_col = [5.4, -6, 3.3], ival = v,
          r = 1, alpha = 1, gras_tolerance = 1e-12)
f.x                                      # [4.4 -1 5.5; 1 -5 -2.2]

gras([4.0 -1 3; 1 -5 -2], [13.75, -8.5], [8.5, -5.25, 2]).x
                                         # [8 -0.25 6; 0.5 -5 -4]

# version 2.0: totals with standard errors that disagree (sums 411 and 405),
# one subtotal and three earlier tables
years = [[20 90 40; 10 45 100; -4 12 15],
         [21.3 93 41; 11.7 50.3 102.7; -4.3 12.3 16.3],
         [23 97.8 43; 11.6 52.4 110.5; -4.6 13.2 18.2]]
f = igras(; b_row = [191, 189, 31], se_row = [4, 3, 1],
          b_col = [34, 179, 192], se_col = [1, 2, 2],
          ival = [23.8 100.2 48.1; 13 56.1 114; -5.3 15 19.4],
          history = years, b_sub = [70], se_sub = [1],
          sub = [0 0 0 1 1 0 0 0 0])
round.(f.x; digits = 1)     # [25.7 107.3 52.2; 13.3 57 119.4; -5.1 15.6 20.4]
round.(f.se; digits = 1)    # [1.1 2 1.9; 0.9 1.2 2; 0.6 1 1]
```

## Documentation

The [development documentation](https://econcz.github.io/ImputedGRAS.jl/dev/) follows `main` and describes the method, the examples and every argument:

- [How iGRAS Works](https://econcz.github.io/ImputedGRAS.jl/dev/method/) — in plain terms, a worked example, the two stages, the GRAS step, stopping and precision, zeros, signs, fixed cells and bounds
- [Uncertain Totals, Subtotals and Standard Errors](https://econcz.github.io/ImputedGRAS.jl/dev/uncertain/) — what is new in version 2.0, the four steps with all formulas, standard errors and intervals, doubtful subtotals, which setting to use, the rules in detail, a Monte Carlo comparison, relation to other methods
- [Examples](https://econcz.github.io/ImputedGRAS.jl/dev/examples/) — pure GRAS, fixed cells and bounds, precision, convergence, `update`, hooks, diagnostics, uncertain totals and a subtotal
- [User Reference](https://econcz.github.io/ImputedGRAS.jl/dev/reference/) — every keyword and field
- [Troubleshooting and Limitations](https://econcz.github.io/ImputedGRAS.jl/dev/troubleshooting/) — all messages with their causes and remedies
- [Differences and Changes](https://econcz.github.io/ImputedGRAS.jl/dev/versions/) — Julia-specific differences and what is new
- [Citing and License](https://econcz.github.io/ImputedGRAS.jl/dev/citing/)
- [API](https://econcz.github.io/ImputedGRAS.jl/dev/api/) — the docstrings

**Precision.** The stopping tolerance is relative to the size of the cells of each row and column. A small net total of large cells can therefore be missed; a warning is logged when a nonzero total is missed by at least its own size. Check `f.gras.row_error` and `f.gras.col_error` against the precision you need.

## Monte Carlo Comparison

**Mean WAPE in percent (lower is better)**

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

*Note.* Mean WAPE over the draws that all methods solved; lower is better. `=` marks a tie (the difference from iGRAS 2.0 with `reports = "huber"` is within 2 Monte Carlo standard errors), **bold type** a method that is more accurate than iGRAS 2.0 with `reports = "huber"`. Wrong signs are counted in the tables with negative cells. Seconds: median on one core (Apple M5 Max); for iGRAS 2.0 they include the completion of the older table and the learning from the earlier ones, for the methods after iGRAS 1.0 they do not. Design: a new table is estimated from an older table with missing cells, three earlier tables, and totals and subtotals with errors; 10,240 draws, seed 62000000, December 26, 2026, rigras 2.0.0 on R 4.5.3. Results on simulated tables need not hold for a given real table. iGRAS 1.0 fills in the missing cells by convex least squares programming with prior information (CLSP-PI) and balances the completed table by pure GRAS. It is used in one call: the missing cells are filled in from the new totals. In a check with 640 draws of case 1 its WAPE fell from 32.8 to 14.3 when the older table was first completed to its own totals.

The [manual](https://econcz.github.io/ImputedGRAS.jl/dev/uncertain/#monte-carlo-comparison) has more results.

## Citing

If you use iGRAS in your work, please cite the methods:

Temurshoev, U., Miller, R. E., & Bouwmeester, M. C. (2013). A note on the GRAS method. *Economic Systems Research*, *25*(3), 361–367. [https://doi.org/10.1080/09535314.2012.746645](https://doi.org/10.1080/09535314.2012.746645)

Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

and the version of the package you used (`pkgversion(ImputedGRAS)`):

ImputedGRAS.jl, version 2.2.0: Imputation-Initialized Generalized RAS [Julia package]. [https://github.com/econcz/ImputedGRAS.jl](https://github.com/econcz/ImputedGRAS.jl)

```bibtex
@article{temurshoev2013gras,
  author  = {Temurshoev, U. and Miller, R. E. and Bouwmeester, M. C.},
  title   = {A Note on the {GRAS} Method},
  journal = {Economic Systems Research},
  year    = {2013},
  volume  = {25},
  number  = {3},
  pages   = {361--367},
  doi     = {10.1080/09535314.2012.746645}
}

@article{bolotov2025clsp,
  author  = {Bolotov, I.},
  title   = {{CLSP}: Linear Algebra Foundations of a Modular Two-Step Convex
             Optimization-Based Estimator for Ill-Posed Problems},
  journal = {Mathematics},
  year    = {2025},
  volume  = {13},
  number  = {21},
  pages   = {3476},
  doi     = {10.3390/math13213476}
}

@manual{imputedgrasjl,
  title   = {{ImputedGRAS.jl}: Imputation-Initialized Generalized {RAS}},
  note    = {Julia package version 2.2.0},
  url     = {https://github.com/econcz/ImputedGRAS.jl}
}
```

## License

MIT License — see the [LICENSE](LICENSE) file.
