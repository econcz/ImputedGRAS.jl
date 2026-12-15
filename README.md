# ImputedGRAS.jl — Imputation-Initialized Generalized RAS

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://econcz.github.io/ImputedGRAS.jl/dev/)
[![CI](https://github.com/econcz/ImputedGRAS.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/econcz/ImputedGRAS.jl/actions/workflows/CI.yml?query=branch%3Amain)

**Imputation-Initialized Generalized RAS (iGRAS)** completes and balances tables with known row and column totals, such as input–output tables, supply and use tables, social accounting matrices and transaction matrices. It works in two stages: [TMPinvi.jl](https://github.com/econcz/TMPinvi.jl) first estimates the missing cells of a table (the *seed*), and the Generalized RAS method (GRAS) of Temurshoev, Miller and Bouwmeester (2013) then rescales the whole seed so that it meets the totals exactly within a tolerance, keeping its zeros and the signs of its cells ([How iGRAS Works](https://econcz.github.io/ImputedGRAS.jl/dev/method/#how-igras-works)).

The second stage can be used on its own ("pure GRAS"): a complete table, e.g. last year's accounts, is rebalanced to new totals without the imputation (`gras` or `igras(; ..., impute = false)`).

GRAS is described in Temurshoev, Miller and Bouwmeester (2013) and the first-stage estimator in Bolotov (2025), see [Bibliography](https://econcz.github.io/ImputedGRAS.jl/dev/citing/#bibliography). Version 1.0.2 of ImputedGRAS.jl implements the methodology of version 1.0.2 of the Python package [pyigras](https://github.com/econcz/pyigras); the [Julia-specific differences](https://econcz.github.io/ImputedGRAS.jl/dev/versions/#julia-specific-differences) are listed in the documentation. Changes between versions are listed in [CHANGELOG.md](CHANGELOG.md).

The same estimator is available in Python ([pyigras](https://github.com/econcz/pyigras)), R ([rigras](https://github.com/econcz/rigras)), MATLAB and GNU Octave ([migras](https://github.com/econcz/migras)) and Stata ([`igras`](https://github.com/econcz/stata-igras)). They follow the same methodology and return the same tables up to rounding.

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/econcz/ImputedGRAS.jl")
```

The package requires Julia ≥ 1.10 and depends on [TMPinvi.jl](https://github.com/econcz/TMPinvi.jl), which brings TMPinv.jl and CLSPModels.jl. Until these are registered in the General registry, add them first with `Pkg.add(url = ...)` from their GitHub repositories. The GRAS stage (`gras`) uses Base Julia only. Run the tests with `Pkg.test("ImputedGRAS")`.

```julia
using ImputedGRAS

v = [2.59 -2.53 3.59;                    # NaN = unknown cell
     NaN  -4.91 NaN]
f = igras(; b_row = [8.9, -6.2], b_col = [5.4, -6, 3.3], ival = v,
          r = 1, alpha = 1, gras_tolerance = 1e-12)
f.x                                      # [4.4 -1 5.5; 1 -5 -2.2]

gras([4.0 -1 3; 1 -5 -2], [13.75, -8.5], [8.5, -5.25, 2]).x
                                         # [8 -0.25 6; 0.5 -5 -4]
```

## Documentation

The [development documentation](https://econcz.github.io/ImputedGRAS.jl/dev/) follows `main` and describes the method, the examples and every argument:

- [How iGRAS Works](https://econcz.github.io/ImputedGRAS.jl/dev/method/) — in plain terms, a worked example, the two stages, the GRAS step, stopping and precision, zeros, signs, fixed cells and bounds
- [Examples](https://econcz.github.io/ImputedGRAS.jl/dev/examples/) — pure GRAS, fixed cells and bounds, precision, convergence, `update`, hooks, diagnostics
- [User Reference](https://econcz.github.io/ImputedGRAS.jl/dev/reference/) — every keyword and field
- [Troubleshooting and Limitations](https://econcz.github.io/ImputedGRAS.jl/dev/troubleshooting/) — all messages with their causes and remedies
- [Differences and Changes](https://econcz.github.io/ImputedGRAS.jl/dev/versions/) — Julia-specific differences and what is new
- [Citing and License](https://econcz.github.io/ImputedGRAS.jl/dev/citing/)
- [API](https://econcz.github.io/ImputedGRAS.jl/dev/api/) — the docstrings

**Precision.** The stopping tolerance is relative to the size of the cells of each row and column. A small net total of large cells can therefore be missed; a warning is logged when a nonzero total is missed by at least its own size. Check `f.gras.row_error` and `f.gras.col_error` against the precision you need.

## Citing

If you use iGRAS in your work, please cite the methods:

Temurshoev, U., Miller, R. E., & Bouwmeester, M. C. (2013). A note on the GRAS method. *Economic Systems Research*, *25*(3), 361–367. [https://doi.org/10.1080/09535314.2012.746645](https://doi.org/10.1080/09535314.2012.746645)

Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

and the version of the package you used (`pkgversion(ImputedGRAS)`):

ImputedGRAS.jl, version 1.0.2: Imputation-Initialized Generalized RAS [Julia package]. [https://github.com/econcz/ImputedGRAS.jl](https://github.com/econcz/ImputedGRAS.jl)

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
  note    = {Julia package version 1.0.2},
  url     = {https://github.com/econcz/ImputedGRAS.jl}
}
```

## License

MIT License — see the [LICENSE](LICENSE) file.
