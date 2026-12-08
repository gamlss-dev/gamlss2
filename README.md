
<!-- README.md is generated from README.qmd via: quarto render README.qmd --to gfm -->

<img src="https://gamlss-dev.github.io/gamlss2/gamlss2.png" align="right" alt="gamlss2 logo" width="120" />

# gamlss2: Infrastructure for Flexible Distributional Regression

## Overview

`gamlss2` provides infrastructure for generalized additive models for
location, scale, and shape (GAMLSS) and for distributional regression
more generally. Each parameter of the response distribution can have its
own additive predictor. For an overview of the methods, see [Merder et
al. (2026)](https://doi.org/10.1038/s43586-026-00498-z).

`gamlss2` reimplements the classic
[`gamlss`](https://CRAN.R-project.org/package=gamlss) package by
[Stasinopoulos and Rigby (2007)](https://doi.org/10.18637/jss.v023.i07)
with an emphasis on efficiency. Its modular design makes it easier to
add model terms, define distribution families with more than four
parameters, and integrate modeling approaches such as gradient boosting,
Bayesian estimation, regression trees, and forests.

The package supports all model terms from
[`mgcv`](https://CRAN.R-project.org/package=mgcv). Distribution families
can be defined directly but are best set up based on
[`distributions3`](https://zeileis.github.io/distributions3/)
probability distribution objects (including a convenience interface to
the classic `gamlss.dist` families).

- Main model function:
  [`gamlss2()`](https://gamlss-dev.github.io/gamlss2/man/gamlss2.html).
- Default optimizer:
  [`RS()`](https://gamlss-dev.github.io/gamlss2/man/RS_CG.html).
  Optimizer functions can be exchanged.
- Most important methods: `summary()`,
  [`plot()`](https://gamlss-dev.github.io/gamlss2/man/plots.html),
  [`predict()`](https://gamlss-dev.github.io/gamlss2/man/predict.gamlss2.html).
- Family creation:
  [`?gamlss2,family`](https://gamlss-dev.github.io/gamlss2/man/gamlss2.family.html).
- User-defined model terms:
  [`?special_terms`](https://gamlss-dev.github.io/gamlss2/man/special_terms.html).

## Installation

The development version of `gamlss2` can be installed via

``` r
install.packages("gamlss2",
  repos = c("https://gamlss-dev.R-universe.dev",
            "https://cloud.R-project.org"))
```

## License

The package is available under the [General Public License version
3](https://www.R-project.org/Licenses/GPL-3) or [version
2](https://www.R-project.org/Licenses/GPL-2)

## Vignettes

- [First
  Steps](https://gamlss-dev.github.io/gamlss2/vignettes/firststeps.html):
  Basic workflow.
- [Prediction and
  Uncertainty](https://gamlss-dev.github.io/gamlss2/vignettes/prediction.html):
  Predictions, confidence intervals, and prediction intervals.
- [Forecasting and Assessment with
  topmodels](https://gamlss-dev.github.io/gamlss2/vignettes/topmodels.html):
  Model assessment and calibration using the `topmodels` package.
- [Bayesian
  GAMLSS](https://gamlss-dev.github.io/gamlss2/vignettes/bayesian.html):
  Bayesian sampling, posterior summaries, and diagnostics.
- [Family
  Extensions](https://gamlss-dev.github.io/gamlss2/vignettes/family_extensions.html):
  Truncation, censoring, rounding, and extra point masses.
- [Family
  Objects](https://gamlss-dev.github.io/gamlss2/vignettes/families.html):
  Overview and examples on how to implement custom families.
- [Special Model
  Terms](https://gamlss-dev.github.io/gamlss2/vignettes/specials.html):
  Using and setting up new special model terms (e.g., neural networks).
