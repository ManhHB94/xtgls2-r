# xtgls2 (R)

General GLS estimators for **large-N, fixed-T panel data**, following Kiefer (1980) and Wooldridge (2002, 2010):
pooled GLS, random-effects GLS, fixed-effects GLS (Helmert transformation) and first-difference GLS, with an
unstructured or an AR(1) error covariance matrix, for **balanced and unbalanced** panels.

An R port of the Stata command [`xtgls2`](https://github.com/ManhHB94/xtgls2) (version 3.0), with the same
numerical results; there is also a [Python package](https://github.com/ManhHB94/xtgls2-python) of the same name.
It uses base R only (no dependencies besides `stats`).

## Installation

```r
# install.packages("remotes")
remotes::install_github("ManhHB94/xtgls2-r")
```

or, from a clone of the repository, `R CMD INSTALL .` (or `devtools::install()`).

## Quick start

```r
library(xtgls2)
d <- read.csv(system.file("extdata", "sim_unbalanced.csv", package = "xtgls2"))   # simulated unbalanced panel

# Stata:  xtgls2 y k w, fegls cov(ar1) robust
fit <- xtgls2(y ~ k + w, data = d, ivar = "id", tvar = "year",
              model = "fegls", cov = "ar1", robust = TRUE)
summary(fit)

coef(fit); vcov(fit); confint(fit)
wald_xtgls2(fit, c("k", "w"))
predict(fit, newdata = d)                       # linear prediction (type = "residuals" for residuals)
```

The formula accepts factor variables and the panel time-series operators `L(x, k)`, `F(x, k)`, `D(x, k)`, `S(x, k)`
(calendar based, within panel; they are evaluated on the whole panel before `subset` is applied):

```r
xtgls2(y ~ L(y) + k + w + factor(year), d, ivar = "id", tvar = "year", model = "regls",
       cov = "ar1", igls = TRUE, cluster = "id")
```

## Stata option → R argument

| Stata | R |
|---|---|
| `pgls` / `ols`, `re`, `fe`, `fd` | `model = "pgls"`, `"regls"`, `"fegls"`, `"fdgls"` (abbreviations accepted) |
| `noconstant` | `noconstant = TRUE` (always for `fegls`, `fdgls`) |
| `igls`, `iterate(#)`, `tolerance(#)` | `igls = TRUE`, `iterate =`, `tolerance =` |
| `robust`, `cluster(var)` | `robust = TRUE`, `cluster = "var"` |
| `nmk` | `nmk = TRUE` |
| `[aweight=w]`, `[pweight=w]` | `aweight = "w"`, `pweight = "w"` |
| `cov(ar1)` | `cov = "ar1"` |
| `lamest(ac|fdbc|bl)`, `lambda(#)`, `lamcap(#)` | `lamest =`, `lambda =`, `lamcap =` |
| `nopdfix`, `pdfloor(#)` | `nopdfix = TRUE`, `pdfloor =` |
| `level(#)` | `level = 0.95` (a fraction) |
| `if` | `subset = <expression>` |
| `xtset ..., delta(#)` | `tdelta =`; a `Date` time variable needs `time_freq =` |
| `predict, xb / residuals` | `predict(fit, type = "xb")`, `predict(fit, type = "residuals")` |
| `predict, scores` | `fit$unit_scores` (one row per panel) |

Differences from Stata: the intercept is the **first** coefficient, `(Intercept)`, as usual in R; `margins` is not implemented.

## Validation

`tests/testthat/test-golden.R` compares the R engine with 58 specifications (all estimators, balanced and unbalanced
panels with a calendar gap, AR(1), iterated GLS, weights, clusters, small-sample options, fixed lambda, capped lambda, ...)
whose results were computed by the Python package; the Python package was itself checked against an independent
per-panel implementation, a port of `xtgls2.mata` and Stata. `tests/testthat/test-properties.R` checks theoretical
properties (FEGLS = FDGLS under AR(1) without gaps, scores summing to zero, the closed-form balanced FGLS).
Run `devtools::test()` or `R CMD check`.

## Methods

See `?xtgls2` and the Stata help file: `Var = (sum X0' inv(Omega_i) X0)^-1` (ordinary) or the cluster-robust sandwich,
with `Omega_i = S_i Omega S_i'`, Omega estimated pairwise from first-step residuals or AR(1)-structured.

## Citation and license

MIT license. If you use the package, please cite it and the references above.
