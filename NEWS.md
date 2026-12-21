# xtgls2 3.0.0

First R release; the numerical results follow the Stata command `xtgls2` version 3.0 and the Python package of the same name
(the tests compare with golden values computed by the Python package).

* Estimators `pgls`, `regls`, `fegls` (Helmert) and `fdgls` for balanced and unbalanced panels.
* Unstructured or AR(1) error covariance (`lamest = "ac"`, `"fdbc"`, `"bl"`, fixed `lambda`, `lamcap`).
* Iterated GLS, cluster-robust variance, small-sample adjustments (`nmk`), analytic and probability weights.
* Formula interface with panel time-series operators `L()`, `F()`, `D()`, `S()` and factor variables.
* S3 methods `print`, `summary`, `coef`, `vcov`, `confint`, `nobs`, `predict`, `fitted`, `residuals`, `logLik`; `wald_xtgls2()`.
