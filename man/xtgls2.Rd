\name{xtgls2}
\alias{xtgls2}
\title{General GLS estimators for large-N, fixed-T panel data}
\description{
Pooled (\code{pgls}), random-effects (\code{regls}), fixed-effects (\code{fegls}, Helmert transformation)
and first-difference (\code{fdgls}) general GLS estimators for balanced and unbalanced panels, with an
unstructured or an AR(1) error covariance matrix. An R port of the Stata command \code{xtgls2}.
}
\usage{
xtgls2(formula, data, ivar, tvar, model = "pgls", noconstant = FALSE, igls = FALSE,
  robust = FALSE, cluster = NULL, nmk = FALSE, aweight = NULL, pweight = NULL,
  cov = "unstructured", lamest = NULL, lambda = NULL, lamcap = 0.99, nopdfix = FALSE,
  pdfloor = 0.01, level = 0.95, iterate = 300, tolerance = 1e-7, tdelta = 1,
  time_freq = NULL, subset = NULL)
}
\arguments{
  \item{formula}{a formula \code{y ~ x1 + x2}. Time-series operators \code{L(x, k)}, \code{F(x, k)},
    \code{D(x, k)} and \code{S(x, k)} (calendar based, within panel) and factor variables
    (\code{factor(z)}) can be used; factor variables are not allowed with \code{fdgls}.}
  \item{data}{a data frame.}
  \item{ivar, tvar}{names of the panel variable and of the time variable (numeric, or Date together
    with \code{time_freq}).}
  \item{model}{\code{"pgls"}, \code{"regls"}, \code{"fegls"} or \code{"fdgls"}; the Stata abbreviations
    \code{"p"}, \code{"re"}, \code{"fe"}, \code{"fd"} and \code{"ols"} are accepted.}
  \item{noconstant}{suppress the constant (always the case for \code{fegls} and \code{fdgls}).}
  \item{igls}{iterated GLS.}
  \item{robust}{cluster-robust variance (clusters are the panels unless \code{cluster} is given).}
  \item{cluster}{name of a cluster variable that contains the panels (each panel in one cluster);
    implies \code{robust}.}
  \item{nmk}{small-sample adjustments; with \code{cov = "ar1"} also t and F statistics.}
  \item{aweight, pweight}{name of the weight variable. \code{pweight} implies \code{robust}; weights are
    not allowed with \code{regls} and must be constant within panel (except \code{aweight} with \code{pgls}).}
  \item{cov}{\code{"unstructured"} or \code{"ar1"}.}
  \item{lamest}{estimator of the AR(1) parameter: \code{"ac"} (pgls), \code{"fdbc"} (default for regls, the
    only choice for fegls and fdgls) or \code{"bl"} (regls).}
  \item{lambda}{fix the AR(1) parameter instead of estimating it.}
  \item{lamcap}{estimated lambda is capped at \code{+-lamcap} (pgls, regls) or \code{[-lamcap, 1]} (fegls, fdgls).}
  \item{nopdfix, pdfloor}{do not repair an Omega that is not positive definite (unbalanced panels); floor of
    the repair relative to the largest eigenvalue.}
  \item{level}{confidence level.}
  \item{iterate, tolerance}{iterated GLS: maximum number of iterations and tolerance on the coefficients.}
  \item{tdelta}{spacing of the time variable between two consecutive periods.}
  \item{time_freq}{\code{"year"}, \code{"quarter"}, \code{"month"}, \code{"week"} or \code{"day"} when \code{tvar}
    is a Date column.}
  \item{subset}{an expression evaluated in \code{data} selecting the estimation sample (Stata \code{if});
    time-series operators use the whole panel.}
}
\value{
An object of class \code{"xtgls2"}: a list with the coefficients, their covariance matrix
(\code{vcov}), standard errors, test statistics, \code{nobs}, \code{n_groups}, the AR(1) parameters
(\code{lambda}, \code{sigma_e}, \code{sigma_u}), the error covariance matrices (\code{omega},
\code{omega0}), fitted values and residuals aligned with \code{data}, per-panel scores
(\code{unit_scores}) and further components. Methods: \code{print}, \code{summary}, \code{coef},
\code{vcov}, \code{confint}, \code{nobs}, \code{predict}, \code{fitted}, \code{residuals}, \code{logLik}.
}
\details{
For panel \eqn{i}, \eqn{y_{0i} = T_i y_i}, \eqn{X_{0i} = T_i X_i} with \eqn{T_i = I} (pgls, regls), the
Helmert matrix of order \eqn{T_i} (fegls) or the first-difference matrix over calendar-adjacent periods
(fdgls); \eqn{\hat\beta = (\sum X_{0i}'\Omega_i^{-1}X_{0i})^{-1}\sum X_{0i}'\Omega_i^{-1}y_{0i}}.
\eqn{\Omega_i = S_i \Omega S_i'} where \eqn{\Omega} is estimated from first-step residuals (pairwise for
unbalanced panels) or, with \code{cov = "ar1"}, has the AR(1) structure.
}
\references{
Kiefer, N. M. (1980). Estimation of fixed effect models for time series of cross-sections with arbitrary
intertemporal covariance. \emph{Journal of Econometrics}, 14(2), 195-202.

Wooldridge, J. M. (2002, 2010). \emph{Econometric Analysis of Cross Section and Panel Data}. MIT Press.
}
\examples{
d <- read.csv(system.file("extdata", "sim_unbalanced.csv", package = "xtgls2"))
fit <- xtgls2(y ~ k + w, data = d, ivar = "id", tvar = "year", model = "fegls",
              cov = "ar1", robust = TRUE)
summary(fit)
confint(fit)
wald_xtgls2(fit, c("k", "w"))
}
