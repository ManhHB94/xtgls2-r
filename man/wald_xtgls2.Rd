\name{wald_xtgls2}
\alias{wald_xtgls2}
\title{Wald test after xtgls2}
\description{Wald test of linear restrictions \eqn{Rb = q}; by default the listed coefficients
(all slopes if \code{terms} is \code{NULL}) are tested to be jointly zero. With small-sample
statistics (\code{cov = "ar1"} and \code{nmk}) an F test is returned.}
\usage{wald_xtgls2(object, terms = NULL, R = NULL, q = NULL)}
\arguments{
  \item{object}{an object of class \code{"xtgls2"}.}
  \item{terms}{names of the coefficients tested jointly equal to zero.}
  \item{R}{restriction matrix whose columns follow \code{coef(object)}.}
  \item{q}{right-hand side (default zero).}
}
\value{A list with \code{statistic}, \code{df}, \code{p.value} and \code{kind} (\code{"chi2"} or \code{"F"}).}
