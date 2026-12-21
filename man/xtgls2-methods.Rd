\name{xtgls2-methods}
\alias{print.xtgls2}
\alias{summary.xtgls2}
\alias{print.summary.xtgls2}
\alias{coef.xtgls2}
\alias{vcov.xtgls2}
\alias{nobs.xtgls2}
\alias{fitted.xtgls2}
\alias{residuals.xtgls2}
\alias{logLik.xtgls2}
\alias{confint.xtgls2}
\alias{predict.xtgls2}
\title{Methods for xtgls2 objects}
\description{Standard accessor, summary and prediction methods for objects returned by \code{\link{xtgls2}}.}
\usage{
\method{print}{xtgls2}(x, digits = max(3L, getOption("digits") - 3L), ...)
\method{summary}{xtgls2}(object, ...)
\method{print}{summary.xtgls2}(x, digits = max(3L, getOption("digits") - 3L),
  signif.stars = getOption("show.signif.stars"), ...)
\method{coef}{xtgls2}(object, ...)
\method{vcov}{xtgls2}(object, ...)
\method{nobs}{xtgls2}(object, ...)
\method{fitted}{xtgls2}(object, ...)
\method{residuals}{xtgls2}(object, ...)
\method{logLik}{xtgls2}(object, ...)
\method{confint}{xtgls2}(object, parm, level = object$level, ...)
\method{predict}{xtgls2}(object, newdata = NULL, type = c("xb", "residuals"), ...)
}
\arguments{
  \item{x, object}{an object of class \code{"xtgls2"} (or its summary).}
  \item{digits}{number of significant digits.}
  \item{signif.stars}{show significance stars.}
  \item{parm}{coefficients (names or numbers) for which confidence intervals are computed.}
  \item{level}{confidence level.}
  \item{newdata}{a data frame containing the panel and time variables and the regressors; \code{NULL}
    returns the values for the estimation sample.}
  \item{type}{\code{"xb"} for the linear prediction, \code{"residuals"} for the residuals;
    for \code{fdgls} both refer to first differences.}
  \item{...}{further arguments (ignored).}
}
\value{\code{fitted} and \code{residuals} are aligned with the rows of the estimation data, with
\code{NA} outside the estimation sample.}
