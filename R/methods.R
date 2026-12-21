## S3 methods for objects of class "xtgls2"

.est_label <- function(object) {
  base <- switch(object$model, pgls = "PGLS", regls = "REGLS", fegls = "FEGLS", fdgls = "FDGLS")
  paste0(if (isTRUE(object$spec$igls)) "Iterated GLS (" else "General GLS (", base, ")")
}

## @export
coef.xtgls2 <- function(object, ...) object$coefficients

## @export
vcov.xtgls2 <- function(object, ...) object$vcov

## @export
nobs.xtgls2 <- function(object, ...) object$nobs

## @export
fitted.xtgls2 <- function(object, ...) object$fitted

## @export
residuals.xtgls2 <- function(object, ...) object$resid

## @export
logLik.xtgls2 <- function(object, ...) {
  if (!is.finite(object$loglik)) return(structure(NA_real_, df = NA_real_, nobs = object$nobs, class = "logLik"))
  structure(object$loglik, df = object$df_ic, nobs = object$n_ic, class = "logLik")
}

## @export
confint.xtgls2 <- function(object, parm, level = object$level, ...) {
  cf <- object$coefficients
  pnames <- names(cf)
  if (missing(parm)) parm <- pnames else if (is.numeric(parm)) parm <- pnames[parm]
  a <- (1 - level) / 2
  crit <- if (object$small_sample) qt(1 - a, object$df_resid) else qnorm(1 - a)
  ci <- cbind(cf[parm] - crit * object$std.error[parm], cf[parm] + crit * object$std.error[parm])
  dimnames(ci) <- list(parm, paste(format(100 * c(a, 1 - a), trim = TRUE, digits = 3), "%"))
  ci
}

## @export
predict.xtgls2 <- function(object, newdata = NULL, type = c("xb", "residuals"), ...) {
  type <- match.arg(type)
  if (is.null(newdata)) return(if (type == "xb") object$fitted else object$resid)
  sp <- object$spec
  data <- as.data.frame(newdata)
  uid <- as.integer(factor(data[[sp$ivar]]))
  tval <- .time_values(data[[sp$tvar]], sp$time_freq)
  tt <- if (type == "xb") stats::delete.response(object$terms) else object$terms
  dz <- .design(tt, data, uid, tval, sp$tdelta, xlev = object$xlevels)
  mf <- dz$mf
  X <- model.matrix(attr(mf, "terms"), mf)
  xb <- as.vector(X[, names(object$coefficients), drop = FALSE] %*% object$coefficients)
  if (object$model == "fdgls") xb <- xb - dz$env$.lag1(xb)
  if (type == "xb") return(xb)
  yv <- as.numeric(model.response(mf))
  if (object$model == "fdgls") yv <- yv - dz$env$.lag1(yv)
  yv - xb
}

## @export
print.xtgls2 <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\n", .est_label(x), " estimation (xtgls2)\n", sep = "")
  cat("\nCall:\n", paste(deparse(x$call), collapse = "\n"), "\n", sep = "")
  cat("\nCoefficients:\n")
  print.default(format(x$coefficients, digits = digits), print.gap = 2L, quote = FALSE)
  cat("\n")
  invisible(x)
}

## @export
summary.xtgls2 <- function(object, ...) {
  tab <- cbind(Estimate = object$coefficients, `Std. Error` = object$std.error,
               stat = object$statistic, p = object$p.value)
  colnames(tab)[3:4] <- if (object$small_sample) c("t value", "Pr(>|t|)") else c("z value", "Pr(>|z|)")
  out <- c(list(coefficients = tab), object[setdiff(names(object), c("coefficients"))])
  class(out) <- "summary.xtgls2"
  out
}

## @export
print.summary.xtgls2 <- function(x, digits = max(3L, getOption("digits") - 3L), signif.stars = getOption("show.signif.stars"), ...) {
  sp <- x$spec
  cat("\n", .est_label(x), " estimation (xtgls2)\n", sep = "")
  cat("\nCall:\n", paste(deparse(x$call), collapse = "\n"), "\n\n", sep = "")
  cat(sprintf("Dependent variable: %s\n", sp$depvar))
  cat(sprintf("Error covariance:   %s\n", if (sp$ar1) "AR(1)" else "Unstructured"))
  vce <- if (sp$robust) {
    sprintf("Robust, clustered by %s (%d clusters)", if (is.null(sp$cluster)) sp$ivar else sp$cluster, x$n_clusters)
  } else "Nonrobust"
  cat(sprintf("Covariance:         %s\n", vce))
  cat(sprintf("Observations: %d   Panels: %d   Periods: %d   Obs per panel (min/avg/max): %d/%.1f/%d\n",
              x$nobs, x$n_groups, x$n_periods, as.integer(x$obs_per_group[1]), x$obs_per_group[2], as.integer(x$obs_per_group[3])))
  if (sp$ar1) {
    lab <- if (!is.null(sp$lambda)) "fixed" else toupper(sp$lamest)
    txt <- sprintf("lambda_%s = %.6f   sigma_e = %.6f", lab, x$lambda, x$sigma_e)
    if (x$model == "regls") txt <- paste0(txt, sprintf("   sigma_u = %.6f", x$sigma_u))
    cat("AR(1) parameters:   ", txt, "\n", sep = "")
  } else if (x$model == "regls" && is.finite(x$sigma_e)) {
    cat(sprintf("RE (Swamy-Arora):   sigma_e = %.6f   sigma_u = %.6f\n", x$sigma_e, x$sigma_u))
  }
  if (isTRUE(sp$igls)) cat(sprintf("Iterations:         %d (%s)\n", x$iterations, if (x$converged) "converged" else "NOT converged"))
  if (!is.null(sp$wtype)) cat(sprintf("Weights:            %s (mean %.6g)\n", sp$wtype, x$weights_mean))
  cat("\nCoefficients:\n")
  stats::printCoefmat(x$coefficients, digits = digits, signif.stars = signif.stars, has.Pvalue = TRUE, P.values = TRUE)
  cat("\n")
  if (x$df_m > 0) {
    if (x$small_sample) {
      cat(sprintf("F(%d, %d) = %.3f   Prob > F = %.4f\n", x$df_m, as.integer(x$df_resid), x$fvalue, x$f_p))
    } else {
      cat(sprintf("Wald chi2(%d) = %.3f   Prob > chi2 = %.4f\n", x$df_m, x$chi2, x$chi2_p))
    }
  }
  cat(sprintf("R-squared (descriptive): within = %.4f   between = %.4f   overall = %.4f\n",
              x$r2_within, x$r2_between, x$r2_overall))
  if (is.finite(x$loglik)) cat(sprintf("Log-likelihood = %.3f\n", x$loglik))
  for (nt in x$notes) cat("Note: ", nt, "\n", sep = "")
  if (length(x$dropped) > 0) cat("Note: dropped because of collinearity: ", paste(x$dropped, collapse = ", "), "\n", sep = "")
  invisible(x)
}

## Wald test after xtgls2
##
## Tests linear restrictions \code{R b = q}; by default the listed coefficients (all slopes if
## \code{terms} is \code{NULL}) are tested to be jointly zero.
## @param object an object of class \code{"xtgls2"}
## @param terms names of the coefficients to be tested jointly equal to zero
## @param R restriction matrix (columns in the order of \code{coef(object)})
## @param q right-hand side (default zero)
## @return a list with the statistic, degrees of freedom, p-value and its kind (chi2 or F)
## @export
wald_xtgls2 <- function(object, terms = NULL, R = NULL, q = NULL) {
  b <- object$coefficients
  k <- length(b)
  if (is.null(R)) {
    if (is.null(terms)) terms <- setdiff(names(b), "(Intercept)")
    R <- matrix(0, length(terms), k, dimnames = list(NULL, names(b)))
    for (i in seq_along(terms)) R[i, terms[i]] <- 1
  }
  R <- matrix(R, ncol = k)
  if (is.null(q)) q <- rep(0, nrow(R))
  d <- as.vector(R %*% b - q)
  M <- R %*% object$vcov %*% t(R)
  stat <- as.numeric(t(d) %*% solve(M, d))
  df <- nrow(R)
  if (object$small_sample) {
    f <- stat / df
    return(list(statistic = f, df = c(df, object$df_resid), p.value = pf(f, df, object$df_resid, lower.tail = FALSE), kind = "F"))
  }
  list(statistic = stat, df = df, p.value = pchisq(stat, df, lower.tail = FALSE), kind = "chi2")
}
