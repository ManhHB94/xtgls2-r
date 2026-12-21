## User interface of xtgls2: formula, data, panel and time variables, Stata-like options.

.models <- c(pgls = "pgls", p = "pgls", ols = "pgls", pooled = "pgls",
             regls = "regls", re = "regls", random = "regls",
             fegls = "fegls", fe = "fegls", fixed = "fegls",
             fdgls = "fdgls", fd = "fdgls", firstdiff = "fdgls")
.model_code <- c(pgls = 1L, regls = 2L, fegls = 3L, fdgls = 4L)

## time values: numeric, or Date together with time_freq
.time_values <- function(x, freq = NULL) {
  if (inherits(x, "POSIXt")) x <- as.Date(x)
  if (inherits(x, "Date")) {
    if (is.null(freq)) stop("tvar is a Date column: give time_freq ('year', 'quarter', 'month', 'week' or 'day')", call. = FALSE)
    freq <- switch(tolower(freq), y = "year", q = "quarter", m = "month", w = "week", d = "day", tolower(freq))
    lt <- as.POSIXlt(x)
    yr <- lt$year + 1900
    return(switch(freq, year = yr, quarter = yr * 4 + lt$mon %/% 3, month = yr * 12 + lt$mon,
                  week = floor(as.numeric(x) / 7), day = as.numeric(x),
                  stop("unknown time_freq", call. = FALSE)))
  }
  if (!is.numeric(x)) stop("tvar must be numeric or Date", call. = FALSE)
  as.numeric(x)
}

## environment holding the time-series operators L(), F(), D(), S() of the panel (calendar based)
.ts_env <- function(uid, tval, tdelta, parent) {
  env <- new.env(parent = parent)
  key <- function(u, t) paste0(u, "_", formatC(round(t / tdelta, 8), format = "f", digits = 8))
  keys <- key(uid, tval)
  lagk <- function(x, k) x[match(key(uid, tval - k * tdelta), keys)]
  env$L <- function(x, k = 1) { x <- as.numeric(x); if (k == 0) x else lagk(x, k) }
  env$F <- function(x, k = 1) { x <- as.numeric(x); if (k == 0) x else lagk(x, -k) }
  env$D <- function(x, k = 1) { x <- as.numeric(x); for (i in seq_len(k)) x <- x - lagk(x, 1); x }
  env$S <- function(x, k = 1) { x <- as.numeric(x); x - lagk(x, k) }
  env$.lag1 <- function(x) lagk(as.numeric(x), 1)
  env
}

.design <- function(tt, data, uid, tval, tdelta, xlev = NULL) {
  env <- .ts_env(uid, tval, tdelta, parent = environment(tt))
  attr(tt, ".Environment") <- env
  mf <- if (is.null(xlev)) model.frame(tt, data = data, na.action = na.pass)
        else model.frame(tt, data = data, na.action = na.pass, xlev = xlev)
  list(tt = tt, mf = mf, env = env)
}

## General GLS estimators for large-N, fixed-T panel data
##
## See the package documentation.
## @export
xtgls2 <- function(formula, data, ivar, tvar, model = "pgls", noconstant = FALSE, igls = FALSE,
                   robust = FALSE, cluster = NULL, nmk = FALSE, aweight = NULL, pweight = NULL,
                   cov = "unstructured", lamest = NULL, lambda = NULL, lamcap = 0.99,
                   nopdfix = FALSE, pdfloor = 0.01, level = 0.95, iterate = 300, tolerance = 1e-7,
                   tdelta = 1, time_freq = NULL, subset = NULL) {
  cl <- match.call()
  ## ----- options
  m <- .models[tolower(model[1])]
  if (is.na(m)) stop("model must be pgls, regls, fegls or fdgls", call. = FALSE)
  model <- unname(m)
  mcode <- .model_code[[model]]
  noconstant <- isTRUE(noconstant) || model %in% c("fegls", "fdgls")
  if (!is.null(aweight) && !is.null(pweight)) stop("specify only one of aweight and pweight", call. = FALSE)
  wvar <- if (!is.null(aweight)) aweight else pweight
  wtype <- if (!is.null(aweight)) "aweight" else if (!is.null(pweight)) "pweight" else NULL
  if (!is.null(wvar) && model == "regls") stop("weights are not allowed with regls", call. = FALSE)
  robust <- isTRUE(robust) || !is.null(cluster) || identical(wtype, "pweight")
  cv <- tolower(cov[1])
  ar1 <- if (cv %in% c("unstructured", "unstr", "un", "unrestricted")) FALSE
         else if (cv == "ar1") TRUE else stop("cov must be 'unstructured' or 'ar1'", call. = FALSE)
  if ((!is.null(lamest) || !is.null(lambda)) && !ar1) stop("lamest and lambda require cov = 'ar1'", call. = FALSE)
  if (!is.null(lamest)) {
    lamest <- tolower(lamest)
    if (!lamest %in% c("ac", "fdbc", "bl")) stop("lamest must be ac, fdbc or bl", call. = FALSE)
    if (lamest == "ac" && model != "pgls") stop("lamest = 'ac' is only available with pgls", call. = FALSE)
    if (lamest == "bl" && model != "regls") stop("lamest = 'bl' is only available with regls", call. = FALSE)
    if (lamest == "fdbc" && model == "pgls") stop("lamest = 'fdbc' is not available with pgls (use 'ac')", call. = FALSE)
  }
  lamest_used <- if (!is.null(lamest)) lamest else if (model == "pgls") "ac" else "fdbc"
  if (!is.null(lambda)) {
    if ((model %in% c("pgls", "regls") && !(lambda > -1 && lambda < 1)) ||
        (model %in% c("fegls", "fdgls") && !(lambda > -1 && lambda <= 1)))
      stop("lambda must lie in (-1, 1) (fegls, fdgls: (-1, 1])", call. = FALSE)
  }
  if (!(lamcap > 0 && lamcap < 1)) stop("lamcap must be in (0, 1)", call. = FALSE)
  if (!(pdfloor > 0 && pdfloor < 1)) stop("pdfloor must be in (0, 1)", call. = FALSE)
  if (!inherits(formula, "formula")) stop("formula must be a formula, e.g. y ~ x1 + x2", call. = FALSE)
  data <- as.data.frame(data)
  for (v in c(ivar, tvar)) if (!v %in% names(data)) stop(sprintf("variable '%s' not found", v), call. = FALSE)
  sub_expr <- substitute(subset)
  subs <- NULL
  if (!is.null(sub_expr)) {
    subs <- eval(sub_expr, data, parent.frame())
    if (!is.logical(subs)) stop("subset must evaluate to a logical vector", call. = FALSE)
    subs <- subs & !is.na(subs)
  }

  ## ----- design matrix (time-series operators are evaluated on the whole panel, then the subset is applied)
  uid_raw <- data[[ivar]]
  tval <- .time_values(data[[tvar]], time_freq)
  uidf <- factor(uid_raw)
  uid_all <- as.integer(uidf)
  tt0 <- terms(formula, data = data)
  dz <- .design(tt0, data, uid_all, tval, tdelta)
  mf <- dz$mf
  mt <- attr(mf, "terms")
  if (model == "fdgls" && ncol(mf) > 1) {
    isf <- vapply(mf[-1], function(v) is.factor(v) || is.character(v) || is.logical(v), logical(1))
    if (any(isf)) stop("factor variables not allowed with fdgls", call. = FALSE)
  }
  y <- as.numeric(model.response(mf))
  X <- model.matrix(mt, mf)
  hascons <- !noconstant && "(Intercept)" %in% colnames(X)
  if (!hascons) X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  if (ncol(X) == 0) stop("no regressors", call. = FALSE)
  cpos <- if (hascons) 1L else NULL
  names_all <- colnames(X)
  xlevels <- lapply(mf[vapply(mf, is.factor, logical(1))], levels)

  ok <- is.finite(y) & rowSums(!is.finite(X)) == 0 & is.finite(tval) & !is.na(uid_raw)
  if (!is.null(subs)) ok <- ok & subs
  wv <- NULL
  if (!is.null(wvar)) {
    if (!wvar %in% names(data)) stop(sprintf("variable '%s' not found", wvar), call. = FALSE)
    wv <- as.numeric(data[[wvar]])
    if (any(wv < 0, na.rm = TRUE)) stop("negative weights are not allowed", call. = FALSE)
    ok <- ok & is.finite(wv) & wv > 0
  }
  clid <- NULL
  if (!is.null(cluster)) {
    if (!cluster %in% names(data)) stop(sprintf("variable '%s' not found", cluster), call. = FALSE)
    clv <- data[[cluster]]
    ok <- ok & !is.na(clv)
    clid <- as.integer(factor(clv))
  }
  if (!any(ok)) .xt_error("no observations")
  pos <- which(ok)
  ufac <- factor(uid_raw[pos])
  ucodes <- as.integer(ufac)
  wsel <- if (!is.null(wv)) wv[pos] else NULL
  if (!is.null(wsel)) {
    wmin <- as.vector(tapply(wsel, ucodes, min))
    wmax <- as.vector(tapply(wsel, ucodes, max))
    if (any(wmax - wmin > 1e-12 * pmax(1, wmax)) && !(identical(wtype, "aweight") && model == "pgls"))
      .xt_error("weights must be constant within panel (only aweights with pgls may vary)")
  }

  eng <- .fit_engine(y[pos], X[pos, , drop = FALSE], ucodes, tval[pos], mcode, cpos, w = wsel,
                     clid = if (!is.null(clid)) clid[pos] else NULL, igls = igls, robust = robust,
                     nmk = nmk, ar1 = ar1, lamest = if (ar1) lamest_used else NULL, lam_fix = lambda,
                     lamcap = lamcap, nopdfix = nopdfix, pdfloor = pdfloor, maxit = iterate,
                     tol = tolerance, tdelta = tdelta)

  kept <- names_all[eng$keep]
  dropped <- names_all[!eng$keep]
  b <- stats::setNames(eng$b, kept)
  V <- eng$V
  dimnames(V) <- list(kept, kept)
  Vmb <- eng$Vmb
  dimnames(Vmb) <- list(kept, kept)
  se <- stats::setNames(sqrt(diag(V)), kept)
  stat <- b / se
  small <- isTRUE(eng$tmode)
  pval <- if (small) 2 * pt(abs(stat), eng$df_r, lower.tail = FALSE) else 2 * pnorm(abs(stat), lower.tail = FALSE)
  fvalue <- NA_real_; f_p <- NA_real_; chi2_p <- NA_real_
  if (small && eng$df_m > 0) {
    fvalue <- eng$chi2 / eng$df_m
    f_p <- pf(fvalue, eng$df_m, eng$df_r, lower.tail = FALSE)
  } else if (eng$df_m > 0) {
    chi2_p <- pchisq(eng$chi2, eng$df_m, lower.tail = FALSE)
  }
  notes <- character(0)
  if (eng$nsing > 0) {
    what <- if (model == "fegls") "no within variation" else "no usable first difference"
    notes <- c(notes, sprintf("%d singleton panel(s) dropped (%s)", eng$nsing, what))
  }
  if (eng$omega_nfix > 0)
    notes <- c(notes, sprintf("Omega was not positive definite (smallest eigenvalue %.4g); eigenvalues below %g x the largest were raised (%d of %d iteration(s))",
                              eng$omega_mineig, pdfloor, eng$omega_nfix, eng$iterations))
  if (ar1 && isTRUE(eng$lam_capped))
    notes <- c(notes, sprintf("estimated lambda (%.4f) was capped at %.4f (lamcap)", eng$lam_raw, eng$lam))
  if (igls && !eng$converged) notes <- c(notes, "iterated GLS did not converge")

  nd <- nrow(data)
  fit_full <- rep(NA_real_, nd)
  fit_full[pos[eng$rows_used]] <- eng$fitted
  res_full <- rep(NA_real_, nd)
  res_full[pos[eng$rows_used]] <- eng$resid
  smp <- rep(FALSE, nd)
  smp[pos[eng$rows_used]] <- TRUE
  Sc <- eng$scores
  dimnames(Sc) <- list(levels(ufac)[eng$units], kept)

  out <- list(
    call = cl, formula = formula, terms = mt, xlevels = xlevels, model = model,
    coefficients = b, vcov = V, vcov_model = Vmb, std.error = se, statistic = stat, p.value = pval,
    small_sample = small, nobs = eng$nobs, n_groups = eng$N, n_periods = eng$T,
    n_clusters = eng$nC, df_m = eng$df_m, df_resid = if (small) eng$df_r else NA_real_,
    chi2 = eng$chi2, chi2_p = chi2_p, fvalue = fvalue, f_p = f_p, level = level,
    r2_overall = eng$r2_o, r2_within = eng$r2_w, r2_between = eng$r2_b, loglik = eng$ll,
    n_ic = eng$n_ic, df_ic = eng$df_ic, iterations = eng$iterations, converged = eng$converged,
    lambda = eng$lam, lambda_raw = eng$lam_raw, sigma_e = eng$sigma_e, sigma_u = eng$sigma_u,
    sigma_eta = eng$sigma_eta, theta = c(min = eng$theta_min, mean = eng$theta_avg, max = eng$theta_max),
    omega = eng$Omega, omega0 = eng$Omega0, omega_repairs = eng$omega_nfix,
    omega_min_eigenvalue = eng$omega_mineig, n_singletons = eng$nsing, weights_mean = eng$wmean,
    weights_vary = eng$wvary, tdiff = eng$tdiff, periods = eng$tg, dropped = dropped, notes = notes,
    obs_per_group = c(min = eng$g_min, mean = eng$g_avg, max = eng$g_max),
    unit_scores = Sc, fitted = fit_full, resid = res_full, sample = smp,
    spec = list(ivar = ivar, tvar = tvar, tdelta = tdelta, time_freq = time_freq, hascons = hascons,
                names_all = names_all, keep = eng$keep, igls = igls, ar1 = ar1, robust = robust,
                cluster = cluster, nmk = nmk, wtype = wtype, lamest = lamest_used, lambda = lambda,
                depvar = deparse(formula[[2]]))
  )
  class(out) <- "xtgls2"
  out
}
