## Numerical engine of xtgls2 (matrix formulas, unbalanced panels).
##
## Data layout: panels in rows, the T distinct time values of the estimation sample in
## columns (zero-filled where a panel is not observed; M is the observed-cell indicator).
## The regressors are kept as a list of N x T matrices (one per column of X).

.xt_error <- function(msg) {
  stop(structure(class = c("xtgls2_error", "error", "condition"),
                 list(message = msg, call = NULL)))
}

.sym <- function(A) 0.5 * (A + t(A))

.helmert <- function(T) {
  H <- matrix(0, T - 1, T)
  for (r in seq_len(T - 1)) {
    H[r, seq_len(r)] <- 1 / sqrt(r * (r + 1))
    H[r, r + 1] <- -r / sqrt(r * (r + 1))
  }
  H
}

.pinv <- function(S, tol = 1e-12) {
  s <- svd(S)
  pos <- s$d > tol * max(s$d)
  s$v[, pos, drop = FALSE] %*% (t(s$u[, pos, drop = FALSE]) / s$d[pos])
}

.is_pd <- function(S) {
  ev <- tryCatch(eigen(.sym(S), symmetric = TRUE, only.values = TRUE)$values,
                 error = function(e) NULL)
  if (is.null(ev) || any(!is.finite(ev))) return(FALSE)
  mx <- max(ev)
  mx > 0 && min(ev) > 1e-10 * mx
}

## columns that are neither (numerically) constant after the transformation nor collinear
.keep_columns <- function(Xs, Xraw) {
  ssr <- colSums(Xraw^2)
  sst <- colSums(Xs^2)
  keep <- (sst > 1e-24 * ssr) & (ssr > 0)
  ix <- which(keep)
  if (length(ix) == 0) return(keep)
  G <- crossprod(Xs[, ix, drop = FALSE])
  d <- sqrt(diag(G))
  Gs <- G / outer(d, d)
  chosen <- integer(0)
  for (j in seq_along(ix)) {
    if (length(chosen) == 0) {
      piv <- 1
    } else {
      piv <- 1 - sum(Gs[chosen, j] * solve(Gs[chosen, chosen, drop = FALSE], Gs[chosen, j]))
    }
    if (piv > 1e-10) chosen <- c(chosen, j) else keep[ix[j]] <- FALSE
  }
  keep
}

## group the panels by their pattern of observed cells
.patterns <- function(mask) {
  N <- nrow(mask)
  T <- ncol(mask)
  if (T <= 40) {
    key <- as.numeric(mask %*% (2^(seq_len(T) - 1)))
  } else {
    key <- apply(mask, 1, function(r) paste(as.integer(r), collapse = ""))
  }
  groups <- split(seq_len(N), key)
  lapply(unname(groups), function(idx) list(mask = mask[idx[1], ], idx = idx))
}

.pdfix <- function(Om, floor) {
  e <- eigen(.sym(Om), symmetric = TRUE)
  lam <- e$values
  lmin <- min(lam)
  fl <- floor * max(abs(lam))
  lam <- ifelse(lam < fl, fl, lam)
  list(Om = .sym(e$vectors %*% (lam * t(e$vectors))), lmin = lmin)
}

.xb <- function(Xl, b) Reduce(`+`, Map(function(m, bj) m * bj, Xl, b))

## ---------------------------------------------------------------------------------------------
## AR(1) building blocks
## ---------------------------------------------------------------------------------------------
.gamma_ar1 <- function(lam, Lg) (lam^Lg) / (1 - lam^2)

.gmat <- function(lam, Lg) {
  if (abs(lam - 1) < 1e-14) return(Lg / 2)
  (1 - lam^Lg) / (1 - lam^2)
}

.ar1_omega <- function(model, lam, Lg, A) {
  if (model <= 2) return(.gamma_ar1(lam, Lg))
  .sym(-A %*% .gmat(lam, Lg) %*% t(A))
}

.adjm <- function(adjc, N) matrix(adjc, N, length(adjc), byrow = TRUE)

.lam_ac <- function(U, Mf, adjc) {
  N <- nrow(U); T <- ncol(U)
  Pm <- Mf[, -1, drop = FALSE] * Mf[, -T, drop = FALSE] * .adjm(adjc, N)
  den <- sum(Pm * U[, -T, drop = FALSE]^2)
  if (den <= 0) return(list(lam = NA_real_, n = 0L))
  list(lam = sum(Pm * U[, -1, drop = FALSE] * U[, -T, drop = FALSE]) / den, n = sum(Pm))
}

.diff_residuals <- function(U, Mf, adjc) {
  N <- nrow(U); T <- ncol(U)
  Dm <- (Mf[, -1, drop = FALSE] * Mf[, -T, drop = FALSE]) * .adjm(adjc, N)
  list(Du = (U[, -1, drop = FALSE] - U[, -T, drop = FALSE]) * Dm, Dm = Dm)
}

.lam_fdbc <- function(Du, Dm) {
  Tm <- ncol(Du)
  if (Tm < 2) return(list(lam = NA_real_, n = 0L))
  Pm <- Dm[, -1, drop = FALSE] * Dm[, -Tm, drop = FALSE]
  den <- sum(Pm * Du[, -Tm, drop = FALSE]^2)
  if (den <= 0) return(list(lam = NA_real_, n = 0L))
  list(lam = 2 * sum(Pm * Du[, -1, drop = FALSE] * Du[, -Tm, drop = FALSE]) / den + 1, n = sum(Pm))
}

.lam_bl <- function(U, Mf, Lg) {
  S <- crossprod(U)
  Nn <- crossprod(Mf)
  q <- numeric(3)
  for (s in 0:2) {
    sel <- abs(Lg - s) < 1e-8
    d <- sum(Nn[sel])
    if (d <= 0) return(list(lam = NA_real_, n = 0L))
    q[s + 1] <- sum(S[sel]) / d
  }
  if (q[1] - q[2] == 0) return(list(lam = NA_real_, n = 0L))
  list(lam = (q[2] - q[3]) / (q[1] - q[2]), n = as.integer(sum(Nn[abs(Lg - 1) < 1e-8]) / 2))
}

## OLS on the calendar first differences (slope columns); residuals on the (N, T-1) grid
.fd_ols_residuals <- function(Xw, yw, M, adjc, slp) {
  N <- nrow(M); T <- ncol(M)
  Dm <- (M[, -1, drop = FALSE] & M[, -T, drop = FALSE] & .adjm(adjc, N)) * 1
  dY <- (yw[, -1, drop = FALSE] - yw[, -T, drop = FALSE]) * Dm
  if (length(slp) == 0) return(list(Du = dY, Dm = Dm))
  Xd <- do.call(cbind, lapply(slp, function(j)
    as.vector((Xw[[j]][, -1, drop = FALSE] - Xw[[j]][, -T, drop = FALSE]) * Dm)))
  Xr <- do.call(cbind, lapply(slp, function(j) as.vector(Xw[[j]])))
  yd <- as.vector(dY)
  kp <- .keep_columns(Xd, Xr)
  if (any(kp)) {
    Xk <- Xd[, kp, drop = FALSE]
    du <- yd - as.vector(Xk %*% solve(crossprod(Xk), crossprod(Xk, yd)))
  } else {
    du <- yd
  }
  list(Du = matrix(du, nrow(dY), ncol(dY)) * Dm, Dm = Dm)
}

## every panel observed over a single run of calendar-consecutive periods?
.contiguous <- function(Mf, adjc) {
  N <- nrow(Mf); T <- ncol(Mf)
  Pm <- matrix(0, N, T)
  Pm[, -1] <- Mf[, -1, drop = FALSE] * Mf[, -T, drop = FALSE] * .adjm(adjc, N)
  all(rowSums(Mf * (1 - Pm)) == 1)
}

## Prais-Winsten transform on runs of calendar-consecutive observed periods
.pw_apply <- function(V, Mf, adjc, lam) {
  N <- nrow(V); T <- ncol(V)
  Pm <- matrix(0, N, T)
  Pm[, -1] <- Mf[, -1, drop = FALSE] * Mf[, -T, drop = FALSE] * .adjm(adjc, N)
  St <- Mf * (1 - Pm)
  Vp <- matrix(0, N, T)
  Vp[, -1] <- V[, -T, drop = FALSE]
  list(V = St * sqrt(1 - lam^2) * V + Pm * (V - lam * Vp), St = St)
}

.re_pw <- function(U, Mf, adjc, lam, kre) {
  N <- nrow(U)
  pw <- .pw_apply(U, Mf, adjc, lam)
  Us <- pw$V
  St <- pw$St
  Ti <- rowSums(Mf)
  alpha <- sqrt((1 + lam) / (1 - lam))
  d2 <- alpha^2 + (Ti - 1)
  f <- (alpha * rowSums(St * Us) + rowSums((Mf - St) * Us)) / d2
  ss <- sum(St * (Us - alpha * f)^2) + sum((Mf - St) * (Us - f)^2)
  den <- sum(Ti - 1) - kre
  if (den <= 0) .xt_error("regls with cov(ar1): not enough degrees of freedom for the variance components")
  s2 <- ss / den
  su2 <- max(0, (sum(d2 * f^2) - N * s2) / ((1 - lam)^2 * sum(d2)))
  list(s2 = s2, su2 = su2)
}

.re_wls <- function(U, Mf, Lg, lam) {
  T <- ncol(U)
  S <- crossprod(U)
  Nn <- crossprod(Mf)
  W <- Nn * outer(seq_len(T), seq_len(T), "<=")
  Z <- lam^Lg
  Y <- S / ifelse(Nn > 0, Nn, 1)
  a11 <- sum(W); a12 <- sum(W * Z); a22 <- sum(W * Z^2)
  b1 <- sum(W * Y); b2 <- sum(W * Z * Y)
  d <- a11 * a22 - a12^2
  su2 <- (a22 * b1 - a12 * b2) / d
  se <- (a11 * b2 - a12 * b1) / d
  if (su2 < 0) {
    su2 <- 0
    se <- b2 / a22
  }
  if (se <= 0) .xt_error("regls with cov(ar1): the variance of the idiosyncratic error is not positive")
  list(s2 = se * (1 - lam^2), su2 = su2)
}

## one-way random effects (Swamy-Arora, as xtreg, re): residuals and variance components
.re_first_step <- function(Y, Xl, M, cpos) {
  N <- nrow(Y); T <- ncol(Y); k <- length(Xl)
  Mf <- M * 1
  Ti <- rowSums(Mf)
  nn <- sum(Ti)
  yb <- rowSums(Y * Mf) / Ti
  Xb <- do.call(cbind, lapply(Xl, function(m) rowSums(m * Mf) / Ti))
  ix <- setdiff(seq_len(k), cpos)
  ywd <- as.vector((Y - yb) * Mf)
  if (length(ix) > 0) {
    Xwd <- do.call(cbind, lapply(ix, function(j) as.vector((Xl[[j]] - Xb[, j]) * Mf)))
    Xr <- do.call(cbind, lapply(ix, function(j) as.vector(Xl[[j]] * Mf)))
    kp <- .keep_columns(Xwd, Xr)
    Xwd <- Xwd[, kp, drop = FALSE]
  } else {
    Xwd <- matrix(0, length(ywd), 0)
  }
  if (ncol(Xwd) > 0) {
    rssw <- sum(lm.fit(Xwd, ywd)$residuals^2)
  } else {
    rssw <- sum(ywd^2)
  }
  Kw <- ncol(Xwd)
  if (nn - N - Kw <= 0) .xt_error("regls: not enough degrees of freedom to estimate the variance components")
  se2 <- rssw / (nn - N - Kw)
  fb <- lm.fit(Xb, yb)
  rssb <- sum(fb$residuals^2)
  Kb <- fb$rank
  if (N - Kb <= 0) .xt_error("regls: not enough panels to estimate the between regression")
  sB2 <- rssb / (N - Kb)
  Tbar <- if (min(Ti) == max(Ti)) Ti[1] else N / sum(1 / Ti)
  su2 <- max(0, sB2 - se2 / Tbar)
  th <- if (su2 > 0) 1 - sqrt(se2 / (se2 + Ti * su2)) else numeric(N)
  yq <- (Y - th * yb) * Mf
  Xq <- do.call(cbind, lapply(seq_len(k), function(j) as.vector((Xl[[j]] - th * Xb[, j]) * Mf)))
  b <- as.vector(solve(crossprod(Xq), crossprod(Xq, as.vector(yq))))
  list(u = (Y - .xb(Xl, b)) * Mf, b = b, se2 = se2, su2 = su2, theta = th)
}

.r2_corr <- function(a, b, w) {
  sw <- sum(w)
  ma <- sum(w * a) / sw
  mb <- sum(w * b) / sw
  cab <- sum(w * (a - ma) * (b - mb))
  vaa <- sum(w * (a - ma)^2)
  vbb <- sum(w * (b - mb)^2)
  if (vaa <= 0 || vbb <= 0) return(NA_real_)
  cab^2 / (vaa * vbb)
}

## descriptive R-squared (overall, within, between): squared weighted correlations
.rsq <- function(Y, xb, wn, M) {
  Mf <- M * 1
  wk <- wn * Mf
  Ti <- rowSums(Mf)
  dm <- function(V) (V - rowSums(V * Mf) / Ti) * Mf
  r2o <- .r2_corr(as.vector(Y * Mf), as.vector(xb * Mf), as.vector(wk))
  r2w <- .r2_corr(as.vector(dm(Y)), as.vector(dm(xb)), as.vector(wk))
  r2b <- .r2_corr(rowSums(Y * Mf) / Ti, rowSums(xb * Mf) / Ti, rowSums(wk) / Ti)
  c(r2o, r2w, r2b)
}

.grid <- function(uid, tval, tdelta) {
  units <- sort(unique(uid))
  uix <- match(uid, units)
  tg <- sort(unique(tval))
  tix <- match(tval, tg)
  N <- length(units)
  T <- length(tg)
  M <- matrix(FALSE, N, T)
  M[cbind(uix, tix)] <- TRUE
  if (sum(M) != length(uid)) .xt_error("repeated time values within panel")
  adjc <- if (T > 1) abs(diff(tg) / tdelta - 1) < 1e-8 else logical(0)
  list(units = units, uix = uix, tg = tg, tix = tix, M = M, adjc = adjc)
}

## ---------------------------------------------------------------------------------------------
## the estimation itself: model = 1 pgls, 2 regls, 3 fegls, 4 fdgls
## ---------------------------------------------------------------------------------------------
.stack <- function(Xl) do.call(cbind, lapply(Xl, as.vector))

.fit_engine <- function(y, X, uid, tval, model, cpos, w = NULL, clid = NULL, igls = FALSE,
                        robust = FALSE, nmk = FALSE, ar1 = FALSE, lamest = NULL, lam_fix = NULL,
                        lamcap = 0.99, nopdfix = FALSE, pdfloor = 0.01, maxit = 300,
                        tol = 1e-7, tdelta = 1) {
  n <- length(y)
  k0 <- ncol(X)
  lamest_code <- if (is.null(lamest)) 0L else match(lamest, c("ac", "fdbc", "bl"))

  ## ----- panels with nothing to contribute (fegls: one observation; fdgls: no first difference)
  rows <- seq_len(n)
  nsing <- 0L
  repeat {
    g <- .grid(uid[rows], tval[rows], tdelta)
    N <- nrow(g$M)
    T <- ncol(g$M)
    if (model >= 3 && T < 2) .xt_error("fegls and fdgls need at least two periods")
    if (model == 3) {
      bad <- rowSums(g$M) < 2
    } else if (model == 4) {
      Dm_all <- g$M[, -1, drop = FALSE] & g$M[, -T, drop = FALSE] & .adjm(g$adjc, N)
      bad <- rowSums(Dm_all) == 0
    } else {
      bad <- rep(FALSE, N)
    }
    if (!any(bad)) break
    nsing <- nsing + sum(bad)
    rows <- rows[!(uid[rows] %in% g$units[bad])]
    if (length(rows) == 0) .xt_error("no observations left after dropping the panels without usable observations")
  }
  units <- g$units; uix <- g$uix; tg <- g$tg; tix <- g$tix; M <- g$M; adjc <- g$adjc
  Mf <- M * 1
  Lg <- abs(outer(tg, tg, "-")) / tdelta
  tgap <- any(!adjc)

  ## ----- weights: normalised to mean one, data multiplied by sqrt(weight)
  if (!is.null(w)) {
    wv <- w[rows]
    wmean <- mean(wv)
    wn_rows <- wv / wmean
    wmin <- as.vector(tapply(wv, uix, min))
    wmax <- as.vector(tapply(wv, uix, max))
    wvary <- any(wmax - wmin > 1e-12 * pmax(1, abs(wmax)))
  } else {
    wmean <- 1
    wvary <- FALSE
    wn_rows <- rep(1, length(rows))
  }
  sw_rows <- sqrt(wn_rows)

  fill <- function(v) {
    m <- matrix(0, N, T)
    m[cbind(uix, tix)] <- v
    m
  }
  Xg <- lapply(seq_len(k0), function(j) fill(X[rows, j]))
  yg <- fill(y[rows])
  swg <- fill(sw_rows)
  wng <- fill(wn_rows)
  Xw <- lapply(Xg, function(m) m * swg)
  yw <- yg * swg

  ## ----- transformation of the model
  A <- NULL; Hf <- NULL; tdiff <- NULL
  if (model %in% c(1, 2)) {
    Xs <- Xw; ys <- yw; ms <- M; To <- T
  } else if (model == 3) {
    Ti <- rowSums(Mf)
    Hf <- .helmert(T)
    Xs <- lapply(Xw, function(m) ((m - rowSums(m) / Ti) * Mf) %*% t(Hf))
    ys <- ((yw - rowSums(yw) / Ti) * Mf) %*% t(Hf)
    To <- T - 1
    ms <- matrix(TRUE, N, To)
    A <- Hf
  } else {
    Dm_all <- M[, -1, drop = FALSE] & M[, -T, drop = FALSE] & .adjm(adjc, N)
    kc <- colSums(Dm_all) > 0
    Dmk <- Dm_all[, kc, drop = FALSE] * 1
    Xs <- lapply(Xw, function(m) (m[, -1, drop = FALSE] - m[, -T, drop = FALSE])[, kc, drop = FALSE] * Dmk)
    ys <- (yw[, -1, drop = FALSE] - yw[, -T, drop = FALSE])[, kc, drop = FALSE] * Dmk
    ms <- Dm_all[, kc, drop = FALSE]
    To <- sum(kc)
    Afull <- matrix(0, T - 1, T)
    Afull[cbind(seq_len(T - 1), seq_len(T - 1))] <- -1
    Afull[cbind(seq_len(T - 1), 2:T)] <- 1
    A <- Afull[kc, , drop = FALSE]
    tdiff <- tg[-1][kc]
  }

  keep <- .keep_columns(.stack(Xs), .stack(Xw))
  if (!any(keep)) .xt_error("no regressor left after removing collinear variables")
  Xs <- Xs[keep]; Xw <- Xw[keep]; Xg <- Xg[keep]
  k <- sum(keep)
  cposk <- if (!is.null(cpos) && keep[cpos]) sum(keep[seq_len(cpos)]) else NULL
  slp <- setdiff(seq_len(k), cposk)

  msf <- ms * 1
  unbal <- if (model <= 3) !all(M) else !all(ms)
  nobs <- if (model == 3) sum(M) else sum(ms)
  kk <- if (nmk) k else 0
  pats <- .patterns(if (model == 3) M else ms)
  nO <- To
  if (!ar1 && !unbal && model != 2 && N < To)
    .xt_error("Omega is singular: it needs at least as many panels as time periods used")

  ## ----- weights of the GLS step (inverse of the pattern sub-matrices of Omega)
  build_weights <- function(Om) {
    Gs <- vector("list", length(pats))
    fail <- FALSE
    for (ip in seq_along(pats)) {
      o <- which(pats[[ip]]$mask)
      D <- NULL
      if (model == 3) {
        if (length(o) == T) {
          S <- Om
        } else {
          D <- .helmert(length(o)) %*% diag(T)[o, , drop = FALSE] %*% t(Hf)
          S <- D %*% Om %*% t(D)
        }
      } else {
        S <- Om[o, o, drop = FALSE]
      }
      if (!.is_pd(S)) fail <- TRUE
      Si <- tryCatch(solve(S), error = function(e) {
        fail <<- TRUE
        .pinv(S)
      })
      if (model == 3) {
        Gp <- if (is.null(D)) Si else t(D) %*% Si %*% D
      } else {
        Gp <- matrix(0, To, To)
        Gp[o, o] <- Si
      }
      Gs[[ip]] <- .sym(Gp)
    }
    list(Gs = Gs, fail = fail)
  }

  gls_step <- function(Gs) {
    Am <- matrix(0, k, k)
    cv <- numeric(k)
    for (ip in seq_along(pats)) {
      idx <- pats[[ip]]$idx
      G <- Gs[[ip]]
      Zl <- lapply(Xs, function(m) m[idx, , drop = FALSE])
      ZG <- lapply(Zl, function(z) z %*% G)
      Y <- ys[idx, , drop = FALSE]
      for (j in seq_len(k)) {
        for (l in j:k) {
          v <- sum(ZG[[j]] * Zl[[l]])
          Am[j, l] <- Am[j, l] + v
          if (l != j) Am[l, j] <- Am[l, j] + v
        }
        cv[j] <- cv[j] + sum(ZG[[j]] * Y)
      }
    }
    list(A = Am, c = cv)
  }

  apply_weights <- function(u, Gs) {
    Wu <- matrix(0, nrow(u), ncol(u))
    for (ip in seq_along(pats)) {
      idx <- pats[[ip]]$idx
      Wu[idx, ] <- u[idx, , drop = FALSE] %*% Gs[[ip]]
    }
    Wu
  }

  ## ----- unstructured Omega
  Mk <- NULL
  if (model == 3 && unbal && !ar1) {
    Mk <- matrix(0, nO * nO, nO * nO)
    for (p in pats) {
      o <- which(p$mask)
      if (length(o) == T) {
        P <- diag(nO)
      } else {
        D <- .helmert(length(o)) %*% diag(T)[o, , drop = FALSE] %*% t(Hf)
        P <- crossprod(D)
      }
      Mk <- Mk + length(p$idx) * kronecker(P, P)
    }
    if (kappa(Mk, exact = TRUE) > 1e12)
      .xt_error("Omega of the fegls model is not identified by the observation patterns of this panel")
  }

  omega_unstructured <- function(u) {
    if (!unbal) return(.sym(crossprod(u) / N))
    if (model == 3) {
      R <- crossprod(u)
      sol <- solve(Mk, as.vector(R))
      return(.sym(matrix(sol, nO, nO)))
    }
    num <- crossprod(u)
    den <- crossprod(msf)
    if (any(den < 1)) .xt_error("Omega cannot be estimated: for some pair of periods no panel is observed in both")
    .sym(num / den)
  }

  ## ----- first step
  sige_sa <- NA_real_; sigu_sa <- NA_real_
  th_min <- th_avg <- th_max <- NA_real_
  Xs2 <- .stack(Xs)
  if (model == 2) {
    fs <- .re_first_step(yg, Xg, M, cposk)
    ul0 <- fs$u
    b0 <- fs$b
    u <- ul0
    sige_sa <- sqrt(fs$se2)
    sigu_sa <- sqrt(fs$su2)
    th_min <- min(fs$theta); th_avg <- mean(fs$theta); th_max <- max(fs$theta)
  } else {
    b0 <- as.vector(solve(crossprod(Xs2), crossprod(Xs2, as.vector(ys))))
    u <- (ys - .xb(Xs, b0)) * msf
    ul0 <- u
  }
  bprev <- b0

  Du0 <- NULL; Dm0 <- NULL
  contig <- FALSE
  if (ar1) {
    if (is.null(lam_fix)) {
      if (lamest_code == 2 && model %in% c(2, 3)) {
        fo <- .fd_ols_residuals(Xw, yw, M, adjc, slp)
        Du0 <- fo$Du; Dm0 <- fo$Dm
      } else if (lamest_code == 2 && model == 4) {
        Du0 <- u; Dm0 <- msf
      }
    }
    if (model == 2) contig <- .contiguous(Mf, adjc)
  }
  kre <- kk

  ## ----- (iterated) GLS
  it <- 0L
  diff <- tol + 1
  nfix <- 0L
  mineig0 <- NA_real_
  lam_raw <- NA_real_; lam_used <- NA_real_
  lam_capped <- FALSE
  ntri <- 0L
  s2eta <- NA_real_; su2 <- NA_real_
  Gs <- NULL
  Ainv <- NULL
  b <- NULL
  while (it < maxit && diff > tol) {
    if (!igls) diff <- 0
    if (ar1) {
      if (!is.null(lam_fix)) {
        lam_raw <- as.numeric(lam_fix)
      } else {
        ul <- NULL; Du <- NULL; Dm <- NULL
        if (it == 0) {
          ul <- ul0; Du <- Du0; Dm <- Dm0
        } else if (model == 3) {
          ul <- (yw - .xb(Xw, bprev)) * Mf
          dr <- .diff_residuals(ul, Mf, adjc); Du <- dr$Du; Dm <- dr$Dm
        } else if (model == 4) {
          Du <- u; Dm <- msf
        } else {
          ul <- u
          if (lamest_code == 2) {
            dr <- .diff_residuals(ul, Mf, adjc); Du <- dr$Du; Dm <- dr$Dm
          }
        }
        lh <- if (lamest_code == 1) .lam_ac(ul, Mf, adjc)
              else if (lamest_code == 3) .lam_bl(ul, Mf, Lg)
              else .lam_fdbc(Du, Dm)
        lam_raw <- lh$lam
        ntri <- lh$n
        if (!is.finite(lam_raw))
          .xt_error("lambda cannot be estimated: not enough calendar-adjacent observations in the panels")
      }
      rlo <- -lamcap
      rhi <- if (model <= 2) lamcap else 1
      lam_capped <- (lam_raw < rlo) || (lam_raw > rhi)
      lam_used <- min(max(lam_raw, rlo), rhi)
      if (lam_used < 0 && !all(abs(Lg - round(Lg)) < 1e-8))
        .xt_error("negative lambda is not defined when periods are not equally spaced")
      if (model == 2) {
        if (contig) {
          if (it == 0) {
            Xp <- lapply(Xg, function(m) .pw_apply(m, Mf, adjc, lam_used)$V)
            yp <- .pw_apply(yg, Mf, adjc, lam_used)$V
            Xp2 <- .stack(Xp)
            bpw <- as.vector(solve(crossprod(Xp2), crossprod(Xp2, as.vector(yp))))
            ulc <- (yg - .xb(Xg, bpw)) * Mf
          } else {
            ulc <- u
          }
          cmp <- .re_pw(ulc, Mf, adjc, lam_used, kre)
        } else {
          ulc <- if (it == 0) ul0 else u
          cmp <- .re_wls(ulc, Mf, Lg, lam_used)
        }
        s2eta <- cmp$s2
        su2 <- cmp$su2
        Om <- su2 * matrix(1, T, T) + s2eta * .gamma_ar1(lam_used, Lg)
      } else {
        Om <- .ar1_omega(model, lam_used, Lg, A)
      }
      Om <- .sym(Om)
      bw <- build_weights(Om)
      Gs <- bw$Gs
      if (bw$fail) .xt_error("the AR(1) error covariance matrix is singular; check lambda")
    } else {
      Om <- omega_unstructured(u)
      bw <- build_weights(Om)
      Gs <- bw$Gs
      if (bw$fail) {
        lmin <- min(eigen(.sym(Om), symmetric = TRUE, only.values = TRUE)$values)
        if (unbal && !nopdfix) {
          pf <- .pdfix(Om, pdfloor)
          Om <- pf$Om
          nfix <- nfix + 1L
          if (is.na(mineig0)) mineig0 <- pf$lmin
          bw <- build_weights(Om)
          Gs <- bw$Gs
        } else if (unbal) {
          .xt_error(sprintf(paste0("Omega is not positive definite for some observation pattern (smallest eigenvalue %.6g); ",
                                   "remove nopdfix to repair it"), lmin))
        } else {
          .xt_error("Omega is singular: it needs at least as many panels as time periods used")
        }
      }
    }
    st <- gls_step(Gs)
    Ainv <- tryCatch(solve(st$A), error = function(e) .xt_error("the matrix X'inv(Omega)X is singular"))
    b <- as.vector(Ainv %*% st$c)
    if (it > 0) diff <- max(abs(b - bprev) / (abs(bprev) + 1))
    u <- (ys - .xb(Xs, b)) * msf
    bprev <- b
    it <- it + 1L
  }
  converged <- diff <= tol

  ## ----- AR(1): scale parameter and scaling of Omega
  sige <- NA_real_; sigu <- NA_real_
  if (ar1) {
    if (model != 2) {
      dfs <- if (model == 3) nobs - N - kk else nobs - kk
      if (dfs <= 0) .xt_error("not enough degrees of freedom to estimate sigma_eta^2")
      Wu0 <- apply_weights(u, Gs)
      s2eta <- sum(u * Wu0) / dfs
      Gs <- lapply(Gs, function(g) g / s2eta)
      Ainv <- Ainv * s2eta
      Om <- Om * s2eta
    }
    sige <- sqrt(s2eta / (1 - lam_used^2))
    sigu <- if (model == 2) sqrt(su2) else NA_real_
  } else if (model == 2) {
    sige <- sige_sa
    sigu <- sigu_sa
  }

  ## ----- scores, clusters and variance
  Wu <- apply_weights(u, Gs)
  Sc <- do.call(cbind, lapply(Xs, function(m) rowSums(m * Wu)))
  if (!is.null(clid)) {
    cl_rows <- clid[rows]
    first <- as.integer(tapply(seq_along(uix), uix, min))
    cl_unit <- cl_rows[first]
    if (any(cl_rows != cl_unit[uix])) .xt_error("cluster variable must be constant within panel")
    cu <- sort(unique(cl_unit))
    cinv <- match(cl_unit, cu)
    nC <- length(cu)
    Scc <- rowsum(Sc, cinv)
  } else {
    nC <- N
    Scc <- Sc
  }
  if (robust) {
    if (nC < 2) .xt_error("robust standard errors need at least two clusters")
    Bm <- crossprod(Scc)
    adj <- nC / (nC - 1)
    if (nmk) adj <- adj * (nobs - 1) / (nobs - k)
    V <- adj * Ainv %*% Bm %*% Ainv
  } else {
    V <- Ainv * (if (nmk && !ar1) nobs / (nobs - k) else 1)
  }
  V <- .sym(V)

  ## ----- Wald test of the slopes, small-sample statistics (cov(ar1) with nmk)
  sl <- !(seq_len(k) %in% cposk)
  chi2 <- NA_real_; dfm <- 0L
  if (any(sl)) {
    Vs <- V[sl, sl, drop = FALSE]
    bs <- b[sl]
    dfm <- qr(Vs)$rank
    chi2 <- as.numeric(t(bs) %*% .pinv(Vs) %*% bs)
  }
  tmode <- ar1 && nmk
  dfr <- NA_real_
  if (tmode) dfr <- if (robust) nC - 1 else if (model == 3) nobs - N - k else nobs - k

  ## ----- fit, residuals on the original scale, descriptive R-squared
  xb_g <- .xb(Xg, b)
  r2 <- .rsq(yg, xb_g, wng, M)
  if (model == 4) {
    dxb <- xb_g[, -1, drop = FALSE] - xb_g[, -T, drop = FALSE]
    dyg <- yg[, -1, drop = FALSE] - yg[, -T, drop = FALSE]
    valid <- M[, -1, drop = FALSE] & M[, -T, drop = FALSE] & .adjm(adjc, N)
    ep <- tix - 1L
    okrow <- ep >= 1L
    epc <- pmax(ep, 1L)
    okrow <- okrow & valid[cbind(uix, epc)]
    fit_all <- dxb[cbind(uix, epc)]
    res_all <- (dyg - dxb)[cbind(uix, epc)]
    rows_used <- rows[okrow]
    fit_rows <- fit_all[okrow]
    res_rows <- res_all[okrow]
  } else {
    rows_used <- rows
    fit_rows <- xb_g[cbind(uix, tix)]
    res_rows <- (yg - xb_g)[cbind(uix, tix)]
  }

  ## log likelihood (iterated GLS, balanced, unweighted, unstructured Omega)
  ncv <- if (ar1) (if (model == 2) 3L else 2L) else To * (To + 1L) / 2L
  ll <- NA_real_; n_ic <- NA_real_; df_ic <- NA_real_
  if (igls && !unbal && is.null(w) && !ar1) {
    lnd <- as.numeric(determinant(Om, logarithm = TRUE)$modulus)
    qf <- sum(u * apply_weights(u, Gs))
    ll <- -0.5 * (N * To * log(2 * pi) + N * lnd + qf)
    n_ic <- N * To
    df_ic <- ncv + k
  }

  list(
    b = b, V = V, Vmb = Ainv, keep = keep, k = k, cpos = cposk, nobs = nobs, N = N, T = T, To = To,
    nC = nC, units = units, rows_used = rows_used, fitted = fit_rows, resid = res_rows,
    Omega0 = Om, Omega = if (model == 3) t(A) %*% Om %*% A else Om, scores = Sc,
    chi2 = chi2, df_m = dfm, tmode = tmode, df_r = dfr, ncv = ncv, df_pear = nobs - ncv - k,
    r2_o = r2[1], r2_w = r2[2], r2_b = r2[3], iterations = it, converged = converged, diff = diff,
    omega_nfix = nfix, omega_mineig = mineig0, nsing = nsing, tgap = tgap, wmean = wmean, wvary = wvary,
    lam = if (ar1) lam_used else NA_real_, lam_raw = if (ar1) lam_raw else NA_real_,
    lam_capped = if (ar1) lam_capped else FALSE, ntri = if (ar1) ntri else 0L,
    sigma_e = sige, sigma_u = sigu, sigma_eta = if (ar1) sqrt(s2eta) else NA_real_,
    theta_min = th_min, theta_avg = th_avg, theta_max = th_max,
    ll = ll, n_ic = n_ic, df_ic = df_ic, unbalanced = unbal, contiguous = contig,
    g_min = min(rowSums(M)), g_avg = mean(rowSums(M)), g_max = max(rowSums(M)),
    tdiff = tdiff, tg = tg
  )
}
