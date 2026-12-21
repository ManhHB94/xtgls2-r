test_that("FEGLS equals FDGLS with AR(1) errors when there are no gaps", {
  d <- load_sim("sim_balanced")
  fe <- xtgls2(y ~ k + w, d, ivar = "id", tvar = "year", model = "fegls", cov = "ar1", robust = TRUE)
  fd <- xtgls2(y ~ k + w, d, ivar = "id", tvar = "year", model = "fdgls", cov = "ar1", robust = TRUE)
  expect_equal(fe$lambda, fd$lambda, tolerance = 1e-9)
  expect_equal(unname(coef(fe)), unname(coef(fd)), tolerance = 1e-9)
  expect_equal(unname(fe$std.error), unname(fd$std.error), tolerance = 1e-9)
})

test_that("unit scores sum to zero at the solution", {
  for (nm in c("sim_balanced", "sim_unbalanced")) {
    d <- load_sim(nm)
    for (m in c("pgls", "regls", "fegls", "fdgls")) {
      for (cv in c("unstructured", "ar1")) {
        fit <- xtgls2(y ~ k + w, d, ivar = "id", tvar = "year", model = m, cov = cv)
        expect_lt(max(abs(colSums(fit$unit_scores))), 1e-6)
      }
    }
  }
})

test_that("balanced pgls equals the closed-form FGLS", {
  d <- load_sim("sim_balanced")
  fit <- xtgls2(y ~ k + w, d, ivar = "id", tvar = "year", model = "pgls")
  d <- d[order(d$id, d$year), ]
  N <- fit$n_groups; T <- fit$n_periods
  X <- cbind(k = d$k, w = d$w, const = 1)
  y <- matrix(d$y, N, T, byrow = TRUE)
  Xl <- lapply(1:3, function(j) matrix(X[, j], N, T, byrow = TRUE))
  b0 <- solve(crossprod(X), crossprod(X, d$y))
  U <- y - Reduce(`+`, Map(function(m, b) m * b, Xl, as.vector(b0)))
  Oi <- solve(crossprod(U) / N)
  A <- matrix(0, 3, 3); cv <- numeric(3)
  for (j in 1:3) {
    ZG <- Xl[[j]] %*% Oi
    for (l in 1:3) A[j, l] <- sum(ZG * Xl[[l]])
    cv[j] <- sum(ZG * y)
  }
  b <- solve(A, cv)
  expect_equal(unname(coef(fit)[c("k", "w", "(Intercept)")]), as.vector(b), tolerance = 1e-8)
})

test_that("predict, formula operators and the printed summary work", {
  ## a balanced panel: with L(k) on the gapped, unbalanced panel there are too few runs of three consecutive
  ## periods to estimate lambda (the Python package stops with the same message)
  d <- load_sim("sim_balanced")
  fit <- xtgls2(y ~ L(k) + w + factor(ind), d, ivar = "id", tvar = "year", model = "regls",
                cov = "ar1", igls = TRUE, robust = TRUE)
  p <- predict(fit, d)
  expect_equal(p[fit$sample], unname(fitted(fit)[fit$sample]), tolerance = 1e-9)
  r <- predict(fit, d, type = "residuals")
  expect_equal(r[fit$sample], unname(residuals(fit)[fit$sample]), tolerance = 1e-9)
  expect_true(all(c("L(k)", "w", "factor(ind)2") %in% names(coef(fit))))
  out <- capture.output(print(summary(fit)))
  expect_true(any(grepl("AR\\(1\\) parameters", out)))
  expect_equal(dim(confint(fit)), c(length(coef(fit)), 2))
  w <- wald_xtgls2(fit, c("w"))
  expect_true(w$p.value >= 0 && w$p.value <= 1)
  fd <- xtgls2(y ~ k + w, d, ivar = "id", tvar = "year", model = "fdgls")
  expect_equal(predict(fd, d)[fd$sample], unname(fitted(fd)[fd$sample]), tolerance = 1e-9)
})

test_that("options are validated", {
  d <- load_sim("sim_unbalanced")
  base <- list(formula = y ~ k + w, data = d, ivar = "id", tvar = "year")
  expect_error(do.call(xtgls2, c(base, list(model = "regls", aweight = "wgt"))), "regls")
  expect_error(do.call(xtgls2, c(base, list(aweight = "wgt", pweight = "wgt"))), "only one")
  expect_error(do.call(xtgls2, c(base, list(lamest = "ac"))), "cov")
  expect_error(do.call(xtgls2, c(base, list(model = "fegls", cov = "ar1", lamest = "ac"))), "pgls")
  expect_error(do.call(xtgls2, modifyList(base, list(formula = y ~ k + factor(ind), model = "fdgls"))), "factor")
  neg <- d; neg$wgt[1] <- -1
  expect_error(xtgls2(y ~ k + w, neg, ivar = "id", tvar = "year", aweight = "wgt"), "negative")
  d$bad <- as.integer(d$year > 2002)
  expect_error(xtgls2(y ~ k + w, d, ivar = "id", tvar = "year", cluster = "bad"), "constant within panel")
  hi <- load_sim("sim_balanced")
  fit <- xtgls2(y ~ k + w, hi, ivar = "id", tvar = "year", cov = "ar1", lambda = 0.3)
  expect_equal(fit$lambda, 0.3)
  s <- xtgls2(y ~ k + w, hi, ivar = "id", tvar = "year", subset = year > 2001)
  expect_equal(s$nobs, sum(hi$year > 2001))
})
