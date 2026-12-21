## Results of the Python package (validated against an independent per-panel implementation and a
## port of xtgls2.mata) on two simulated panels: the R engine must reproduce them.
golden <- read.csv(test_path("golden.csv"), stringsAsFactors = FALSE)

parse_args <- function(s) {
  parts <- strsplit(s, ";", fixed = TRUE)[[1]]
  keys <- sub("=.*$", "", parts)
  vals <- sub("^[^=]*=", "", parts)
  out <- list()
  for (i in seq_along(keys)) {
    k <- keys[i]; v <- vals[i]
    out[[k]] <- if (k == "formula") stats::as.formula(v)
      else if (v %in% c("True", "False")) v == "True"
      else if (k %in% c("lam", "lamcap")) as.numeric(v)
      else v
  }
  ## exact names only: out$lam would partially match out$lamcap or out$lamest
  if ("lam" %in% names(out)) {
    names(out)[names(out) == "lam"] <- "lambda"
  }
  out
}

scalar_of <- function(fit, nm) {
  switch(nm,
    nobs = fit$nobs, n_groups = fit$n_groups, n_periods = fit$n_periods, chi2 = fit$chi2,
    df_m = fit$df_m, lambda = fit$lambda, sigma_e = fit$sigma_e, sigma_u = fit$sigma_u,
    iterations = fit$iterations, r2_within = fit$r2_within, r2_between = fit$r2_between,
    r2_overall = fit$r2_overall, loglik = fit$loglik, df_resid = fit$df_resid,
    n_clusters = fit$n_clusters, NULL)
}

## one test per case, so that a failure does not hide the other cases
for (cid in unique(golden$case)) {
  local({
    g <- golden[golden$case == cid, ]
    label <- paste("case", cid, g$args[1], g$dataset[1])
    test_that(label, {
      d <- load_sim(g$dataset[1])
      args <- parse_args(g$args[1])
      call_args <- c(list(data = d, ivar = "id", tvar = "year"), args)
      if (any(g$item == "error")) {
        expect_error(do.call(xtgls2, call_args), "lambda cannot be estimated")
        return(invisible())
      }
      fit <- do.call(xtgls2, call_args)
      cf <- g[g$item == "coef", ]
      se <- g[g$item == "se", ]
      for (i in seq_len(nrow(cf))) {
        nm <- cf$name[i]
        expect_true(nm %in% names(fit$coefficients), info = nm)
        expect_equal(unname(fit$coefficients[nm]), as.numeric(cf$value[i]), tolerance = 1e-6, info = paste("coef", nm))
        expect_equal(unname(fit$std.error[nm]), as.numeric(se$value[se$name == nm]), tolerance = 1e-6, info = paste("se", nm))
      }
      expect_equal(length(fit$coefficients), nrow(cf))
      sc <- g[g$item == "scalar", ]
      for (i in seq_len(nrow(sc))) {
        want <- suppressWarnings(as.numeric(sc$value[i]))
        if (is.na(want)) next
        got <- scalar_of(fit, sc$name[i])
        if (is.null(got)) next
        expect_equal(as.numeric(got), want, tolerance = 1e-6, info = sc$name[i])
      }
    })
  })
}
