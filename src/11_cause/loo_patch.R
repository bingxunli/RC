# Patch cause:::in_sample_elpd_loo for loo >= 2.10 compatibility.
# loo_compare() gained a leading character "model" column; positional comp[2,1]
# returns a string and breaks -1*comp[2,1]. Use named columns instead.
suppressPackageStartupMessages({library(loo); library(dplyr)})
patched_elpd <- function(X, fits, variants, nsamps = 1000) {
  stopifnot(inherits(X, "cause_data"))
  if (!missing(variants)) {
    if (!all(variants %in% X$snp)) stop("Not all `variants` are in data.", call. = FALSE)
    X <- dplyr::filter(X, snp %in% variants)
    X <- new_cause_data(X)
  }
  stopifnot(length(fits) >= 2)
  k <- length(fits)
  for (x in fits) stopifnot(inherits(x, "cause_post"))
  mods <- expand.grid(m1 = seq_len(k), m2 = seq_len(k))
  mods <- mods %>% dplyr::filter(m1 < m2) %>% mutate(delta_elpd = NA, se_delta_elpd = NA)
  if (!is.null(names(fits))) {
    mods$model1 <- names(fits)[mods$m1]; mods$model2 <- names(fits)[mods$m2]
  } else { mods$model1 <- mods$m1; mods$model2 <- mods$m2 }
  lls <- lapply(fits, FUN = function(fit) {
    if (is.null(fit$joint_post)) {
      return(loglik_loo(0, 0, 0, fit$rho, fit$mix_grid$S1, fit$mix_grid$S2,
                        fit$mix_grid$pi, X$beta_hat_1, X$beta_hat_2, X$seb1, X$seb2))
    }
    samps <- samp_from_grid(fit$joint_post, c("q", "gamma", "eta"), nsamps)
    t(loglik_loo(samps$gamma, samps$eta, samps$q, fit$rho,
                 fit$mix_grid$S1, fit$mix_grid$S2, fit$mix_grid$pi,
                 X$beta_hat_1, X$beta_hat_2, X$seb1, X$seb2))
  })
  loos <- lapply(lls, function(llmat) {
    if (ncol(llmat) == 1) return(NULL)
    suppressWarnings(loo::loo(llmat, r_eff = rep(1, nrow(X))))
  })
  get_elpd <- function(comp, col) {
    if (col %in% colnames(comp)) return(as.numeric(comp[2, col]))
    as.numeric(comp[2, 1])
  }
  for (j in seq_len(nrow(mods))) {
    i1 <- mods$m1[j]; i2 <- mods$m2[j]
    if (is.null(loos[[i1]])) {
      diff <- lls[[i1]] - loos[[i2]]$pointwise[, 1]
      est <- sum(diff); se <- sd(diff) * sqrt(nrow(X))
    } else if (is.null(loos[[i2]])) {
      diff <- loos[[i1]]$pointwise[, 1] - lls[[i2]]
      est <- sum(diff); se <- sd(diff) * sqrt(nrow(X))
    } else {
      comp <- suppressWarnings(loo::loo_compare(loos[[i1]], loos[[i2]]))
      rn1 <- rownames(comp)[1]
      d <- get_elpd(comp, "elpd_diff"); sdv <- get_elpd(comp, "se_diff")
      if (!is.na(rn1) && rn1 == "model2") { est <- d; se <- sdv }
      else { est <- -1 * d; se <- sdv }
    }
    mods$delta_elpd[j] <- est; mods$se_delta_elpd[j] <- se
  }
  mods <- mods %>% mutate(z = delta_elpd/se_delta_elpd) %>%
    dplyr::select(model1, model2, delta_elpd, se_delta_elpd, z)
  class(mods) <- c("cause_elpd", "data.frame")
  list(mods = mods, loos = loos)
}
assignInNamespace("in_sample_elpd_loo", patched_elpd, ns="cause")
cat("[loo_patch] installed patched cause:::in_sample_elpd_loo\n")
