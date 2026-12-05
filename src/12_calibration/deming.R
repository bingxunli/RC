#!/usr/bin/env Rscript
# Recompute the Figure 4 calibration statistics on the 127-instrument UVMR
# estimates, keeping the LDL-C side (231 instruments, 228 available) as
# published.  Estimator reverse-engineered from the archived point table and
# validated by reproducing the archived summary exactly:
#   weights 1/se_y^2, weighted Deming with error-variance ratio
#   delta = mean(se_y^2)/mean(se_x^2), ratio meta-analysis by IVW.
suppressPackageStartupMessages(library(data.table))

OUT <- Sys.getenv("MR_DIR", file.path(Sys.getenv("RC_ROOT", "."), "results", "mr"))
rc <- fread(file.path(OUT, "UVMR_primary.csv"))
rc <- rc[method == "IVW-random", .(phenocode, y = estimate, sy = se, p)]
ld <- fread(Sys.getenv("RC_LDL_UVMR", file.path(OUT, "UVMR_LDL_results.csv")))
ld <- ld[method == "IVW-random", .(phenocode, x = estimate, sx = se)]
d <- merge(rc, ld, by = "phenocode")
cat("endpoints joined:", nrow(d), "\n")

w <- 1 / d$sy^2
mx <- weighted.mean(d$x, w); my <- weighted.mean(d$y, w)
dx <- d$x - mx; dy <- d$y - my
Sxx <- sum(w * dx^2); Syy <- sum(w * dy^2); Sxy <- sum(w * dx * dy)
delta <- mean(d$sy^2) / mean(d$sx^2)
slope <- (Syy - delta * Sxx + sqrt((Syy - delta * Sxx)^2 + 4 * delta * Sxy^2)) / (2 * Sxy)
inter <- my - slope * mx
resid <- d$y - (inter + slope * d$x)
r2 <- 1 - sum(w * resid^2) / sum(w * (d$y - my)^2)
b_ols <- sum(w * dx * dy) / sum(w * dx^2)

set.seed(1)
bs <- replicate(2000, {
  i <- sample(nrow(d), replace = TRUE)
  x <- d$x[i]; y <- d$y[i]; ww <- w[i]
  mxb <- weighted.mean(x, ww); myb <- weighted.mean(y, ww)
  ddx <- x - mxb; ddy <- y - myb
  A <- sum(ww * ddx^2); B <- sum(ww * ddy^2); C <- sum(ww * ddx * ddy)
  (B - delta * A + sqrt((B - delta * A)^2 + 4 * delta * C^2)) / (2 * C)
})
cat(sprintf("Deming slope %.4f  95%% CI %.4f to %.4f\n",
            slope, quantile(bs, .025), quantile(bs, .975)))
cat(sprintf("intercept %+.4f  weighted R2 %.4f  OLS %.4f  delta %.3f\n",
            inter, r2, b_ols, delta))
cat(sprintf("residual SD (log-OR) %.4f\n", sqrt(sum(w * resid^2) / sum(w))))

r <- d$y / d$x
vr <- (d$sy^2 / d$x^2) + (d$y^2 * d$sx^2 / d$x^4)
wr <- 1 / vr
b_f <- sum(wr * r) / sum(wr)
Q <- sum(wr * (r - b_f)^2)
se_r <- sqrt(1 / sum(wr))
cat(sprintf("ratio IVW %.4f  SE %.4f  Q %.1f on %d df  I2 %.1f%%\n",
            b_f, se_r, Q, nrow(d) - 1,
            max(0, (Q - (nrow(d) - 1)) / Q) * 100))

cat(sprintf("RC Bonferroni hits: %d ; nominal: %d\n",
            sum(d$p < 0.05 / nrow(d)), sum(d$p < 0.05)))

vx <- sum(w * (d$x - mx)^2) / sum(w)
cat(sprintf("x-axis reliability %.4f (weighted mean sx2 %.5f / var_x %.5f)\n",
            1 - weighted.mean(d$sx^2, w) / vx, weighted.mean(d$sx^2, w), vx))
