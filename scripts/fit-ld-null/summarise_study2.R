# Summarise Study 2 of fit-ld-null: rejection rates of the joint-bootstrap
# test of the fit-LD association when the data follow the Rasch model.
#
# Per cell and statistic: the rejection rate at alpha = .05 for the lower and
# upper one-sided tests and the two-sided test (2 x the smaller one-sided p,
# capped at 1), each in % with its Monte Carlo SE in percentage points
# (Morris et al., 2019), and the mean observed correlation next to the mean of
# the bootstrap correlations. Both p-values are summarised: mid-p (primary,
# columns mid_*) and ordinary (columns ord_*), see mc_p_from_counts() in
# functions.R. Cell files saved before 2026-12-19 hold only the ordinary
# p-values; the mid-p values are reconstructed exactly from them
# (mc_counts_from_p()). tie_pct is the mean share of bootstrap rhos tied with
# the observed rho.
#
# Writes results/fit-ld-null/study2_summary.rds plus a dated copy (tracked),
# or study2_smoke_summary.rds with --smoke.
#
# Run from the rasch_book folder:
#   Rscript scripts/fit-ld-null/summarise_study2.R [--smoke]

source("scripts/fit-ld-null/functions.R")
opt <- parse_cli(list(smoke = FALSE, alpha = 0.05))
cell_dir <- file.path("results/fit-ld-null",
                      if (isTRUE(opt$smoke)) "study2_smoke_cells" else "study2_cells")
files <- list.files(cell_dir, "\\.rds$", full.names = TRUE)
stopifnot(length(files) > 0)

rate <- function(x) {
  p <- mean(x)
  c(pct = 100 * p, mcse_pp = 100 * sqrt(p * (1 - p) / length(x)))
}

rows <- list(); pvals <- list()
for (f in files) {
  r <- readRDS(f)
  res <- r$results
  stats <- names(res[[1]]$rho_obs)
  grab <- function(nm) do.call(rbind, lapply(res, `[[`, nm))
  pl <- grab("p_lower"); pu <- grab("p_upper")
  B <- vapply(res, `[[`, numeric(1), "B_ok")
  cnt <- mc_counts_from_p(pl, pu, B)          # B recycles down the rows
  if (!is.null(res[[1]]$p_mid_lower)) {
    ml <- grab("p_mid_lower"); mu <- grab("p_mid_upper")
  } else {
    mp <- mc_p_from_counts(cnt$lt, cnt$eq, cnt$gt)
    ml <- mp$mid_lower; mu <- mp$mid_upper
  }
  dimnames(ml) <- dimnames(mu) <- dimnames(pl)
  two <- function(a, b) pmin(2 * pmin(a, b), 1)  # first argument keeps the shape
  p2 <- two(pl, pu); m2 <- two(ml, mu)
  ro <- grab("rho_obs"); bm <- grab("boot_mean")
  rows[[r$id]] <- do.call(rbind, lapply(stats, function(s) {
    rr <- function(p) rate(p[, s] < opt$alpha)
    ml_ <- rr(ml); mu_ <- rr(mu); m2_ <- rr(m2)
    ol_ <- rr(pl); ou_ <- rr(pu); o2_ <- rr(p2)
    data.frame(id = r$id, k = r$k, n = r$n, mu = r$mu, stat = s,
               reps = nrow(pl), B = r$B,
               tie_pct = 100 * mean(cnt$eq[, s] / B, na.rm = TRUE),
               mid_lower_pct = ml_[["pct"]], mid_lower_mcse = ml_[["mcse_pp"]],
               mid_upper_pct = mu_[["pct"]], mid_upper_mcse = mu_[["mcse_pp"]],
               mid_two_pct = m2_[["pct"]], mid_two_mcse = m2_[["mcse_pp"]],
               ord_lower_pct = ol_[["pct"]], ord_lower_mcse = ol_[["mcse_pp"]],
               ord_upper_pct = ou_[["pct"]], ord_upper_mcse = ou_[["mcse_pp"]],
               ord_two_pct = o2_[["pct"]], ord_two_mcse = o2_[["mcse_pp"]],
               mean_rho_obs = mean(ro[, s], na.rm = TRUE),
               mean_rho_boot = mean(bm[, s], na.rm = TRUE),
               ks_p_mid_lower = suppressWarnings(
                 stats::ks.test(ml[, s], "punif")$p.value))
  }))
  pvals[[r$id]] <- data.frame(id = r$id, k = r$k, mu = r$mu,
                              stat = rep(stats, each = nrow(pl)),
                              p_lower = as.vector(pl), p_upper = as.vector(pu),
                              p_mid_lower = as.vector(ml),
                              p_mid_upper = as.vector(mu),
                              n_tied = as.vector(cnt$eq), B = rep(B, length(stats)))
}

out <- list(rates = do.call(rbind, rows), pvalues = do.call(rbind, pvals),
            alpha = opt$alpha, created = as.character(Sys.Date()))
base <- if (isTRUE(opt$smoke)) "study2_smoke_summary" else "study2_summary"
saveRDS(out, file.path("results/fit-ld-null", paste0(base, ".rds")))
if (!isTRUE(opt$smoke)) {
  saveRDS(out, file.path("results/fit-ld-null",
                         paste0(base, "_", Sys.Date(), ".rds")))
}
num <- vapply(out$rates, is.numeric, logical(1))
show <- out$rates; show[num] <- lapply(show[num], round, 2)
options(width = 200)
print(show[order(show$stat, show$k, show$mu),
           c("stat", "k", "mu", "reps", "tie_pct", "mid_lower_pct", "mid_upper_pct",
             "mid_two_pct", "mid_two_mcse", "ord_two_pct", "mean_rho_obs",
             "mean_rho_boot")], row.names = FALSE)
