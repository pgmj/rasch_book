# Summarise Study 1 of fit-ld-null from the per-cell files.
#
# Per replication: the within-dataset Spearman correlations of functions.R
# rho_set(), raw and centred. Centring subtracts each item's and pair's null
# mean, estimated as the mean over the cell's replications (the generating
# parameters are fixed within a cell, so that mean is the null mean; with
# 2000 replications the replication's own contribution is negligible).
#
# Per pair: the asymmetry of partial gamma, gA - gB (functions.R header).
#
# Writes results/fit-ld-null/study1_summary.rds plus a dated copy (tracked),
# or study1_smoke_summary.rds with --smoke (not tracked).
#
# Run from the rasch_book folder:
#   Rscript scripts/fit-ld-null/summarise_study1.R [--smoke]

source("scripts/fit-ld-null/functions.R")
opt <- parse_cli(list(smoke = FALSE))
cell_dir <- file.path("results/fit-ld-null",
                      if (isTRUE(opt$smoke)) "study1_smoke_cells" else "study1_cells")
files <- list.files(cell_dir, "\\.rds$", full.names = TRUE)
stopifnot(length(files) > 0)

rho_rows <- list(); rho_summ <- list(); asym <- list(); cells <- list()
for (f in files) {
  r <- readRDS(f)
  st <- r$stats; k <- r$k; idx <- pair_index(k)
  nm <- null_means(st)
  R <- nrow(st$infit)
  rhos <- t(vapply(seq_len(R), function(b) {
    s <- list(infit = st$infit[b, ], rsdiff = st$rsdiff[b, ], q3 = st$q3[b, ],
              gA = st$gA[b, ], gB = st$gB[b, ])
    rho_set(s, idx, k, nm$item, nm$pair)
  }, numeric(9)))
  long <- data.frame(id = r$id, k = k, n = r$n, mu = r$mu,
                     stat = rep(colnames(rhos), each = R),
                     rho = as.vector(rhos))
  rho_rows[[r$id]] <- long

  rho_summ[[r$id]] <- do.call(rbind, lapply(colnames(rhos), function(s) {
    v <- rhos[, s]; v <- v[is.finite(v)]
    data.frame(id = r$id, k = k, n = r$n, mu = r$mu, stat = s,
               reps = length(v), mean = mean(v), mcse = sd(v) / sqrt(length(v)),
               sd = sd(v), q025 = unname(quantile(v, .025)),
               median = median(v), q975 = unname(quantile(v, .975)),
               pct_negative = 100 * mean(v < 0))
  }))

  d <- st$gA - st$gB
  asym[[r$id]] <- data.frame(
    id = r$id, k = k, n = r$n, mu = r$mu,
    a = idx[, "a"], b = idx[, "b"],
    loc_a = r$pars$loc[idx[, "a"]], loc_b = r$pars$loc[idx[, "b"]],
    mean_gA = colMeans(st$gA), mean_gB = colMeans(st$gB),
    mean_diff = colMeans(d), sd_diff = apply(d, 2, sd),
    sd_gA = apply(st$gA, 2, sd), sd_gB = apply(st$gB, 2, sd),
    cor_gA_gB = vapply(seq_len(ncol(d)), function(j) cor(st$gA[, j], st$gB[, j]),
                       numeric(1)))
  cells[[r$id]] <- data.frame(id = r$id, k = k, n = r$n, mu = r$mu, reps = R,
                              failures = sum(!st$ok),
                              mean_attempts = mean(st$attempts),
                              max_attempts = max(st$attempts),
                              minutes = r$minutes, easyRasch2 = r$easyRasch2)
}

out <- list(rho = do.call(rbind, rho_rows),
            rho_summary = do.call(rbind, rho_summ),
            asymmetry = do.call(rbind, asym),
            cells = do.call(rbind, cells),
            created = as.character(Sys.Date()))
base <- if (isTRUE(opt$smoke)) "study1_smoke_summary" else "study1_summary"
saveRDS(out, file.path("results/fit-ld-null", paste0(base, ".rds")))
if (!isTRUE(opt$smoke)) {
  saveRDS(out, file.path("results/fit-ld-null",
                         paste0(base, "_", Sys.Date(), ".rds")))
}

show <- out$rho_summary
show <- show[order(show$stat, show$k, show$n, show$mu), ]
print(within(show, { mean <- round(mean, 3); mcse <- round(mcse, 3);
  sd <- round(sd, 2); q025 <- round(q025, 2); median <- round(median, 2);
  q975 <- round(q975, 2); pct_negative <- round(pct_negative) }), row.names = FALSE)
