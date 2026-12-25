# Study 1 of fit-ld-null: what item fit and local dependence statistics do
# together under the Rasch model, with no dependence in the data.
#
# Theory being checked. With maximum-likelihood person estimates each person's
# raw residuals sum to zero, so for any item the sum of its residual
# covariances with the other items is about minus its own residual variance.
# An item that overfits by chance has a smaller residual variance and hence
# LESS negative residual correlations (Q3) with the rest. The prediction is a
# negative within-dataset correlation between infit and Q3 under the null, one
# that a rank correlation does not lose as n grows. Partial gamma conditions on
# the rest score instead of theta and should be less exposed.
#
# Per replication: simulate a PCM dataset, compute infit, item-restscore
# (observed - expected gamma), Q3 and partial gamma in both directions, and
# keep them all. The association statistics (functions.R, rho_set) and the
# asymmetry of partial gamma are computed afterwards in summarise_study1.R,
# so the raw values are kept and new summaries need no re-run.
#
# Grid (12 cells): k (5, 10, 20) x n (300, 800) x targeting (person mean 0 or
# 1.5 logits), 4 categories, item locations on [-1.5, 1.5], N(mu, 1) persons.
#
# Output: results/fit-ld-null/study1_cells/<cell>.rds (not tracked); the
# summary script writes the tracked summary.
#
# Run from the rasch_book folder.
#   Smoke (container): Rscript scripts/fit-ld-null/study1_null.R --smoke --cores=4
#   Full (host):       Rscript scripts/fit-ld-null/study1_null.R --cores=10
#   Options: --cores=N (default 10), --reps=N (default 2000), --smoke

source("scripts/fit-ld-null/functions.R")

opt <- parse_cli(list(cores = 10L, reps = 2000L, smoke = FALSE))
if (isTRUE(opt$smoke)) opt$reps <- min(opt$reps, 20L)
SEED <- 20261218L

out_dir <- file.path("results/fit-ld-null",
                     if (isTRUE(opt$smoke)) "study1_smoke_cells" else "study1_cells")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

design <- expand.grid(k = c(5L, 10L, 20L), n = c(300L, 800L), mu = c(0, 1.5))
design$cell <- seq_len(nrow(design))
design$id <- with(design, sprintf("k%02d_n%d_mu%s", k, n, sub("\\.", "", format(mu))))

one_rep <- function(r, cell, pars, n) {
  seed <- SEED + 100000L * cell + r
  pin_seed(seed)
  n_cats <- vapply(pars$thr, function(d) length(d) + 1L, integer(1))
  for (attempt in 1:20) {
    theta <- stats::rnorm(n, pars$mu, pars$sd)
    X <- sim_partial_score(pars$thr, theta)
    if (all_categories(X, n_cats)) break
  }
  if (!all_categories(X, n_cats)) return("validation_failed")
  s <- stats_one(X)
  if (is.list(s)) s$attempts <- attempt
  s
}

for (i in seq_len(nrow(design))) {
  d <- design[i, ]
  f <- file.path(out_dir, paste0(d$id, ".rds"))
  if (file.exists(f)) { message("skip ", d$id); next }
  pars <- make_pars(d$k, d$mu)
  t0 <- Sys.time()
  raw <- parallel::mclapply(seq_len(opt$reps), one_rep, cell = d$cell,
                            pars = pars, n = d$n, mc.cores = opt$cores)
  st <- stack_stats(raw)
  st$attempts <- vapply(raw[st$ok], `[[`, numeric(1), "attempts")
  res <- c(as.list(d), list(pars = pars, reps = opt$reps, stats = st,
                            seed_base = SEED,
                            minutes = as.numeric(Sys.time() - t0, units = "mins"),
                            session = utils::sessionInfo(),
                            easyRasch2 = as.character(packageVersion("easyRasch2")),
                            date = as.character(Sys.Date())))
  saveRDS(res, f)
  message(sprintf("%s: %d of %d usable, %.1f min", d$id, sum(st$ok),
                  opt$reps, res$minutes))
}
