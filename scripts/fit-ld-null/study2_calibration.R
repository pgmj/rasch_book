# Study 2 of fit-ld-null: is the per-dataset joint parametric bootstrap test
# of the fit-LD association calibrated?
#
# The rasch_discrLD paper refers each dataset's observed association (the
# within-dataset Spearman correlation between an item's fit statistic and its
# largest LD statistic, functions.R rho_set) to a joint bootstrap: datasets
# simulated from that dataset's own estimates (CML thresholds, WLE person
# locations resampled, the "resample" DGP of RMitemInfitCutoff() and
# RMlocdepQ3Cutoff()), with all four statistics computed on the SAME simulated
# dataset. This study checks the rejection rate of that test when the data
# follow the Rasch model, i.e. its Type I error rate.
#
# Per replication (outer):
#   1. simulate a dataset from the cell's true PCM;
#   2. joint bootstrap with B simulated datasets (inner) from its estimates;
#   3. centre on the bootstrap means of each item and pair, compute the
#      observed and simulated correlations, and the p-values
#        lower one-sided  (1 + #{rho* <= rho}) / (B + 1)   (the paper's
#                         hypothesis: overfit goes with strong LD, so a
#                         negative infit correlation, a positive rsdiff one)
#        upper one-sided  (1 + #{rho* >= rho}) / (B + 1)
#      for all eight statistics of rho_set (raw and centred).
#
# Grid (4 cells): k (5, 10) x n = 800 x targeting (person mean 0 or 1.5).
#
# Output: results/fit-ld-null/study2_cells/<cell>.rds (not tracked);
# summarise_study2.R writes the tracked summary.
#
# Run from the rasch_book folder.
#   Smoke (container): Rscript scripts/fit-ld-null/study2_calibration.R --smoke --cores=4
#   Full (host):       Rscript scripts/fit-ld-null/study2_calibration.R --cores=10
#   Options: --cores=N (10), --reps=N outer (500), --B=N inner (500), --smoke
# The outer replications run in parallel and the inner bootstrap within each
# worker, so a restart re-runs only unfinished cells.

source("scripts/fit-ld-null/functions.R")

opt <- parse_cli(list(cores = 10L, reps = 500L, B = 500L, smoke = FALSE))
if (isTRUE(opt$smoke)) { opt$reps <- min(opt$reps, 8L); opt$B <- min(opt$B, 50L) }
SEED <- 20261219L

out_dir <- file.path("results/fit-ld-null",
                     if (isTRUE(opt$smoke)) "study2_smoke_cells" else "study2_cells")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

design <- expand.grid(k = c(5L, 10L), n = 800L, mu = c(0, 1.5))
design$cell <- seq_len(nrow(design))
design$id <- with(design, sprintf("k%02d_n%d_mu%s", k, n, sub("\\.", "", format(mu))))

# simulate until every category of every item is observed (max 20 tries)
draw_valid <- function(thr, theta_fun, n_cats) {
  for (attempt in 1:20) {
    X <- sim_partial_score(thr, theta_fun())
    if (all_categories(X, n_cats)) return(X)
  }
  NULL
}

one_outer <- function(r, cell, pars, n, B) {
  seed <- SEED + 100000L * cell + r
  pin_seed(seed)
  k <- pars$k; idx <- pair_index(k)
  n_cats <- vapply(pars$thr, function(d) length(d) + 1L, integer(1))

  X <- draw_valid(pars$thr, function() stats::rnorm(n, pars$mu, pars$sd), n_cats)
  if (is.null(X)) return("outer validation failed")
  obs <- stats_one(X)
  if (!is.list(obs)) return(paste("outer:", obs))

  # the joint bootstrap from this dataset's own estimates
  pool <- wle_theta_pool(as.data.frame(X))
  thr_hat <- pool$thr_list
  n_cats_hat <- vapply(thr_hat, function(d) length(d) + 1L, integer(1))
  inner_seeds <- sample.int(.Machine$integer.max, B)
  boot <- lapply(seq_len(B), function(b) {
    pin_seed(inner_seeds[b])
    Xb <- draw_valid(thr_hat, function() sample(pool$thetas, n, replace = TRUE),
                     n_cats_hat)
    if (is.null(Xb)) return("inner validation failed")
    stats_one(Xb)
  })
  st <- stack_stats(boot)
  nm <- null_means(st)
  Bok <- nrow(st$infit)

  rho_obs <- rho_set(obs, idx, k, nm$item, nm$pair)
  rho_boot <- t(vapply(seq_len(Bok), function(b) {
    s <- list(infit = st$infit[b, ], rsdiff = st$rsdiff[b, ], q3 = st$q3[b, ],
              gA = st$gA[b, ], gB = st$gB[b, ])
    rho_set(s, idx, k, nm$item, nm$pair)
  }, numeric(length(rho_obs))))

  # ordinary and mid-p one-sided p-values (functions.R: mc_p_from_counts)
  pv <- vapply(names(rho_obs), function(s) {
    v <- rho_boot[, s]; v <- v[is.finite(v)]
    p <- mc_p_from_counts(sum(v < rho_obs[s]), sum(v == rho_obs[s]),
                          sum(v > rho_obs[s]))
    unlist(p)
  }, numeric(4))

  list(rho_obs = rho_obs, p_lower = pv["lower", ], p_upper = pv["upper", ],
       p_mid_lower = pv["mid_lower", ], p_mid_upper = pv["mid_upper", ],
       boot_mean = colMeans(rho_boot, na.rm = TRUE),
       boot_sd = apply(rho_boot, 2, sd, na.rm = TRUE),
       B_ok = Bok, failures = st$failures, seed = seed)
}

for (i in seq_len(nrow(design))) {
  d <- design[i, ]
  f <- file.path(out_dir, paste0(d$id, ".rds"))
  if (file.exists(f)) { message("skip ", d$id); next }
  pars <- make_pars(d$k, d$mu)
  t0 <- Sys.time()
  raw <- parallel::mclapply(seq_len(opt$reps), one_outer, cell = d$cell,
                            pars = pars, n = d$n, B = opt$B,
                            mc.cores = opt$cores, mc.preschedule = FALSE)
  ok <- vapply(raw, is.list, logical(1))
  res <- c(as.list(d), list(
    pars = pars, reps = opt$reps, B = opt$B, seed_base = SEED,
    results = raw[ok], failures = table(unlist(raw[!ok])),
    minutes = as.numeric(Sys.time() - t0, units = "mins"),
    session = utils::sessionInfo(),
    easyRasch2 = as.character(packageVersion("easyRasch2")),
    date = as.character(Sys.Date())))
  saveRDS(res, f)
  message(sprintf("%s: %d of %d usable, %.1f min", d$id, sum(ok), opt$reps,
                  res$minutes))
}
