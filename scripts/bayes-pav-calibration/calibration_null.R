# Calibration curves of plot_calibration() when the partial credit model (PCM)
# holds, and with one item of low discrimination
#
# Questions:
#   1. Under data generated from the fitted PCM, where do the PAV curves
#      lie relative to the diagonal and the band, for in-sample predictions
#      (joint and independent band) and for PSIS-LOO predictions?
#   2. With one item of discrimination 0.5 (the others 1), does that
#      item's curve stand out (flatter, more outside the band), in-sample
#      and with LOO?
#
# Design: 2 conditions x 2 sample sizes, REPS replications.
#   cond   null    PCM, all discriminations 1
#          lowdisc item I1 discrimination 0.5 (adjacent-category logits
#                  a * (theta - tau_k)), the others 1
#   n      300 and 1000 persons, theta ~ N(0, 1), complete data
#   9 items, 4 categories (brms codes 1-4), item locations -1 to 1,
#   thresholds at location + (-1.2, 0, 1.2).
#   Model: response | thres(gr = item) ~ 1 + (1 | id), family acat, brms
#   default priors (as in the package examples).
#
# Per replication and per mode, one row per item x event with
#   outside  share of the item's responses whose CEP is outside the band
#   slope    OLS slope of cep on p (1 = parallel to the diagonal)
#   citl     mean(cep - p) = mean(y) - mean(p), calibration in the large
#   dev_lo   mean(cep - p) over the lowest 10% of p
#   dev_hi   mean(cep - p) over the highest 10% of p
# Modes: insample_joint, insample_indep (band = "independent"), loo.
# The slope and tail deviations are rough summaries of the curve shape.
#
# Run from the rasch_book folder (10 workers unless --cores is given):
#   nohup Rscript scripts/bayes-pav-calibration/calibration_null.R --cores=10 > results/bayes-pav-calibration/calibration_null.log 2>&1 &
# Smoke test (2 replications, n = 150, short chains):
#   SMOKE=1 Rscript scripts/bayes-pav-calibration/calibration_null.R --cores=2
#
# Each replication is saved on its own, so an interrupted run resumes where
# it stopped. The saved results were computed on 2026-11-28 with the
# development version 0.4.0.9001 of easyRaschBayes.

stopifnot(file.exists("_quarto.yml"),
          "plot_calibration" %in% getNamespaceExports("easyRaschBayes"))
smoke <- Sys.getenv("SMOKE") == "1"

suppressMessages({
  library(easyRaschBayes)
  library(brms)
})

arg <- grep("^--cores=", commandArgs(trailingOnly = TRUE), value = TRUE)
N_WORKERS <- if (length(arg)) as.integer(sub("--cores=", "", arg)) else
  if (smoke) 2L else 10L
REPS      <- if (smoke) 2L else 100L
ITER      <- if (smoke) 400L else 1000L
WARMUP    <- if (smoke) 200L else 500L
CHAINS    <- 4L
NDRAWS    <- if (smoke) 200L else 1000L   # draws used by the calibration
B         <- if (smoke) 100L else 500L
SIZES     <- if (smoke) c(150L) else c(300L, 1000L)

out_dir <- file.path("results", "bayes-pav-calibration",
                     if (smoke) "calibration_null_smoke_cells" else
                       "calibration_null_cells")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# --- Generating values, fixed across replications ---
items <- sprintf("I%d", 1:9)
loc   <- setNames(seq(-1, 1, length.out = 9), items)
steps <- c(-1.2, 0, 1.2)
disc_for <- function(cond) {
  a <- setNames(rep(1, 9), items)
  if (cond == "lowdisc") a["I1"] <- 0.5
  a
}

simulate_data <- function(cond, n) {
  a <- disc_for(cond)
  theta <- rnorm(n)
  d <- expand.grid(id = seq_len(n), item = items, stringsAsFactors = FALSE)
  tau <- outer(loc[d$item], steps, "+")             # rows x 3
  eta <- a[d$item] * (theta[d$id] - tau)            # adjacent-category logits
  lp <- cbind(0, t(apply(eta, 1L, cumsum)))
  p <- exp(lp - apply(lp, 1L, max))
  p <- p / rowSums(p)
  u <- runif(nrow(d))
  d$response <- 1L + rowSums(u > t(apply(p, 1L, cumsum))[, -4L,
                                                         drop = FALSE])
  d
}

conditions <- expand.grid(cond = c("null", "lowdisc"), n = SIZES,
                          stringsAsFactors = FALSE)
conditions$cell <- paste0(conditions$cond, "_n", conditions$n)

# --- Compile once, then reuse with update(recompile = FALSE) ---
# chains = 0 compiles without sampling. rstan then prints "the number of
# chains is less than 1; sampling not done", which is expected, so the
# output is captured.
set.seed(1)
t0 <- Sys.time()
invisible(utils::capture.output(suppressMessages(
  base_fit <- brm(response | thres(gr = item) ~ 1 + (1 | id),
                  data = simulate_data("null", 40), family = acat,
                  chains = 0, refresh = 0)
)))
cat(format(Sys.time()), "compiled in",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\n")

# --- One replication ---
summarise_mode <- function(d) {
  do.call(rbind, lapply(split(d, list(d$item, d$event), drop = TRUE),
                        function(x) {
    lo <- x$p <= stats::quantile(x$p, 0.1)
    hi <- x$p >= stats::quantile(x$p, 0.9)
    data.frame(
      item = as.character(x$item[1]), event = as.character(x$event[1]),
      n_resp = nrow(x), outside = mean(x$outside),
      slope = unname(stats::coef(stats::lm(cep ~ p, x))[2]),
      citl = mean(x$cep - x$p),
      dev_lo = mean(x$cep[lo] - x$p[lo]),
      dev_hi = mean(x$cep[hi] - x$p[hi]),
      pareto_k_high = sum(x$pareto_k > 0.7, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }))
}

run_one <- function(cond_row, rep) {
  f <- file.path(out_dir, cond_row$cell, sprintf("rep_%03d.rds", rep))
  if (file.exists(f)) return(invisible(NULL))
  seed <- 1e5 * match(cond_row$cell, conditions$cell) + rep
  set.seed(seed)
  dat <- simulate_data(cond_row$cond, cond_row$n)
  t0 <- Sys.time()
  fit <- suppressMessages(update(
    base_fit, newdata = dat, recompile = FALSE, chains = CHAINS, cores = 1,
    iter = ITER, warmup = WARMUP, refresh = 0, seed = seed
  ))
  fit_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  rhat_max <- max(brms::rhat(fit), na.rm = TRUE)

  t1 <- Sys.time()
  modes <- list(
    insample_joint = list(loo = FALSE, band = "joint"),
    insample_indep = list(loo = FALSE, band = "independent"),
    loo            = list(loo = TRUE,  band = "independent")
  )
  tabs <- lapply(seq_along(modes), function(m) {
    set.seed(seed + m)
    d <- suppressMessages(plot_calibration(
      fit, loo = modes[[m]]$loo, band = modes[[m]]$band, B = B,
      ndraws_use = NDRAWS, output = "data"
    ))
    cbind(mode = names(modes)[m], summarise_mode(d))
  })
  calib_sec <- as.numeric(difftime(Sys.time(), t1, units = "secs"))

  res <- list(
    info = data.frame(cell = cond_row$cell, cond = cond_row$cond,
                      n = cond_row$n, rep = rep, seed = seed,
                      data_sum = sum(dat$response * seq_len(nrow(dat))),
                      rhat_max = rhat_max, fit_sec = fit_sec,
                      calib_sec = calib_sec, stringsAsFactors = FALSE),
    items = cbind(cell = cond_row$cell, cond = cond_row$cond,
                  n = cond_row$n, rep = rep, do.call(rbind, tabs))
  )
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  saveRDS(res, f)
  invisible(NULL)
}

jobs <- expand.grid(ci = seq_len(nrow(conditions)), rep = seq_len(REPS))
cat(format(Sys.time()), "starting", nrow(jobs), "fits on", N_WORKERS,
    "workers\n")
status <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
  cell <- conditions$cell[jobs$ci[j]]
  t0 <- Sys.time()
  out <- tryCatch({
    run_one(conditions[jobs$ci[j], ], jobs$rep[j])
    "ok"
  }, error = function(e) paste("error:", conditionMessage(e)))
  cat(format(Sys.time()), cell, "rep", jobs$rep[j], out, "in",
      round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
      "min\n")
  out
}, mc.cores = N_WORKERS, mc.preschedule = FALSE)
status <- unlist(status)
cat(format(Sys.time()), "finished.", sum(status == "ok"), "ok,",
    sum(status != "ok"), "errors\n")
if (any(status != "ok")) print(table(status[status != "ok"]))

# --- Combine (dated and undated copies) ---
files <- list.files(out_dir, pattern = "^rep_.*\\.rds$", recursive = TRUE,
                    full.names = TRUE)
reps <- lapply(files, readRDS)
all_res <- list(info = dplyr::bind_rows(lapply(reps, `[[`, "info")),
                items = dplyr::bind_rows(lapply(reps, `[[`, "items")))
name <- if (smoke) "calibration_null_smoke" else "calibration_null"
saveRDS(all_res, file.path("results", "bayes-pav-calibration", paste0(name, ".rds")))
saveRDS(all_res, file.path("results", "bayes-pav-calibration",
                           paste0(name, Sys.Date(), ".rds")))
cat("saved", length(reps), "replications\n")
saveRDS(utils::sessionInfo(), file.path("results", "bayes-pav-calibration",
                                       paste0(name, "_session.rds")))
