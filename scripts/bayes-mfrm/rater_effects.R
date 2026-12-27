# Which fit statistic reacts to which rater effect? Models without a halo term
# (easyRaschBayes)
#
# Models (arms) and conditions, n = 300, 100 replications each, 700 fits:
#   common  response ~ 1 + item + (1 | rater) + (1 | id), RM and RSM,
#           conditions misfit and halo_two
#   thres   response | thres(gr = rater) ~ 1 + item + (1 | id), RSM,
#           conditions null, misfit and halo_two
# The conditions are described in helpers.R. Both arms use the same datasets.
#
# Saved per replication: mean same-rater Q3 per rater (one-sided max-T p_adj),
# infit per rater (two-sided max-T p_adj), threshold estimates per rater
# (thres), and two tests of Q3 pooled over all raters, not used in the chapter.
#
# Run from the rasch_book folder (about 1.5 hours on 10 cores):
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript scripts/bayes-mfrm/rater_effects.R --cores=10 > results/bayes-mfrm/rater_effects.log 2>&1 &
# Smoke test: SMOKE=1 Rscript scripts/bayes-mfrm/rater_effects.R --cores=2
# Each replication is saved, so an interrupted run continues where it stopped.

stopifnot(file.exists("_quarto.yml"),
          packageVersion("easyRaschBayes") >= "0.4.0.9001")
smoke <- Sys.getenv("SMOKE") == "1"

suppressMessages({
  library(easyRaschBayes)
  library(brms)
})

args <- commandArgs(trailingOnly = TRUE)
cores_arg <- sub("^--cores=", "", grep("^--cores=", args, value = TRUE))
N_WORKERS <- if (length(cores_arg)) as.integer(cores_arg[1]) else if (smoke) 2L else 10L
ITER      <- if (smoke) 400L else 1500L
WARMUP    <- if (smoke) 200L else 500L
CHAINS    <- 2L
NDRAWS    <- if (smoke) 200L else 1000L
N_PERSONS <- if (smoke) 150L else 300L
REPS      <- if (smoke) 2L else 100L
REPS_THRES_NULL <- if (smoke) 2L else 100L

name <- if (smoke) "rater_effects_smoke" else "rater_effects"
out_dir <- file.path("results", "bayes-mfrm", paste0(name, "_cells"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source("scripts/bayes-mfrm/helpers.R")

# Seed: 1e5 x the position of the condition in this table + the replication
seed_ids <- with(expand.grid(model_type = c("rm", "rsm"),
                              cond = c("null", "misfit", "halo03",
                                       "halo_two"),
                              stringsAsFactors = FALSE),
                  paste0(model_type, "_", cond, "_n", N_PERSONS))
seed_of <- function(model_type, cond, rep) {
  1e5 * match(paste0(model_type, "_", cond, "_n", N_PERSONS), seed_ids) + rep
}

# --- Models ---
model_formula <- function(arm) {
  if (arm == "thres") {
    bf(response | thres(gr = rater) ~ 1 + item + (1 | id))
  } else {
    bf(response ~ 1 + item + (1 | rater) + (1 | id))
  }
}
model_family <- function(model_type) {
  if (model_type == "rsm") acat() else bernoulli()
}
model_prior <- function() {
  prior(normal(0, 3), class = "Intercept") +
    prior(normal(0, 3), class = "b") +
    prior(exponential(1), class = "sd")
}

conditions <- rbind(
  expand.grid(arm = "common", model_type = c("rm", "rsm"),
              cond = c("misfit", "halo_two"), stringsAsFactors = FALSE),
  data.frame(arm = "thres", model_type = "rsm",
             cond = c("null", "misfit", "halo_two"))
)
conditions$n <- N_PERSONS
conditions$reps <- ifelse(conditions$arm == "thres" &
                            conditions$cond == "null", REPS_THRES_NULL, REPS)
conditions$key <- paste0(conditions$arm, "_", conditions$model_type)
conditions$id <- paste0(conditions$key, "_", conditions$cond, "_n",
                        conditions$n)

# Compile each model once (chains = 0), reuse with update(recompile = FALSE)
base_fits <- list()
for (i in seq_len(nrow(conditions))) {
  key <- conditions$key[i]
  if (!is.null(base_fits[[key]])) next
  set.seed(1)
  t0 <- Sys.time()
  invisible(utils::capture.output(suppressMessages(
    base_fits[[key]] <- brm(
      model_formula(conditions$arm[i]),
      data = simulate_data(conditions$model_type[i], "null", 40),
      family = model_family(conditions$model_type[i]),
      prior = model_prior(), chains = 0, refresh = 0
    )
  )))
  cat(format(Sys.time()), "compiled", key, "in",
      round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\n")
}

run_one <- function(cond_row, rep) {
  f <- file.path(out_dir, cond_row$id, sprintf("rep_%03d.rds", rep))
  if (file.exists(f)) return(invisible(NULL))
  seed <- seed_of(cond_row$model_type, cond_row$cond, rep)
  set.seed(seed)
  dat <- simulate_data(cond_row$model_type, cond_row$cond, cond_row$n)
  t0 <- Sys.time()
  fit <- suppressMessages(update(
    base_fits[[cond_row$key]],
    newdata = dat, recompile = FALSE, chains = CHAINS, cores = 1,
    iter = ITER, warmup = WARMUP, refresh = 0, seed = seed
  ))
  fit_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  rhat_max <- max(brms::rhat(fit), na.rm = TRUE)
  n_div <- sum(subset(nuts_params(fit), Parameter == "divergent__")$Value)
  info <- data.frame(id = cond_row$id, arm = cond_row$arm,
                     model_type = cond_row$model_type, cond = cond_row$cond,
                     n = cond_row$n, rep = rep)

  # Q3
  t1 <- Sys.time()
  set.seed(seed + 1)
  q3 <- suppressMessages(q3_statistic(fit, facet_var = rater,
                                      ndraws_use = NDRAWS))
  hs <- halo_stats(q3)
  q3s <- q3_post(q3)$summary
  pair <- data.frame(
    info,
    min_p_adj_same = min(q3s$q3_p_adj[q3s$pair_type == "same rater"],
                         na.rm = TRUE),
    min_p_adj_all = min(q3s$q3_p_adj, na.rm = TRUE)
  )
  q3_sec <- as.numeric(difftime(Sys.time(), t1, units = "secs"))

  # Rater infit
  t2 <- Sys.time()
  set.seed(seed + 2)
  inf <- suppressMessages(infit_statistic(fit, facet_var = rater,
                                          by = "facet", ndraws_use = NDRAWS))
  ir <- infit_by_rater(inf)
  infit_sec <- as.numeric(difftime(Sys.time(), t2, units = "secs"))

  # Rater thresholds (thres arm)
  thresholds <- NULL
  if (cond_row$arm == "thres") {
    th <- facet_parameters(fit, facet_var = rater)$thresholds
    thresholds <- data.frame(info, rater = as.character(th$rater),
                             threshold = th$threshold,
                             location = th$location)
  }

  rs <- rater_setup(cond_row$cond, cond_row$model_type)
  truth <- function(r) {
    data.frame(halo_sd_true = unname(rs$halo_sd[r]),
               disc_true = unname(rs$disc[r]),
               stretch_true = unname(rs$stretch[r]))
  }
  per_rater <- merge(hs$per_rater, ir, by = "rater")
  per_rater <- data.frame(info, per_rater, truth(per_rater$rater))
  res <- list(
    info = data.frame(info, rhat_max = rhat_max, n_div = n_div,
                      fit_sec = fit_sec, q3_sec = q3_sec,
                      infit_sec = infit_sec),
    pooled = data.frame(info, hs$pooled),
    per_rater = per_rater,
    pair = pair,
    thresholds = thresholds
  )
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  saveRDS(res, f)
  invisible(NULL)
}

jobs <- do.call(rbind, lapply(seq_len(nrow(conditions)), function(i) {
  data.frame(ci = i, rep = seq_len(conditions$reps[i]))
}))
# Interleave conditions, so a stopped run has some of each
jobs <- jobs[order(jobs$rep, jobs$ci), ]
cat(format(Sys.time()), "starting", nrow(jobs), "fits on", N_WORKERS,
    "workers\n")
status <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
  id <- conditions$id[jobs$ci[j]]
  t0 <- Sys.time()
  out <- tryCatch({
    run_one(conditions[jobs$ci[j], ], jobs$rep[j])
    "ok"
  }, error = function(e) paste("error:", conditionMessage(e)))
  cat(format(Sys.time()), id, "rep", jobs$rep[j], out, "in",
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
parts <- c("info", "pooled", "per_rater", "pair", "thresholds")
all_res <- lapply(parts, function(el) dplyr::bind_rows(lapply(reps, `[[`, el)))
names(all_res) <- parts
all_res$session <- sessionInfo()
saveRDS(all_res, file.path("results", "bayes-mfrm", paste0(name, ".rds")))
saveRDS(all_res, file.path("results", "bayes-mfrm",
                           paste0(name, Sys.Date(), ".rds")))
cat("saved", length(reps), "replications\n")
