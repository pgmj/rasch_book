# Differential severity from a refitted model that keeps the random rater effect
# (1 | rater). Not in the package. Shows a trend of the estimates over the
# severity of the raters.
#
# 16 design cells, 100 replications each. Same datasets as the block main of
# group_severity.R.
#   scenario   null        no differential severity
#              one         R1 gives the focal group +1 logit higher ratings
#              two_same    R1 +1 and R2 +1
#              two_mixed   R1 +1 and R2 -1
#   n          200 and 400 persons
#   raters     6 and 12, each person rated by two adjacent raters
#   items      4 items with 4 categories (rating scale model)
#   groups     half of the persons in each, focal group mean +0.3
# Models: rating ~ 1 + item + (1 | rater) + (1 | id), family = acat, and the same
# with a group effect and rater x focal group contrasts, with the priors of
# interaction_statistic(). The chapter uses the anchor "true".
#
# Run from the rasch_book folder:
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript scripts/bayes-mfrm-interaction/group_random_effect.R --cores=10 > results/bayes-mfrm-interaction/group_random_effect.log 2>&1 &
# Smoke test (1 replication per design cell):
#   SMOKE=1 Rscript scripts/bayes-mfrm-interaction/group_random_effect.R --cores=4

stopifnot(file.exists("_quarto.yml"))
suppressMessages({
  library(easyRaschBayes)
  library(brms)
})
source("scripts/bayes-mfrm-interaction/helpers.R")
smoke <- Sys.getenv("SMOKE") == "1"

cores_arg <- grep("^--cores=", commandArgs(trailingOnly = TRUE), value = TRUE)
ncores_env <- Sys.getenv("NCORES")
N_WORKERS <- if (length(cores_arg)) {
  suppressWarnings(as.integer(sub("^--cores=", "", cores_arg[length(cores_arg)])))
} else if (nzchar(ncores_env)) {
  suppressWarnings(as.integer(ncores_env))
} else if (smoke) 4L else 10L
if (is.na(N_WORKERS) || N_WORKERS < 1L) {
  stop("--cores (or NCORES) must be a positive integer.")
}
REPS   <- if (smoke) 1L else 100L
CHAINS <- 4L
ITER   <- 1000L
WARMUP <- 500L
NDRAWS <- 1000L
DSF    <- 1
IMPACT <- 0.3
PROB   <- 0.95
ROPE   <- 0.5
ITEMS  <- c("c1", "c2", "c3", "c4")
TAU    <- c(-1.5, 0, 1.5)
ADAPT_MAIN  <- 0.9

name <- if (smoke) "group_random_effect_smoke" else "group_random_effect"
out_dir <- file.path("results", "bayes-mfrm-interaction", paste0(name, "_cells"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

conditions <- expand.grid(scenario = c("null", "one", "two_same", "two_mixed"),
                          n = c(200L, 400L), raters = c(6L, 12L),
                          stringsAsFactors = FALSE)
conditions$cell <- with(conditions, sprintf("%s_n%d_r%d", scenario, n, raters))
conditions$cell_id <- seq_len(nrow(conditions))

# True differential severity per rater (focal minus reference, positive =
# higher ratings for the focal group)
dsf_vector <- function(scenario, raters) {
  v <- setNames(numeric(raters), sprintf("R%d", seq_len(raters)))
  if (scenario != "null") v["R1"] <- DSF
  if (scenario == "two_same")  v["R2"] <- DSF
  if (scenario == "two_mixed") v["R2"] <- -DSF
  v
}

sim_ratings <- function(scenario, n, raters, seed) {
  set.seed(seed)
  rl <- sprintf("R%d", seq_len(raters))
  focal <- sample(rep(c(FALSE, TRUE), length.out = n))
  theta <- rnorm(n) + IMPACT * focal
  sev <- setNames(seq(-0.5, 0.5, length.out = raters), rl)
  loc <- setNames(seq(-0.45, 0.45, length.out = length(ITEMS)), ITEMS)
  dsf <- dsf_vector(scenario, raters)
  pair <- (seq_len(n) - 1L) %% raters + 1L
  d <- rbind(
    expand.grid(item = ITEMS, id = seq_len(n), stringsAsFactors = FALSE),
    expand.grid(item = ITEMS, id = seq_len(n), stringsAsFactors = FALSE)
  )
  first <- rep(c(TRUE, FALSE), each = n * length(ITEMS))
  r_idx <- ifelse(first, pair[d$id], pair[d$id] %% raters + 1L)
  d$rater <- rl[r_idx]
  eta <- theta[d$id] - loc[d$item] - sev[d$rater] +
    dsf[d$rater] * focal[d$id]
  lo <- cbind(0, eta - TAU[1], 2 * eta - TAU[1] - TAU[2],
              3 * eta - sum(TAU))
  pr <- exp(lo - apply(lo, 1, max))
  pr <- pr / rowSums(pr)
  u <- runif(nrow(pr))
  d$rating <- 1L + rowSums(u > t(apply(pr, 1, cumsum))[, 1:3, drop = FALSE])
  d$group <- factor(ifelse(focal[d$id], "focal", "reference"),
                    levels = c("reference", "focal"))
  d$id <- factor(d$id)
  d
}

fit_model <- function(formula, d, seed, adapt) {
  brm(formula, data = d, family = acat(), seed = seed, chains = CHAINS,
      cores = 1, iter = ITER, warmup = WARMUP, backend = "stanli",
      refresh = 0, silent = 2, control = list(adapt_delta = adapt))
}

fit_diag <- function(fit, secs) {
  np <- nuts_params(fit)
  summ <- posterior::summarise_draws(posterior::as_draws_df(fit),
                                     "rhat", "ess_bulk")
  data.frame(divergent = sum(np$Value[np$Parameter == "divergent__"]),
             rhat_max = max(summ$rhat, na.rm = TRUE),
             ess_bulk_min = min(summ$ess_bulk, na.rm = TRUE),
             fit_sec = secs)
}

# The refit of interaction_statistic(interaction = "group"), compiled
# once per worker and number of raters
refit_cache <- new.env()
refit_draws <- function(fit, d, seed) {
  rf <- suppressMessages(interaction_statistic(
    fit, facet_var = rater, interaction = "group", group_var = group,
    data = d, refit = FALSE))
  # The package uses fixed rater effects here (group_severity.R)
  rf$refit_formula <- brms::bf(stats::as.formula(sub(
    "+ rater + difgroup", "+ (1 | rater) + difgroup",
    paste(deparse(rf$refit_formula$formula, width.cutoff = 500), collapse = ""),
    fixed = TRUE)))
  rd <- rf$refit_data
  key <- paste0("r", length(unique(rd$rater)))
  t0 <- Sys.time()
  if (is.null(refit_cache[[key]])) {
    fit2 <- brm(rf$refit_formula, data = rd, prior = rf$refit_prior,
                family = acat(), seed = seed, chains = CHAINS, cores = 1,
                iter = ITER, warmup = WARMUP, backend = "stanli",
                refresh = 0, silent = 2,
                control = list(adapt_delta = ADAPT_MAIN))
    refit_cache[[key]] <- fit2
  } else {
    fit2 <- suppressMessages(update(refit_cache[[key]], newdata = rd,
                                    recompile = FALSE, seed = seed,
                                    refresh = 0, silent = 2))
  }
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  lev <- levels(factor(rd$rater))
  items <- unique(rd$rater)
  cn <- grep("^difc[0-9]+$", names(rd), value = TRUE)
  cn <- cn[order(as.integer(sub("difc", "", cn)))]
  ex <- .extract_dif_fixed(fit2, items, cn, .stz_basis(length(items)),
                           "difgroup")
  list(D = ex$draws_mat[, lev, drop = FALSE], rater = lev,
       diag = fit_diag(fit2, secs))
}

anchor_summaries <- function(D, truth) {
  lab <- data.frame(rater = colnames(D), truth = truth,
                    stringsAsFactors = FALSE)
  U <- truth == 0
  g <- .group_anchor(D, "gini")
  inputs <- list(
    mean = D,
    median = .group_anchor(D, "median")$draws,
    gini = g$draws,
    true = D - rowMeans(D[, U, drop = FALSE])
  )
  out <- list()
  for (m in names(inputs)) for (adj in c("none", "simultaneous")) {
    s <- .draws_summary(inputs[[m]], lab, PROB, ROPE, "Bias", adj)
    s$method <- m
    s$adjust <- adj
    s$is_anchor <- m == "gini" & s$rater == g$element
    out[[paste(m, adj)]] <- s
  }
  list(cells = do.call(rbind, out), gini_anchor = g$element,
       gini_anchor_biased = !U[match(g$element, colnames(D))])
}

run_one <- function(cond_row, rep) {
  f <- file.path(out_dir, cond_row$cell, sprintf("rep_%03d.rds", rep))
  if (file.exists(f)) return(invisible(NULL))
  seed <- 100000L * cond_row$cell_id + rep + 50000L
  d <- sim_ratings(cond_row$scenario, cond_row$n, cond_row$raters, seed)
  t0 <- Sys.time()
  fit <- fit_model(bf(rating ~ 1 + item + (1 | rater) + (1 | id)), d, seed,
                   ADAPT_MAIN)
  dg <- fit_diag(fit, as.numeric(difftime(Sys.time(), t0, units = "secs")))
  rr <- refit_draws(fit, d, seed)
  truth <- unname(dsf_vector(cond_row$scenario, cond_row$raters)[rr$rater])
  as <- anchor_summaries(rr$D, truth)
  dg$model <- "main"
  rr$diag$model <- "refit"
  dgs <- rbind(dg, rr$diag)
  dgs$gini_anchor <- as$gini_anchor
  dgs$gini_anchor_biased <- as$gini_anchor_biased
  meta <- data.frame(cell_id = cond_row$cell, scenario = cond_row$scenario,
                     n = cond_row$n, raters = cond_row$raters, rep = rep,
                     seed = seed, stringsAsFactors = FALSE)
  res <- list(cells = cbind(meta, as$cells, row.names = NULL),
              diag = cbind(meta[rep(1, 2), ], dgs, row.names = NULL))
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  saveRDS(res, f)
  invisible(NULL)
}

jobs <- expand.grid(ci = seq_len(nrow(conditions)), rep = seq_len(REPS))
cat(format(Sys.time()), "starting", nrow(jobs), "datasets on", N_WORKERS,
    "workers\n")
cl <- parallel::makePSOCKcluster(N_WORKERS, outfile = "")
book_dir <- getwd()
parallel::clusterCall(cl, function(dir) {
  setwd(dir)
  suppressMessages({
    library(easyRaschBayes)
    library(brms)
    source("scripts/bayes-mfrm-interaction/helpers.R")
  })
  NULL
}, book_dir)
parallel::clusterExport(cl, c(
  "smoke", "REPS", "CHAINS", "ITER", "WARMUP", "NDRAWS", "DSF", "IMPACT",
  "PROB", "ROPE", "ITEMS", "TAU", "ADAPT_MAIN", "out_dir", "conditions",
  "jobs", "dsf_vector", "sim_ratings", "fit_model", "fit_diag",
  "refit_cache", "refit_draws", "anchor_summaries", "run_one"))
status <- parallel::parLapplyLB(cl, seq_len(nrow(jobs)), function(j) {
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
}, chunk.size = 1L)
parallel::stopCluster(cl)
status <- unlist(status)
cat(format(Sys.time()), "finished.", sum(status == "ok"), "ok,",
    sum(status != "ok"), "errors\n")
if (any(status != "ok")) print(table(status[status != "ok"]))

files <- list.files(out_dir, pattern = "^rep_.*\\.rds$", recursive = TRUE,
                    full.names = TRUE)
reps <- lapply(files, readRDS)
all_res <- list(cells   = do.call(rbind, lapply(reps, `[[`, "cells")),
                diag    = do.call(rbind, lapply(reps, `[[`, "diag")),
                settings = list(reps = REPS, chains = CHAINS, iter = ITER,
                                warmup = WARMUP, ndraws = NDRAWS,
                                adapt_main = ADAPT_MAIN, dsf = DSF,
                                impact = IMPACT,
                                prob = PROB, rope = ROPE, backend = "stanli",
                                date = Sys.time()),
                session = sessionInfo())
saveRDS(all_res, file.path("results", "bayes-mfrm-interaction", paste0(name, ".rds")))
saveRDS(all_res, file.path("results", "bayes-mfrm-interaction",
                       paste0(name, "_", format(Sys.Date(), "%Y%m%d"), ".rds")))
cat("saved", length(reps), "replications\n")
