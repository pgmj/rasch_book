# DIF by a continuous covariate: simulation (easyRaschBayes)
#
# Questions
#   1. How often does dif_statistic(covariate_var =) flag items without DIF
#      (Type I error rate) and items with DIF (power), with the Gini anchor?
#   2. How often does plot_residual_covariate(), applied to the DIF model, show
#      a curve outside its band when the model is right, and when it is not?
#
# Design: 6 cells, one sample size.
#   null            no DIF
#   dif1            I1 has linear DIF of 0.8 logits
#   dif2            I1 and I2 have linear DIF of 0.8 logits, same direction
#   dif_curved      I1 has DIF that rises and then falls, range 0.8 logits
#   impact_curved   no DIF, latent mean also has a curved part (range 0.8)
#   sd_changes      no DIF, latent SD rises from 0.8 (age 20) to 1.6 (age 80)
# In all cells: 400 persons, 8 items with 4 categories, age uniform on 20 to
# 80, linear impact of 0.8 logits. DIF and impact are differences between
# ages 26 and 74, which are also the covariate_values used. Latent SD 1.2
# except in sd_changes.
#
# One DIF model per dataset: 2 chains of 1000 iterations (500 warmup), stanli.
# Saved per item: the DIF estimate, its 95% interval and flag, whether it is
# the anchor, and the share of the residual curve outside its band. Saved per
# dataset: the impact, and Rhat and bulk ESS for the persons, the other
# parameters, the anchored DIF and the impact.
#
# Run from the rasch_book folder:
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript scripts/bayes-dif/dif_covariate_sim.R --cores=10 > results/bayes-dif/dif_covariate_sim.log 2>&1 &
# Options: --cores=N (default 10), --reps=N per cell (default 200).
# Smoke test: SMOKE=1 Rscript scripts/bayes-dif/dif_covariate_sim.R --cores=4 --reps=1
# Each replication is saved, so an interrupted run continues where it stopped.
#
# The saved results were computed in two runs with the same seeds, one for the
# intervals and one for the residual curves and the convergence diagnostics.

stopifnot(file.exists("_quarto.yml"),
          packageVersion("easyRaschBayes") >= "0.4.0.9007")
args <- commandArgs(trailingOnly = TRUE)
int_arg <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(a)) return(default)
  v <- suppressWarnings(as.integer(sub("^[^=]*=", "", a[1])))
  if (is.na(v) || v < 1L) stop("--", name, " must be a positive integer.")
  v
}
CORES <- int_arg("cores", 10L)
REPS  <- int_arg("reps", 200L)
name  <- paste0("dif_covariate_sim", if (nzchar(Sys.getenv("SMOKE"))) "_smoke")
res_dir <- file.path("results", "bayes-dif")
out_dir <- file.path(res_dir, paste0(name, "_cells"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
suppressMessages({ library(easyRaschBayes); library(brms) })

CELLS <- c("null", "dif1", "dif2", "dif_curved", "impact_curved", "sd_changes")
N <- 400L; ITEMS <- paste0("I", 1:8); SIZE <- 0.8; VALUES <- c(26, 74)

sim_data <- function(cell, seed) {
  set.seed(seed)
  age <- runif(N, 20, 80)
  lin <- (age - 50) / diff(VALUES)          # one unit = age 26 to 74
  bent <- 0.5 - ((age - 50) / 30)^2         # 0.5 in the middle, -0.5 at the ends
  sd <- if (cell == "sd_changes") 0.8 * 2^((age - 20) / 60) else 1.2
  theta <- SIZE * lin + (cell == "impact_curved") * SIZE * bent + rnorm(N, 0, sd)
  loc <- seq(-1, 1, length.out = length(ITEMS))[c(4, 7, 1, 6, 3, 8, 2, 5)]
  do.call(rbind, lapply(seq_along(ITEMS), function(i) {
    dif <- if (cell == "dif_curved" && i == 1) SIZE * bent
      else if ((cell == "dif1" && i == 1) || (cell == "dif2" && i <= 2)) SIZE * lin
      else 0
    lp <- cbind(0, t(apply(outer(theta + dif, loc[i] + c(-1, 0, 1), `-`), 1, cumsum)))
    p <- exp(lp - apply(lp, 1, max)); p <- p / rowSums(p)
    data.frame(id = as.character(seq_len(N)), item = ITEMS[i], age = age,
               response = 1L + rowSums(runif(N) > t(apply(p, 1, cumsum))[, -4]))
  }))
}

run_one <- function(cell, rep, template) {
  f <- file.path(out_dir, sprintf("%s_%04d.rds", cell, rep))
  if (file.exists(f)) return("ok")
  seed <- 10000L * match(cell, CELLS) + rep
  d <- sim_data(cell, seed)
  r <- suppressMessages(suppressWarnings(dif_statistic(
    template, covariate_var = age, data = d, covariate_values = VALUES,
    chains = 2, cores = 1, iter = 1000, warmup = 500, seed = seed, refresh = 0)))
  set.seed(seed)
  k <- suppressMessages(plot_residual_covariate(
    r$dif_model, age, data = d, output = "data"))
  s <- r$summary
  by_item <- function(v) as.numeric(tapply(v, k$item, mean)[s$item])
  diag_of <- function(x) {
    m <- matrix(x, ncol = 2)
    c(posterior::rhat(m), posterior::ess_bulk(m))
  }
  dif <- apply(r$dif_draws[, !s$anchor, drop = FALSE], 2, diag_of)
  par <- posterior::summarise_draws(posterior::as_draws_df(r$dif_model),
                                    "rhat", "ess_bulk")
  par <- par[!is.na(par$rhat), ]
  pers <- grepl("^r_id", par$variable)
  imp <- diag_of(r$impact_draws)
  saveRDS(data.frame(
    cell = cell, rep = rep, item = s$item,
    dif_item = s$item %in% switch(cell, dif1 = , dif_curved = "I1",
                                  dif2 = c("I1", "I2"), character(0)),
    anchor = s$anchor, estimate = s$dif_estimate, lower = s$dif_lower,
    upper = s$dif_upper, flag = s$flag, impact = r$impact$estimate,
    curve_outside = by_item(k$outside), band_width = by_item(k$upper - k$lower),
    rhat_persons = max(par$rhat[pers]), rhat_other = max(par$rhat[!pers]),
    ess_other = min(par$ess_bulk[!pers]),
    rhat_dif = max(dif[1, ]), ess_dif = min(dif[2, ]),
    rhat_impact = imp[1], ess_impact = imp[2]), f)
  "ok"
}

jobs <- expand.grid(cell = CELLS, rep = seq_len(REPS), stringsAsFactors = FALSE)
t_start <- Sys.time()
# Baseline model, needed only as the template that dif_statistic() updates
template <- suppressWarnings(brm(
  response | thres(gr = item) ~ 1 + (1 | id), data = sim_data("null", 1),
  family = acat(), prior = prior(normal(0, 3), class = Intercept),
  backend = "stanli", chains = 1, iter = 300, seed = 1, refresh = 0))
cl <- parallel::makePSOCKcluster(min(CORES, nrow(jobs)), outfile = "")
invisible(parallel::clusterEvalQ(cl, {
  suppressMessages({ library(easyRaschBayes); library(brms) })
  NULL
}))
parallel::clusterExport(cl, c("out_dir", "CELLS", "N", "ITEMS", "SIZE",
                              "VALUES", "sim_data", "run_one", "template", "jobs"))
st <- unlist(parallel::parLapplyLB(cl, seq_len(nrow(jobs)), function(j) {
  s <- tryCatch(run_one(jobs$cell[j], jobs$rep[j], template),
                error = function(e) paste("error:", conditionMessage(e)))
  cat(format(Sys.time()), jobs$cell[j], jobs$rep[j], s, "\n")
  s
}, chunk.size = 1L))
parallel::stopCluster(cl)
cat("Failed:", sum(st != "ok"), "\n")
if (any(st != "ok")) print(table(st[st != "ok"]))

files <- list.files(out_dir, pattern = "\\.rds$", full.names = TRUE)
res <- list(items = do.call(rbind, lapply(files, readRDS)), date = Sys.time(),
            session = sessionInfo())
saveRDS(res, file.path(res_dir, paste0(name, ".rds")))
saveRDS(res, file.path(res_dir, paste0(name, "_", format(Sys.Date(), "%Y%m%d"),
                                       ".rds")))
cat("This run took",
    round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), "min\n")
