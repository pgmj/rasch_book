# Residual curves of one simulated dataset with curved DIF in item I1, for the
# example figure. The dataset is a typical one of the cell "dif_curved" of
# dif_covariate_sim.R: the first replication in which the share of the curve of
# I1 outside its band is closest to the median over the 200 replications (same
# seed, data and settings).
#
# Run from the rasch_book folder, about 1 minute:
#   Rscript scripts/bayes-dif/residual_example.R
stopifnot(file.exists("_quarto.yml"),
          packageVersion("easyRaschBayes") >= "0.4.0.9007")
suppressMessages({ library(easyRaschBayes); library(brms) })
src <- readLines("scripts/bayes-dif/dif_covariate_sim.R")
eval(parse(text = src[grep("^CELLS", src):(grep("^run_one", src) - 1L)]))

saved <- subset(readRDS("results/bayes-dif/dif_covariate_sim.rds")$items,
                cell == "dif_curved" & item == "I1")
saved <- saved[order(saved$rep), ]
rep <- saved$rep[which.min(abs(saved$curve_outside - median(saved$curve_outside)))]
seed <- 10000L * match("dif_curved", CELLS) + rep
d <- sim_data("dif_curved", seed)
baseline <- suppressWarnings(brm(
  response | thres(gr = item) ~ 1 + (1 | id), data = d,
  family = acat(), prior = prior(normal(0, 3), class = Intercept),
  backend = "stanli", chains = 1, iter = 300, seed = 1, refresh = 0))
r <- suppressWarnings(dif_statistic(
  baseline, covariate_var = age, data = d, covariate_values = VALUES,
  chains = 2, cores = 1, iter = 1000, warmup = 500, seed = seed, refresh = 0))
set.seed(seed)
curves <- plot_residual_covariate(r$dif_model, age, data = d, output = "data")
res <- list(rep = rep, curves = curves, summary = r$summary, date = Sys.time(),
            session = sessionInfo())
f <- "results/bayes-dif/residual_example"
saveRDS(res, paste0(f, ".rds"))
saveRDS(res, paste0(f, "_", format(Sys.Date(), "%Y%m%d"), ".rds"))
