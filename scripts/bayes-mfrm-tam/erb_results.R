# easyRaschBayes results for the comparison with TAM
# (chapters/bayes-mfrm-tam.qmd). The TAM models are fitted in the chapter.
#
# Two datasets:
#   sim   the simulated ratings of the easyRaschBayes vignette on many-facet
#         Rasch models: 150 persons, 6 raters (3 per person), 4 criteria,
#         4 categories. Generated below with the vignette's code and seed.
#   ex10  TAM's example data data.ex10: 398 persons, 3 raters, 5 dichotomous
#         items, incomplete design.
# Raters are fixed effects in all models, as in TAM, except in rsm_random.
#
# Run from the rasch_book folder:
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 Rscript scripts/bayes-mfrm-tam/erb_results.R --cores=10
# Options: --cores=N (default 10). About 3 minutes on 4 cores.
# Writes results/bayes-mfrm-tam/erb_results.rds and a dated copy.

stopifnot(file.exists("_quarto.yml"),
          packageVersion("easyRaschBayes") >= "0.4.0.9007")
args  <- commandArgs(trailingOnly = TRUE)
CORES <- as.integer(sub("^--cores=", "", grep("^--cores=", args, value = TRUE)))
if (!length(CORES)) CORES <- 10L
NDRAWS <- 1000L
suppressMessages({
  library(easyRaschBayes)
  library(brms)
  library(dplyr)
  library(tidyr)
})
t_start <- Sys.time()
out_dir <- "results/bayes-mfrm-tam"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Data ------------------------------------------------------------------
# Departures from the rating scale model: rater severities, R6 inconsistent
# (discrimination 0.4), R3 with central tendency (wide thresholds), and a halo
# of SD 0.6 for all raters.
items  <- paste0("crit", 1:4)
raters <- paste0("R", 1:6)
truth <- list(
  item_loc = setNames(c(-0.5, -0.1, 0.2, 0.4), items),
  severity = setNames(c(-0.6, -0.2, 0, 0.1, 0.3, 0.4), raters),
  disc = setNames(c(1, 1, 1, 1, 1, 0.4), raters),
  thresholds = c(-1.5, 0, 1.5), thresholds_R3 = c(-2.6, 0, 2.6),
  theta_sd = 1, halo_sd = 0.6)
simulate_ratings <- function(seed = 2026, n = 150L) {
  set.seed(seed)
  theta <- rnorm(n, 0, truth$theta_sd)
  d <- do.call(rbind, lapply(seq_len(n), function(p) {
    r <- raters[((p - 1L) + c(0L, 1L, 3L)) %% 6L + 1L]
    expand.grid(id = p, item = items, rater = r, stringsAsFactors = FALSE)
  }))
  halo <- rnorm(n * 6L, 0, truth$halo_sd)
  loc <- theta[d$id] + halo[(d$id - 1L) * 6L + match(d$rater, raters)] -
    truth$item_loc[d$item] - truth$severity[d$rater]
  a <- truth$disc[d$rater]
  d$rating <- vapply(seq_len(nrow(d)), function(i) {
    tau <- if (d$rater[i] == "R3") truth$thresholds_R3 else truth$thresholds
    lp  <- c(0, cumsum(a[i] * (loc[i] - tau)))
    sample.int(4L, 1L, prob = exp(lp - max(lp)))
  }, integer(1))
  d$id <- factor(d$id)
  d$item  <- factor(d$item, levels = items)
  d$rater <- factor(d$rater, levels = raters)
  d
}
sim <- simulate_ratings()

data(data.ex10, package = "TAM")
ex10 <- data.ex10 |>
  pivot_longer(starts_with("I0"), names_to = "item", values_to = "y") |>
  transmute(id = factor(pid), item = factor(item),
            rater = factor(paste0("R", rater)), y = as.integer(y)) |>
  as.data.frame()

zero_sum <- function(d) {
  contrasts(d$item)  <- contr_sum_zero(levels(d$item))
  contrasts(d$rater) <- contr_sum_zero(levels(d$rater))
  d
}

# ---- Fits ------------------------------------------------------------------
pri <- prior(normal(0, 3), class = "Intercept") +
  prior(normal(0, 1.1547), class = "b") + prior(exponential(1), class = "sd")
pri_ex <- prior(normal(0, 3), class = "Intercept") +
  prior(normal(0, 1.5), class = "b") + prior(exponential(1), class = "sd")
run <- function(formula, data, family = acat(), prior = pri) {
  t0 <- Sys.time()
  f <- brm(formula, data = zero_sum(data), family = family, prior = prior,
           chains = 4, cores = min(4L, CORES), iter = 2000, seed = 2026,
           refresh = 0, silent = 2, backend = "stanli")
  attr(f, "sec") <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  f
}
fits <- list(
  rsm = run(rating ~ 1 + item + rater + (1 | id), sim),
  halo = run(rating ~ 1 + item + rater + (1 | id) + (1 | rater:id), sim),
  scales = run(rating | thres(gr = rater) ~ 1 + item + (1 | id) +
                 (1 | rater:id), sim),
  rsm_random = run(rating ~ 1 + item + (1 | rater) + (1 | id), sim),
  ex10 = run(y ~ 1 + item + rater + (1 | id), ex10, bernoulli(), pri_ex)
)
info <- bind_rows(lapply(fits, function(f) data.frame(
  sec = attr(f, "sec"), max_rhat = max(rhat(f), na.rm = TRUE),
  divergent = sum(subset(nuts_params(f), Parameter == "divergent__")$Value)
)), .id = "model")
print(info)

# ---- Statistics ------------------------------------------------------------
infit <- function(f, by) infit_post(infit_statistic(
  fits[[f]], facet_var = rater, by = by, ndraws_use = NDRAWS))$summary
q3 <- function(f) {
  x <- q3_statistic(fits[[f]], facet_var = rater, ndraws_use = NDRAWS)
  sds <- x |> group_by(item_pair) |>
    summarise(sd_rep = sd(q3_rep), .groups = "drop")    # spread under the model
  left_join(q3_post(x)$summary, sds, by = "item_pair")
}
jobs <- list(
  q3_rsm          = function() q3("rsm"),
  q3_halo         = function() q3("halo"),
  q3_ex10         = function() q3("ex10"),
  infit_cell      = function() infit("halo", "cell"),
  infit_rater     = function() infit("halo", "facet"),
  infit_scales    = function() infit("scales", "facet"),
  bias            = function() interaction_statistic(
    fits$rsm, facet_var = rater, ndraws_use = NDRAWS)$summary)
RNGkind("L'Ecuyer-CMRG")
set.seed(2026)
stats <- parallel::mclapply(jobs, function(f) tryCatch(
  as.data.frame(suppressMessages(f())), error = function(e) conditionMessage(e)),
  mc.cores = CORES, mc.preschedule = FALSE)
bad <- !vapply(stats, is.data.frame, logical(1))
if (any(bad)) { print(stats[bad]); stop("Failed: ", toString(names(jobs)[bad])) }

out <- list(
  data = sim, truth = truth, stats = stats, info = info, ndraws = NDRAWS,
  severity = lapply(fits, function(f)
    as.data.frame(facet_parameters(f, facet_var = rater)$summary)),
  thresholds = as.data.frame(
    facet_parameters(fits$scales, facet_var = rater)$thresholds),
  sds = lapply(fits, function(f) lapply(VarCorr(f), function(v) v$sd)),
  session = sessionInfo())
saveRDS(out, file.path(out_dir, "erb_results.rds"))
saveRDS(out, file.path(out_dir, paste0("erb_results_",
                                       format(Sys.Date(), "%Y%m%d"), ".rds")))
message("Done in ", format(Sys.time() - t_start))
