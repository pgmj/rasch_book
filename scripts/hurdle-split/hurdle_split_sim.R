# hurdle-split: are CML estimates valid when a polytomous scale is split into
# a presence part (0 vs > 0, Rasch model) and a severity part (the responses
# above 0, partial credit model, with zeros set to missing)?
#
# Claim being checked (stated 2026-12-19, not yet verified). Under a hurdle
# partial credit model, given the person, whether a response is above zero
# does not depend on the severity responses. Conditioning on which items are
# positive therefore leaves a partial credit model for the severity part, so
# its CML estimates stay consistent whatever the correlation between the
# presence and severity traits. The same factorisation holds for data from an
# ordinary partial credit model: P(Y = y | Y > 0) is a partial credit model in
# categories 1..m with thresholds 2..m, so the severity part should also be
# recovered there (the presence part has no Rasch truth in that case).
#
# Outcomes per replication: CML item locations (psychotools::itempar, mean
# 0) with model SEs for both parts, and the severity thresholds. Item fit is
# not computed: iarm::out_infit() refits a model with missing responses on
# complete cases only, which is not the severity part.
#
# Design (36 cells): DGP (hurdle rho = .5, hurdle rho = .9, ordinary PCM)
# x k (6, 9) x n (500, 1000) x zero share (about 10%, 30%, 55% of all
# responses), 4 categories. The 30% and 55% levels bracket the symptom scales
# in the rasch_discrLD IRW sample (scale-level shares 43-60%, single items
# about 18-90%); the 10% level checks the presence part with few zeros.
#
# Output: results/hurdle-split/cells/<cell>.rds (not tracked), summarised by
# summarise_hurdle_split.R.
#
# Run from the rasch_book folder.
#   Smoke (container): Rscript scripts/hurdle-split/hurdle_split_sim.R --smoke --cores=4
#   Full (host):       Rscript scripts/hurdle-split/hurdle_split_sim.R --cores=10
#   Options: --cores=N (default 10), --reps=N (default 1000), --smoke

suppressMessages({
  library(psychotools)
})
if (packageVersion("easyRasch2") != "1.5.0") {
  stop("easyRasch2 1.5.0 (CRAN) is required, found ",
       packageVersion("easyRasch2"),
       ". Install with install.packages(\"easyRasch2\").")
}

# ---- options ------------------------------------------------------------------
opt <- list(cores = 10L, reps = 1000L, smoke = FALSE)
for (a in commandArgs(trailingOnly = TRUE)) {
  kv <- strsplit(sub("^--", "", a), "=", fixed = TRUE)[[1]]
  if (length(kv) == 1L) { opt[[kv[1]]] <- TRUE; next }
  if (!kv[1] %in% names(opt)) stop("unknown option --", kv[1])
  opt[[kv[1]]] <- methods::as(kv[2], class(opt[[kv[1]]]))
}
if (isTRUE(opt$smoke)) opt$reps <- min(opt$reps, 20L)
SEED <- 20261220L

out_dir <- file.path("results/hurdle-split", if (isTRUE(opt$smoke)) "smoke_cells" else "cells")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pin_seed <- function(seed) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
}

# ---- generating models ----------------------------------------------------------
# Hurdle PCM. Presence: P(Y > 0) = plogis(theta_p - delta_i), delta_i equally
# spaced on [-2, 2], so items differ in zero share as in real symptom scales
# (at the 55% level about 19% to 88% per item). Severity: Y - 1 given Y > 0 follows a PCM with person
# theta_s and two thresholds at loc_i -/+ 0.6, loc_i equally spaced on
# [-1, 1]. (theta_p, theta_s) bivariate normal, SDs 1, correlation rho,
# means (mu, 0). mu sets the zero share.
# Ordinary PCM: thresholds loc_i - 0.8, loc_i, loc_i + 0.8, loc_i on [-2, 2],
# theta ~ N(mu, 1).
# mu per zero-share level was found by root finding on the expected share of
# zeros (9 items; 6 items give the same to within 0.7 percentage points).
make_pars <- function(dgp, k, zero) {
  if (dgp == "pcm") {
    loc <- seq(-2, 2, length.out = k)
    mu <- c(z10 = 1.42, z30 = -0.10, z55 = -1.49)[[zero]]
    thr <- lapply(loc, function(d) d + c(-0.8, 0, 0.8))
    list(dgp = dgp, k = k, mu = mu, rho = NA_real_, thr = thr,
         # truth for the severity part: thresholds 2..3 of each item
         sev_thr = lapply(thr, `[`, 2:3), pres_loc = rep(NA_real_, k))
  } else {
    mu <- c(z10 = 3.09, z30 = 1.26, z55 = -0.30)[[zero]]
    rho <- c(hurdle50 = 0.5, hurdle90 = 0.9)[[dgp]]
    loc <- seq(-1, 1, length.out = k)
    sev_thr <- lapply(loc, function(d) d + c(-0.6, 0.6))
    list(dgp = dgp, k = k, mu = mu, rho = rho,
         pres_loc = seq(-2, 2, length.out = k), sev_thr = sev_thr)
  }
}

sim_data <- function(pars, n) {
  k <- pars$k
  if (pars$dgp == "pcm") {
    theta <- stats::rnorm(n, pars$mu, 1)
    return(easyRasch2:::sim_partial_score(pars$thr, theta))
  }
  z1 <- stats::rnorm(n); z2 <- stats::rnorm(n)
  theta_p <- pars$mu + z1
  theta_s <- pars$rho * z1 + sqrt(1 - pars$rho^2) * z2
  present <- matrix(stats::runif(n * k), n, k) <
    stats::plogis(outer(theta_p, pars$pres_loc, "-"))
  sev <- easyRasch2:::sim_partial_score(pars$sev_thr, theta_s)
  X <- (sev + 1L) * present
  storage.mode(X) <- "integer"
  X
}

# the two parts; persons with fewer than two positive responses carry no
# information for the severity CML and are dropped (psychotools fails on them)
split_parts <- function(X) {
  P <- (X > 0) * 1L
  S <- X - 1L; S[X == 0] <- NA
  keep <- rowSums(!is.na(S)) >= 2L
  list(P = as.data.frame(P), S = as.data.frame(S[keep, , drop = FALSE]),
       n_sev = sum(keep))
}

valid <- function(parts) {
  P <- parts$P; S <- parts$S
  ok_p <- all(vapply(P, function(v) length(unique(v)) == 2L, logical(1)))
  ok_s <- all(vapply(S, function(v) all(tabulate(v[!is.na(v)] + 1L, 3L) > 0L),
                     logical(1)))
  ok_p && ok_s
}

loc_est <- function(m) {
  ip <- itempar(m)                      # mean-zero item locations
  list(est = as.numeric(coef(ip)), se = sqrt(diag(vcov(ip))))
}

one_rep <- function(r, cell, pars, n) {
  seed <- SEED + 100000L * cell + r
  pin_seed(seed)
  for (attempt in 1:20) {
    X <- sim_data(pars, n)
    parts <- split_parts(X)
    if (valid(parts)) break
    if (attempt == 20L) return("validation failed")
  }
  tryCatch({
    ms <- pcmodel(parts$S)
    sev <- loc_est(ms)
    tp <- threshpar(ms, type = "mode", ref = NULL)
    sev_thr <- unlist(lapply(tp, as.numeric))
    pres <- if (pars$dgp == "pcm") list(est = NA, se = NA) else
      loc_est(raschmodel(parts$P))
    list(sev_est = sev$est, sev_se = sev$se, sev_thr = sev_thr,
         pres_est = pres$est, pres_se = pres$se,
         zero_share = mean(X == 0), n_sev = parts$n_sev,
         attempts = attempt, seed = seed)
  }, error = function(e) paste("fit:", conditionMessage(e)))
}

design <- expand.grid(dgp = c("hurdle50", "hurdle90", "pcm"), k = c(6L, 9L),
                      n = c(500L, 1000L), zero = c("z10", "z30", "z55"),
                      stringsAsFactors = FALSE)
design$cell <- seq_len(nrow(design))
design$id <- with(design, sprintf("%s_k%02d_n%d_%s", dgp, k, n, zero))

for (i in seq_len(nrow(design))) {
  d <- design[i, ]
  f <- file.path(out_dir, paste0(d$id, ".rds"))
  if (file.exists(f)) { message("skip ", d$id); next }
  pars <- make_pars(d$dgp, d$k, d$zero)
  t0 <- Sys.time()
  raw <- parallel::mclapply(seq_len(opt$reps), one_rep, cell = d$cell,
                            pars = pars, n = d$n, mc.cores = opt$cores,
                            mc.preschedule = FALSE)
  ok <- vapply(raw, is.list, logical(1))
  res <- c(as.list(d), list(
    pars = pars, reps = opt$reps, seed_base = SEED, results = raw[ok],
    failures = table(unlist(lapply(raw[!ok], as.character))),
    minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")),
    easyRasch2 = as.character(packageVersion("easyRasch2")),
    psychotools = as.character(packageVersion("psychotools")),
    session = utils::sessionInfo()))
  saveRDS(res, f)
  message(sprintf("%s: %d of %d usable, %.1f min", d$id, sum(ok), opt$reps,
                  res$minutes))
}
