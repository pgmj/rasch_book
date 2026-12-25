# Summarise hurdle-split: recovery of CML item locations and thresholds in the
# presence and severity parts.
#
# Truth is centred like the estimates: item locations to mean 0 within each
# part (psychotools::itempar), severity thresholds to the mean of all
# severity thresholds (threshpar(ref = NULL) centres the same way). Per cell,
# part and item: bias, empirical SE (SD of the estimates across replications),
# root mean square model SE, SE ratio (model / empirical, Morris et al. 2019:
# above 1 = SEs too large) and coverage of the 95% Wald interval, with Monte
# Carlo SEs of bias and coverage.
#
# Writes results/hurdle-split/hurdle_split_summary.rds plus a dated copy, or
# smoke_summary.rds with --smoke.
#
# Run from the rasch_book folder:
#   Rscript scripts/hurdle-split/summarise_hurdle_split.R [--smoke]

smoke <- "--smoke" %in% commandArgs(trailingOnly = TRUE)
cell_dir <- file.path("results/hurdle-split", if (smoke) "smoke_cells" else "cells")
files <- list.files(cell_dir, "\\.rds$", full.names = TRUE)
stopifnot(length(files) > 0)

centre <- function(x) x - mean(x)

recov <- function(est, se, truth) {
  R <- nrow(est)
  err <- sweep(est, 2, truth)
  emp <- apply(est, 2, sd)
  out <- data.frame(item = seq_along(truth), truth = truth,
                    bias = colMeans(err), bias_mcse = emp / sqrt(R),
                    emp_se = emp)
  out$model_se <- out$se_ratio <- out$coverage <- out$coverage_mcse <- NA_real_
  if (!is.null(se)) {
    lo <- est - 1.96 * se; hi <- est + 1.96 * se
    cover <- colMeans(sweep(lo, 2, truth, "<=") & sweep(hi, 2, truth, ">="))
    out$model_se <- sqrt(colMeans(se^2))
    out$se_ratio <- out$model_se / emp
    out$coverage <- 100 * cover
    out$coverage_mcse <- 100 * sqrt(cover * (1 - cover) / R)
  }
  out$reps <- R
  out
}

rows <- list(); cells <- list()
for (f in files) {
  r <- readRDS(f); res <- r$results; p <- r$pars
  grab <- function(nm) do.call(rbind, lapply(res, `[[`, nm))
  tag <- data.frame(id = r$id, dgp = r$dgp, k = r$k, n = r$n, zero = r$zero)

  sev_truth <- centre(vapply(p$sev_thr, mean, numeric(1)))
  rows[[paste(r$id, "sev")]] <- cbind(tag, part = "severity", what = "location",
                                      recov(grab("sev_est"), grab("sev_se"), sev_truth))
  thr_truth <- centre(unlist(p$sev_thr))
  rows[[paste(r$id, "thr")]] <- cbind(tag, part = "severity", what = "threshold",
                                      recov(grab("sev_thr"), NULL, thr_truth))
  if (r$dgp != "pcm") {
    rows[[paste(r$id, "pres")]] <- cbind(tag, part = "presence", what = "location",
                                         recov(grab("pres_est"), grab("pres_se"),
                                               centre(p$pres_loc)))
  }
  att <- vapply(res, `[[`, numeric(1), "attempts")
  cells[[r$id]] <- cbind(tag, reps = r$reps, usable = length(res),
                         zero_share = 100 * mean(vapply(res, `[[`, numeric(1), "zero_share")),
                         pct_sev_persons = 100 * mean(vapply(res, `[[`, numeric(1), "n_sev")) / r$n,
                         mean_attempts = mean(att), max_attempts = max(att),
                         minutes = r$minutes, easyRasch2 = r$easyRasch2,
                         psychotools = r$psychotools)
}

out <- list(recovery = do.call(rbind, rows), cells = do.call(rbind, cells),
            created = as.character(Sys.Date()))
base <- if (smoke) "smoke_summary" else "hurdle_split_summary"
saveRDS(out, file.path("results/hurdle-split", paste0(base, ".rds")))
if (!smoke) saveRDS(out, file.path("results/hurdle-split",
                                   paste0(base, "_", Sys.Date(), ".rds")))

options(width = 160)
rc <- out$recovery
rg <- function(v) if (all(is.na(v))) NA_character_ else
  paste(formatC(range(v, na.rm = TRUE), format = "f", digits = 3), collapse = " to ")
grp <- split(rc, rc[c("part", "what", "dgp", "k", "n", "zero")], drop = TRUE)
show <- do.call(rbind, lapply(grp, function(g) data.frame(
  g[1, c("part", "what", "dgp", "k", "n", "zero")],
  max_abs_bias = round(max(abs(g$bias)), 3),
  max_bias_mcse = round(max(g$bias_mcse), 3),
  se_ratio = rg(g$se_ratio), coverage = rg(g$coverage))))
print(show[order(show$part, show$what, show$dgp, show$k, show$n), ], row.names = FALSE)
print(out$cells[, c("id", "usable", "zero_share", "pct_sev_persons",
                    "mean_attempts", "max_attempts")], row.names = FALSE)
