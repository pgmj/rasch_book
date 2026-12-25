# Summarise stage A of overfit-resolution.
#
# Writes results/overfit-resolution/stage_a_summary.rds plus a dated copy, or
# stage_a_smoke_summary.rds with --smoke, holding:
#   calibration  parameter values and the infit they give
#   cells        usable replications, redrawn datasets, closed-up categories
#   roles        infit per cell and item role in the original scale
#   sets         infit of the focal item (or of the superitem holding it) per cell
#                and set, and the % of replications below the 2.5th percentile of
#                the same statistic in the Rasch scenario, overall (pct_overfit)
#                and among those overfitting in the original scale (pct_still)
#   pairs        Q3 and partial gamma in both rest-score directions, original scale
#   detect       % of replications in which a pair with the focal item is beyond
#                the 95th percentile of the Rasch scenario (each pair by itself)
#
# Partial gamma directions for a pair (focal, other):
#   g_excl_focal  rest score without the focal item (the other item is in it)
#   g_excl_other  rest score without the other item (the focal item is in it)
#
# Run from the rasch_book folder:
#   Rscript scripts/overfit-resolution/summarise_stage_a.R [--smoke]

source("scripts/overfit-resolution/functions.R")
suppressMessages({library(dplyr); library(tidyr)})
opt <- parse_cli(list(smoke = FALSE))
base <- "results/overfit-resolution"
cell_dir <- file.path(base, if (isTRUE(opt$smoke)) "stage_a_smoke_cells" else "stage_a_cells")
files <- list.files(cell_dir, "^k.*\\.rds$", full.names = TRUE)
stopifnot(length(files) > 0)
files <- files[order(!grepl("_rasch_", files))]            # the null first
cal <- bind_rows(lapply(list.files(cell_dir, "^calibration", full.names = TRUE), readRDS))
num <- function(L, f, ...) vapply(L, f, numeric(1), ...)

null <- list(); cells <- list(); roles <- list(); sets <- list(); pairs <- list(); detect <- list()
for (f in files) {
  r <- readRDS(f); R <- r$results; k <- r$k
  id <- data.frame(k = k, scenario = r$scenario, form = r$form, strength = r$strength)
  cells[[r$id]] <- cbind(id, reps = r$reps, usable = length(R),
    pct_redrawn = 100 * mean(num(R, `[[`, "attempts") > 1),
    pct_closed = 100 * mean(num(R, function(x) max(num(x$sets, `[[`, "collapsed"))) > 0))
  if (r$scenario == "rasch") {
    # 2.5th percentile per set key and unit
    nl <- list()
    for (s in seq_along(R[[1]]$sets)) {       # by position: set names repeat here
      M <- do.call(rbind, lapply(R, function(x) x$sets[[s]]$infit))
      nl[[R[[1]]$sets[[s]]$key]] <- apply(M, 2, quantile, .025)
    }
    P <- function(g) apply(do.call(rbind, lapply(R, function(x) g(x$sets$full))), 2, quantile, .95)
    null[[as.character(k)]] <- list(low = nl, q3 = P(function(s) s$q3),
      g = P(function(s) pmax(s$gA, s$gB)), asym = P(function(s) abs(s$gA - s$gB)))
  }
  nl <- null[[as.character(k)]]
  # infit by role, original scale
  rl <- bind_rows(lapply(seq_along(R), function(q)
    data.frame(rep = q, role = R[[q]]$role, infit = R[[q]]$sets$full$infit)))
  roles[[r$id]] <- cbind(id, rl |> group_by(role, rep) |> summarise(infit = mean(infit), .groups = "drop") |>
    group_by(role) |> summarise(mcse = sd(infit) / sqrt(n()), infit = mean(infit)))
  # the focal unit in every set
  one <- function(x, s) {
    st <- x$sets[[s]]; u <- st$unit[which(x$role == "focal")]
    if (is.na(u)) return(c(NA, NA))
    lo <- nl$low[[st$key]]
    c(st$infit[u], if (is.null(lo)) NA else st$infit[u] < lo[u])
  }
  F0 <- t(vapply(R, one, numeric(2), s = "full"))
  for (s in if (r$scenario == "rasch") c("full", "rem_unrel", "sup_unrel") else names(R[[1]]$sets)) {
    v <- t(vapply(R, one, numeric(2), s = s)); of <- F0[, 2] == 1
    sets[[paste(r$id, s)]] <- cbind(id, set = s, infit = mean(v[, 1]), mcse = sd(v[, 1]) / sqrt(nrow(v)),
      pct_overfit = 100 * mean(v[, 2]), n_of = sum(of), pct_still = 100 * mean(v[of, 2]))
  }
  # pairs with the focal item
  idx <- pair_index(k)
  pr <- bind_rows(lapply(seq_along(R), function(q) {
    x <- R[[q]]; s <- x$sets$full; fo <- which(x$role == "focal")
    w <- which(idx[, "a"] == fo | idx[, "b"] == fo); isA <- idx[w, "a"] == fo
    # fit-ld-null/functions.R: gA = rest score without b, gB = without a
    data.frame(rep = q, other = x$role[ifelse(isA, idx[w, "b"], idx[w, "a"])], q3 = s$q3[w],
      g_excl_focal = ifelse(isA, s$gB[w], s$gA[w]), g_excl_other = ifelse(isA, s$gA[w], s$gB[w]),
      hit_q3 = s$q3[w] > nl$q3[w], hit_g = pmax(s$gA, s$gB)[w] > nl$g[w],
      hit_asym = abs(s$gA - s$gB)[w] > nl$asym[w])
  }))
  pairs[[r$id]] <- cbind(id, pr |> group_by(other) |>
    summarise(across(c(q3, g_excl_focal, g_excl_other), mean)))
  detect[[r$id]] <- cbind(id, pr |> group_by(other) |>
    summarise(across(starts_with("hit"), ~ 100 * mean(.x))))
}
out <- list(calibration = cal, cells = bind_rows(cells), roles = bind_rows(roles), sets = bind_rows(sets),
            pairs = bind_rows(pairs), detect = bind_rows(detect), created = as.character(Sys.Date()))
name <- if (isTRUE(opt$smoke)) "stage_a_smoke_summary" else "stage_a_summary"
saveRDS(out, file.path(base, paste0(name, ".rds")))
if (!isTRUE(opt$smoke)) saveRDS(out, file.path(base, sprintf("%s_%s.rds", name, Sys.Date())))

options(width = 170)
show <- function(d, dig = 2) print(as.data.frame(mutate(d, across(where(is.numeric), ~ round(.x, dig)))), row.names = FALSE)
SET <- c("full", "sup_partner", "sup_first", "clean", "sup_unrel", "rem_partner", "rem_unrel")
wide <- function(v) out$sets |> select(k, scenario, form, strength, set, all_of(v)) |>
  pivot_wider(names_from = set, values_from = all_of(v)) |> select(k, scenario, form, strength, any_of(SET))
cat("\nCalibration\n"); show(out$calibration, 3)
cat("\nCells with lost, redrawn or closed-up datasets\n")
show(filter(out$cells, usable < reps | pct_redrawn > 0 | pct_closed > 0))
cat("\nInfit of the focal item or its superitem, by set\n"); show(wide("infit"))
cat("\n% of replications still overfitting, of those overfitting in the original scale\n"); show(wide("pct_still"), 0)
cat("\nInfit of the other roles, original scale\n")
show(out$roles |> filter(role != "focal") |> select(-mcse) |> pivot_wider(names_from = role, values_from = infit))
cat("\nPairs with the focal item, original scale, and % beyond the Rasch limits\n")
show(left_join(out$pairs, out$detect, by = c("k", "scenario", "form", "strength", "other")))
