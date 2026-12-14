# Recompute the per-cell summaries of two runs from their per-cell files:
#
#   - Study 3, per-item impacts and projection (dif_impact_ext_sim_3d.R),
#     results/dif-impact/ext3d_results_cells/ -> ext3d_results.rds
#   - Study 4 (crossed_coverage.R),
#     results/dif-impact/crossed_coverage_cells/ -> crossed_coverage.rds
#
# The summaries follow the summarise functions' current formulas (SE ratio as
# root mean squared SE over the SD of the errors, Morris et al. 2019, since
# 2026-12-14) rather than those in force when the cells ran. The run metadata
# (date, package_version, run_time, session) are kept, and the date of the
# recomputation is stored as `resummarised`. The cell folders are not tracked.
#
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 Rscript scripts/dif-impact/resummarise_cells.R

source("scripts/dif-impact/dif_impact_ext_sim.R")  # summarise_ext(); run block does not fire

# crossed_coverage.R runs its simulation when sourced, so only the definition
# of summarise_c() is evaluated.
ex <- parse("scripts/dif-impact/crossed_coverage.R")
is_def <- vapply(ex, function(e) {
  is.call(e) && identical(e[[1]], as.name("<-")) &&
    identical(e[[2]], as.name("summarise_c"))
}, TRUE)
stopifnot(sum(is_def) == 1L)
eval(ex[[which(is_def)]])

out_dir <- "results/dif-impact"
save_both <- function(x, stem) {
  saveRDS(x, file.path(out_dir, paste0(stem, ".rds")))
  saveRDS(x, file.path(out_dir, sprintf("%s_%s.rds", stem,
                                        format(Sys.Date(), "%Y-%m-%d"))))
}
read_cell <- function(stem, i) {
  f <- file.path(out_dir, paste0(stem, "_cells"), sprintf("cell_%02d.rds", i))
  if (!file.exists(f)) stop("missing per-cell file: ", f)
  readRDS(f)
}

# Study 3, per-item impacts and projection -----------------------------------
x3 <- readRDS(file.path(out_dir, "ext3d_results.rds"))
for (i in seq_along(x3$results)) {
  r <- read_cell("ext3d_results", i)
  stopifnot(identical(r$cell, x3$results[[i]]$cell))
  x3$results[[i]]$summary <- summarise_ext(r)
}
x3$resummarised <- Sys.Date()
save_both(x3, "ext3d_results")

# Study 4 --------------------------------------------------------------------
cv <- readRDS(file.path(out_dir, "crossed_coverage.rds"))
stopifnot(nrow(cv$cells) == 48L)  # the full grid, not the smoke test
cv$summary <- do.call(rbind, lapply(seq_len(nrow(cv$cells)), function(i) {
  r <- read_cell("crossed_coverage", i)
  stopifnot(isTRUE(all.equal(as.data.frame(r$cell), cv$cells[i, ],
                             check.attributes = FALSE)))
  s <- summarise_c(r)
  cbind(as.data.frame(r$cell)[rep(1L, nrow(s)), , drop = FALSE],
        s, n_errors = length(r$errors),
        reps_warn = mean(tapply(r$estimates$warnings, r$estimates$rep, max) > 0),
        truth_conv = r$truth$conv, row.names = NULL)
}))
cv$resummarised <- Sys.Date()
save_both(cv, "crossed_coverage")
message("Done")
