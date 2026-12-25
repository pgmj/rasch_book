# Large-sample check for overfit-resolution: mean infit of the focal item, or of
# the superitem holding it, in every set (functions.R, make_sets), without
# sampling error worth mentioning (n = 40000, mean of 2 datasets). Uses the
# calibrated values of a stage A run. About a minute per scale length on 4 cores.
# Run from the rasch_book folder:
#   Rscript scripts/overfit-resolution/check_resolution.R --k=7 [--smoke] [--cores=4]
# --smoke uses the calibration of the smoke run.

source("scripts/overfit-resolution/functions.R")
opt <- parse_cli(list(k = 7L, cores = 4L, smoke = FALSE))
cal <- readRDS(sprintf("results/overfit-resolution/%s/calibration_k%02d.rds",
                       if (isTRUE(opt$smoke)) "stage_a_smoke_cells" else "stage_a_cells", opt$k))
val <- function(p, sc, t, fo = "uniform") cal$value[cal$par == p & cal$scenario == sc & cal$target == t & cal$form == fo]
jobs <- list(list("rasch", list(), "uniform", NA_real_))
for (t in c(.85, .75)) {
  for (fo in c("uniform", "ridge", "directed")) jobs <- c(jobs, list(list("pair", list(lambda = val("lambda", "pair", t, fo)), fo, t)))
  jobs <- c(jobs, list(list("cluster", list(lambda = val("lambda", "cluster", t)), "uniform", t),
    list("steep", list(a = val("a", "steep", t)), "uniform", t), list("steep2", list(a = val("a", "steep2", t)), "uniform", t)))
}
res <- parallel::mclapply(jobs, function(j) {
  if (anyNA(unlist(j[[2]]))) return(NULL)
  m <- rowMeans(sapply(1:2, function(s) {
    pin_seed(s); g <- gen_scenario(j[[1]], opt$k, 40000, j[[2]], j[[3]])
    sapply(make_sets(g$role), function(st) {
      a <- apply_set(g$X, st)
      utils::capture.output(f <- out_infit(pcmodel(as.data.frame(a$X)), se = FALSE))
      unname(f$Infit[a$unit[which(g$role == "focal")]])
    })
  }))
  data.frame(k = opt$k, scenario = j[[1]], form = j[[3]], target = j[[4]], t(round(m, 3)))
}, mc.cores = opt$cores, mc.preschedule = FALSE)
options(width = 170); print(as.data.frame(dplyr::bind_rows(res)), row.names = FALSE)
