# Stage A of overfit-resolution (PLAN.md): do LD and unequal discrimination
# look different in infit, Q3 and partial gamma?
#
# No bootstrap. First finds the parameters that give each cause of misfit the
# same mean infit, then simulates every scenario and computes all statistics in
# the original scale and after each change to it (functions.R, make_sets):
# partner removed, focal item and partner summed to a superitem, and the same two
# changes with an unrelated item. The Rasch scenario is given every set used in
# the other scenarios, so each has its own null distribution.
#
# Output in results/overfit-resolution/: stage_a_cells/<cell>.rds (not
# tracked). summarise_stage_a.R writes the tracked summary.
#
# Run from the rasch_book folder.
#   Smoke (container): Rscript scripts/overfit-resolution/stage_a_signatures.R --smoke --cores=4
#   Full (host):       Rscript scripts/overfit-resolution/stage_a_signatures.R --cores=10
#   Options: --cores=N (10), --reps=N (200, five times as many for the Rasch
#   scenario, which gives the null distribution), --k=7 (default 0, both), --smoke

source("scripts/overfit-resolution/functions.R")
opt <- parse_cli(list(cores = 10L, reps = 200L, k = 0L, smoke = FALSE))
if (isTRUE(opt$smoke)) opt$reps <- min(opt$reps, 20L)
SEED <- 20261223L
N <- 800L
ks <- if (opt$k == 0L) c(7L, 10L) else opt$k
out_dir <- file.path("results/overfit-resolution",
                     if (isTRUE(opt$smoke)) "stage_a_smoke_cells" else "stage_a_cells")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
TARGET <- c(moderate = 0.85, strong = 0.75)
TARGET_FLAT <- 1.25

# ---- calibration ------------------------------------------------------------------
cal_grid <- list(a = c(1, 1.3, 1.6, 2, 2.5, 3, 4, 6), flat = c(1, .8, .6, .4, .2, .05),
                 lambda = c(0, .2, .4, .7, 1, 1.5, 2, 3))
cal_jobs <- function(k) {
  j <- list()
  for (t in TARGET) j <- c(j, list(
    list("a", "steep", k, t), list("a", "steep2", k, t), list("lambda", "cluster", k, t),
    list("lambda", "pair", k, t), list("lambda", "pair", k, t, form = "ridge"),
    list("lambda", "pair", k, t, form = "directed")))
  c(j, list(list("flat", "flat", k, TARGET_FLAT, role = "flat")))
}
get_calibration <- function(k) {
  f <- file.path(out_dir, sprintf("calibration_k%02d.rds", k))
  if (file.exists(f)) return(readRDS(f))
  big <- if (isTRUE(opt$smoke)) list(n = 10000, seeds = 1:2) else list(n = 40000, seeds = 1:4)
  r <- parallel::mclapply(cal_jobs(k), function(a) {
    do.call(calibrate, c(a, list(grid = cal_grid[[a[[1]]]]), big))
  }, mc.cores = opt$cores, mc.preschedule = FALSE)
  bad <- !vapply(r, is.data.frame, logical(1))
  if (any(bad)) stop("calibration failed: ", as.character(r[bad][[1]]))
  r <- do.call(rbind, r)
  saveRDS(r, f)
  r
}

# ---- design -----------------------------------------------------------------------
both <- c("pair", "cluster", "steep", "slopes")
design <- rbind(
  data.frame(scenario = "rasch", form = "none", strength = "none"),
  expand.grid(scenario = both, form = "uniform", strength = names(TARGET)),
  expand.grid(scenario = "pair", form = c("ridge", "directed"), strength = names(TARGET)),
  data.frame(scenario = setdiff(SCENARIOS, c("rasch", both)), form = "uniform",
             strength = "moderate"))
design$form[design$scenario %in% c("steep", "slopes", "steep2", "flat")] <- "none"
design <- merge(design, data.frame(k = c(7L, 10L)))
design$cell <- seq_len(nrow(design))
design$id <- with(design, sprintf("k%02d_%s_%s_%s", k, scenario, form, strength))
design <- design[design$k %in% ks, ]

cell_pars <- function(d, cal) {
  v <- function(par, scenario, form = "uniform", target = TARGET[[d$strength]]) {
    cal$value[cal$par == par & cal$scenario == scenario & cal$form == form &
                cal$target == target]
  }
  flat <- function() v("flat", "flat", target = TARGET_FLAT)
  switch(d$scenario,
    rasch = list(),
    pair = list(lambda = v("lambda", "pair", d$form)),
    cluster = list(lambda = v("lambda", "cluster")),
    steep = list(a = v("a", "steep")),
    steep2 = list(a = v("a", "steep2")),
    steep_pair = , steep_otherpair = list(a = v("a", "steep"), lambda = v("lambda", "pair")),
    slopes = list(sd_log = c(moderate = 0.15, strong = 0.30)[[d$strength]]),
    flat = list(flat = flat()),
    pair_flat = list(lambda = v("lambda", "pair"), flat = flat()),
    two_pairs = list(lambda = v("lambda", "pair")))
}
# every set of the scenarios with fixed roles, for the Rasch scenario
null_sets <- function(k) {
  st <- unlist(lapply(setdiff(SCENARIOS, "slopes"), function(s) make_sets(item_roles(s, k))),
               recursive = FALSE)
  st[!duplicated(vapply(st, set_key, ""))]
}

# ---- one replication ----------------------------------------------------------------
one_rep <- function(r, d, par) {
  pin_seed(SEED + 100000L * d$cell + r)
  for (attempt in 1:20) {
    g <- gen_scenario(d$scenario, d$k, N, par, d$form)
    if (all_categories(g$X, rep(4L, d$k))) break
    if (attempt == 20L) return("unused category")
  }
  sets <- if (d$scenario == "rasch") null_sets(d$k) else make_sets(g$role)
  res <- lapply(sets, function(set) {
    a <- apply_set(g$X, set)
    s <- stats_one(a$X)
    if (is.list(s)) s <- c(s, list(key = set_key(set), unit = a$unit, collapsed = a$collapsed))
    s
  })
  bad <- !vapply(res, is.list, logical(1))
  if (any(bad)) return(paste("fit:", names(res)[bad][1], res[bad][[1]]))
  list(role = g$role, slope = g$slope, sets = res, attempts = attempt)
}

for (k in ks) {
  t0 <- Sys.time(); cal <- get_calibration(k)
  message(sprintf("calibration k = %d, %.1f min", k,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  print(cal, digits = 3)
  for (i in which(design$k == k)) {
    d <- as.list(design[i, ]); d <- lapply(d, function(x) if (is.factor(x)) as.character(x) else x)
    f <- file.path(out_dir, paste0(d$id, ".rds"))
    if (file.exists(f)) { message("skip ", d$id); next }
    par <- cell_pars(d, cal)
    if (anyNA(unlist(par))) { message(d$id, ": target infit not reachable, skipped"); next }
    reps <- if (d$scenario == "rasch") 5L * opt$reps else opt$reps
    t0 <- Sys.time()
    raw <- parallel::mclapply(seq_len(reps), one_rep, d = d, par = par,
                              mc.cores = opt$cores)
    ok <- vapply(raw, function(x) is.list(x), logical(1))
    saveRDS(c(d, list(par = par, n = N, reps = reps, results = raw[ok],
      failures = table(vapply(raw[!ok], function(x) as.character(x)[1], character(1))),
      easyRasch2 = as.character(packageVersion("easyRasch2")),
      session = utils::sessionInfo(), date = as.character(Sys.Date()))), f)
    message(sprintf("%s: %d of %d usable, %.1f min", d$id, sum(ok), reps,
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
}
