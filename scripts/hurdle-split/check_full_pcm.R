# hurdle-split check: in the ordinary-PCM control cells, does an ordinary PCM
# fitted to the full data recover the item locations where the severity part
# of the split fails (55% zeros)?
#
# Replays the exact datasets of the main run: same seeds, same redraw rule
# (every category used in both parts), so the full-data fit and the severity
# fit see identical data. Fits psychotools::pcmodel to the full 0-3 data and
# compares item locations (itempar, mean 0) with the truth (mean of the three
# thresholds, centred). Severity results are read from the main-run cells.
#
# Degenerate replication: largest location SE above 5 (the rule used in
# PLAN.md for the severity part).
#
# Writes results/hurdle-split/check_full_pcm.rds plus a dated copy.
# Run from the rasch_book folder (container is fine, about 5-10 min on 4 cores):
#   Rscript scripts/hurdle-split/check_full_pcm.R --cores=4

suppressMessages(library(psychotools))
if (packageVersion("easyRasch2") != "1.5.0") stop("easyRasch2 1.5.0 required")

opt <- list(cores = 10L)
for (a in commandArgs(trailingOnly = TRUE)) {
  kv <- strsplit(sub("^--", "", a), "=", fixed = TRUE)[[1]]
  if (kv[1] == "cores") opt$cores <- as.integer(kv[2]) else stop("unknown option ", a)
}

# reuse the main script's definitions (everything above the design loop)
src <- readLines("scripts/hurdle-split/hurdle_split_sim.R")
stop_at <- grep("^design <- expand.grid", src) - 1L
start_at <- grep("^SEED <- ", src)
defs <- src[start_at:stop_at]
defs <- defs[!grepl("^out_dir|^dir.create", defs)]
eval(parse(text = defs))

design <- expand.grid(dgp = c("hurdle50", "hurdle90", "pcm"), k = c(6L, 9L),
                      n = c(500L, 1000L), zero = c("z10", "z30", "z55"),
                      stringsAsFactors = FALSE)
design$cell <- seq_len(nrow(design))
design$id <- with(design, sprintf("%s_k%02d_n%d_%s", dgp, k, n, zero))
design <- design[design$dgp == "pcm", ]

full_rep <- function(r, cell, pars, n) {
  pin_seed(SEED + 100000L * cell + r)
  for (attempt in 1:20) {
    X <- sim_data(pars, n)
    parts <- split_parts(X)
    if (valid(parts)) break
    if (attempt == 20L) return(NULL)
  }
  tryCatch({
    m <- pcmodel(as.data.frame(X))
    loc <- loc_est(m)
    list(r = r, est = loc$est, se = loc$se,
         top_full = colSums(X == 3L),
         top_sev = colSums(as.matrix(parts$S) == 2L, na.rm = TRUE))
  }, error = function(e) NULL)
}

summ <- function(est, se, truth) {
  bad <- apply(se, 1, max) > 5
  one <- function(keep) {
    e <- est[keep, , drop = FALSE]; s <- se[keep, , drop = FALSE]
    err <- sweep(e, 2, truth); emp <- apply(e, 2, sd)
    data.frame(item = seq_along(truth), truth = truth,
               bias = colMeans(err), bias_mcse = emp / sqrt(sum(keep)),
               emp_se = emp, se_ratio = sqrt(colMeans(s^2)) / emp,
               coverage = 100 * colMeans(abs(err) <= 1.96 * s))
  }
  list(n_degenerate = sum(bad), reps = nrow(est),
       all = one(rep(TRUE, nrow(est))), clean = one(!bad))
}

out <- list()
for (i in seq_len(nrow(design))) {
  d <- design[i, ]
  main <- readRDS(file.path("results/hurdle-split/cells", paste0(d$id, ".rds")))
  pars <- main$pars
  used <- vapply(main$results, function(x) x$seed, numeric(1)) - SEED - 100000L * d$cell
  t0 <- Sys.time()
  raw <- parallel::mclapply(used, full_rep, cell = d$cell, pars = pars, n = d$n,
                            mc.cores = opt$cores, mc.preschedule = FALSE)
  ok <- !vapply(raw, is.null, logical(1))
  raw <- raw[ok]
  grab <- function(nm, L) do.call(rbind, lapply(L, `[[`, nm))
  truth <- vapply(pars$thr, mean, numeric(1)); truth <- truth - mean(truth)
  sev_truth <- vapply(pars$thr, function(t) mean(t[2:3]), numeric(1))
  sev_truth <- sev_truth - mean(sev_truth)
  sev_res <- main$results[ok]
  out[[d$id]] <- list(
    id = d$id, k = d$k, n = d$n, zero = d$zero, fits = sum(ok),
    full = summ(grab("est", raw), grab("se", raw), truth),
    severity = summ(grab("sev_est", sev_res), grab("sev_se", sev_res), sev_truth),
    top_full = grab("top_full", raw), top_sev = grab("top_sev", raw),
    minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  message(sprintf("%s: %d fits, %.1f min", d$id, sum(ok), out[[d$id]]$minutes))
}
out$created <- as.character(Sys.Date())
saveRDS(out, "results/hurdle-split/check_full_pcm.rds")
saveRDS(out, sprintf("results/hurdle-split/check_full_pcm_%s.rds", Sys.Date()))
