# Shared functions for the fit-ld-null study: how item fit and local dependence
# statistics co-vary within a dataset under the Rasch (partial credit) model.
#
# Written 2026-12-18 for the rasch_discrLD paper
# (paper_writing/rasch_discrLD), which cites the chapter for the joint null.
#
# Every statistic uses the computation the easyRasch2 functions use, so a
# value here is the package's value, not an approximation of it:
#   infit             iarm::out_infit(psychotools::pcmodel(X))  (RMitemInfit)
#   item-restscore    iarm::item_restscore(psychotools::pcmodel(X))
#                     observed minus expected gamma              (RMitemRestscore)
#   Q3                easyRasch2:::.q3_residual_matrix(X, "CML")  (RMlocdepQ3)
#   partial gamma     easyRasch2:::.partgam_ld_gamma(X, 1 / 2)    (RMlocdepGamma)
#
# Partial gamma directions. For a pair (a, b) with a before b in column order,
#   gA = gamma(a, b) given the rest score WITHOUT b  (direction 1 row a, b)
#   gB = gamma(b, a) given the rest score WITHOUT a  (direction 2 row b, a)
# RMlocdepGamma() tests max(gA, gB). The asymmetry is gA - gB.

suppressMessages({
  library(psychotools)
  library(iarm)
})

# The studies use the CRAN release easyRasch2 1.5.0 (decided 2026-12-18).
# Study 1 ran under 1.4.0.9019; the internals below are unchanged between
# that version and 1.5.0 (git diff of R/ shows only person_change.R and
# reliability.R), so its results stand.
if (packageVersion("easyRasch2") != "1.5.0") {
  stop("easyRasch2 1.5.0 (CRAN) is required, found ",
       packageVersion("easyRasch2"),
       ". Install with install.packages(\"easyRasch2\").")
}

sim_partial_score <- function(...) easyRasch2:::sim_partial_score(...)
wle_theta_pool <- function(...) easyRasch2:::.wle_theta_pool(...)
q3_matrix <- function(...) easyRasch2:::.q3_residual_matrix(...)
partgam_ld <- function(...) easyRasch2:::.partgam_ld_gamma(...)

# ---- generating model ---------------------------------------------------------
# k items with 4 categories. Item locations equally spaced on [-1.5, 1.5],
# thresholds at location -0.8, 0, +0.8. Person locations N(mu, 1); mu = 0 is
# targeted, mu = 1.5 puts the sample mean at the edge of the item range.
make_pars <- function(k, mu, sd = 1, spread = 0.8) {
  loc <- seq(-1.5, 1.5, length.out = k)
  list(thr = lapply(loc, function(d) d + c(-spread, 0, spread)),
       loc = loc, mu = mu, sd = sd, k = k)
}

# Pin the generator as well as the seed: forked workers can start under a
# different RNG kind, and seeding alone would then draw a different stream.
pin_seed <- function(seed) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
}

# Every category of every item must be observed, or CML cannot estimate the
# item (the rule the easyRasch2 bootstrap workers apply).
all_categories <- function(X, n_cats) {
  all(vapply(seq_len(ncol(X)), function(j) {
    all(tabulate(X[, j] + 1L, nbins = n_cats[j]) > 0L)
  }, logical(1)))
}

# ---- pair bookkeeping ---------------------------------------------------------
pair_index <- function(k) {
  idx <- which(upper.tri(diag(k)), arr.ind = TRUE)
  idx <- idx[order(idx[, "row"], idx[, "col"]), , drop = FALSE]
  colnames(idx) <- c("a", "b")
  idx
}

# per-item maximum (or mean) of a pair statistic over the item's pairs
item_summary <- function(v, idx, k, fun = max) {
  vapply(seq_len(k), function(i) fun(v[idx[, "a"] == i | idx[, "b"] == i]),
         numeric(1))
}

# ---- the statistics on one dataset ---------------------------------------------
# Returns a list of numeric vectors (items: infit, rsdiff; pairs in pair_index
# order: q3, gA, gB), or a character string naming the failure.
stats_one <- function(X) {
  X <- as.data.frame(X)
  k <- ncol(X)
  colnames(X) <- paste0("I", seq_len(k))
  idx <- pair_index(k)
  tryCatch({
    m <- pcmodel(X)
    # iarm prints to the console; capture it so host logs stay readable
    invisible(utils::capture.output(fi <- out_infit(m), rs <- item_restscore(m)))
    infit <- as.numeric(fi$Infit)
    rsdiff <- as.numeric(rs[, "observed"]) - as.numeric(rs[, "expected"])

    q3m <- q3_matrix(X, estimator = "CML", fast = TRUE)
    q3 <- q3m[cbind(idx[, "a"], idx[, "b"])]

    key <- function(i, j) paste(i, j)
    g1 <- partgam_ld(X, direction = 1L)
    g2 <- partgam_ld(X, direction = 2L)
    nm <- colnames(X)
    gA <- g1$gamma[match(key(nm[idx[, "a"]], nm[idx[, "b"]]),
                         key(g1$Item1, g1$Item2))]
    gB <- g2$gamma[match(key(nm[idx[, "b"]], nm[idx[, "a"]]),
                         key(g2$Item1, g2$Item2))]
    list(infit = infit, rsdiff = rsdiff, q3 = q3, gA = gA, gB = gB)
  }, error = function(e) conditionMessage(e))
}

# ---- the association statistics -------------------------------------------------
# Within one dataset: Spearman correlation across items between an item-level
# fit statistic and the item's largest pair-level LD statistic.
#   fit:  infit (low = overfit) or rsdiff (high = overfit)
#   LD:   q3, or pg = max(gA, gB)
# "centred" versions subtract each item's and each pair's null mean first
# (supplied as item_mean / pair_mean lists), which removes differences that
# come only from item locations.
rho_set <- function(s, idx, k, item_mean = NULL, pair_mean = NULL) {
  pg <- pmax(s$gA, s$gB)
  out <- c()
  for (centred in c(FALSE, TRUE)) {
    if (centred && is.null(item_mean)) next
    infit <- s$infit; rsdiff <- s$rsdiff; q3 <- s$q3; pgc <- pg
    if (centred) {
      infit <- infit - item_mean$infit; rsdiff <- rsdiff - item_mean$rsdiff
      q3 <- q3 - pair_mean$q3; pgc <- pg - pair_mean$pg
    }
    mq3 <- item_summary(q3, idx, k)
    mpg <- item_summary(pgc, idx, k)
    tag <- if (centred) "_c" else ""
    sp <- function(a, b) suppressWarnings(stats::cor(a, b, method = "spearman"))
    out[paste0("infit_q3", tag)] <- sp(infit, mq3)
    out[paste0("infit_pg", tag)] <- sp(infit, mpg)
    out[paste0("rs_q3", tag)] <- sp(rsdiff, mq3)
    out[paste0("rs_pg", tag)] <- sp(rsdiff, mpg)
    if (!centred) {
      # the mechanism: an item's MEAN Q3 (the residual-sum constraint acts on
      # the sum of an item's covariances, not on its maximum)
      out["infit_meanq3"] <- sp(infit, item_summary(q3, idx, k, mean))
    }
  }
  out
}

# stack a list of stats_one() results into matrices (replications in rows)
stack_stats <- function(lst) {
  ok <- vapply(lst, is.list, logical(1))
  get <- function(nm) do.call(rbind, lapply(lst[ok], `[[`, nm))
  list(infit = get("infit"), rsdiff = get("rsdiff"), q3 = get("q3"),
       gA = get("gA"), gB = get("gB"), ok = ok,
       failures = table(unlist(lst[!ok])))
}

# column means as the null mean per item / pair
null_means <- function(st) {
  list(item = list(infit = colMeans(st$infit), rsdiff = colMeans(st$rsdiff)),
       pair = list(q3 = colMeans(st$q3), pg = colMeans(pmax(st$gA, st$gB))))
}

# ---- Monte Carlo p-values: ordinary and mid-p ------------------------------------
# Spearman correlations over k = 5 items take few values, so the observed rho is
# often tied with bootstrap rhos (2.6-6.5% of B in Study 2). The ordinary
# p-value, (1 + #as or more extreme) / (B + 1), counts every tie as more extreme
# and is conservative. The mid-p (Lancaster, 1961; Agresti, 2001; Agresti &
# Gottard, 2007) counts ties as half. The observed value is one of the B + 1
# exchangeable draws and is tied with itself, so it also counts as half:
#   lower: (#less + (#ties + 1) / 2) / (B + 1), upper symmetric.
# The two one-sided mid-p values then sum to exactly 1. Decided 2026-12-19:
# mid-p is the primary p-value for the fit-LD test, the ordinary one is kept
# for comparison.
# From counts (lt = #less, eq = #tied, gt = #greater among the B finite draws):
mc_p_from_counts <- function(lt, eq, gt) {
  B1 <- lt + eq + gt + 1
  list(lower = (1 + lt + eq) / B1, upper = (1 + gt + eq) / B1,
       mid_lower = (lt + (eq + 1) / 2) / B1, mid_upper = (gt + (eq + 1) / 2) / B1)
}
# From the ordinary one-sided p-values saved by study2_calibration.R before
# 2026-12-19 (these hold the counts exactly; B = finite bootstrap draws):
#   #(<=) = p_lower (B + 1) - 1, #(>=) = p_upper (B + 1) - 1,
#   #tied = #(<=) + #(>=) - B.
mc_counts_from_p <- function(p_lower, p_upper, B) {
  le <- p_lower * (B + 1) - 1; ge <- p_upper * (B + 1) - 1
  eq <- le + ge - B
  ok <- is.na(eq) | (abs(eq - round(eq)) < 1e-6 & round(eq) >= 0)
  if (!all(ok)) stop("p-values do not reconstruct to whole tie counts: ",
                     "B is not the number of finite bootstrap draws")
  eq <- round(eq)
  list(lt = round(le) - eq, eq = eq, gt = round(ge) - eq)
}

parse_cli <- function(defaults) {
  opt <- defaults
  for (a in commandArgs(trailingOnly = TRUE)) {
    kv <- strsplit(sub("^--", "", a), "=", fixed = TRUE)[[1]]
    if (length(kv) == 1L) { opt[[kv[1]]] <- TRUE; next }
    if (!kv[1] %in% names(defaults)) stop("unknown option --", kv[1])
    opt[[kv[1]]] <- methods::as(kv[2], class(defaults[[kv[1]]]))
  }
  opt
}

`%||%` <- function(a, b) if (is.null(a)) b else a
