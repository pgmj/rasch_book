# overfit-resolution: data generation for the scenarios in PLAN.md.
#
# The statistics (conditional infit, item-restscore, Q3, partial gamma in both
# rest-score directions) and the seed handling come from the fit-ld-null study,
# which also checks that easyRasch2 1.5.0 is installed.

source("scripts/fit-ld-null/functions.R")

# ---- response model -------------------------------------------------------------
# Category probabilities, n rows by m + 1 columns. Generalized partial credit
# model: log numerator for category x is a * (x * eta - sum of the first x
# thresholds). a = 1 gives the partial credit model.
cat_prob <- function(eta, delta, a = 1) {
  m <- length(delta); cd <- cumsum(delta)
  num <- cbind(0, outer(eta, seq_len(m)) - rep(cd, each = length(eta))) * a
  num <- num - apply(num, 1L, max)
  p <- exp(num)
  p / rowSums(p)
}
draw_cat <- function(p) {
  u <- stats::runif(nrow(p)); m <- ncol(p) - 1L
  for (x in 2L:(m + 1L)) p[, x] <- p[, x - 1L] + p[, x]
  as.integer(pmin(rowSums(p < u), m))
}

# ---- local dependence ---------------------------------------------------------------
# Three forms, all tying the responses of the items directly to each other:
#   uniform   loglinear, every pair of items in the group gets lambda * x * y
#   ridge     loglinear, every pair gets lambda * I(x == y): extra agreement on
#             the same category (the shape fitted to a real PHQ-9 pair in
#             paper_writing/rasch_q3fwer)
#   directed  the location of the second item is shifted by the response to the
#             first, lambda * (2x - m) / m (Marais & Andrich, 2008). One-sided,
#             and the total score is not sufficient
# In the loglinear forms the joint distribution given theta is the product of the
# item probabilities and a term free of theta, so the total score stays
# sufficient. Category factors keep each item's marginal distribution as it is
# without LD.
.LD_CACHE <- new.env(parent = emptyenv())
ld_cells <- function(thr, slope, lambda, form, mu) {
  key <- paste(form, paste(sprintf("%.12g", c(lambda, unlist(thr), slope, mu)), collapse = "|"))
  if (!is.null(.LD_CACHE[[key]])) return(.LD_CACHE[[key]])
  m <- length(thr)
  C <- as.matrix(expand.grid(lapply(thr, function(d) 0:length(d))))
  w <- numeric(nrow(C))
  for (a in seq_len(m - 1L)) for (b in (a + 1L):m)
    w <- w + lambda * if (form == "uniform") C[, a] * C[, b] else (C[, a] == C[, b])
  w <- w - max(w)
  g <- seq(mu - 7, mu + 7, length.out = 401L); dg <- stats::dnorm(g, mu); dg <- dg / sum(dg)
  pr <- Map(function(d, a) cat_prob(g, d, a), thr, slope)
  target <- lapply(pr, function(p) colSums(p * dg))
  base <- Reduce(`*`, lapply(seq_len(m), function(i) pr[[i]][, C[, i] + 1L]))
  for (it in seq_len(3000L)) {
    err <- 0
    for (i in seq_len(m)) {
      P <- base * rep(exp(w), each = length(g))
      pop <- colSums(P * (dg / rowSums(P)))
      f <- target[[i]] / tapply(pop, C[, i], sum)
      err <- max(err, abs(f - 1)); w <- w + log(f)[C[, i] + 1L]
    }
    if (err < 1e-8) break
    if (it == 3000L) stop("ld_cells(): margins not matched, lambda = ", lambda)
  }
  assign(key, list(cells = C, w = as.numeric(w)), envir = .LD_CACHE)
  .LD_CACHE[[key]]
}
draw_group <- function(theta, thr, slope, lambda, form, mu) {
  if (form == "directed") {
    stopifnot(length(thr) == 2L)
    x1 <- draw_cat(cat_prob(theta, thr[[1]], slope[1]))
    m <- length(thr[[1]])
    return(cbind(x1, draw_cat(cat_prob(theta + lambda * (2 * x1 - m) / m, thr[[2]], slope[2]))))
  }
  ld <- ld_cells(thr, slope, lambda, form, mu)
  lp <- Map(function(d, a) log(cat_prob(theta, d, a)), thr, slope)
  L <- Reduce(`+`, lapply(seq_along(thr), function(i) lp[[i]][, ld$cells[, i] + 1L]))
  L <- L + rep(ld$w, each = length(theta))
  P <- exp(L - apply(L, 1L, max)); P <- P / rowSums(P)
  ld$cells[draw_cat(P) + 1L, , drop = FALSE]
}

# ---- item roles -------------------------------------------------------------------
# The focal item is the middle one unless given. Its nearest neighbours in
# location take the other roles. A separate pair uses the two first items.
# Roles: focal, partner, partner2 (cluster), steep2, flat, pairA, pairB, other.
SCENARIOS <- c("rasch", "pair", "cluster", "steep", "steep2", "steep_pair",
               "steep_otherpair", "slopes", "flat", "pair_flat", "two_pairs")
item_roles <- function(scenario, k, focal = ceiling(k / 2)) {
  role <- rep("other", k); role[focal] <- "focal"
  nb <- setdiff(order(abs(seq_len(k) - focal), -seq_len(k)), focal)
  if (scenario %in% c("pair", "cluster", "steep_pair", "pair_flat", "two_pairs"))
    role[nb[1]] <- "partner"
  if (scenario == "cluster") role[nb[2]] <- "partner2"
  if (scenario == "steep2") role[nb[1]] <- "steep2"
  if (scenario == "flat") role[nb[1]] <- "flat"
  if (scenario == "pair_flat") role[nb[2]] <- "flat"
  if (scenario %in% c("steep_otherpair", "two_pairs")) {
    stopifnot(all(role[1:2] == "other"))
    role[1:2] <- c("pairA", "pairB")
  }
  role
}

partner_items <- function(role) which(role %in% c("partner", "partner2", "steep2"))
# Unrelated items, nearest to the focal item first.
unrelated_items <- function(role) {
  o <- which(role == "other")
  o[order(abs(o - which(role == "focal")), -o)]
}

# ---- changing the scale --------------------------------------------------------------
# A set is list(drop = items to remove, merge = list of item groups to sum).
# full         the original scale
# rem_partner  the focal item's partners removed
# rem_unrel    the nearest unrelated items removed instead, same number
# sup_partner  focal item and all its partners summed to a superitem
# sup_first    cluster only: focal item and one partner summed
# sup_unrel    focal item summed with the nearest unrelated item
# clean        every dependent group summed and the flat item removed
make_sets <- function(role) {
  f <- which(role == "focal"); p <- partner_items(role); u <- unrelated_items(role)
  oth <- which(role %in% c("pairA", "pairB")); flat <- which(role == "flat")
  st <- list(full = list(),
             rem_unrel = list(drop = utils::head(u, max(1L, length(p)))),
             sup_unrel = list(merge = list(c(f, u[1]))))
  if (length(p)) {
    st$rem_partner <- list(drop = p)
    st$sup_partner <- list(merge = list(c(f, p)))
  }
  if (length(p) == 2L) st$sup_first <- list(merge = list(c(f, which(role == "partner"))))
  if (length(oth) || length(flat)) {
    mg <- list(); if (length(p)) mg <- list(c(f, p)); if (length(oth)) mg <- c(mg, list(oth))
    st$clean <- list(drop = flat, merge = mg)
  }
  st
}
set_key <- function(set) {
  paste("drop", paste(sort(set$drop), collapse = ","), "merge",
        paste(vapply(set$merge, function(g) paste(sort(g), collapse = "+"), ""), collapse = ","))
}
# Applies a set. unit[i] is the column of the new data holding item i (NA when
# removed). Score categories of a superitem that nobody used are closed up,
# since CML cannot estimate them. collapsed counts them.
apply_set <- function(X, set) {
  k <- ncol(X); grp <- seq_len(k)
  for (g in set$merge) grp[g] <- min(g)
  grp[set$drop] <- NA
  ids <- sort(unique(grp[!is.na(grp)])); collapsed <- 0L
  Y <- vapply(ids, function(id) {
    v <- rowSums(X[, which(grp == id), drop = FALSE]); u <- sort(unique(v))
    collapsed <<- collapsed + (max(v) + 1L - length(u)); match(v, u) - 1
  }, numeric(nrow(X)))
  storage.mode(Y) <- "integer"
  list(X = Y, unit = match(grp, ids), collapsed = collapsed)
}

# ---- one dataset ------------------------------------------------------------------
# par: a (slope of steep items), flat (slope of the flat item), lambda (LD),
# sd_log (scenario slopes). form: the form of LD. In the directed form the focal
# item is the one that depends on its partner.
LD_SCEN <- c("pair", "cluster", "steep_pair", "pair_flat", "two_pairs")
gen_scenario <- function(scenario, k, n, par, form = "uniform", mu = 0) {
  thr <- make_pars(k, mu)$thr
  slope <- rep(1, k)
  if (scenario == "slopes") {
    # the same set of slopes in every replication, in random order over items
    slope <- sample(exp(par$sd_log * stats::qnorm(stats::ppoints(k))))
    role <- item_roles(scenario, k, focal = which.max(slope))
  } else {
    role <- item_roles(scenario, k)
    if (scenario %in% c("steep", "steep2", "steep_pair", "steep_otherpair"))
      slope[role %in% c("focal", "steep2")] <- par$a
    slope[role == "flat"] <- if (is.null(par$flat)) 1 else par$flat
  }
  theta <- stats::rnorm(n, mu)
  groups <- list()
  if (scenario %in% LD_SCEN)
    groups <- list(c(which(role %in% c("partner", "partner2")), which(role == "focal")))
  if (scenario %in% c("steep_otherpair", "two_pairs"))
    groups <- c(groups, list(which(role %in% c("pairA", "pairB"))))
  X <- matrix(0L, n, k)
  for (i in setdiff(seq_len(k), unlist(groups))) X[, i] <- draw_cat(cat_prob(theta, thr[[i]], slope[i]))
  for (g in groups) X[, g] <- draw_group(theta, thr[g], slope[g], par$lambda, form, mu)
  list(X = X, role = role, slope = slope)
}

# ---- calibration --------------------------------------------------------------------
# Infit of one role in a large sample, mean over seeds. The same seeds are used
# for every parameter value, so the curve is smooth enough for root finding.
big_infit <- function(scenario, k, par, role, form = "uniform", n = 40000,
                      seeds = 1:4) {
  mean(vapply(seeds, function(s) {
    pin_seed(910000L + s)
    d <- gen_scenario(scenario, k, n, par, form)
    utils::capture.output(f <- out_infit(pcmodel(as.data.frame(d$X)), se = FALSE))
    mean(f$Infit[d$role == role])
  }, numeric(1)))
}

# Parameter value at which the infit of `role` equals `target`. Scans a grid
# from no effect outwards and refines the first crossing. value = NA if the
# target is not reached, with the most extreme infit found.
calibrate <- function(parameter, scenario, k, target, grid, role = "focal",
                      form = "uniform", ...) {
  f <- function(v) big_infit(scenario, k, stats::setNames(list(v), parameter), role,
                             form, ...)
  down <- target < 1
  prev <- grid[1]; best <- NA
  for (v in grid[-1]) {
    y <- f(v)
    best <- if (down) min(best, y, na.rm = TRUE) else max(best, y, na.rm = TRUE)
    if ((down && y <= target) || (!down && y >= target)) {
      r <- stats::uniroot(function(z) f(z) - target, sort(c(prev, v)),
                          tol = 0.005, extendInt = "no")$root
      return(data.frame(k = k, scenario = scenario, form = form, par = parameter,
                        target = target, value = r, infit = f(r)))
    }
    prev <- v
  }
  data.frame(k = k, scenario = scenario, form = form, par = parameter,
             target = target, value = NA_real_, infit = best)
}
