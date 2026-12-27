# Data generation and per-rater statistics, sourced by rater_effects.R and
# rater_effects_halo.R in this folder.

# 5 items, 8 raters, each person rated by two adjacent raters on all items.
# misfit: rater R2 has discrimination 0.4, and in the RSM R5 has thresholds x 1.8
# halo_two: raters R3 and R7 have a halo with SD 0.6
items  <- sprintf("I%d", 1:5)
raters <- sprintf("R%d", 1:8)
b_item   <- setNames(seq(-0.8, 0.8, length.out = 5), items)
severity <- setNames(seq(-0.5, 0.5, length.out = 8), raters)
tau_rsm  <- c(-1.2, 0, 1.2)

rater_setup <- function(cond, model_type) {
  halo_sd <- setNames(rep(0, 8), raters)
  disc    <- setNames(rep(1, 8), raters)
  stretch <- setNames(rep(1, 8), raters)
  if (cond == "misfit") {
    disc["R2"] <- 0.4
    if (model_type == "rsm") stretch["R5"] <- 1.8
  }
  if (cond == "halo_two") halo_sd[c("R3", "R7")] <- 0.6
  list(halo_sd = halo_sd, disc = disc, stretch = stretch)
}

simulate_data <- function(model_type, cond, n) {
  rs <- rater_setup(cond, model_type)
  theta <- rnorm(n)
  d <- do.call(rbind, lapply(seq_len(n), function(p) {
    r <- raters[((p - 1L) + 0:1) %% 8L + 1L]
    expand.grid(id = p, item = items, rater = r, stringsAsFactors = FALSE)
  }))
  h <- matrix(rnorm(n * 8L), n, 8L) %*% diag(rs$halo_sd)
  ri <- match(d$rater, raters)
  loc <- theta[d$id] + h[cbind(d$id, ri)] - b_item[d$item] - severity[ri]
  a <- rs$disc[ri]
  if (model_type == "rsm") {
    tau <- outer(rs$stretch[ri], tau_rsm)
    lp <- cbind(0, t(apply(a * (loc - tau), 1L, cumsum)))
    p <- exp(lp - apply(lp, 1L, max))
    p <- p / rowSums(p)
    u <- runif(nrow(d))
    d$response <- 1L + rowSums(u > t(apply(p, 1L, cumsum))[, -4L,
                                                           drop = FALSE])
  } else {
    d$response <- rbinom(nrow(d), 1L, plogis(a * loc))
  }
  d$id <- factor(d$id)
  d$item <- factor(d$item, levels = items)
  d$rater <- factor(d$rater, levels = raters)
  d
}

# Same-rater Q3, pooled and per rater, with a one-sided max-T adjustment over
# the raters
midp_upper <- function(obs, rep) {
  ok <- !is.na(obs) & !is.na(rep)
  mean(rep[ok] > obs[ok]) + 0.5 * mean(rep[ok] == obs[ok])
}

halo_stats <- function(q3) {
  q3 <- as.data.frame(q3)
  draws <- sort(unique(q3$draw))
  same <- q3$pair_type == "same rater"
  q3$rater_1 <- sub("^.*:", "", as.character(q3$item_1))
  per_draw <- function(sel, col) {
    v <- tapply(q3[[col]][sel], q3$draw[sel], mean, na.rm = TRUE)
    as.numeric(v[as.character(draws)])
  }
  obs_same <- per_draw(same, "q3")
  rep_same <- per_draw(same, "q3_rep")
  obs_other <- per_draw(!same, "q3")
  rep_other <- per_draw(!same, "q3_rep")
  pooled <- data.frame(
    statistic = c("mean_same", "contrast"),
    obs_mean = c(mean(obs_same), mean(obs_same - obs_other)),
    rep_mean = c(mean(rep_same), mean(rep_same - rep_other)),
    p = c(midp_upper(obs_same, rep_same),
          midp_upper(obs_same - obs_other, rep_same - rep_other))
  )
  rr <- sort(unique(q3$rater_1[same]))
  obs_r <- sapply(rr, function(r) per_draw(same & q3$rater_1 == r, "q3"))
  rep_r <- sapply(rr, function(r) per_draw(same & q3$rater_1 == r,
                                           "q3_rep"))
  obs_r <- matrix(obs_r, ncol = length(rr))
  rep_r <- matrix(rep_r, ncol = length(rr))
  per_rater <- data.frame(
    rater = rr,
    obs_mean = colMeans(obs_r, na.rm = TRUE),
    rep_mean = colMeans(rep_r, na.rm = TRUE),
    p = vapply(seq_along(rr), function(j) midp_upper(obs_r[, j], rep_r[, j]),
               numeric(1)),
    p_adj = easyRaschBayes:::.ppp_maxt_upper(colMeans(obs_r, na.rm = TRUE), rep_r)
  )
  list(pooled = pooled, per_rater = per_rater)
}

# --- Rater infit: mid-p ppp and two-sided max-T over raters ---
infit_by_rater <- function(inf) {
  d <- as.data.frame(inf)
  keys <- sort(unique(as.character(d$rater)))
  rep_mat <- sapply(keys, function(k) {
    x <- d[d$rater == k, ]
    x$infit_rep[order(x$draw)]
  })
  obs <- vapply(keys, function(k) mean(d$infit[d$rater == k]), numeric(1))
  data.frame(
    rater = keys,
    infit_obs = obs,
    infit_rep = colMeans(rep_mat),
    infit_ppp = vapply(keys, function(k) {
      x <- d[d$rater == k, ]
      mean(x$infit > x$infit_rep) + 0.5 * mean(x$infit == x$infit_rep)
    }, numeric(1)),
    infit_p_adj = easyRaschBayes:::.ppp_maxt(obs, rep_mat),
    row.names = NULL
  )
}
