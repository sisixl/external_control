#!/usr/bin/env Rscript

# QC simulation for Tavneos (China PMC RCT) co-primary binary endpoints (W26 & W52)
# Scenarios: slide 12 bold (default: N=80; weights w=0 and w=0.4; control rates 70.1% (W26) and 54.9% (W52)).
#
# This script is standalone. It embeds/uses logic adapted from:
# - binary_correlated_endpoints.R (correlated binary data generation)
# - mixture_prior.R (mixture prior posterior weight and sampling)
#
# Author: <your name>
# Date: <date>

options(stringsAsFactors = FALSE)

# -----------------------
# 1) Correlated binary data generation (adapted from binary_correlated_endpoints.R)
# -----------------------

get_marginal <- function(x, ps, concordance, correction = NULL) {
  nps <- length(ps)
  if (!all(x %in% c(0, 1))) stop("x must be 0/1.")
  if (length(x) != nps) stop("x must have the same length as ps.")
  if (length(concordance) == 1 && nps > 1) concordance <- rep(concordance, nps - 1)

  marginal <- ifelse(x[1] == 1, log(ps[1]), log(1 - ps[1]))

  for (i in 1:(nps - 1)) {
    upper01 <- 1 - ps[i] + ps[i + 1]
    lower01 <- ps[i] + ps[i + 1] - 1
    upper10 <- 1 + ps[i] - ps[i + 1]
    lower10 <- 1 - ps[i] - ps[i + 1]

    lower <- max(lower01, lower10)
    upper <- min(upper01, upper10)

    if (concordance[i] > upper) {
      c <- if (is.null(correction)) upper else max(upper - correction, lower)
    } else if (concordance[i] < lower) {
      c <- if (is.null(correction)) lower else min(lower + correction, upper)
    } else {
      c <- concordance[i]
    }

    # transition probabilities
    p01 <- (ps[i + 1] - ps[i] - c + 1) / 2 / (1 - ps[i])
    p10 <- -(ps[i + 1] - ps[i] + c - 1) / 2 / ps[i]

    # clamp for floating precision
    p01 <- max(0, min(1, p01))
    p10 <- max(0, min(1, p10))

    transition <- rbind(c(1 - p01, p01), c(p10, 1 - p10))
    marginal <- marginal + log(transition[x[i] + 1, x[i + 1] + 1])
  }
  marginal
}

check_compatible <- function(ps, concordance, echo = TRUE) {
  nps <- length(ps)
  if (length(concordance) == 1 && nps > 1) concordance <- rep(concordance, nps - 1)
  res <- NULL

  for (i in 1:(nps - 1)) {
    upper01 <- 1 - ps[i] + ps[i + 1]
    lower01 <- ps[i] + ps[i + 1] - 1
    upper10 <- 1 + ps[i] - ps[i + 1]
    lower10 <- 1 - ps[i] - ps[i + 1]

    lower <- max(lower01, lower10)
    upper <- min(upper01, upper10)

    if (concordance[i] > upper || concordance[i] < lower) {
      res <- rbind(res, c(i, i + 1, ps[i], ps[i + 1], concordance[i], lower, upper))
    }
  }

  if (!is.null(res)) {
    res <- as.data.frame(res)
    names(res) <- c("ps_index1", "ps_index2", "p1", "p2", "concordance", "lower_bound", "upper_bound")
    if (echo) {
      cat("Incompatibility found!\n")
      print(res)
    }
  }
  res
}

gen_corr_binary <- function(nsbj, ps, concordance, correction = NULL) {
  m <- length(ps)
  if (any(ps > 1 | ps < 0)) stop("Invalid probability in ps.")
  if (any(concordance > 1 | concordance < 0)) stop("Concordance must be between 0 and 1.")
  if (m < 2) stop("Length of ps must be at least 2.")
  if (!(length(concordance) %in% c(m - 1, 1))) stop("Length of concordance must be either 1 or m-1.")
  if (!is.null(correction) && correction < 0) stop("correction must be NULL or non-negative.")

  check <- check_compatible(ps, concordance, echo = FALSE)
  if (!is.null(check)) {
    print(check)
    if (is.null(correction)) stop("Incompatible marginals and concordance. Provide 'correction' to proceed.")
    message("Correction applied to concordance to ensure marginals. Simulated concordance may differ.")
  }

  # Enumerate all paths in {0,1}^m using base R
  xs_df <- expand.grid(rep(list(c(0, 1)), m))
  xs_list <- lapply(seq_len(nrow(xs_df)), function(i) as.numeric(xs_df[i, ]))

  probs <- exp(sapply(xs_list, get_marginal, ps = ps, concordance = concordance, correction = correction))
  probs[is.na(probs)] <- 0

  indx <- sample.int(length(probs), size = nsbj, replace = TRUE, prob = probs)
  res <- do.call(rbind, xs_list[indx])

  colnames(res) <- paste0("t", seq_len(m))
  res
}

# Assumption used in the slide deck: W52 responders are a subset of W26 responders.
# Under this assumption, concordance is derived as: concordance = P(W52=1) + P(W26=0) = p52 + (1-p26)
concordance_from_nested <- function(p26, p52) {
  p52 + (1 - p26)
}

# -----------------------
# 2) Mixture prior helpers (from mixture_prior.R)
# -----------------------

get_simple_mix_p1 <- function(n, r, ai, bi, av, bv, weight) {
  fi <- choose(n, r) * beta(a = r + ai, b = n - r + bi) / beta(a = ai, b = bi)
  fv <- choose(n, r) * beta(a = r + av, b = n - r + bv) / beta(a = av, b = bv)

  p1 <- (weight * fi) / (weight * fi + (1 - weight) * fv)
  p1
}

simple_rmixbeta <- function(p1, n, r, ai, bi, av, bv) {
  p <- runif(1)
  ifelse(p <= p1, rbeta(1, r + ai, n - r + bi), rbeta(1, r + av, n - r + bv))
}

# vectorized wrapper (uses get_simple_mix_p1 + Beta draws)
rmixbeta_posterior <- function(n_draw, n, r, ai, bi, av, bv, weight) {
  p1 <- get_simple_mix_p1(n = n, r = r, ai = ai, bi = bi, av = av, bv = bv, weight = weight)
  z <- rbinom(n_draw, size = 1, prob = p1)
  out <- numeric(n_draw)
  idx1 <- which(z == 1)
  idx0 <- which(z == 0)
  if (length(idx1) > 0) out[idx1] <- rbeta(length(idx1), r + ai, n - r + bi)
  if (length(idx0) > 0) out[idx0] <- rbeta(length(idx0), r + av, n - r + bv)
  list(draws = out, p1 = p1)
}

# -----------------------
# 3) Bayesian analysis for a single endpoint
# -----------------------

analyze_endpoint <- function(r_trt, n_trt, r_ctl, n_ctl,
                            hist_r, hist_n,
                            margin = -0.20,
                            prior_weight = 0.0,
                            vague_ab = c(0.5, 0.5),
                            n_post = 5000) {

  # Treatment prior: vague Beta(a,b)
  a_t <- vague_ab[1]
  b_t <- vague_ab[2]

  # Control prior: mixture of
  # informative Beta(hist_r + a0, hist_n - hist_r + b0)  [using same baseline as vague_ab]
  # and vague Beta(a0, b0)
  a0 <- vague_ab[1]
  b0 <- vague_ab[2]

  ai <- hist_r + a0
  bi <- (hist_n - hist_r) + b0
  av <- a0
  bv <- b0

  # Posterior draws
  p_trt <- rbeta(n_post, r_trt + a_t, n_trt - r_trt + b_t)
  mix <- rmixbeta_posterior(n_draw = n_post, n = n_ctl, r = r_ctl,
                            ai = ai, bi = bi, av = av, bv = bv,
                            weight = prior_weight)
  p_ctl <- mix$draws

  diff <- p_trt - p_ctl
  post_prob <- mean(diff > margin)
  post_mean <- mean(diff)

  success <- (post_prob >= 0.95) && (post_mean > margin)

  list(
    success = success,
    post_prob = post_prob,
    post_mean = post_mean,
    p1 = mix$p1
  )
}

# -----------------------
# 4) One simulated trial (both endpoints)
# -----------------------

simulate_trial <- function(n_total,
                           ratio_trt = 3,
                           p_ctl_w26, p_ctl_w52,
                           p_trt_w26, p_trt_w52,
                           hist_w26 = list(r = 115, n = 164),
                           hist_w52 = list(r = 90, n = 164),
                           margin = -0.20,
                           prior_weight = 0.0,
                           borrow_endpoints = c("w26", "w52"),
                           vague_ab = c(0.5, 0.5),
                           n_post = 5000) {

  n_ctl <- n_total / (ratio_trt + 1)
  n_trt <- n_total - n_ctl
  if (abs(n_ctl - round(n_ctl)) > 1e-8) stop("n_total must be divisible by (ratio_trt+1) for exact allocation.")
  n_ctl <- as.integer(round(n_ctl))
  n_trt <- as.integer(round(n_trt))

  conc_ctl <- concordance_from_nested(p_ctl_w26, p_ctl_w52)
  conc_trt <- concordance_from_nested(p_trt_w26, p_trt_w52)

  # Generate (W26, W52) for each arm
  dat_ctl <- gen_corr_binary(nsbj = n_ctl, ps = c(p_ctl_w26, p_ctl_w52), concordance = conc_ctl)
  dat_trt <- gen_corr_binary(nsbj = n_trt, ps = c(p_trt_w26, p_trt_w52), concordance = conc_trt)

  r_ctl_w26 <- sum(dat_ctl[, 1])
  r_ctl_w52 <- sum(dat_ctl[, 2])
  r_trt_w26 <- sum(dat_trt[, 1])
  r_trt_w52 <- sum(dat_trt[, 2])

  # Borrowing weights per endpoint
  w_w26 <- if ("w26" %in% borrow_endpoints) prior_weight else 0
  w_w52 <- if ("w52" %in% borrow_endpoints) prior_weight else 0

  a_w26 <- analyze_endpoint(r_trt = r_trt_w26, n_trt = n_trt,
                            r_ctl = r_ctl_w26, n_ctl = n_ctl,
                            hist_r = hist_w26$r, hist_n = hist_w26$n,
                            margin = margin, prior_weight = w_w26,
                            vague_ab = vague_ab, n_post = n_post)

  a_w52 <- analyze_endpoint(r_trt = r_trt_w52, n_trt = n_trt,
                            r_ctl = r_ctl_w52, n_ctl = n_ctl,
                            hist_r = hist_w52$r, hist_n = hist_w52$n,
                            margin = margin, prior_weight = w_w52,
                            vague_ab = vague_ab, n_post = n_post)

  list(
    success_w26 = a_w26$success,
    success_w52 = a_w52$success,
    success_coprimary = a_w26$success && a_w52$success,
    post_mean_w26 = a_w26$post_mean,
    post_mean_w52 = a_w52$post_mean,
    post_prob_w26 = a_w26$post_prob,
    post_prob_w52 = a_w52$post_prob,
    p1_w26 = a_w26$p1,
    p1_w52 = a_w52$p1,
    n_ctl = n_ctl,
    n_trt = n_trt,
    r_ctl_w26 = r_ctl_w26,
    r_ctl_w52 = r_ctl_w52,
    r_trt_w26 = r_trt_w26,
    r_trt_w52 = r_trt_w52
  )
}

# -----------------------
# 5) Run many trials + summarize
# -----------------------

run_scenario <- function(label,
                         n_total,
                         prior_weight,
                         p_ctl_w26, p_ctl_w52,
                         p_trt_w26, p_trt_w52,
                         true_delta_w26, true_delta_w52,
                         n_sim = 1000,
                         n_post = 5000,
                         seed = 1,
                         borrow_endpoints = c("w26", "w52"),
                         ratio_trt = 3,
                         margin = -0.20) {

  set.seed(seed)
  out <- vector("list", n_sim)
  for (i in seq_len(n_sim)) {
    out[[i]] <- simulate_trial(
      n_total = n_total,
      ratio_trt = ratio_trt,
      p_ctl_w26 = p_ctl_w26, p_ctl_w52 = p_ctl_w52,
      p_trt_w26 = p_trt_w26, p_trt_w52 = p_trt_w52,
      prior_weight = prior_weight,
      borrow_endpoints = borrow_endpoints,
      margin = margin,
      n_post = n_post
    )
  }

  # extract
  success_w26 <- sapply(out, `[[`, "success_w26")
  success_w52 <- sapply(out, `[[`, "success_w52")
  success_cp  <- sapply(out, `[[`, "success_coprimary")

  post_mean_w26 <- sapply(out, `[[`, "post_mean_w26")
  post_mean_w52 <- sapply(out, `[[`, "post_mean_w52")

  p1_w26 <- sapply(out, `[[`, "p1_w26")
  p1_w52 <- sapply(out, `[[`, "p1_w52")

  n_ctl <- out[[1]]$n_ctl

  data.frame(
    scenario = label,
    n_total = n_total,
    n_ctl = n_ctl,
    n_trt = n_total - n_ctl,
    prior_weight = prior_weight,
    borrow_endpoints = paste(borrow_endpoints, collapse = "+"),
    n_sim = n_sim,
    n_post = n_post,
    margin = margin,
    true_delta_w26 = true_delta_w26,
    true_delta_w52 = true_delta_w52,
    power_w26 = mean(success_w26),
    power_w52 = mean(success_w52),
    power_coprimary = mean(success_cp),
    est_mean_w26 = mean(post_mean_w26),
    est_mean_w52 = mean(post_mean_w52),
    bias_w26 = mean(post_mean_w26 - true_delta_w26),
    bias_w52 = mean(post_mean_w52 - true_delta_w52),
    mean_p1_w26 = mean(p1_w26),
    mean_p1_w52 = mean(p1_w52),
    eff_borrowed_w26 = n_ctl * mean(p1_w26),
    eff_borrowed_w52 = n_ctl * mean(p1_w52)
  )
}

# -----------------------
# 6) Default scenarios (slide 12 bold) + run
# -----------------------

main <- function() {
  # Default: slide 12 bold values
  # - N=80
  # - weights w=0 and w=0.4
  n_total_vec <- c(80)
  w_vec <- c(0.0, 0.4)

  # Target scenario (ADVOCATE observed rates)
  p_ctl_w26 <- 0.701
  p_trt_w26 <- 0.723
  p_ctl_w52 <- 0.549
  p_trt_w52 <- 0.657
  true_delta_w26 <- p_trt_w26 - p_ctl_w26
  true_delta_w52 <- p_trt_w52 - p_ctl_w52

  # Null scenario: treatment is 20% less than control (absolute difference -0.20)
  p_trt_w26_null <- p_ctl_w26 - 0.20
  p_trt_w52_null <- p_ctl_w52 - 0.20
  true_delta_null <- -0.20

  # Simulation controls
  n_sim <- 1000
  n_post <- 5000
  seed <- 20260114
  borrow_endpoints <- c("w26", "w52")  # set c("w26") to borrow for W26 only

  res <- NULL
  for (n_total in n_total_vec) {
    for (w in w_vec) {
      res <- rbind(res, run_scenario(
        label = "Target",
        n_total = n_total, prior_weight = w,
        p_ctl_w26 = p_ctl_w26, p_ctl_w52 = p_ctl_w52,
        p_trt_w26 = p_trt_w26, p_trt_w52 = p_trt_w52,
        true_delta_w26 = true_delta_w26, true_delta_w52 = true_delta_w52,
        n_sim = n_sim, n_post = n_post, seed = seed,
        borrow_endpoints = borrow_endpoints
      ))

      res <- rbind(res, run_scenario(
        label = "Null",
        n_total = n_total, prior_weight = w,
        p_ctl_w26 = p_ctl_w26, p_ctl_w52 = p_ctl_w52,
        p_trt_w26 = p_trt_w26_null, p_trt_w52 = p_trt_w52_null,
        true_delta_w26 = true_delta_null, true_delta_w52 = true_delta_null,
        n_sim = n_sim, n_post = n_post, seed = seed + 1000,
        borrow_endpoints = borrow_endpoints
      ))
    }
  }

  print(res)

  # Write results to CSV in working directory
  out_csv <- sprintf("qc_results_%s.csv", format(Sys.time(), "%Y%m%d_%H%M%S"))
  write.csv(res, out_csv, row.names = FALSE)
  cat("\nSaved results to:", out_csv, "\n")
}

# Run if called as a script
if (sys.nframe() == 0) {
  main()
}
