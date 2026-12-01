#' Unique writer-rater assignment from rating data
#'
#' @param data Long rating data, one row per rating.
#' @param writer,rater,focal,match Column names (`match` optional).
#' @return Data frame with one row per writer-rater pair and columns `writer`,
#'   `rater`, `focal` and (if supplied) `match`.
#' @export
assignment_from_data <- function(data, writer = "writer", rater = "rater",
                                 focal = "focal", match = NULL) {
  cols <- c(writer, rater, focal, match)
  a <- unique(data[, cols, drop = FALSE])
  names(a) <- c("writer", "rater", "focal", if (!is.null(match)) "match")
  if (is.null(match)) a$match <- 0
  rownames(a) <- NULL
  a
}

#' Can a rating design separate criterion DIF, DRF and match effects?
#'
#' Computes, from the rater assignment alone, the expected (linearised) Fisher
#' information of the [drf_fit()] model under working values of the rating
#' scale, writer SD and DRF SD, and returns (a) the standard errors that the
#' design will deliver for criterion DIF and the match effect, (b) variance
#' inflation factors that quantify how much of that information is lost because
#' DRF must be separated from DIF and from the match effect (values near 1 mean
#' the sources are separable; large values mean they are aliased), and (c) for
#' every rater, whether its DRF is identified at all (it must score both focal
#' and reference writers), the shrinkage reliability of its DRF prediction under
#' the working `tau`, and the minimum detectable DRF: the smallest difference
#' between the rater's focal-group severity and the average rater's that a
#' two-sided level-`alpha` Wald test detects with the requested power, computed
#' from the data-only precision of that contrast. No ratings are needed.
#'
#' @param assignment Data frame with columns `writer`, `rater`, `focal` (0/1)
#'   and optionally `match` (0/1), one row per writer-rater pair (see
#'   [assignment_from_data()]).
#' @param n_criteria Number of criteria each rater scores per writer.
#' @param b Optional K x C threshold matrix (e.g., from a pilot fit). Defaults
#'   to `K` equally spaced thresholds between -2 and 2 for every criterion.
#' @param K Number of thresholds when `b` is not given.
#' @param sigma,tau,mu Working writer SD, DRF SD and focal ability shift (logits).
#' @param omega Working SD of the rater-by-writer (halo) interaction; set to 0
#'   to ignore it. It is integrated out pair by pair, so its many levels do not
#'   enlarge the information matrix.
#' @param alpha,power Two-sided test level and target power for the minimum
#'   detectable DRF effect.
#' @param fit Optional `drf_fit`; if given, `b`, `sigma` and `tau` are taken
#'   from it.
#' @return Object of class `drf_design`.
#' @export
design_check <- function(assignment, n_criteria = NULL, b = NULL, K = 4,
                         sigma = 1, tau = 0.3, mu = 0, omega = 0.3, alpha = 0.05, power = 0.8,
                         fit = NULL) {
  if (!is.null(fit)) {
    fx <- fit$obj$env$parList(par = fit$obj$env$last.par.best)
    st <- stats::contr.sum(fit$K) %*% matrix(fx$stepf, fit$K - 1)
    if (ncol(st) == 1) st <- matrix(st, fit$K, length(fx$loc))
    b <- sweep(st, 2, fx$loc, "+")
    sigma <- exp(fx$log_sigma); mu <- fx$mu
    if (fit$spec$drf) tau <- exp(fx$log_tau)
    omega <- if (isTRUE(fit$spec$halo)) exp(fx$log_omega) else 0
    colnames(b) <- fit$levels$criterion
    n_criteria <- ncol(b)
  }
  if (is.null(b)) {
    if (is.null(n_criteria)) stop("supply n_criteria, b, or fit")
    b <- matrix(seq(-2, 2, length.out = K), K, n_criteria)
  }
  C <- ncol(b)
  a <- assignment
  if (is.null(a$match)) a$match <- 0
  wf <- factor(a$writer); rf <- factor(a$rater)
  N <- nlevels(wf); R <- nlevels(rf)
  fw <- as.numeric(tapply(as.numeric(as.logical(a$focal)), wf, function(v) v[1]))
  ncomp <- n_components(as.integer(wf), as.integer(rf), N, R)
  if (ncomp > 1) stop("the rating design is disconnected (", ncomp, " separate writer-rater ",
                      "networks); rater severities and group effects are not comparable across them")
  has_match <- any(a$match != 0)

  # expected score information: each writer is given the ability at its
  # within-group normal quantile, so heterogeneity in information is retained
  th <- numeric(N)
  for (g in unique(fw)) {
    id <- which(fw == g); ng <- length(id)
    th[id] <- mu * g + sigma * stats::qnorm((rank(seq_len(ng), ties.method = "first") - 0.5) / ng)
  }
  wnc <- vapply(seq_len(C), function(c) {
    bc <- b[!is.na(b[, c]), c]
    vapply(th, function(e) pcm_var(e, bc), 0)
  }, numeric(N))

  A_del <- stats::contr.sum(R)
  A_dif <- stats::contr.sum(C)
  P <- nrow(a)
  # parameter layout: theta (N) | delta (R-1) | mu | dif (C-1) | gamma | u (R) | loc (C)
  i_th <- seq_len(N); i_de <- N + seq_len(R - 1); i_mu <- N + R
  i_di <- i_mu + seq_len(C - 1); i_ga <- max(i_di) + 1; i_u <- i_ga + seq_len(R)
  i_lc <- max(i_u) + seq_len(C)
  np <- max(i_lc)
  H <- matrix(0, np, np)
  G <- matrix(0, P, np); sw <- numeric(P)
  for (c in seq_len(C)) {
    X <- matrix(0, P, np)
    X[cbind(seq_len(P), as.integer(wf))] <- 1
    X[, i_de] <- -A_del[as.integer(rf), , drop = FALSE]
    X[, i_di] <- fw[as.integer(wf)] * matrix(A_dif[c, ], P, C - 1, byrow = TRUE)
    X[, i_ga] <- a$match
    X[cbind(seq_len(P), i_u[as.integer(rf)])] <- fw[as.integer(wf)]
    X[, i_lc[c]] <- -1
    wc <- wnc[as.integer(wf), c]
    H <- H + crossprod(X * sqrt(wc))
    G <- G + X * wc; sw <- sw + wc
  }
  # integrate out the pair-level halo effect (Schur complement, pair by pair)
  if (omega > 0) H <- H - crossprod(G / sqrt(sw + 1 / omega^2))
  # priors: theta ~ N(mu f, sigma^2); u ~ N(0, tau^2)
  H[cbind(i_th, i_th)] <- H[cbind(i_th, i_th)] + 1 / sigma^2
  H[i_th, i_mu] <- H[i_th, i_mu] - fw / sigma^2
  H[i_mu, i_th] <- H[i_mu, i_th] - fw / sigma^2
  H[i_mu, i_mu] <- H[i_mu, i_mu] + sum(fw^2) / sigma^2
  H[cbind(i_u, i_u)] <- H[cbind(i_u, i_u)] + 1 / tau^2

  keep_ga <- if (has_match) i_ga else integer(0)
  act <- setdiff(seq_len(np), if (has_match) integer(0) else i_ga)
  V <- matrix(NA_real_, np, np)
  V[act, act] <- solve(H[act, act])
  act0 <- setdiff(act, i_u)
  V0 <- matrix(NA_real_, np, np)
  V0[act0, act0] <- solve(H[act0, act0])

  # criterion DIF SEs on the full C-vector scale
  VD <- A_dif %*% V[i_di, i_di] %*% t(A_dif)
  VD0 <- A_dif %*% V0[i_di, i_di] %*% t(A_dif)
  crit <- data.frame(criterion = if (!is.null(colnames(b))) colnames(b) else paste0("C", seq_len(C)),
                     se_dif = sqrt(diag(VD)), vif_drf = diag(VD) / diag(VD0))
  glob <- data.frame(quantity = "mu", se = sqrt(V[i_mu, i_mu]), vif_drf = V[i_mu, i_mu] / V0[i_mu, i_mu])
  if (has_match) {
    glob[2, ] <- list("gamma", sqrt(V[i_ga, i_ga]), V[i_ga, i_ga] / V0[i_ga, i_ga])
    cg <- V[i_ga, i_u] / sqrt(V[i_ga, i_ga] * diag(V[i_u, i_u]))
  } else cg <- rep(NA_real_, R)

  # data-only precision of each rater's DRF contrast (u_r minus the rater
  # average), from the same information with an essentially flat prior on u
  Hw <- H; Hw[cbind(i_u, i_u)] <- Hw[cbind(i_u, i_u)] - 1 / tau^2 + 1 / 100
  Vw <- solve(Hw[act, act]); iu <- match(i_u, act)
  Cm <- diag(R) - matrix(1 / R, R, R)
  sd_data <- sqrt(pmax(0, diag(Cm %*% Vw[iu, iu] %*% t(Cm))))
  pr <- data.frame(w = as.integer(wf), r = as.integer(rf), f = fw[as.integer(wf)], m = a$match)
  postsd <- sqrt(diag(V[i_u, i_u]))
  rel <- pmax(1e-12, 1 - postsd^2 / tau^2)
  zc <- stats::qnorm(1 - alpha / 2); zp <- stats::qnorm(power)
  rt <- data.frame(rater = levels(rf),
                   n_writers = tabulate(pr$r, R),
                   n_focal = as.vector(tapply(pr$f, factor(pr$r, levels = seq_len(R)), sum)),
                   n_focal_match = as.vector(tapply(pr$f * pr$m, factor(pr$r, levels = seq_len(R)), sum)),
                   post_sd = postsd, reliability = rel,
                   se_data = sd_data, mde = (zc + zp) * sd_data,
                   corr_gamma = cg)
  rt$n_focal[is.na(rt$n_focal)] <- 0; rt$n_focal_match[is.na(rt$n_focal_match)] <- 0
  rt$identified <- rt$n_focal > 0 & rt$n_focal < rt$n_writers
  rt$mde[!rt$identified] <- Inf; rt$se_data[!rt$identified] <- Inf
  structure(list(criterion = crit, global = glob, rater = rt,
                 summary = c(n_writers = N, n_raters = R, ratings_per_writer = P / N,
                             prop_raters_identified = mean(rt$identified),
                             median_drf_reliability = stats::median(rel),
                             median_mde = if (any(rt$identified)) stats::median(rt$mde[rt$identified]) else Inf,
                             mean_vif_dif = mean(crit$vif_drf),
                             max_abs_corr_gamma_u = if (has_match) max(abs(cg)) else NA),
                 working = list(b = b, sigma = sigma, tau = tau, mu = mu, omega = omega, alpha = alpha, power = power)),
            class = "drf_design")
}

#' @export
print.drf_design <- function(x, ...) {
  cat("drfsplit design check\n")
  s <- x$summary
  cat(sprintf("  %d writers, %d raters, %.1f ratings per writer\n", s[1], s[2], s[3]))
  cat(sprintf("  raters with identifiable DRF: %.0f%%\n", 100 * s[4]))
  cat(sprintf("  median DRF reliability: %.2f; median minimum detectable DRF (identified raters): %.2f logits\n", s[5], s[6]))
  cat(sprintf("  mean variance inflation of criterion DIF due to DRF: %.2f\n", s[7]))
  if (!is.na(s[8])) cat(sprintf("  max |corr(gamma, u_r)|: %.2f\n", s[8]))
  invisible(x)
}

pcm_var <- function(eta, b) {
  s <- c(0, cumsum(eta - b))
  p <- exp(s - max(s)); p <- p / sum(p)
  k <- seq_along(p) - 1
  sum(k^2 * p) - sum(k * p)^2
}

n_components <- function(w, r, N, R) {
  parent <- seq_len(N + R)
  find <- function(i) { while (parent[i] != i) i <- parent[i]; i }
  for (k in seq_along(w)) {
    a <- find(w[k]); b <- find(N + r[k])
    if (a != b) parent[a] <- b
  }
  length(unique(vapply(seq_len(N + R), find, 0L)))
}
