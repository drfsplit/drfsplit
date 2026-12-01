#' Fit the DIF / DRF / match decomposition model
#'
#' Fits a many-facet partial credit model in which, for writer n, rater r and
#' criterion c, the adjacent-category logit is
#' \deqn{\eta_{nrc} = \theta_n - \delta_r + f_n (D_c + u_r) + \gamma m_{nr} - b_{ck},}
#' where \eqn{f_n} indicates the focal group, \eqn{D_c} is criterion DIF (fixed),
#' \eqn{u_r \sim N(0, \tau^2)} is rater-specific differential functioning toward
#' the focal group (DRF), and \eqn{m_{nr}} indicates that rater and writer share
#' a language or region. Writer abilities \eqn{\theta_n \sim N(\mu f_n, \sigma^2)}
#' and DRF effects are integrated out with the Laplace approximation.
#'
#' @param data Long data frame, one row per rating.
#' @param writer,rater,criterion,score Column names. Scores must be integers
#'   starting at 0 (see [recode_ratings()]).
#' @param focal Column name of a logical/0-1 writer-level focal indicator.
#' @param match Optional column name of a 0/1 rater-writer match indicator.
#' @param drf Logical; include the random DRF effect.
#' @param halo Logical; include a random rater-by-writer interaction
#'   \eqn{v_{nr} \sim N(0, \omega^2)} shared by all criteria a rater scores for
#'   a writer (halo). Without it, the dependence among one rater's criterion
#'   scores for one writer is mistaken for evidence of DRF.
#' @param dif Logical; include criterion DIF.
#' @param anchor Optional character vector of anchor criteria whose DIF is
#'   fixed at 0. If `NULL`, DIF is identified by a sum-to-zero constraint.
#' @param model `"rsm"` (default; criterion locations plus step parameters
#'   shared across criteria) or `"pcm"` (criterion-specific steps).
#' @param start Optional `drf_fit` whose non-rater-specific estimates are used
#'   as starting values (useful when refitting subsamples).
#' @param control List passed to [stats::nlminb()].
#' @return An object of class `drf_fit`.
#' @examples
#' \donttest{
#' f <- drf_fit(drf_example, match = "match")
#' f
#' drf_decompose(f)$criterion
#' design_check(assignment_from_data(drf_example, match = "match"), fit = f)
#' }
#' @export
drf_fit <- function(data, writer = "writer", rater = "rater",
                    criterion = "criterion", score = "score",
                    focal = "focal", match = NULL, drf = TRUE, halo = TRUE, dif = TRUE,
                    anchor = NULL, model = c("rsm", "pcm"), start = NULL,
                    control = list(eval.max = 2000, iter.max = 1000)) {
  model <- match.arg(model)
  d <- data[!is.na(data[[score]]), , drop = FALSE]
  wf <- factor(d[[writer]]); rf <- factor(d[[rater]]); cf <- factor(d[[criterion]])
  N <- nlevels(wf); R <- nlevels(rf); C <- nlevels(cf)
  x <- as.integer(d[[score]])
  if (any(x < 0)) stop("scores must be non-negative integers starting at 0")
  foc_w <- tapply(as.numeric(as.logical(d[[focal]])), wf, function(v) v[1])
  if (any(tapply(as.numeric(as.logical(d[[focal]])), wf, function(v) length(unique(v))) > 1))
    stop("focal must be constant within writer")
  kmax <- as.integer(tapply(x, cf, max))
  K <- max(kmax)
  if (any(tabulate(x + 1, nbins = K + 1) == 0))
    stop("scores must use every category 0..K; collapse empty categories first")
  if (model == "pcm" && (any(kmax < K) || any(tapply(x, cf, min) > 0)))
    stop("under model = 'pcm' every criterion must use categories 0..K")
  mt <- if (is.null(match)) rep(0, nrow(d)) else as.numeric(d[[match]])
  if (!is.null(match) && length(unique(mt)) < 2) {
    warning("match indicator is constant in these data; gamma is not estimated")
    match <- NULL
  }

  Adif <- dif_contrast(levels(cf), anchor)
  Adel <- stats::contr.sum(R)
  Astep <- stats::contr.sum(K)
  tab <- tabulate(x + 1, nbins = K + 1) + 0.5
  lg <- -diff(log(tab)); lg <- lg - mean(lg)
  st0 <- qr.solve(Astep, lg)
  loc0 <- as.numeric(tapply(x, cf, function(v) -stats::qlogis((mean(v) + 0.5) / (K + 1))))
  pf <- if (halo) factor(paste(as.integer(wf), as.integer(rf))) else factor(rep(1, nrow(d)))
  P <- nlevels(pf)
  pars <- list(loc = loc0, stepf = matrix(st0, K - 1, C), delta_free = rep(0, R - 1),
               mu = 0, log_sigma = 0, dif = rep(0, ncol(Adif)), gamma = 0,
               log_tau = log(0.3), log_omega = log(0.3), theta = rep(0, N), u = rep(0, R),
               v = rep(0, P))
  if (!is.null(start)) {
    sp <- start$obj$env$parList(par = start$obj$env$last.par.best)
    for (nm in c("loc", "stepf", "mu", "log_sigma", "dif", "gamma", "log_tau", "log_omega"))
      if (length(sp[[nm]]) == length(pars[[nm]])) pars[[nm]][] <- sp[[nm]]
  }
  map <- list()
  if (model == "rsm") map$stepf <- factor(rep(seq_len(K - 1), C))
  if (is.null(match)) map$gamma <- factor(NA)
  if (!dif || ncol(Adif) == 0) {
    if (ncol(Adif) == 0) Adif <- matrix(0, C, 1)
    pars$dif <- rep(0, ncol(Adif)); map$dif <- factor(rep(NA, ncol(Adif)))
  }
  # switched-off random terms are fixed at 0 and their prior densities are
  # omitted (use_drf / use_halo), so nested models share one likelihood scale
  if (!halo) { map$log_omega <- factor(NA); map$v <- factor(rep(NA, P)) }
  if (!drf) { map$log_tau <- factor(NA); map$u <- factor(rep(NA, R)) }
  random <- c("theta", if (drf) "u", if (halo) "v")
  profile <- c("loc", "delta_free", "mu", "dif", "gamma")
  profile <- profile[!profile %in% names(map)]
  if (!isTRUE(getOption("drfsplit.profile", TRUE))) profile <- NULL
  tmbdat <- list(x = x, wr = as.integer(wf) - 1L, ra = as.integer(rf) - 1L,
                 cr = as.integer(cf) - 1L, foc = as.numeric(foc_w), mt = mt,
                 pr = as.integer(pf) - 1L,
                 Adif = Adif, Adel = Adel, Astep = Astep,
                 use_drf = as.integer(drf), use_halo = as.integer(halo))
  fit1 <- function(profile) {
    obj <- TMB::MakeADFun(tmbdat, pars, map = map, random = random, profile = profile,
                          DLL = "drfsplit", silent = TRUE)
    list(obj = obj, opt = stats::nlminb(obj$par, obj$fn, obj$gr, control = control))
  }
  # profiling the location-type fixed effects into the inner problem is much
  # faster; if the inner problem is near-singular, fall back to the plain fit
  ft <- tryCatch(fit1(profile), error = function(e) NULL)
  if (is.null(ft) || !is.finite(ft$opt$objective)) { profile <- NULL; ft <- fit1(NULL) }
  obj <- ft$obj; opt <- ft$opt
  boundary <- FALSE
  if (drf && exp(obj$env$parList(par = obj$env$last.par.best)$log_tau) < 1e-3) {
    # DRF variance at the boundary: the Hessian is singular, so refit without
    # the random DRF term (the boundary LRT statistic is then 0)
    warning("DRF SD estimated at the boundary (tau ~ 0); returning the model without DRF")
    boundary <- TRUE; drf <- FALSE
    map$log_tau <- factor(NA); map$u <- factor(rep(NA, R)); pars$u[] <- 0
    random <- setdiff(random, "u"); tmbdat$use_drf <- 0L
    ft <- tryCatch(fit1(profile), error = function(e) NULL)
    if (is.null(ft) || !is.finite(ft$opt$objective)) ft <- fit1(NULL)
    obj <- ft$obj; opt <- ft$opt
  }
  sdr <- TMB::sdreport(obj)
  if (!isTRUE(sdr$pdHess))
    warning("Hessian not positive definite: some parameters are not identified by this ",
            "rating design; see design_check()")
  structure(list(obj = obj, opt = opt, sdr = sdr, levels = list(writer = levels(wf),
    rater = levels(rf), criterion = levels(cf)), focal = foc_w, Adif = Adif,
    K = K, call = match.call(), spec = list(drf = drf, dif = dif,
    match = !is.null(match), halo = halo, anchor = anchor, model = model,
    drf_boundary = boundary), nobs = nrow(d),
    data = list(wf = wf, rf = rf, mt = mt)),
    class = "drf_fit")
}

dif_contrast <- function(crit, anchor) {
  C <- length(crit)
  if (is.null(anchor)) {
    A <- stats::contr.sum(C)
  } else {
    if (!all(anchor %in% crit)) stop("unknown anchor criteria")
    free <- which(!crit %in% anchor)
    A <- matrix(0, C, length(free)); A[cbind(free, seq_along(free))] <- 1
  }
  A
}

#' @export
print.drf_fit <- function(x, ...) {
  s <- summary.drf_fit(x)
  cat("drfsplit model fit:", x$nobs, "ratings,", length(x$levels$writer), "writers,",
      length(x$levels$rater), "raters,", length(x$levels$criterion), "criteria\n")
  cat("logLik =", format(-x$opt$objective, nsmall = 2), " convergence =", x$opt$convergence, "\n\n")
  print(s$global, digits = 3)
  invisible(x)
}

#' @export
summary.drf_fit <- function(object, ...) {
  rep <- summary(object$sdr, "report")
  fx <- rep
  g <- data.frame(parameter = character(), estimate = numeric(), se = numeric())
  add <- function(nm, est, se) g[nrow(g) + 1, ] <<- list(nm, est, se)
  add("mu (focal ability shift)", fx["mu", 1], fx["mu", 2])
  add("sigma (writer SD)", rep["sigma", 1], rep["sigma", 2])
  if (object$spec$match) add("gamma (rater-writer match)", fx["gamma", 1], fx["gamma", 2])
  if (object$spec$drf) add("tau (DRF SD)", rep["tau", 1], rep["tau", 2])
  if (isTRUE(object$spec$halo)) add("omega (rater-by-writer SD)", rep["omega", 1], rep["omega", 2])
  list(global = g, decomposition = drf_decompose(object))
}

#' Criterion DIF and rater DRF estimates
#'
#' @param fit A `drf_fit` object.
#' @param alpha Level for Benjamini-Hochberg-adjusted rater flags.
#' @return A list with `criterion` (DIF per criterion), `rater` (DRF per rater,
#'   conditional SEs, BH-adjusted p-values and flags) and `share` (proportion of
#'   focal-specific variance across rater-by-criterion cells due to criterion
#'   DIF versus DRF).
#' @export
drf_decompose <- function(fit, alpha = 0.05) {
  rep <- summary(fit$sdr, "report")
  di <- rep[rownames(rep) == "criterion_dif", , drop = FALSE]
  crit <- data.frame(criterion = fit$levels$criterion, dif = di[, 1], se = di[, 2])
  crit$z <- crit$dif / crit$se
  if (!is.null(fit$spec$anchor)) crit$z[crit$criterion %in% fit$spec$anchor] <- NA
  crit$p <- 2 * stats::pnorm(-abs(crit$z))
  out <- list(criterion = crit)
  if (fit$spec$drf) {
    rn <- summary(fit$sdr, "random")
    uu <- rn[rownames(rn) == "u", , drop = FALSE]
    pr <- unique(data.frame(w = as.integer(fit$data$wf), r = as.integer(fit$data$rf)))
    nfoc <- as.vector(tapply(fit$focal[pr$w], factor(pr$r, levels = seq_along(fit$levels$rater)), sum))
    nfoc[is.na(nfoc)] <- 0
    rt <- data.frame(rater = fit$levels$rater, n_focal_writers = nfoc,
                     drf = uu[, 1], se = uu[, 2])
    tau <- rep["tau", 1]
    rt$reliability <- pmax(0, 1 - rt$se^2 / tau^2)
    rt$z <- rt$drf / rt$se
    rt$p <- 2 * stats::pnorm(-abs(rt$z))
    rt$p_bh <- stats::p.adjust(rt$p, "BH")
    rt$flag <- rt$p_bh < alpha
    out$rater <- rt
    vD <- if (fit$spec$dif) mean((crit$dif - mean(crit$dif))^2) else 0
    out$share <- c(criterion_dif = vD / (vD + tau^2), drf = tau^2 / (vD + tau^2))
  }
  out
}

#' Likelihood-ratio and Wald tests for the three sources
#'
#' Tests H0: tau = 0 (no DRF) with a boundary-corrected likelihood-ratio test
#' (50:50 mixture of chi-square 0 and 1), H0: all criterion DIF = 0 with a Wald
#' test, and H0: gamma = 0 with a Wald test.
#' @param fit A `drf_fit` fitted with `drf = TRUE`.
#' @param data The data used for `fit` (needed to refit the null model).
#' @param null_fit Optional already-fitted model identical to `fit` but with
#'   `drf = FALSE`; avoids refitting.
#' @export
drf_test <- function(fit, data = NULL, null_fit = NULL) {
  out <- data.frame(source = character(), statistic = numeric(), df = numeric(), p = numeric())
  if (isTRUE(fit$spec$drf_boundary))
    out[1, ] <- list("DRF (tau = 0)", 0, 1, 1)
  if (fit$spec$drf) {
    f0 <- null_fit
    if (is.null(f0)) {
      args <- as.list(fit$call)[-1]
      args <- lapply(args, eval, envir = parent.frame())
      args$data <- data; args$drf <- FALSE; args$start <- fit
      f0 <- do.call(drf_fit, args)
    }
    lr <- max(0, 2 * (f0$opt$objective - fit$opt$objective))
    out[nrow(out) + 1, ] <- list("DRF (tau = 0)", lr, 1, 0.5 * stats::pchisq(lr, 1, lower.tail = FALSE))
  }
  if (fit$spec$dif) {
    fx <- fit$sdr$value; V <- fit$sdr$cov
    id <- which(names(fx) == "dif_free")
    w <- as.numeric(t(fx[id]) %*% solve(V[id, id], fx[id]))
    out[nrow(out) + 1, ] <- list("Criterion DIF (all D = 0)", w, length(id),
                                 stats::pchisq(w, length(id), lower.tail = FALSE))
  }
  if (fit$spec$match) {
    fx <- summary(fit$sdr, "report")
    z <- fx["gamma", 1] / fx["gamma", 2]
    out[nrow(out) + 1, ] <- list("Match (gamma = 0)", z^2, 1, stats::pchisq(z^2, 1, lower.tail = FALSE))
  }
  out
}
