#' Simulate many-facet ratings with known DIF, DRF and match effects
#'
#' @param n_writers,n_raters,n_criteria Design sizes.
#' @param raters_per_writer Raters per writer (random assignment); use
#'   `n_raters` for a fully crossed design.
#' @param prop_focal Proportion of focal-group writers.
#' @param K Number of thresholds (scores 0..K).
#' @param dif Criterion DIF vector (length `n_criteria`, logits).
#' @param tau DRF SD; `drf` may be given directly instead.
#' @param drf Optional vector of rater DRF effects.
#' @param gamma Match effect (logits).
#' @param p_match Probability that a rater shares the writer's language. Match
#'   is generated from latent rater and writer language labels.
#' @param mu,sigma Focal ability shift and writer SD.
#' @param omega SD of the rater-by-writer (halo) interaction.
#' @param assignment Optional data frame (`writer`, `rater`) overriding random
#'   assignment.
#' @param seed Random seed.
#' @return Long data frame with columns writer, rater, criterion, score, focal,
#'   match; true values are attached as attribute `truth`.
#' @export
simulate_drf <- function(n_writers = 200, n_raters = 40, n_criteria = 6,
                         raters_per_writer = 3, prop_focal = 0.2, K = 4,
                         dif = NULL, tau = 0.3, drf = NULL, gamma = 0,
                         p_match = 0.2, mu = 0, sigma = 1, omega = 0, assignment = NULL,
                         seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  if (is.null(dif)) dif <- rep(0, n_criteria)
  if (is.null(drf)) drf <- stats::rnorm(n_raters, 0, tau)
  nf <- round(prop_focal * n_writers)
  focal <- rep(c(1, 0), c(nf, n_writers - nf))
  theta <- stats::rnorm(n_writers, mu * focal, sigma)
  delta <- stats::rnorm(n_raters, 0, 0.3); delta <- delta - mean(delta)
  b <- matrix(seq(-1.5, 1.5, length.out = K), K, n_criteria) +
    matrix(stats::rnorm(n_criteria, 0, 0.3), K, n_criteria, byrow = TRUE)
  nlang <- max(2, round(1 / p_match))
  wlang <- ifelse(focal == 1, 1L, sample(2:nlang, n_writers, TRUE))
  rlang <- sample(seq_len(nlang), n_raters, TRUE)
  if (is.null(assignment)) {
    assignment <- do.call(rbind, lapply(seq_len(n_writers), function(n)
      data.frame(writer = n, rater = sample(n_raters, raters_per_writer))))
  }
  vpair <- stats::rnorm(nrow(assignment), 0, omega)
  rows <- assignment[rep(seq_len(nrow(assignment)), each = n_criteria), c("writer", "rater")]
  rows$v <- rep(vpair, each = n_criteria)
  rows$criterion <- rep(seq_len(n_criteria), nrow(assignment))
  n <- rows$writer; r <- rows$rater; c <- rows$criterion
  m <- as.numeric(wlang[n] == rlang[r])
  eta <- theta[n] - delta[r] + focal[n] * (dif[c] + drf[r]) + gamma * m + rows$v
  score <- vapply(seq_along(eta), function(i) {
    s <- c(0, cumsum(eta[i] - b[, c[i]])); p <- exp(s - max(s))
    sample.int(K + 1, 1, prob = p) - 1L
  }, 0L)
  out <- data.frame(writer = sprintf("W%03d", n), rater = sprintf("R%02d", r),
                    criterion = sprintf("C%d", c), score = score,
                    focal = focal[n], match = m)
  attr(out, "truth") <- list(dif = dif, drf = drf, gamma = gamma, mu = mu,
                             sigma = sigma, omega = omega, delta = delta, b = b)
  out
}

#' Recode rating-scale scores to consecutive integer categories
#'
#' Rounds half-points up, sets values outside `range` to `NA`, and shifts the
#' result to start at 0.
#' @param x Numeric scores.
#' @param range Admissible range of raw scores.
#' @export
recode_ratings <- function(x, range = c(0, 10)) {
  x <- as.numeric(x)
  x[!is.na(x) & (x < range[1] | x > range[2])] <- NA
  as.integer(floor(x + 0.5) - range[1])
}

#' Rater-writer language match indicator
#'
#' @param writer_region Writer region codes.
#' @param rater_l1 Rater first languages.
#' @param map Named list mapping region codes to the L1 labels counted as a
#'   match. The default covers the ICNALE regions; Singapore is left unmatched
#'   because its writers do not share a single L1.
#' @export
match_by_language <- function(writer_region, rater_l1, map = NULL) {
  if (is.null(map)) map <- list(IDN = "Indonesian", JPN = "Japanese", THA = "Thai",
    CHN = "Chinese", TWN = "Chinese", HKG = "Chinese", KOR = "Korean",
    PHL = c("Filipino", "Filipino/English"), PAK = c("Urdu", "Punjabi & Urdu"),
    ENS = c("English", "Filipino/English"))
  l1 <- trimws(as.character(rater_l1))
  as.numeric(mapply(function(g, l) !is.null(map[[g]]) && l %in% map[[g]],
                    as.character(writer_region), l1))
}

#' Read the ICNALE Global Rating Archives essay ratings
#'
#' The ICNALE GRA may not be redistributed; obtain `ICNALE GRA 2_1.xlsx` from
#' the ICNALE website after registration and pass its path here.
#' @param path Path to `ICNALE GRA 2_1.xlsx`.
#' @param mode `"E"` for essays (default) or `"S"` for speeches.
#' @param focal_region Region code defining the focal writer group.
#' @return Long data frame: writer, rater, criterion, score (0-10), region,
#'   focal, rater_l1, rater_job, match.
#' @export
read_icnale_gra <- function(path, mode = "E", focal_region = "IDN") {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("install 'readxl'")
  r <- as.data.frame(readxl::read_excel(path, sheet = "3_Rating", skip = 2))
  rt <- as.data.frame(readxl::read_excel(path, sheet = "2_Rater", skip = 1))
  r <- r[r[["S/E"]] == mode, ]
  crit <- grep("\\((Language|Content|Attitude)\\)$", names(r), value = TRUE)
  long <- data.frame(writer = rep(r[["Sample Code"]], each = length(crit)),
                     rater = rep(r[["Rater Code"]], each = length(crit)),
                     region = rep(r[["Region"]], each = length(crit)),
                     criterion = rep(sub(" \\(.*$", "", crit), nrow(r)),
                     raw = as.vector(t(as.matrix(r[, crit]))))
  long$score <- recode_ratings(long$raw)
  # the rating sheet codes essay raters W_nnn, the rater sheet E_nnn (same nnn;
  # verified against the 6_Check sheet)
  key <- if (mode == "E") sub("^W_", "E_", long$rater) else long$rater
  i <- match(key, rt[["Rater Code"]])
  if (anyNA(i)) warning(sum(is.na(i)), " ratings could not be linked to rater background data")
  long$rater_l1 <- trimws(rt[["L1"]][i])
  long$rater_job <- trimws(rt[["Current job type"]][i])
  long$focal <- as.numeric(long$region == focal_region)
  long$match <- match_by_language(long$region, long$rater_l1)
  long
}
