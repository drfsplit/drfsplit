#' drfsplit: separating criterion DIF, DRF and rater-writer match effects
#'
#' Main functions: [drf_fit()], [drf_decompose()], [drf_test()],
#' [design_check()], [simulate_drf()], [read_icnale_gra()].
#' @keywords internal
"_PACKAGE"

#' Synthetic example ratings
#'
#' Simulated (not real) ratings: 200 writers (25% focal), 30 raters, 4 raters
#' per writer, 6 criteria scored 0-4, with criterion DIF on C1 (+0.5) and C2
#' (-0.5), DRF SD 0.4 and a match effect of 0.3 logits. Generated with
#' `simulate_drf(n_writers = 200, n_raters = 30, n_criteria = 6,
#' raters_per_writer = 4, prop_focal = 0.25, dif = c(0.5, -0.5, 0, 0, 0, 0),
#' tau = 0.4, gamma = 0.3, p_match = 0.25, seed = 2026)`.
#' @format Data frame with columns writer, rater, criterion, score, focal, match.
"drf_example"
