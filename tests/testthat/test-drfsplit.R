test_that("recode_ratings rounds half points and drops out-of-range values", {
  expect_equal(recode_ratings(c(0, 1.5, 6.6, 10, 19, NA)), c(0L, 2L, 7L, 10L, NA, NA))
})

test_that("match_by_language uses the region map", {
  expect_equal(match_by_language(c("IDN", "IDN", "SIN", "TWN"),
                                 c("Indonesian", "Thai", "English", "Chinese")), c(1, 0, 0, 1))
})

test_that("drf_fit recovers criterion DIF, match effect and DRF", {
  d <- simulate_drf(n_writers = 240, n_raters = 30, n_criteria = 4, raters_per_writer = 4,
                    prop_focal = 0.3, dif = c(0.6, -0.6, 0, 0), tau = 0.5, gamma = 0.5,
                    p_match = 0.3, omega = 0.3, seed = 11)
  f <- drf_fit(d, match = "match")
  expect_equal(f$opt$convergence, 0)
  dd <- drf_decompose(f)
  expect_lt(max(abs(dd$criterion$dif - c(0.6, -0.6, 0, 0))), 0.25)
  expect_lt(abs(summary(f$sdr, "report")["gamma", 1] - 0.5), 0.2)
  expect_gt(stats::cor(dd$rater$drf, attr(d, "truth")$drf), 0.7)
  tst <- drf_test(f, d)
  expect_lt(tst$p[tst$source == "DRF (tau = 0)"], 0.01)
})

test_that("design_check matches fitted standard errors and detects aliasing", {
  d <- simulate_drf(n_writers = 240, n_raters = 30, n_criteria = 4, raters_per_writer = 4,
                    prop_focal = 0.3, tau = 0.4, gamma = 0.3, p_match = 0.3, seed = 3)
  f <- drf_fit(d, match = "match")
  dc <- design_check(assignment_from_data(d, match = "match"), fit = f)
  expect_lt(max(abs(dc$criterion$se_dif / drf_decompose(f)$criterion$se - 1)), 0.15)
  # a rater who sees only focal writers cannot have its DRF separated from severity
  fw <- 1:10; rw <- 11:40
  a <- rbind(data.frame(writer = rep(fw, each = 2),
                        rater = as.vector(rbind(1, 2 + (fw - 1) %% 11)), focal = 1),
             data.frame(writer = rep(rw, each = 2),
                        rater = as.vector(rbind(2 + rw %% 11, 2 + (rw + 1) %% 11)), focal = 0))
  a$match <- 0
  dc2 <- design_check(a, n_criteria = 4)
  expect_false(dc2$rater$identified[dc2$rater$rater == "1"])
  expect_true(is.infinite(dc2$rater$mde[dc2$rater$rater == "1"]))
  # disconnected designs are refused
  b <- data.frame(writer = 1:4, rater = c(1, 1, 2, 2), focal = c(1, 0, 1, 0), match = 0)
  expect_error(design_check(b, n_criteria = 3), "disconnected")
})
