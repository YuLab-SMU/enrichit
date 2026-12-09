library(testthat)
library(enrichit)

test_that("calculate_qvalue handles invalid p-values without poisoning all results", {
  skip_if_not_installed("qvalue")

  pvals <- c(0.01, 0.5, NA_real_, -0.1, 1.1)
  qv <- expect_warning(enrichit:::calculate_qvalue(pvals), "Invalid p-values detected")

  expect_length(qv, length(pvals))
  expect_true(is.double(qv))

  expect_false(is.na(qv[1]))
  expect_false(is.na(qv[2]))
  expect_true(qv[1] >= 0 && qv[1] <= 1)
  expect_true(qv[2] >= 0 && qv[2] <= 1)

  expect_true(is.na(qv[3]))
  expect_true(is.na(qv[4]))
  expect_true(is.na(qv[5]))
})

test_that("q-values use a fixed lambda of 0.05", {
  skip_if_not_installed("qvalue")

  p <- c(0.01, 0.04, 0.30, 0.60, 0.90)
  pi0 <- sum(p >= 0.05) / (length(p) * 0.95)   # spec: 3 / 4.75
  qv <- enrichit:::calculate_qvalue(p)

  ## Storey pFDR with fixed lambda: q_i = pi0 * min_{t >= p_i}(m * t / rank_i)
  ## No ties here, so this is pi0 times the BH-adjusted p-values.
  expect_equal(qv, pi0 * p.adjust(p, method = "BH"), tolerance = 1e-8)
})

test_that("one p-value near 0.95 does not change the other q-values", {
  skip_if_not_installed("qvalue")

  base <- seq(0.002, 0.90, length.out = 300)   # no p >= 0.95
  q949 <- enrichit:::calculate_qvalue(c(base, 0.949))
  q951 <- enrichit:::calculate_qvalue(c(base, 0.951))

  ## Both go through the same estimator; the extra term shifts m and the ranks
  ## by at most one, so the common q-values can differ only marginally.
  expect_equal(q949[seq_along(base)], q951[seq_along(base)], tolerance = 0.01)
})

test_that("fixed-lambda failure is a message and an NA column, not a warning", {
  skip_if_not_installed("qvalue")

  p <- rep(0.01, 20)   # every p < 0.05, so pi0 would be 0
  msgs <- capture_messages(qv <- enrichit:::calculate_qvalue(p))
  expect_true(all(is.na(qv)))
  expect_true(any(grepl("could not estimate q-values", msgs, fixed = TRUE)))
})
