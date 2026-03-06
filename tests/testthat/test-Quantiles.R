test_that("FindQuantile returns value in level range.", {
  counts <- c(10, 20, 30, 40)
  q50 <- Ordinal:::FindQuantile(counts, 0.5)
  expect_true(q50 >= 0.5)
  expect_true(q50 <= length(counts) + 0.5)
  q0 <- Ordinal:::FindQuantile(counts, 0)
  expect_equal(q0, 0.5)
  q1 <- Ordinal:::FindQuantile(counts, 1)
  expect_equal(q1, length(counts) + 0.5)
})

test_that("FindQuantile is consistent with proportions.", {
  counts <- c(25, 25, 25, 25)
  expect_equal(Ordinal:::FindQuantile(counts, 0.5), 2.5)
})

test_that("QuantDiffCI returns named vector with expected elements.", {
  set.seed(1)
  counts0 <- as.numeric(rmultinom(n = 1, size = 100, prob = rep(0.25, 4)))
  counts1 <- as.numeric(rmultinom(n = 1, size = 100, prob = rep(0.25, 4)))
  ci <- QuantDiffCI(
    counts0 = counts0,
    counts1 = counts1,
    q = 0.5,
    B = 100,
    alpha = 0.05
  )
  expect_named(ci, c("Quantile", "Arm1", "Arm0", "Delta", "L", "U"))
  expect_gte(ci["Delta"], ci["L"])
  expect_lte(ci["Delta"], ci["U"])
})

test_that("QuantDiffP returns named vector with P in [0,1].", {
  set.seed(1)
  counts0 <- c(50, 50, 0, 0)
  counts1 <- c(0, 0, 50, 50)
  pval <- QuantDiffP(counts0, counts1, B = 100, q = 0.5)
  expect_named(pval, c("Quantile", "Arm1", "Arm0", "Delta", "P"))
  expect_gte(pval["P"], 0)
  expect_lte(pval["P"], 1)
})
