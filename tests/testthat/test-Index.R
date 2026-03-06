test_that("ProbIndex returns value in [0, 1].", {
  counts0 <- c(10, 20, 30, 40)
  counts1 <- c(40, 30, 20, 10)
  pi_01 <- Ordinal:::ProbIndex(counts1, counts0)
  expect_true(pi_01 >= 0)
  expect_true(pi_01 <= 1)
})

test_that("ProbIndex is 0.375 when both arms have same uniform distribution.", {
  # For identical discrete uniform on 4 levels, P(Y1 > Y0) = 0.375.
  counts <- c(25, 25, 25, 25)
  pi_val <- Ordinal:::ProbIndex(counts, counts)
  expect_true(abs(pi_val - 0.375) < 1e-10)
})

test_that("ProbIndexDiffCI returns named vector with L <= Delta <= U.", {
  set.seed(1)
  counts0 <- as.numeric(rmultinom(n = 1, size = 100, prob = rep(0.25, 4)))
  counts1 <- as.numeric(rmultinom(n = 1, size = 100, prob = rep(0.25, 4)))
  ci <- ProbIndexDiffCI(counts0, counts1, B = 100, alpha = 0.05)
  expect_named(ci, c("Arm1", "Arm0", "Delta", "L", "U"))
  expect_gte(ci["Delta"], ci["L"])
  expect_lte(ci["Delta"], ci["U"])
})

test_that("ProbIndexDiffP returns named vector with P in [0,1].", {
  set.seed(1)
  counts0 <- c(50, 50, 0, 0)
  counts1 <- c(0, 0, 50, 50)
  pval <- ProbIndexDiffP(counts0, counts1, B = 100)
  expect_named(pval, c("Arm1", "Arm0", "Delta", "P"))
  expect_gte(pval["P"], 0)
  expect_lte(pval["P"], 1)
})
