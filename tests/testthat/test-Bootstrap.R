test_that("BootCounts preserves total count.", {
  counts <- c(10, 20, 30, 40)
  set.seed(1)
  boot <- Ordinal:::BootCounts(counts)
  expect_equal(sum(boot), sum(counts))
  expect_equal(length(boot), length(counts))
})

test_that("PermCounts preserves row totals and returns matrix.", {
  counts0 <- c(25, 25, 25, 25)
  counts1 <- c(20, 30, 30, 20)
  set.seed(1)
  perm <- Ordinal:::PermCounts(counts0, counts1)
  expect_equal(ncol(perm), 2)
  expect_equal(nrow(perm), length(counts0))
  expect_equal(sum(perm[, 1]), sum(counts0))
  expect_equal(sum(perm[, 2]), sum(counts1))
  expect_equal(colnames(perm), c("Arm0", "Arm1"))
})
