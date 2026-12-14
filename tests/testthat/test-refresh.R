test_that("one category gives only ties", {
  set.seed(13)
  counts <- PermCounts(c(4, 5, 6), c(9, 2, 4))
  expect_equal(rowSums(counts), c(13, 7, 10))
  expect_equal(unname(ProbIndexDiffCI(4, 6, B = 10)), rep(0, 5))
  expect_equal(unname(ProbIndexDiffP(4, 6, B = 10)["P"]), 1)
  expect_equal(ProbIndex(c(1, 2, 3), c(2, 2, 2)), 8/18)
})
