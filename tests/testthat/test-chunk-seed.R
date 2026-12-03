test_that("chunk seeds are deterministic, distinct per chunk and change with the master seed", {
  s1 <- cascadecore:::.chunk_seed(1L, "BelgiumReg|CP")
  expect_identical(s1, cascadecore:::.chunk_seed(1L, "BelgiumReg|CP"))
  expect_false(identical(s1, cascadecore:::.chunk_seed(1L, "BelgiumReg|EA")))
  expect_false(identical(s1, cascadecore:::.chunk_seed(1L, "AustriaReg|CP")))
  expect_false(identical(s1, cascadecore:::.chunk_seed(2L, "BelgiumReg|CP")))
  expect_true(is.integer(s1) && !is.na(s1))
  # the same chunk draws the same numbers whatever ran before it
  set.seed(s1); a <- runif(3)
  set.seed(999); invisible(runif(10)); set.seed(s1); b <- runif(3)
  expect_identical(a, b)
})
