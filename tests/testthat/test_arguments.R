context("Arguments test")

library(volesti)

test_that("sample_points rejects negative numbers", {
  P = gen_cube(2, 'H')
  expect_error(sample_points(P, n = -1), "number of samples")
  expect_error(sample_points(P, n = 10, random_walk = list("walk" = "CDHR", "walk_length" = -1)), "walk length")
  expect_error(sample_points(P, n = 10, random_walk = list("walk" = "CDHR", "nburns" = -1)), "burn")
  expect_equal(ncol(sample_points(P, n = 10, random_walk = list("walk" = "CDHR", "walk_length" = 1, "nburns" = 0))), 10)
})

test_that("volume rejects a walk length that is not positive", {
  P = gen_cube(2, 'H')
  for (algorithm in c("CB", "CG", "SOB")) {
    expect_error(volume(P, settings = list("algorithm" = algorithm, "walk_length" = -1)), "walk length")
  }
  expect_error(volume(P, settings = list("walk_length" = 0)), "walk length")
})
