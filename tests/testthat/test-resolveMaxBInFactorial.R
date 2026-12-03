test_that("maxBInFactorial: parameter, then meanEcoMaxB, then the saved file, then 5000 with a warning", {
  expect_identical(resolveMaxBInFactorial(7000L, 100L, NULL), 7000L)
  expect_identical(resolveMaxBInFactorial(NA_integer_, 13998L, NULL), 13998L)

  dir <- withr::local_tempdir()
  tablePath <- file.path(dir, "speciesTableFactorial_abc123.df")
  expect_warning(res <- resolveMaxBInFactorial(NA_integer_, NULL, tablePath), "5000")
  expect_identical(res, 5000L)

  saveRDS(13998L, file.path(dir, "maxBFactorial_abc123.rds"))
  expect_identical(resolveMaxBInFactorial(NA_integer_, NULL, tablePath), 13998L)

  ## a table not named speciesTableFactorial_<digest>: there is no saved file to look for
  otherPath <- file.path(dir, "speciesTableFactorial.feather")
  writeLines("not an rds file", otherPath)
  expect_warning(res <- resolveMaxBInFactorial(NA_integer_, NULL, otherPath), "5000")
  expect_identical(res, 5000L)
})
