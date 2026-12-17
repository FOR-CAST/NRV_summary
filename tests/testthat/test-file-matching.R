## InitMulti() finds each replicate's saved files by the year and replicate in the path's own fields.
## Unanchored greps matched a year such as "0" or "2820", or a replicate such as "rep1", anywhere in
## the path, so a folder name could select (or drop) files of other years and replicates.

test_that(".inYears ignores digits in folder names", {
  inYears <- moduleFn(".inYears", new.env())
  f <- "o_2820/rep01/vegTypeMap_year0700.tif"
  expect_false(inYears(f, 2820))
  expect_true(inYears(f, 700))
  expect_true(inYears(f, c(0, 700)))
  expect_false(inYears("o/cohortData.qs2", 0))
})

test_that(".inReps matches whole path components only", {
  inReps <- moduleFn(".inReps", new.env())
  f <- c("o/rep01/a.tif", "o/rep10/a.tif", "o/rep1/a.tif")
  expect_equal(inReps(f, "rep01"), c(TRUE, FALSE, FALSE))
  expect_false(inReps("o/rep10/a.tif", "rep1"))
  expect_equal(inReps(f, c("rep01", "rep10")), c(TRUE, TRUE, FALSE))
})

test_that("aux.xml sidecars carry no year", {
  fileYear <- nrvtools::file_year
  inYears <- moduleFn(".inYears", new.env())
  f <- "o/rep01/pixelGroupMap_year0700.tif.aux.xml"
  expect_true(is.na(fileYear(f)))
  expect_false(inYears(f, 700))
})

test_that("file_year reads a cohort part file's year from its own folder only", {
  ## the parquet cohorts are `<rep>/cohortData/year=<YYYY>/part-0.parquet`: the year is the folder's
  fileYear <- nrvtools::file_year
  inYears <- moduleFn(".inYears", new.env())
  expect_identical(fileYear("run_2820/rep01/cohortData/year=0700/part-0.parquet"), 700L)
  expect_true(inYears("run_2820/rep01/cohortData/year=0700/part-0.parquet", 700))
  f <- c("run_2820/rep01/x.parquet", "o/year=0700/rep01/part-0.parquet", "o/rep01/cohortData/year=07x0/part-0.parquet",
         "o/rep01/cohortData/year=0700/part-1.parquet", "o/rep01/cohortData/xyear=0700/part-0.parquet",
         "o/year=0700/part-0.parquet/x.tif")
  expect_identical(fileYear(f), rep(NA_integer_, length(f)))
})
