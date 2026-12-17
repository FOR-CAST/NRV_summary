## The annual landscape series that the `autocorr` event reads: the recorder and the series' labels. Ported from the
## PE fork (PE#14, PE#16); the checks are opt-in here (`recordAnnualSeries`, the `autocorr` event). The autocorrelation
## itself is nrvtools::autocorr_summary()'s, tested in nrvtools; the event is tested in test-annual-series.R.

## the module functions under test, looked up when called (see moduleFn())
.annualSeriesRow <- function(...) nrvtools::annual_series_row(...)
.bindAnnualRows <- function(...) moduleFn(".bindAnnualRows", new.env())(...)
.annualSeriesLabel <- function(...) moduleFn(".annualSeriesLabel", new.env())(...)

test_that("a merged species code is labelled with all of its names", {
  sppEquiv <- data.frame(LandR = c("Pice_mar", "Pice_gla", "Pice_gla", "Betu_pap"),
                         EN_generic_full = c("Black spruce", "White spruce", "Engelmann spruce", "Paper birch"))
  expect_identical(.annualSeriesLabel(c("lead_Pice_gla", "lead_Betu_pap"), sppEquiv),
                   c("Leading: White spruce / Engelmann spruce", "Leading: Paper birch"))
  ## the same name twice is said once
  dup <- data.frame(LandR = c("Pice_gla", "Pice_gla"), EN_generic_full = c("Spruce", "Spruce"))
  expect_identical(.annualSeriesLabel("lead_Pice_gla", dup), "Leading: Spruce")
})

test_that("the annual recorder returns one row per call, equal to the same scalars from the maps", {
  ## 4 x 4 pixels of 100 m; pixel group 3 has no cohorts (not forest)
  pgm <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 400, ymin = 0, ymax = 400, vals = rep(c(1, 2, 3, 1), 4))
  names(pgm) <- "pixelGroup"
  cd <- data.table::data.table(pixelGroup = c(1L, 1L, 2L, 2L), speciesCode = c("Pice_mar", "Betu_pap", "Betu_pap", "Pice_mar"),
                               age = c(30L, 60L, 150L, 160L), B = c(1000L, 500L, 2000L, 100L))
  sppEquiv <- data.table::data.table(LandR = c("Pice_mar", "Betu_pap"), Type = c("Conifer", "Deciduous"),
                                     EN_generic_full = c("Black spruce", "Paper birch"))
  cuts <- c(0L, 40L, 80L, 120L)
  row <- function(t) .annualSeriesRow(t, cd, tabulate(terra::values(pgm, mat = FALSE)), 1, cuts, 0.8, 2L, sppEquiv, "LandR")
  rows <- lapply(c(5, 6), row)
  expect_identical(nrow(rows[[1]]), 1L)
  expect_identical(rows[[1]]$time, 5)
  expect_identical(nrow(.bindAnnualRows(rows)), 2L)

  ## the same scalars from the maps map_generators makes
  sam <- LandR::standAgeMapGenerator(cd, pgm, weight = "biomass", doAssertion = FALSE)
  vtm <- LandR::vegTypeMapGenerator(cd, pgm, 0.8, mixedType = 2L, sppEquiv = sppEquiv, sppEquivCol = "LandR",
                                    colors = c(Pice_mar = "black", Betu_pap = "white", Mixed = "grey"), doAssertion = FALSE)
  age <- terra::values(sam, mat = FALSE)
  forest <- !is.na(age)
  lv <- terra::levels(vtm)[[1L]]
  lead <- tabulate(match(terra::values(vtm, mat = FALSE)[forest], lv[[1L]]), nbins = nrow(lv)) / sum(forest)
  expected <- c(propYoung = mean(age[forest] < 40), propOld = mean(age[forest] >= 120), meanStandAge = mean(age[forest]),
                setNames(lead, paste0("lead_", lv[[2L]])))
  got <- unlist(rows[[1]][setdiff(names(expected), "totalBiomassTg")])
  expect_equal(got[order(names(got))], expected[order(names(expected))])
  ## biomass: 8 pixels of group 1 (1500 g/m2) and 4 of group 2 (2100 g/m2), 1 ha each
  expect_equal(rows[[1]]$totalBiomassTg, (8 * 1500 + 4 * 2100) * 0.01 / 1e6)
})

test_that("series have full names, a species by its full name, one label per series", {
  sppEquiv <- data.frame(LandR = c("Pice_mar", "Betu_pap"), EN_generic_full = c("Black spruce", "Paper birch"))
  series <- c("propYoung", "lead_Pice_mar", "lead_Betu_pap", "lead_Mixed", "meanStandAge")
  expect_identical(.annualSeriesLabel(series, sppEquiv),
                   c("Proportion of forest young", "Leading: Black spruce", "Leading: Paper birch",
                     "Leading: Mixed", "Mean stand age"))
  expect_identical(.annualSeriesLabel(series[1:2]), c("Proportion of forest young", "Leading: Pice_mar"))
})

test_that("lead_ labels fall back to the species code without EN_generic_full", {
  noFull <- data.frame(LandR = c("Pice_mar", "Betu_pap"), Type = c("Conifer", "Deciduous"))
  series <- c("propYoung", "lead_Pice_mar", "lead_Mixed")
  expect_identical(.annualSeriesLabel(series, noFull),
                   c("Proportion of forest young", "Leading: Pice_mar", "Leading: Mixed"))
})
