data("Rhizo", "Rhizo.map", "Rhizo.tax", package = "AMOR",
     envir = environment())
Dat <- create_dataset(Rhizo, Rhizo.map, Rhizo.tax)
mat <- .tab_matrix(Rhizo)

test_that("measurable_taxa warns and keeps its old behaviour", {
  expect_warning(res <- measurable_taxa(Dat), "deprecated")
  expect_identical(res, filter_dataset(Dat, filter_samples = FALSE))
  expect_warning(res <- measurable_taxa(Dat = Dat, min_reads_otu = 10,
                                        clean = FALSE), "deprecated")
  expect_identical(res, filter_dataset(Dat, filter_samples = FALSE,
                                       min_reads_otu = 10, clean = FALSE))

  expect_warning(res <- measurable_taxa(Tab = mat), "deprecated")
  expect_identical(res, mat[find_measurable_taxa(mat), , drop = FALSE])
  expect_warning(res <- measurable_taxa(Rhizo), "deprecated")
  expect_identical(res, Rhizo[find_measurable_taxa(Rhizo), ])

  expect_warning(res <- measurable_taxa(Tab = mat, table = FALSE),
                 "deprecated")
  expect_identical(res, find_measurable_taxa(mat))
})

test_that("findGoodOTUs and findGoodSamples warn", {
  expect_warning(res <- findGoodOTUs(Dat, table = FALSE), "deprecated")
  expect_identical(res, find_measurable_taxa(Dat))
  expect_warning(res <- findGoodSamples(mat, 400), "deprecated")
  expect_identical(res, find_good_samples(mat, 400))
})
