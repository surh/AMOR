# 4 samples; t1 abundant everywhere, t2 abundant in 2 samples,
# t3 many reads in one sample, t4 low everywhere
tab <- tibble::tibble(taxon_id = c("t1", "t2", "t3", "t4"),
                      s1 = c(30, 30, 100, 1), s2 = c(30, 30, 0, 1),
                      s3 = c(30, 0, 0, 1), s4 = c(30, 0, 0, 0))
mat <- as.matrix(tab[, -1])
rownames(mat) <- tab$taxon_id

test_that("absolute method", {
  expect_identical(find_measurable_taxa(tab, min_reads_otu = 25,
                                        min_samples_otu = 2),
                   c(t1 = TRUE, t2 = TRUE, t3 = FALSE, t4 = FALSE))
  expect_identical(unname(find_measurable_taxa(tab, 25, 3)),
                   c(TRUE, FALSE, FALSE, FALSE))
  expect_identical(unname(find_measurable_taxa(tab, 1, 3)),
                   c(TRUE, FALSE, FALSE, TRUE))
})

test_that("AbsProp method", {
  # >= 60 reads in total and present in >= half of the samples
  expect_identical(find_measurable_taxa(tab, min_reads_otu = 60,
                                        min_samples_otu = 0.5,
                                        method = "AbsProp"),
                   c(t1 = TRUE, t2 = TRUE, t3 = FALSE, t4 = FALSE))
  expect_identical(unname(find_measurable_taxa(tab, 3, 0.75, "AbsProp")),
                   c(TRUE, FALSE, FALSE, TRUE))
})

test_that("Dataset, Tab tibble and matrix agree", {
  Dat <- create_dataset(tab)
  for(method in c("absolute", "AbsProp")){
    m <- if(method == "absolute") 2 else 0.5
    ref <- find_measurable_taxa(Dat, 25, m, method = method)
    expect_identical(find_measurable_taxa(tab, 25, m, method = method), ref)
    expect_identical(find_measurable_taxa(mat, 25, m, method = method), ref)
  }
})

test_that("the result can be all FALSE", {
  expect_false(any(find_measurable_taxa(tab, 1000, 1)))
})

test_that("defaults are 25 reads in 5 samples", {
  data("Rhizo", package = "AMOR", envir = environment())
  m <- .tab_matrix(Rhizo)
  expect_identical(find_measurable_taxa(Rhizo),
                   rowSums(m >= 25) >= 5)
})

test_that("invalid inputs are rejected", {
  expect_error(find_measurable_taxa(tab, method = "relative"), "should be one")
  expect_error(find_measurable_taxa(tab, 25, 2, method = "AbsProp"),
               "range \\[0,1\\]")
  expect_error(find_measurable_taxa(tab, min_reads_otu = -1), "non-negative")
  expect_error(find_measurable_taxa(tab, min_samples_otu = NA), "non-negative")
  expect_error(find_measurable_taxa(matrix(letters[1:4], 2)), "numeric")
})
