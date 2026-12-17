tab <- tibble::tibble(taxon_id = c("t1", "t2", "t3"),
                      s1 = c(1, 0, 3), s2 = c(0, 5, 2), s3 = c(4, 4, 0))
mat <- as.matrix(tab[, -1])
rownames(mat) <- tab$taxon_id

test_that("Dataset, Tab tibble and matrix give the same distances", {
  Dat <- create_dataset(tab)
  d <- beta_diversity(Dat)
  expect_s3_class(d, "dist")
  expect_identical(labels(d), samples(Dat))
  expect_equal(beta_diversity(tab), d)
  expect_equal(beta_diversity(mat), d)
  expect_equal(beta_diversity(t(mat), sample_dim = 1), d)
})

test_that("Bray-Curtis values are correct", {
  d <- as.matrix(beta_diversity(mat))
  # s1 vs s2: |1-0| + |0-5| + |3-2| = 7; total = 4 + 7 = 11
  expect_equal(d["s1", "s2"], 7 / 11)
  expect_equal(unname(diag(d)), c(0, 0, 0))
})

test_that("invalid arguments are rejected", {
  expect_error(beta_diversity(mat, method = "Jaccard"), "Unknown method")
  expect_error(beta_diversity(mat, sample_dim = 3), "Invalid sample_dim")
  expect_error(beta_diversity(tab, sample_dim = 1), "sample_dim must be 2")
  expect_error(beta_diversity(matrix(letters[1:4], 2)), "numeric")
})
