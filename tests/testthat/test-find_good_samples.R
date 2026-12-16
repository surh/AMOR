tab <- tibble::tibble(taxon_id = c("t1", "t2"),
                      s1 = c(5, 5), s2 = c(0, 0), s3 = c(3, 0), s4 = c(9, 1))
mat <- as.matrix(tab[, -1])
rownames(mat) <- tab$taxon_id

test_that("Dataset, Tab tibble and matrix agree", {
  expected <- c(s1 = TRUE, s2 = FALSE, s3 = TRUE, s4 = TRUE)
  expect_identical(find_good_samples(create_dataset(tab)), expected)
  expect_identical(find_good_samples(tab), expected)
  expect_identical(find_good_samples(mat), expected)
})

test_that("min_counts is inclusive", {
  expect_identical(unname(find_good_samples(tab, min_counts = 10)),
                   c(TRUE, FALSE, FALSE, TRUE))
  expect_identical(unname(find_good_samples(tab, min_counts = 0)),
                   rep(TRUE, 4))
  expect_identical(unname(find_good_samples(tab, min_counts = 11)),
                   c(FALSE, FALSE, FALSE, FALSE))
})

test_that("unnamed matrices give unnamed results", {
  expect_identical(find_good_samples(unname(mat), 3),
                   c(TRUE, FALSE, TRUE, TRUE))
})

test_that("invalid inputs are rejected", {
  expect_error(find_good_samples(tab, min_counts = -1), "non-negative")
  expect_error(find_good_samples(tab, min_counts = c(1, 2)), "single")
  expect_error(find_good_samples(matrix(letters[1:4], 2)), "numeric")
})
