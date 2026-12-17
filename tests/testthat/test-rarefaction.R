tab <- tibble::tibble(taxon_id = c("t1", "t2", "t3", "t4"),
                      s1 = c(0, 5, 1, 4), s2 = c(10, 0, 1, 9),
                      s3 = c(3, 3, 0, 4), s4 = c(8, 1, 1, 0))
map <- tibble::tibble(sample_id = c("s1", "s2", "s3", "s4"),
                      group = c("B", "A", "B", "A"))
tax <- tibble::tibble(taxon_id = c("t1", "t2", "t3", "t4"),
                      Taxonomy = c("a", "b", "c", "d"))
Dat <- create_dataset(tab, map, tax)
m <- .tab_matrix(tab)

# Previous implementation, for comparison
old_rarefaction <- function(x, sample){
  sample <- rep(sample, length = ncol(x))
  nm <- rownames(x)
  for(i in 1:ncol(x)){
    col <- sample(rep(nm, times = x[, i]), sample[i])
    col <- table(col)
    x[, i] <- 0
    x[names(col), i] <- col
  }
  x
}

test_that("each sample is rarefied to the sample size", {
  set.seed(1)
  res <- rarefaction(Dat, sample = 5)
  expect_s3_class(res, "Dataset")
  r <- .tab_matrix(res$Tab)
  expect_equal(unname(colSums(r)), rep(5, 4))
  expect_true(all(r <= m))
  expect_true(all(r == round(r)))
  expect_identical(res$Map, Dat$Map)
  expect_identical(res$Tax, Dat$Tax)
  expect_identical(taxa(res), taxa(Dat))
  expect_identical(samples(res), samples(Dat))
})

test_that("results are reproducible and match the previous version", {
  set.seed(712)
  r1 <- rarefaction(Dat, sample = 6)
  set.seed(712)
  r2 <- rarefaction(Dat, sample = 6)
  expect_identical(r1, r2)
  set.seed(712)
  expect_equal(.tab_matrix(r1$Tab), old_rarefaction(m, 6))
})

test_that("sample can be given per sample, and can be zero", {
  set.seed(3)
  res <- rarefaction(Dat, sample = c(1, 2, 3, 0))
  expect_equal(unname(colSums(.tab_matrix(res$Tab))), c(1, 2, 3, 0))
  # Sample size equal to the total keeps the counts
  res <- rarefaction(Dat, sample = colSums(m))
  expect_equal(.tab_matrix(res$Tab), m)
})

test_that("default method with a tibble or matrix returns a Dataset", {
  set.seed(9)
  res <- rarefaction(Dat, sample = 4)
  set.seed(9)
  expect_identical(rarefaction(tab, sample = 4, Map = map, Tax = tax), res)
  set.seed(9)
  res2 <- rarefaction(m, sample = 4)
  expect_s3_class(res2, "Dataset")
  expect_identical(res2$Tab, res$Tab)
  expect_null(res2$Map)
})

test_that("invalid input gives errors", {
  expect_error(rarefaction(normalize(Dat), sample = 1), "counts")
  expect_error(rarefaction(Dat, sample = -1), "non-negative integers")
  expect_error(rarefaction(Dat, sample = 1.5), "non-negative integers")
  expect_error(rarefaction(Dat, sample = "5"), "non-negative integers")
  expect_error(rarefaction(Dat, sample = c(1, 2)), "one value per sample")
  expect_error(rarefaction(Dat, sample = 11), "3 sample\\(s\\).*s1, s3, s4")
  expect_error(rarefaction(Dat, sample = 11), "filter_dataset")
  m2 <- m
  rownames(m2) <- NULL
  expect_error(rarefaction(m2, sample = 1), "row \\(taxa\\)")
})
