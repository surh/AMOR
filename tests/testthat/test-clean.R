tab <- tibble::tibble(taxon_id = c("t1", "t2", "t3"),
                      s1 = c(1, 0, 3), s2 = c(0, 0, 0), s3 = c(4, 0, 0))
map <- tibble::tibble(sample_id = c("s1", "s2", "s3"), group = c("A", "B", "C"))
tax <- tibble::tibble(taxon_id = c("t1", "t2", "t3"),
                      Taxonomy = c("Root;k__A", "Root;k__B", "Root;k__C"))

test_that("empty samples and taxa are removed consistently", {
  Dat <- create_dataset(tab, map, tax)
  expect_output(res <- clean(Dat), "1 samples removed")
  expect_s3_class(res, "Dataset")
  expect_identical(samples(res), c("s1", "s3"))
  expect_identical(taxa(res), c("t1", "t3"))
  expect_identical(res$Map$sample_id, samples(res))
  expect_identical(res$Map$group, c("A", "C"))
  expect_identical(res$Tax$taxon_id, taxa(res))
})

test_that("works without Map and Tax", {
  res <- clean(create_dataset(tab), verbose = FALSE)
  expect_null(res$Map)
  expect_null(res$Tax)
  expect_identical(samples(res), c("s1", "s3"))
})

test_that("clean data is unchanged", {
  Dat <- create_dataset(tab[c(1, 3), c("taxon_id", "s1", "s3")])
  expect_identical(clean(Dat, verbose = FALSE), Dat)
})

test_that("non-Dataset input is rejected", {
  expect_error(clean(tab), "Dataset")
})
