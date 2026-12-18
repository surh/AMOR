tab <- tibble::tibble(taxon_id = c("t1", "t2", "t3"),
                      s1 = c(1, 3, 0), s2 = c(10, 5, 5), s3 = c(0, 0, 4))
map <- tibble::tibble(sample_id = c("s1", "s2", "s3"),
                      dna = c(2, 5, 4), group = c("A", "B", "A"))
tax <- tibble::tibble(taxon_id = tab$taxon_id,
                      Taxonomy = c("k;a", "k;b", "k;c"))
Dat <- create_dataset(tab, map, tax)

test_that("default gives relative frequencies", {
  res <- normalize(Dat)
  expect_s3_class(res, "Dataset")
  expect_s3_class(res$Tab, "tbl_df")
  expect_equal(res$Tab$s1, c(0.25, 0.75, 0))
  expect_equal(res$Tab$s2, c(0.5, 0.25, 0.25))
  expect_equal(unname(colSums(res$Tab[, -1])), c(1, 1, 1))
  expect_identical(samples(res), samples(Dat))
  expect_identical(taxa(res), taxa(Dat))
  expect_identical(res$Map, Dat$Map)
  expect_identical(res$Tax, Dat$Tax)
})

test_that("scale multiplies the normalized values", {
  res <- normalize(Dat, scale = 100)
  expect_equal(unname(colSums(res$Tab[, -1])), c(100, 100, 100))
  expect_equal(res$Tab$s1, c(25, 75, 0))
})

test_that("a Map variable is used without multiplying by 100", {
  res <- normalize(Dat, norm = "dna")
  expect_equal(res$Tab$s1, c(0.5, 1.5, 0))
  expect_equal(res$Tab$s2, c(2, 1, 1))
  expect_equal(res$Tab$s3, c(0, 0, 1))
  # Same when the metadata was given as Meta
  res_meta <- normalize(create_dataset(tab, Meta = map, Tax = tax),
                        norm = "dna")
  expect_identical(res_meta, res)
  # Same as passing the values directly
  expect_identical(normalize(Dat, norm = map$dna), res)
  expect_equal(normalize(Dat, norm = "dna", scale = 10)$Tab$s1,
               c(5, 15, 0))
})

test_that("works without Map or Tax when normalizing by totals", {
  res <- normalize(create_dataset(tab))
  expect_null(res$Map)
  expect_null(res$Tax)
  expect_equal(unname(colSums(res$Tab[, -1])), c(1, 1, 1))
})

test_that("invalid inputs are rejected", {
  expect_error(normalize(tab), "class Dataset")
  expect_error(normalize(create_dataset(tab), norm = "dna"),
               "requires a Dataset with Map")
  expect_error(normalize(Dat, norm = "weight"), "not found in Map")
  expect_error(normalize(Dat, norm = "group"), "must be numeric")
  expect_error(normalize(Dat, norm = c(1, 2)), "number of samples \\(3\\)")
  expect_error(normalize(Dat, norm = list(1, 2, 3)), "norm must be")
  expect_error(normalize(Dat, scale = 0), "scale must be")
  expect_error(normalize(Dat, scale = c(1, 2)), "scale must be")

  # Zero totals
  Dat0 <- create_dataset(tibble::tibble(taxon_id = c("t1", "t2"),
                                        s1 = c(1, 2), s2 = c(0, 0)))
  expect_error(normalize(Dat0), "Offending samples: s2. Remove samples")
  expect_no_error(normalize(clean(Dat0, verbose = FALSE)))

  # Zero or NA in the Map variable or vector
  map0 <- map
  map0$dna <- c(2, 0, NA)
  expect_error(normalize(create_dataset(tab, map0), norm = "dna"),
               "Offending samples: s2, s3")
  expect_error(normalize(Dat, norm = c(1, -1, 1)), "Offending samples: s2")
})
