tab <- tibble::tibble(taxon_id = c("t1", "t2", "t3"),
                      s1 = c(0, 5, 1), s2 = c(10, 0, 1),
                      s3 = c(3, 3, 0), s4 = c(8, 1, 1))
map <- tibble::tibble(sample_id = c("s1", "s2", "s3", "s4"),
                      group = c("B", "A", "B", "A"),
                      site = c("x", "x", "x", "x"),
                      ph = c(7.1, 6.5, 6.8, 7.0))
tax <- tibble::tibble(taxon_id = c("t1", "t2", "t3"),
                      Taxonomy = c("k__B;p__X", "k__B;p__Y", "k__B;p__X"))
Dat <- create_dataset(tab, map, tax)

test_that("pooled Tab has FUN of each group", {
  res <- pool_samples(Dat, groups = "group")
  expect_s3_class(res, "Dataset")
  expect_identical(samples(res), c("A", "B"))
  expect_identical(taxa(res), taxa(Dat))
  expect_equal(res$Tab$A, c(18, 1, 2))
  expect_equal(res$Tab$B, c(3, 8, 1))

  res <- pool_samples(Dat, groups = "group", FUN = mean)
  expect_equal(res$Tab$A, c(9, 0.5, 1))
  res <- pool_samples(Dat, groups = "group", FUN = "max")
  expect_equal(res$Tab$B, c(3, 5, 1))
})

test_that("groups can be a column name, a column number or a vector", {
  res <- pool_samples(Dat, groups = "group")
  expect_identical(pool_samples(Dat, groups = 2), res)
  expect_identical(pool_samples(Dat, groups = map$group), res)
  expect_identical(pool_samples(Dat, groups = factor(map$group)), res)
})

test_that("Map keeps the columns constant within groups and Tax is kept", {
  res <- pool_samples(Dat, groups = "group")
  expect_identical(colnames(res$Map), c("sample_id", "group", "site"))
  expect_identical(res$Map$group, c("A", "B"))
  expect_identical(res$Map$site, c("x", "x"))
  expect_identical(res$Tax, Dat$Tax)

  # Without Map, Map stays NULL
  res <- pool_samples(create_dataset(tab), groups = map$group)
  expect_null(res$Map)
})

test_that("a single group and factor level order", {
  res <- pool_samples(Dat, groups = rep("all", 4))
  expect_identical(samples(res), "all")
  expect_equal(res$Tab$all, c(21, 9, 3))
  expect_identical(res$Map$site, "x")

  res <- pool_samples(Dat, groups = factor(map$group, levels = c("B", "A")))
  expect_identical(samples(res), c("B", "A"))
  expect_identical(res$Map$sample_id, c("B", "A"))
})

test_that("default method with a tibble or matrix returns the same Dataset", {
  res <- pool_samples(Dat, groups = "group")
  expect_identical(pool_samples(tab, groups = "group", Map = map,
                                Tax = tax), res)
  mat <- .tab_matrix(tab)
  expect_identical(pool_samples(mat, groups = "group", Map = map,
                                Tax = tax), res)
  res2 <- pool_samples(mat, groups = map$group)
  expect_s3_class(res2, "Dataset")
  expect_identical(res2$Tab, res$Tab)
})

test_that("return.dataset is ignored with a warning", {
  expect_warning(res <- pool_samples(Dat, groups = "group",
                                     return.dataset = TRUE),
                 "always returns a Dataset")
  expect_identical(res, pool_samples(Dat, groups = "group"))
})

test_that("invalid groups give errors", {
  expect_error(pool_samples(Dat, groups = c("A", "B")), "does not match")
  expect_error(pool_samples(Dat, groups = c("A", NA, "B", "A")),
               "missing values")
  expect_error(pool_samples(Dat, groups = "nope"), "not found in Map")
  expect_error(pool_samples(Dat, groups = 9), "out of range")
  expect_error(pool_samples(tab, groups = "group"), "has no Map")
  mat <- .tab_matrix(tab)
  colnames(mat) <- NULL
  expect_error(pool_samples(mat, groups = map$group), "row \\(taxa\\)")
  expect_error(pool_samples(tab[, -1], groups = map$group), "taxon_id")
})
