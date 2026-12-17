tab <- tibble::tibble(taxon_id = c("t1", "t2", "t3", "t4"),
                      s1 = c(1, 2, 3, 4), s2 = c(0, 5, 0, 1))
map <- tibble::tibble(sample_id = c("s1", "s2"), group = c("A", "B"))
tax <- tibble::tibble(taxon_id = tab$taxon_id,
                      Taxonomy = c("k;p1;c1", "k;p1;c2", "k;p2;c3", "k"),
                      Phylum = c("p1", "p1", "p2", NA),
                      Kingdom = c("k", "k", "k", "k"))
Dat <- create_dataset(tab, map, tax)

test_that("collapsing by level returns a consistent Dataset", {
  res <- collapse_by_taxonomy(Dat = Dat, level = 2)
  expect_s3_class(res, "Dataset")
  expect_identical(taxa(res), c("k;p1", "k;p2", "unclassified"))
  expect_identical(res$Tax$Taxonomy, res$Tax$taxon_id)
  expect_identical(res$Tax$Kingdom, c("k", "k", "k"))
  # Phylum varies within the 'unclassified' group? No: it is NA there,
  # and constant in the others, so it is kept
  expect_identical(res$Tax$Phylum, c("p1", "p2", NA))
  expect_identical(res$Map, Dat$Map)
  expect_equal(res$Tab$s1, c(3, 3, 4))
  # Totals per sample are preserved
  expect_equal(colSums(res$Tab[, -1]), colSums(tab[, -1]))
})

test_that("non-constant Tax columns are dropped", {
  res <- collapse_by_taxonomy(Dat = Dat, Group = "Kingdom")
  expect_identical(taxa(res), "k")
  expect_identical(colnames(res$Tax), c("taxon_id", "Kingdom"))
  expect_equal(res$Tab$s2, 6)
})

test_that("Group can be a column number or a vector", {
  by_name <- collapse_by_taxonomy(Dat = Dat, Group = "Kingdom")
  by_num <- collapse_by_taxonomy(Dat = Dat, Group = 4)
  expect_identical(by_name, by_num)

  res <- collapse_by_taxonomy(Dat = create_dataset(tab, map),
                              Group = c("x", "y", "x", "y"))
  expect_identical(taxa(res), c("x", "y"))
  expect_null(res$Tax)
  expect_equal(res$Tab$s1, c(4, 6))
})

test_that("the default method returns the input class", {
  ref <- collapse_by_taxonomy(Dat = Dat, level = 2)$Tab

  res <- collapse_by_taxonomy(tab, tax, level = 2)
  expect_s3_class(res, "tbl_df")
  expect_identical(res, ref)

  mat <- as.matrix(tab[, -1])
  rownames(mat) <- tab$taxon_id
  res <- collapse_by_taxonomy(mat, tax, level = 2)
  expect_true(is.matrix(res))
  expect_equal(res, .tab_matrix(ref))
})

test_that("invalid inputs are rejected", {
  expect_error(collapse_by_taxonomy(tab, tax[1:3, ]), "Missing from Tax: t4")
  expect_error(collapse_by_taxonomy(Dat = Dat, Group = "Phylum"),
               "missing values")
  expect_error(collapse_by_taxonomy(Dat = Dat, Group = "Order"), "not found")
  expect_error(collapse_by_taxonomy(Dat = Dat, Group = 9), "out of range")
  expect_error(collapse_by_taxonomy(Dat = Dat, Group = c("a", "b")),
               "length of groups")
  expect_error(collapse_by_taxonomy(Dat = create_dataset(tab)),
               "requires a Dataset with Tax")
  expect_error(collapse_by_taxonomy(unname(as.matrix(tab[, -1])), tax),
               "row \\(taxa\\) and column")
})
