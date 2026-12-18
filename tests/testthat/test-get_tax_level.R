tax <- tibble::tibble(taxon_id = c("t1", "t2", "t3", "t4"),
                      Taxonomy = c("a;b;c;d", "a;b", "A;B;C", NA))
tab <- tibble::tibble(taxon_id = tax$taxon_id, s1 = 1:4)

test_that("tibble, vector and Dataset inputs give the same result", {
  expected <- c("a;b;c", "unclassified", "A;B;C", "unclassified")
  expect_identical(get_tax_level(tax, level = 3), expected)
  expect_identical(get_tax_level(tax$Taxonomy, level = 3), expected)
  expect_identical(get_tax_level(factor(tax$Taxonomy), level = 3), expected)
  Dat <- create_dataset(tab, Tax = tax)
  expect_identical(get_tax_level(Dat, level = 3), expected)
  expect_identical(get_tax_level(tax, level = 1),
                   c("a", "a", "A", "unclassified"))
})

test_that("custom separator works and is not a regular expression", {
  expect_identical(get_tax_level(c("a|b|c", "x"), level = 2, sepchar = "|"),
                   c("a|b", "unclassified"))
  expect_identical(get_tax_level(c("a.b.c"), level = 2, sepchar = "."),
                   "a.b")
  tab3 <- tibble::tibble(taxon_id = c("t1", "t2"), s1 = c(1, 2))
  tax3 <- tibble::tibble(taxon_id = c("t1", "t2"),
                         Taxonomy = c("k__B|p__X|g__1", "k__B|p__X|g__2"))
  Dat3 <- collapse_by_taxonomy(create_dataset(tab3, Tax = tax3), level = 2,
                               sepchar = "|")
  expect_identical(taxa(Dat3), "k__B|p__X")
})

test_that("invalid inputs are rejected", {
  expect_error(get_tax_level(tax[, "taxon_id"]), "Taxonomy")
  expect_error(get_tax_level(create_dataset(tab)), "no Tax")
  expect_error(get_tax_level(tax, level = 0), "positive integer")
  expect_error(get_tax_level(tax, level = 1.5), "positive integer")
  expect_error(get_tax_level(1:3), "Tax must be")
})
