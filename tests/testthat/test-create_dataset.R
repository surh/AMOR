tab <- tibble::tibble(taxon_id = c("t1", "t2", "t3"),
                      s1 = c(1, 0, 3), s2 = c(0, 5, 2))
map <- tibble::tibble(sample_id = c("s1", "s2"), group = c("A", "B"))
tax <- tibble::tibble(taxon_id = c("t1", "t2", "t3"),
                      Taxonomy = c("Root;k__A", "Root;k__B", "Root;k__C"))

test_that("valid inputs build a Dataset", {
  Dat <- create_dataset(tab, map, tax)
  expect_s3_class(Dat, "Dataset")
  expect_s3_class(Dat$Tab, "tbl_df")
  expect_s3_class(Dat$Map, "tbl_df")
  expect_s3_class(Dat$Tax, "tbl_df")
  expect_identical(samples(Dat), c("s1", "s2"))
  expect_identical(taxa(Dat), c("t1", "t2", "t3"))
  expect_identical(variables(Dat), "group")

  Dat <- create_dataset(tab)
  expect_null(Dat$Map)
  expect_null(Dat$Tax)
  expect_length(variables(Dat), 0)
})

test_that("example data builds a Dataset", {
  env <- new.env()
  data("Rhizo", "Rhizo.map", "Rhizo.tax", package = "AMOR", envir = env)
  Dat <- create_dataset(env$Rhizo, env$Rhizo.map, env$Rhizo.tax)
  expect_length(samples(Dat), 69)
  expect_length(taxa(Dat), 129)
  expect_output(print(Dat), "129 taxa in 69 samples")
})

test_that("missing abundances are rejected", {
  tab_na <- tibble::tibble(taxon_id = c("a", "b"), S1 = c(NA, 1),
                           S2 = c(1, 1))
  expect_error(create_dataset(tab_na), "missing values \\(NA\\).*S1")
})

test_that("print works with few or no taxa", {
  small <- create_dataset(tibble::tibble(taxon_id = c("a", "b"),
                                         S1 = c(1, 0), S2 = c(0, 3)))
  out <- capture.output(print(small))
  expect_true(any(grepl("Samples: S1,S2$", out)))
  env <- new.env()
  data("Rhizo", package = "AMOR", envir = env)
  expect_no_warning(out0 <- capture.output(print(create_dataset(env$Rhizo[0, ]))))
  expect_true(any(grepl("0 taxa in 69 samples", out0)))
})

test_that("Meta is a synonym of Map stored once", {
  Dat <- create_dataset(tab, Meta = map)
  expect_identical(Dat$Meta, Dat$Map)
  expect_identical(Dat[["Meta"]], Dat$Map)
  expect_named(unclass(Dat), c("Tab", "Map", "Tax"))
  Dat$Meta <- map[, "sample_id"]
  expect_identical(colnames(Dat$Map), "sample_id")
  expect_s3_class(Dat, "Dataset")
  expect_error(create_dataset(tab, Map = map, Meta = map), "only one")
})

test_that("Map and Tax are reordered to match Tab", {
  Dat <- create_dataset(tab, map[2:1, ], tax[c(3, 1, 2), ])
  expect_identical(Dat$Map$sample_id, samples(Dat))
  expect_identical(Dat$Tax$taxon_id, taxa(Dat))
})

test_that("ID columns are moved first and factors become character", {
  Dat <- create_dataset(tab[, c("s1", "taxon_id", "s2")],
                        transform(as.data.frame(map),
                                  sample_id = factor(sample_id)))
  expect_identical(colnames(Dat$Tab)[1], "taxon_id")
  expect_type(Dat$Map$sample_id, "character")
})

test_that("invalid inputs are rejected", {
  expect_error(create_dataset(), "Tab is required")
  expect_error(create_dataset(tab[, c("s1", "s2")]), "taxon_id")
  expect_error(create_dataset(tab[, "taxon_id"]), "at least one sample")
  expect_error(create_dataset(transform(tab, s2 = letters[1:3])),
               "must be numeric")
  expect_error(create_dataset(tab[c(1, 1, 2), ]), "duplicated")
  bad <- tab; bad$taxon_id[2] <- NA
  expect_error(create_dataset(bad), "missing")
  expect_error(create_dataset(tab, map[1, ]), "Missing from Map: s2")
  expect_error(create_dataset(tab, rbind(map, tibble::tibble(sample_id = "s9",
                                                             group = "C"))),
               "Not in Tab: s9")
  expect_error(create_dataset(tab, map[, "group"]), "sample_id")
  expect_error(create_dataset(tab, Tax = tax[1:2, ]), "Missing from Tax: t3")
  expect_error(create_dataset(tab, Map = list(sample_id = "s1")), "tibble")
})

test_that("legacy row-named inputs are converted with a message", {
  m <- as.matrix(tab[, c("s1", "s2")])
  rownames(m) <- tab$taxon_id
  map_df <- data.frame(group = c("A", "B"), row.names = c("s1", "s2"))
  tax_df <- data.frame(Taxonomy = tax$Taxonomy, row.names = tax$taxon_id)

  expect_message(Dat <- create_dataset(m, map_df, tax_df), "row names")
  expect_identical(Dat$Tab, tab)
  expect_identical(Dat$Map, map)
  expect_identical(Dat$Tax, tax)

  expect_error(create_dataset(unname(m)), "without row names")
})
