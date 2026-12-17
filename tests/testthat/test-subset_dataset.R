tab <- tibble::tibble(taxon_id = paste0("t", 1:4),
                      s1 = c(1, 0, 0, 2), s2 = c(1, 1, 0, 0),
                      s3 = c(0, 0, 0, 3), s4 = c(2, 0, 4, 0))
map <- tibble::tibble(sample_id = paste0("s", 1:4),
                      site = factor(c("A", "A", "B", "C")),
                      depth = c(1, 5, NA, 10))
tax <- tibble::tibble(taxon_id = paste0("t", 1:4),
                      Taxonomy = c("k__B;p__X", "k__B;p__Y", "k__B;p__X",
                                   "k__A;p__Z"),
                      genus = factor(c("g1", "g2", "g1", "g3")))
Dat <- create_dataset(tab, map, tax)

test_that("samples are selected by conditions on Map", {
  res <- subset_dataset(Dat, samples = site == "A")
  expect_s3_class(res, "Dataset")
  expect_identical(samples(res), c("s1", "s2"))
  expect_identical(res$Map$sample_id, c("s1", "s2"))
  expect_identical(taxa(res), taxa(Dat))
  expect_identical(res$Tax, Dat$Tax)
  expect_equal(res$Tab$s2, c(1, 1, 0, 0))

  # NA counts as FALSE
  res <- subset_dataset(Dat, samples = depth > 2)
  expect_identical(samples(res), c("s2", "s4"))
})

test_that("taxa are selected by conditions on Tax", {
  res <- subset_dataset(Dat, taxa = grepl("p__X", Taxonomy))
  expect_identical(taxa(res), c("t1", "t3"))
  expect_identical(res$Tax$taxon_id, c("t1", "t3"))
  expect_identical(samples(res), samples(Dat))
  expect_identical(res$Map, Dat$Map)
})

test_that("samples and taxa can be selected at once", {
  res <- subset_dataset(Dat, samples = site != "C", taxa = genus == "g1")
  expect_identical(samples(res), c("s1", "s2", "s3"))
  expect_identical(taxa(res), c("t1", "t3"))
  expect_equal(.tab_matrix(res$Tab),
               .tab_matrix(tab)[c("t1", "t3"), c("s1", "s2", "s3")])
})

test_that("inverted conditions remove, and IDs can be used", {
  res <- subset_dataset(Dat, samples = !(site == "A"))
  expect_identical(samples(res), c("s3", "s4"))
  bad <- c("s1", "s4")
  expect_identical(samples(subset_dataset(Dat, samples = !sample_id %in% bad)),
                   c("s2", "s3"))
  expect_identical(taxa(subset_dataset(Dat, taxa = !taxon_id %in% "t2")),
                   c("t1", "t3", "t4"))
  # Character vectors are IDs to keep
  expect_identical(samples(subset_dataset(Dat, samples = c("s4", "s2"))),
                   c("s2", "s4"))
  # IDs work without Map and Tax
  Dat0 <- create_dataset(tab)
  res <- subset_dataset(Dat0, samples = sample_id != "s1",
                        taxa = taxon_id %in% c("t1", "t4"))
  expect_identical(samples(res), c("s2", "s3", "s4"))
  expect_identical(taxa(res), c("t1", "t4"))
})

test_that("objects come from the calling environment", {
  f <- function(min_depth){
    subset_dataset(Dat, samples = depth >= min_depth)
  }
  expect_identical(samples(f(5)), c("s2", "s4"))
  keep <- c(TRUE, FALSE, TRUE, FALSE)
  expect_identical(samples(subset_dataset(Dat, samples = keep)),
                   c("s1", "s3"))
  expect_identical(taxa(subset_dataset(Dat, taxa = TRUE)), taxa(Dat))
  res <- subset_dataset(Dat, taxa = find_measurable_taxa(Dat,
                                                         min_reads_otu = 3,
                                                         min_samples_otu = 1))
  expect_identical(taxa(res), c("t3", "t4"))
})

test_that("drop and clean", {
  res <- subset_dataset(Dat, samples = site == "A", taxa = genus != "g2")
  expect_identical(levels(res$Map$site), c("A", "B", "C"))
  res <- subset_dataset(Dat, samples = site == "A", taxa = genus != "g2",
                        drop = TRUE)
  expect_identical(levels(res$Map$site), "A")
  expect_identical(levels(res$Tax$genus), c("g1", "g3"))

  # t3 has no counts in s1 and s2
  res <- subset_dataset(Dat, samples = site == "A", clean = TRUE)
  expect_identical(taxa(res), c("t1", "t2", "t4"))
  expect_identical(samples(res), c("s1", "s2"))
})

test_that("default method builds a Dataset from tables", {
  res <- subset_dataset(Dat, samples = site == "A", taxa = genus == "g1")
  expect_identical(subset_dataset(tab, samples = site == "A",
                                  taxa = genus == "g1", Map = map,
                                  Tax = tax), res)
  expect_identical(subset_dataset(.tab_matrix(tab), samples = site == "A",
                                  taxa = genus == "g1", Map = map,
                                  Tax = tax), res)
  res <- subset_dataset(tab, samples = c("s1", "s2"))
  expect_s3_class(res, "Dataset")
  expect_identical(samples(res), c("s1", "s2"))
})

test_that("base subset() calls the Dataset method", {
  res <- subset_dataset(Dat, samples = site == "A")
  expect_identical(subset(Dat, site == "A"), res)
  expect_identical(subset(Dat, subset = site == "A"), res)
  expect_identical(subset(Dat, samples = site == "A", taxa = genus == "g1"),
                   subset_dataset(Dat, samples = site == "A",
                                  taxa = genus == "g1"))
  expect_identical(subset(Dat, site == "A", drop = TRUE, clean = TRUE),
                   subset_dataset(Dat, samples = site == "A", drop = TRUE,
                                  clean = TRUE))
  expect_error(subset(Dat, site == "A", subset = site == "B"), "only one")
})

test_that("invalid conditions give errors", {
  expect_error(subset_dataset(Dat, samples = depth), "logical vector")
  expect_error(subset_dataset(Dat, samples = c(TRUE, FALSE)),
               "gives 2 values, but there are 4 samples")
  expect_error(subset_dataset(Dat, samples = c("s1", "s9")),
               "samples not in the Dataset: s9")
  expect_error(subset_dataset(Dat, taxa = "t9"), "taxa not in the Dataset")
  expect_error(subset_dataset(Dat, samples = nope == 1), "nope")
  expect_error(subset_dataset(Dat, samples = site == "Z"), "no samples")
  expect_error(subset_dataset(Dat, taxa = genus == "g9"), "no taxa")
  m <- .tab_matrix(tab)
  rownames(m) <- NULL
  expect_error(subset_dataset(m, samples = "s1"), "row \\(taxa\\)")
})

test_that("remove_samples and remove_taxons are deprecated aliases", {
  expect_warning(res <- remove_samples(Dat, c("s1", "s3")), "deprecated")
  expect_identical(res, subset_dataset(Dat, samples = !sample_id %in%
                                         c("s1", "s3"), drop = TRUE))
  expect_warning(res <- remove_samples(Dat, "s4", droplevels = FALSE))
  expect_identical(levels(res$Map$site), c("A", "B", "C"))
  expect_warning(res <- remove_taxons(Dat, c("t2", "t4")), "subset_dataset")
  expect_identical(res, subset_dataset(Dat, taxa = c("t1", "t3")))

  expect_warning(expect_error(remove_samples(Dat, "s9"), "not in the"))
  expect_warning(expect_error(remove_taxons(Dat, 1), "character"))
  expect_warning(expect_error(remove_taxons(tab, "t1"), "Dataset"))
})
