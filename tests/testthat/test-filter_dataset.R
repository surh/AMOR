# s4 has few reads. t2 is measurable (>= 10 reads in >= 2 samples) only if
# s4 is kept, so the order of the filters matters.
tab <- tibble::tibble(taxon_id = c("t1", "t2", "t3"),
                      s1 = c(50, 10, 0), s2 = c(50, 0, 0),
                      s3 = c(50, 0, 0), s4 = c(0, 10, 0))
map <- tibble::tibble(sample_id = paste0("s", 1:4), group = c("A", "A", "B", "B"))
tax <- tibble::tibble(taxon_id = tab$taxon_id, Taxonomy = c("k;a", "k;b", "k;c"))
Dat <- create_dataset(tab, map, tax)

test_that("samples are filtered before taxa", {
  res <- filter_dataset(Dat, min_counts = 20, min_reads_otu = 10,
                        min_samples_otu = 2)
  expect_identical(samples(res), c("s1", "s2", "s3"))
  expect_identical(taxa(res), "t1")
  expect_identical(res$Map$sample_id, samples(res))
  expect_identical(res$Tax$taxon_id, taxa(res))
})

test_that("each filter can be used alone", {
  res <- filter_dataset(Dat, filter_taxa = FALSE, min_counts = 20)
  expect_identical(samples(res), c("s1", "s2", "s3"))
  # t2 and t3 are kept... until clean removes the now empty ones
  expect_identical(taxa(res), c("t1", "t2"))
  res <- filter_dataset(Dat, filter_taxa = FALSE, min_counts = 20,
                        clean = FALSE)
  expect_identical(taxa(res), c("t1", "t2", "t3"))

  res <- filter_dataset(Dat, filter_samples = FALSE, min_reads_otu = 10,
                        min_samples_otu = 2, clean = FALSE)
  expect_identical(taxa(res), c("t1", "t2"))
  expect_identical(samples(res), samples(Dat))
})

test_that("clean removes samples left empty", {
  # s3 only has reads of t2, which is not measurable
  tab2 <- tibble::tibble(taxon_id = c("t1", "t2"),
                         s1 = c(50, 0), s2 = c(50, 0), s3 = c(0, 3))
  Dat2 <- create_dataset(tab2, map[1:3, ])
  res <- filter_dataset(Dat2, filter_samples = FALSE, min_reads_otu = 10,
                        min_samples_otu = 1)
  expect_identical(taxa(res), "t1")
  expect_identical(samples(res), c("s1", "s2"))
  expect_identical(res$Map$sample_id, c("s1", "s2"))
  res <- filter_dataset(Dat2, filter_samples = FALSE, min_reads_otu = 10,
                        min_samples_otu = 1, clean = FALSE)
  expect_identical(samples(res), c("s1", "s2", "s3"))
  # Same with AbsProp: >= 20 reads in total, present in >= half the samples
  res <- filter_dataset(Dat2, filter_samples = FALSE, min_reads_otu = 20,
                        min_samples_otu = 0.5, method = "AbsProp")
  expect_identical(samples(res), c("s1", "s2"))
})

test_that("the result matches the find_* functions", {
  data("Rhizo", "Rhizo.map", "Rhizo.tax", package = "AMOR",
       envir = environment())
  Rh <- create_dataset(Rhizo, Rhizo.map, Rhizo.tax)
  res <- filter_dataset(Rh, min_counts = 400, clean = FALSE)
  good <- find_good_samples(Rh, min_counts = 400)
  expect_identical(samples(res), names(good)[good])
  Rh2 <- create_dataset(Rhizo[, c("taxon_id", names(good)[good])],
                        Rhizo.map[good, ], Rhizo.tax)
  meas <- find_measurable_taxa(Rh2)
  expect_identical(taxa(res), names(meas)[meas])
})

test_that("verbose reports each step", {
  expect_output(filter_dataset(Dat, min_counts = 20, min_reads_otu = 10,
                               min_samples_otu = 2, verbose = TRUE),
                "1 samples removed by find_good_samples")
})

test_that("errors when nothing passes or input is wrong", {
  expect_error(filter_dataset(Dat, min_counts = 1000), "no sample")
  expect_error(filter_dataset(Dat, min_reads_otu = 1000), "no taxon")
  expect_error(filter_dataset(Dat, method = "other"), "should be one")
  expect_error(filter_dataset(tab), "Dataset")
})
