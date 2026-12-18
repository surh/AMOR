tab <- tibble::tibble(taxon_id = c("001", "OTU_2", "OTU 3"),
                      S1 = c(0, 5, 1), `2` = c(100000, 0, 1),
                      S3 = c(3, 3, 0))
map <- tibble::tibble(sample_id = c("S1", "2", "S3"),
                      group = c("A", "B", "A"),
                      ph = c(7.1, 6.55, NA),
                      code = c("01", "02", "03"),
                      ok = c(TRUE, FALSE, TRUE))
tax <- tibble::tibble(taxon_id = c("001", "OTU_2", "OTU 3"),
                      Taxonomy = c("k__B;p__X", "k__B;p__Y", NA),
                      Confidence = c(0.99, 0.8, 0.5))
Dat <- create_dataset(tab, map, tax)

write_lines <- function(lines, ext = ".tsv"){
  f <- withr::local_tempfile(fileext = ext, .local_envir = parent.frame())
  writeLines(lines, f)
  f
}

test_that("round trips return the same Dataset in every format", {
  for(format in c("qiime", "tsv", "csv")){
    f <- withr::local_tempfile(fileext = paste0(".", format))
    tf <- withr::local_tempfile(fileext = paste0(".", format))
    mf <- withr::local_tempfile(fileext = paste0(".", format))
    write_dataset(Dat, f, format = format, tax_file = tf, map_file = mf)
    res <- read_dataset(f, format = format, tax_file = tf, map_file = mf)
    expect_identical(res, Dat, info = format)
  }
})

test_that("taxonomy can be written as a column of the table", {
  for(format in c("qiime", "tsv", "csv")){
    f <- withr::local_tempfile()
    write_dataset(Dat, f, format = format, taxonomy = TRUE)
    res <- read_dataset(f, format = format)
    expect_identical(res$Tab, Dat$Tab, info = format)
    expect_identical(res$Tax, Dat$Tax[, c("taxon_id", "Taxonomy")],
                     info = format)
  }
  # Without a taxonomy column there is no Tax
  f <- withr::local_tempfile()
  write_dataset(Dat, f)
  expect_null(read_dataset(f)$Tax)
})

test_that("qiime files have the BIOM text header", {
  f <- withr::local_tempfile()
  write_dataset(Dat, f)
  lines <- readLines(f)
  expect_identical(lines[1], "# Constructed from biom file")
  expect_identical(lines[2], "#OTU ID\tS1\t2\tS3")
  expect_identical(lines[3], "001\t0\t100000\t3")

  tf <- withr::local_tempfile()
  mf <- withr::local_tempfile()
  write_dataset(Dat, f, tax_file = tf, map_file = mf)
  expect_identical(readLines(tf)[1], "Feature ID\tTaxon\tConfidence")
  expect_identical(readLines(mf)[1], "sample-id\tgroup\tph\tcode\tok")

  # A matrix or tibble is accepted
  f2 <- withr::local_tempfile()
  write_dataset(.tab_matrix(tab), f2)
  expect_identical(readLines(f2), lines)
  write_dataset(tab, f2)
  expect_identical(readLines(f2), lines)
})

test_that("QIIME 1 tables with a Consensus Lineage column are read", {
  f <- write_lines(c("# QIIME v1.3.0 OTU table",
                     "#OTU ID\tS1\tS2\tConsensus Lineage",
                     "0\t1\t2\tk__Bacteria; p__Firmicutes",
                     "1\t3\t0\tk__Bacteria; p__Proteobacteria"))
  res <- read_dataset(f)
  expect_identical(res$Tab$taxon_id, c("0", "1"))
  expect_identical(samples(res), c("S1", "S2"))
  expect_equal(res$Tab$S2, c(2, 0))
  expect_identical(res$Tax$Taxonomy,
                   c("k__Bacteria;p__Firmicutes",
                     "k__Bacteria;p__Proteobacteria"))
  # The column can also be selected by name or number
  expect_identical(read_dataset(f, taxonomy = "Consensus Lineage"), res)
  expect_identical(read_dataset(f, taxonomy = 4), res)
})

test_that("tables without comment lines are read as qiime", {
  f <- write_lines(c("OTU ID\tS1\tS2", "a\t1\t2"))
  expect_identical(samples(read_dataset(f)), c("S1", "S2"))
})

test_that("QIIME 2 taxonomy and metadata files are read", {
  f <- write_lines(c("# Constructed from biom file",
                     "#OTU ID\ts1\ts2",
                     "f1\t10\t0", "f2\t1\t5"))
  tf <- write_lines(c("Feature ID\tTaxon\tConfidence",
                      "f1\td__Bacteria; p__Firmicutes\t0.99",
                      "f2\td__Bacteria\t0.7",
                      "f3\td__Archaea\t0.9"))
  mf <- write_lines(c("sample-id\tbody-site\tdays",
                      "#q2:types\tcategorical\tnumeric",
                      "s1\tgut\t1", "s2\tskin\t2", "s9\tgut\t3"))
  expect_message(expect_message(
    res <- read_dataset(f, tax_file = tf, map_file = mf),
    "Dropping 1 taxa"), "Dropping 1 samples")
  expect_identical(res$Tax$Taxonomy, c("d__Bacteria;p__Firmicutes",
                                       "d__Bacteria"))
  expect_equal(res$Tax$Confidence, c(0.99, 0.7))
  expect_identical(res$Map$sample_id, c("s1", "s2"))
  expect_identical(res$Map$days, c(1, 2))
  expect_identical(colnames(res$Map), c("sample_id", "body-site", "days"))

  # QIIME 1 mapping file
  mf1 <- write_lines(c("#SampleID\tDescription", "s1\tone", "s2\ttwo"))
  expect_identical(read_dataset(f, map_file = mf1)$Map$Description,
                   c("one", "two"))
})

test_that("comment lines before the header are skipped", {
  f <- write_lines(c("# a comment", "taxon\tS1\tS2", "a\t1\t2"))
  res <- read_dataset(f, format = "tsv")
  expect_identical(samples(res), c("S1", "S2"))
  mf <- write_lines(c("# a comment", "sample-id\tx", "S1\t1", "S2\t2"))
  res <- read_dataset(f, format = "tsv", map_file = mf)
  expect_identical(res$Map$x, c(1, 2))
  # A QIIME 1 header followed by comment lines with several fields
  mf2 <- write_lines(c("#SampleID\tDescription", "#comment\tline",
                       "S1\tone", "S2\ttwo"))
  res <- read_dataset(f, format = "tsv", map_file = mf2)
  expect_identical(res$Map$Description, c("one", "two"))
})

test_that("codes that would change as logicals stay character", {
  f <- write_lines(c("taxon\tS1\tS2", "a\t1\t2"))
  mf <- write_lines(c("id\tsex\tgrp\tflag", "S1\tF\tT\tTRUE",
                      "S2\tF\tT\tFALSE"))
  res <- read_dataset(f, format = "tsv", map_file = mf)
  expect_identical(res$Map$sex, c("F", "F"))
  expect_identical(res$Map$grp, c("T", "T"))
  expect_identical(res$Map$flag, c(TRUE, FALSE))
})

test_that("mothur files round trip and are read with labels", {
  f <- withr::local_tempfile(fileext = ".shared")
  tf <- withr::local_tempfile(fileext = ".cons.taxonomy")
  mf <- withr::local_tempfile()
  write_dataset(Dat, f, format = "mothur", tax_file = tf, map_file = mf)
  expect_identical(strsplit(readLines(f)[1], "\t")[[1]],
                   c("label", "Group", "numOtus", "001", "OTU_2", "OTU 3"))
  expect_identical(readLines(tf)[2], "001\t100003\tk__B;p__X;")
  res <- read_dataset(f, format = "mothur", tax_file = tf, map_file = mf)
  expect_identical(res$Tab, Dat$Tab)
  expect_identical(res$Map, Dat$Map)
  expect_identical(res$Tax$Taxonomy, Dat$Tax$Taxonomy)
  expect_equal(res$Tax$Size, c(100003, 8, 2))

  # Several labels, and bootstrap values in the taxonomy
  f2 <- write_lines(c("label\tGroup\tnumOtus\tOtu1\tOtu2",
                      "0.03\tA\t2\t1\t2", "0.03\tB\t2\t3\t0",
                      "0.05\tA\t2\t3\t0", "0.05\tB\t2\t3\t0"))
  tf2 <- write_lines(c("OTU\tSize\tTaxonomy",
                       "Otu1\t7\tBacteria(100);Firmicutes(98.5);",
                       "Otu2\t2\tBacteria(100);unclassified;"))
  expect_error(read_dataset(f2, format = "mothur"), "several labels")
  expect_error(read_dataset(f2, format = "mothur", label = 0.1),
               "not found")
  res <- read_dataset(f2, format = "mothur", label = 0.03, tax_file = tf2)
  expect_identical(samples(res), c("A", "B"))
  expect_equal(res$Tab$A, c(1, 2))
  expect_identical(res$Tax$Taxonomy, c("Bacteria;Firmicutes",
                                       "Bacteria;unclassified"))
  expect_error(read_dataset(f, format = "mothur", label = 1), "not found")
  bad <- write_lines(c("a\tb\tc", "1\t2\t3"))
  expect_error(read_dataset(bad, format = "mothur"), "not a mothur")
})

test_that("DADA2 sequence tables and taxonomy are read", {
  seqtab <- matrix(c(10, 0, 3, 5, 1, 0), nrow = 2,
                   dimnames = list(c("S1", "S2"), c("ACGT", "TTGA", "GGCC")))
  taxa <- matrix(c("Bacteria", "Bacteria", NA,
                   "Firmicutes", NA, NA),
                 nrow = 3, dimnames = list(c("ACGT", "TTGA", "GGCC"),
                                           c("Kingdom", "Phylum")))
  f <- withr::local_tempfile(fileext = ".rds")
  tf <- withr::local_tempfile(fileext = ".rds")
  saveRDS(seqtab, f)
  saveRDS(taxa, tf)
  res <- read_dataset(f, format = "dada2", tax_file = tf)
  expect_identical(taxa(res), c("ACGT", "TTGA", "GGCC"))
  expect_equal(.tab_matrix(res$Tab), t(seqtab))
  expect_identical(colnames(res$Tax),
                   c("taxon_id", "Kingdom", "Phylum", "Taxonomy"))
  expect_identical(res$Tax$Taxonomy,
                   c("Bacteria;Firmicutes", "Bacteria", NA))

  # Text versions
  f2 <- write_lines(c("\tACGT\tTTGA\tGGCC", "S1\t10\t3\t1", "S2\t0\t5\t0"))
  tf2 <- write_lines(c("seq,Kingdom,Phylum", "ACGT,Bacteria,Firmicutes",
                       "TTGA,Bacteria,NA", "GGCC,NA,NA"), ext = ".csv")
  res2 <- read_dataset(f2, format = "dada2", tax_file = tf2)
  expect_identical(res2, res)

  bad <- withr::local_tempfile(fileext = ".rds")
  saveRDS(list(1), bad)
  expect_error(read_dataset(bad, format = "dada2"), "numeric matrix")
})

test_that("invalid input gives errors", {
  f <- withr::local_tempfile()
  write_dataset(Dat, f, taxonomy = TRUE)
  expect_error(read_dataset(f, format = "biom"), "should be one of")
  expect_error(read_dataset(tempfile()), "does not exist")
  expect_error(read_dataset(f, tax_file = tempfile()), "does not exist")
  expect_error(read_dataset(f, taxonomy = "nope"), "not found")
  expect_error(read_dataset(f, taxonomy = 1), "not found")
  expect_error(read_dataset(f, taxonomy = FALSE), "non-numeric")
  expect_error(read_dataset(f, taxonomy = "taxonomy", tax_file = f),
               "only one of")
  expect_error(read_dataset(write_lines("# only a comment")), "no data")
  expect_error(read_dataset(write_lines("#OTU ID\tS1")), "no data")

  Dat0 <- create_dataset(tab)
  expect_error(write_dataset(Dat0, f, taxonomy = TRUE), "no Tax")
  expect_error(write_dataset(Dat0, f, map_file = tempfile()), "no Map")
  expect_error(write_dataset(Dat0, f, format = "tsv", tax_file = tempfile()),
               "no Tax")
  expect_error(write_dataset(Dat, f, format = "mothur", taxonomy = TRUE),
               "use tax_file")
  expect_error(write_dataset(Dat, f, format = "biom"), "should be one of")
  map_tab <- map
  map_tab$group[1] <- "a\tb"
  expect_error(write_dataset(create_dataset(tab, map_tab), f,
                             map_file = withr::local_tempfile()),
               "tabs or line breaks")
})

test_that("csv values with commas and quotes are quoted", {
  map2 <- map
  map2$group <- c("a, b", "say \"hi\"", "plain")
  Dat2 <- create_dataset(tab, map2)
  f <- withr::local_tempfile(fileext = ".csv")
  mf <- withr::local_tempfile(fileext = ".csv")
  write_dataset(Dat2, f, format = "csv", map_file = mf)
  expect_identical(read_dataset(f, format = "csv", map_file = mf)$Map,
                   Dat2$Map)
})

test_that("read.am and write.qiime still work with deprecation warnings", {
  f <- withr::local_tempfile()
  expect_warning(write.qiime(Dat, f), "deprecated")
  expect_identical(read_dataset(f), create_dataset(tab))
  expect_warning(res <- read.am(f, format = "qiime"), "read_dataset")
  expect_identical(res, create_dataset(tab))
  expect_warning(m <- read.am(f, format = "qiime", simplify = TRUE))
  expect_identical(m, .tab_matrix(tab))

  # "am" format with a taxonomy column given by its old number
  f2 <- write_lines(c("ID\tS1\tS2\ttax", "a\t1\t2\tk__X", "b\t0\t1\tk__Y"))
  expect_warning(res <- read.am(f2, taxonomy = 3))
  expect_identical(res$Tax$Taxonomy, c("k__X", "k__Y"))
  expect_warning(res <- read.am(f2, taxonomy = "tax"))
  expect_identical(samples(res), c("S1", "S2"))
  expect_warning(expect_error(read.am(f2, format = "xyz"), "Unknown"))
})
