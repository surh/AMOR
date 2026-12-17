# Building plots needs a graphics device; use a null one so no Rplots.pdf
# file is created. It is closed when this file finishes.
grDevices::pdf(NULL)
null_device <- grDevices::dev.cur()
withr::defer(grDevices::dev.off(null_device))

tab <- tibble::tibble(taxon_id = c("t1", "t2", "t3", "t4"),
                      s1 = c(0, 5, 1, 2), s2 = c(10, 0, 1, 0),
                      s3 = c(3, 3, 0, 1))
map <- tibble::tibble(sample_id = c("s1", "s2", "s3"),
                      group = c("B", "A", "B"))
tax <- tibble::tibble(taxon_id = c("t1", "t2", "t3", "t4"),
                      Taxonomy = c("k__B;p__X", "k__B;p__Y",
                                   "k__B;p__X", "k__B;p__Z"),
                      Phylum = c("X", "Y", "X", "Z"))
Dat <- create_dataset(tab, map, tax)

value_of <- function(p, sample, taxon){
  d <- p$data
  d$Abundance[d$Sample == sample & d$Taxon == taxon]
}

test_that("Dataset, tibbles and matrix give the same plot data", {
  p <- taxogram(Dat)
  expect_s3_class(p, "ggplot")
  expect_identical(taxogram(Tab = tab, Map = map, Tax = tax)$data, p$data)
  expect_identical(taxogram(tab, map)$data, p$data)
  mat <- .tab_matrix(tab)
  map_df <- data.frame(group = map$group, row.names = map$sample_id)
  expect_message(p2 <- taxogram(Tab = mat, Map = map_df), "row names")
  expect_identical(p2$data, p$data)
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("plot data is long, with Map variables and custom names", {
  p <- taxogram(Dat)
  expect_identical(nrow(p$data), 12L)
  expect_identical(colnames(p$data),
                   c("Sample", "Taxon", "Abundance", "group"))
  expect_equal(value_of(p, "s2", "t1"), 10)
  expect_identical(p$data$group[p$data$Sample == "s2"], rep("A", 4))

  p <- taxogram(Dat, colname = "SampleID", variable.name = "OTU",
                value.name = "Count")
  expect_identical(colnames(p$data), c("SampleID", "OTU", "Count", "group"))
  expect_identical(p$labels$x, "SampleID")
  expect_identical(p$labels$fill, "OTU")
  expect_identical(p$labels$y, "Count")

  # Without Map there are no extra columns
  expect_identical(colnames(taxogram(tab)$data),
                   c("Sample", "Taxon", "Abundance"))
})

test_that("samples keep Dataset order and taxa are ordered by abundance", {
  p <- taxogram(Dat)
  expect_identical(levels(p$data$Sample), c("s1", "s2", "s3"))
  # totals: t1 = 13, t2 = 8, t3 = 2, t4 = 3
  expect_identical(levels(p$data$Taxon), c("t1", "t2", "t4", "t3"))
})

test_that("bars are relative abundances", {
  b <- ggplot2::ggplot_build(taxogram(Dat))$data[[1]]
  expect_equal(as.vector(tapply(b$ymax - b$ymin, b$x, sum)), c(1, 1, 1))
})

test_that("ntaxa keeps the most abundant taxa and puts other last", {
  p <- taxogram(Dat, ntaxa = 2)
  expect_identical(levels(p$data$Taxon), c("t1", "t2", "other"))
  expect_equal(value_of(p, "s1", "other"), 3)
  expect_equal(value_of(p, "s2", "other"), 1)

  p <- taxogram(Dat, ntaxa = 2, other_name = "Rest")
  expect_identical(levels(p$data$Taxon), c("t1", "t2", "Rest"))

  # ntaxa larger than the number of taxa does nothing
  expect_identical(taxogram(Dat, ntaxa = 10)$data, taxogram(Dat)$data)
})

test_that("level and Group collapse with collapse_by_taxonomy", {
  p <- taxogram(Dat, level = 2)
  expect_identical(levels(p$data$Taxon),
                   c("k__B;p__X", "k__B;p__Y", "k__B;p__Z"))
  expect_equal(value_of(p, "s1", "k__B;p__X"), 1)
  expect_equal(value_of(p, "s2", "k__B;p__X"), 11)

  # Same as collapsing first
  expect_identical(p$data,
                   taxogram(collapse_by_taxonomy(Dat, level = 2))$data)

  # By a Tax column or a vector; Group takes precedence over level
  p2 <- taxogram(Dat, Group = "Phylum", level = 2)
  expect_identical(levels(p2$data$Taxon), c("X", "Y", "Z"))
  p3 <- taxogram(tab, Group = c("X", "Y", "X", "Z"))
  expect_identical(p3$data$Abundance, p2$data$Abundance[seq_len(9)])

  # Combined with ntaxa
  p4 <- taxogram(Dat, Group = "Phylum", ntaxa = 1)
  expect_identical(levels(p4$data$Taxon), c("X", "other"))
  expect_equal(value_of(p4, "s1", "other"), 7)
})

test_that("facets are added and checked", {
  p <- taxogram(Dat, facet = ~ group)
  expect_s3_class(p$facet, "FacetGrid")
  expect_no_error(ggplot2::ggplot_build(p))
  expect_s3_class(taxogram(Dat)$facet, "FacetNull")

  expect_error(taxogram(Dat, facet = ~ nope), "not found in Map")
  expect_error(taxogram(tab, facet = ~ group), "requires a Dataset with Map")
  expect_error(taxogram(Dat, facet = "group"), "must be a formula")
})

test_that("samples without counts give empty bars", {
  tab0 <- tibble::tibble(taxon_id = c("a", "b"), s1 = c(1, 2), s2 = c(0, 0))
  p <- taxogram(tab0)
  expect_no_warning(b <- ggplot2::ggplot_build(p)$data[[1]])
  expect_equal(b$ymax[b$x == 2], c(0, 0))
})

test_that("invalid arguments give errors", {
  expect_error(taxogram(Dat, ntaxa = 0), "positive integer")
  expect_error(taxogram(Dat, ntaxa = 1.5), "positive integer")
  expect_error(taxogram(Dat, ntaxa = c(1, 2)), "positive integer")
  expect_error(taxogram(Dat, colname = "group"), "Map variables")
  expect_error(taxogram(Dat, colname = "x", variable.name = "x"),
               "must be different")
  expect_error(taxogram(create_dataset(tab), level = 2), "requires a Dataset")
  mat <- .tab_matrix(tab)
  rownames(mat) <- NULL
  expect_error(taxogram(mat), "row \\(taxa\\) and column")
})

test_that("phylogram still works with a deprecation warning", {
  expect_warning(p <- phylogram(Dat, ntaxa = 2), "deprecated")
  expect_identical(p$data, taxogram(Dat, ntaxa = 2)$data)
  expect_warning(p <- phylogram(Tab = tab, Map = map, facet = ~ group),
                 "taxogram")
  expect_identical(p$data, taxogram(Tab = tab, Map = map)$data)
})

test_that("legend does not keep space for more rows than taxa", {
  legend_height <- function(p){
    gt <- ggplot2::ggplotGrob(p)
    box <- gt$grobs[[which(gt$layout$name == "guide-box-right")]]
    grid::convertHeight(sum(box$heights), "cm", valueOnly = TRUE)
  }
  # 4 taxa: the default nrow.legend = 20 gives the same legend as 4 rows
  expect_equal(legend_height(taxogram(Dat)),
               legend_height(taxogram(Dat, nrow.legend = 4)))
  expect_lt(legend_height(taxogram(Dat, nrow.legend = 2)),
            legend_height(taxogram(Dat)))
})
