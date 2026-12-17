# Building plots needs a graphics device; use a null one so no Rplots.pdf
# file is created. It is closed when this file finishes.
grDevices::pdf(NULL)
null_device <- grDevices::dev.cur()
withr::defer(grDevices::dev.off(null_device))

tab <- tibble::tibble(taxon_id = c("t1", "t2", "t3"),
                      s1 = c(0, 5, 1), s2 = c(10, 0, 1),
                      s3 = c(3, 3, 0), s4 = c(8, 1, 1))
# Map rows in a different order than the samples in Tab
map <- tibble::tibble(sample_id = c("s4", "s3", "s2", "s1"),
                      group = c("A", "B", "A", "B"),
                      batch = c("x", "x", "y", "y"),
                      ph = c(7.1, 6.5, 6.8, 7.0))
Dat <- create_dataset(tab, map)

geoms <- function(p) unname(vapply(p$layers, function(l) class(l$geom)[1],
                                   character(1)))

test_that("taxon plots its abundances matched by sample_id", {
  p <- plotgg(Dat, taxon = "t1", x_var = "group")
  expect_s3_class(p, "ggplot")
  expect_identical(colnames(p$data),
                   c("sample_id", "group", "batch", "ph", "t1"))
  expect_identical(p$data$sample_id, c("s1", "s2", "s3", "s4"))
  expect_equal(p$data$t1, c(0, 10, 3, 8))
  expect_identical(p$data$group, c("B", "A", "B", "A"))
  expect_identical(p$labels$y, "t1")
  expect_identical(p$labels$x, "group")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("variable plots a numeric Map variable", {
  p <- plotgg(Dat, variable = "ph", x_var = "group", col = "batch")
  expect_identical(p$data, Dat$Map)
  expect_identical(p$labels$y, "ph")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("ylab overrides the y-axis label", {
  p <- plotgg(Dat, taxon = "t2", x_var = "group", ylab = "Counts")
  expect_identical(p$labels$y, "Counts")
})

test_that("Dataset, tibble + Map and matrix + Map give the same data", {
  p <- plotgg(Dat, taxon = "t2", x_var = "group")
  expect_identical(plotgg(tab, Map = map, taxon = "t2",
                          x_var = "group")$data, p$data)
  mat <- .tab_matrix(tab)
  expect_identical(plotgg(mat, Map = map, taxon = "t2",
                          x_var = "group")$data, p$data)
  map_df <- as.data.frame(map[, -1])
  rownames(map_df) <- map$sample_id
  expect_message(p2 <- plotgg(mat, map_df, taxon = "t2", x_var = "group"),
                 "row names")
  expect_identical(p2$data, p$data)
})

test_that("a Dataset without Map can plot a taxon in one group", {
  p <- plotgg(create_dataset(tab), taxon = "t1")
  expect_identical(colnames(p$data), c("sample_id", "t1"))
  expect_null(p$labels$x)
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("geom and points options change the layers", {
  expect_identical(geoms(plotgg(Dat, taxon = "t1", x_var = "group")),
                   c("GeomBoxplot", "GeomPoint"))
  expect_identical(geoms(plotgg(Dat, taxon = "t1", x_var = "group",
                                geom = "violin")),
                   c("GeomViolin", "GeomPoint"))
  expect_identical(geoms(plotgg(Dat, taxon = "t1", x_var = "group",
                                points = FALSE)),
                   "GeomBoxplot")
  expect_error(plotgg(Dat, taxon = "t1", geom = "bar"), "should be one of")
  # Violins need more than one sample per box
  p <- plotgg(Dat, taxon = "t1", x_var = "group", geom = "violin",
              col = "group")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("point options are passed to the point layer", {
  p <- plotgg(Dat, taxon = "t1", x_var = "group", col = "batch",
              jitter.width = 0.3, dodge.width = 0.5, point.size = 2,
              point.shape = 24)
  pts <- p$layers[[2]]
  expect_s3_class(pts$position, "PositionJitterdodge")
  expect_equal(pts$position$jitter.width, 0.3)
  expect_equal(pts$position$dodge.width, 0.5)
  expect_equal(pts$position$jitter.height, 0)
  expect_equal(pts$aes_params$size, 2)
  expect_equal(pts$aes_params$shape, 24)
  expect_equal(p$layers[[1]]$position$width, 0.5)

  # Defaults are the values of the old plotgg_taxon/plotgg_var
  pts <- plotgg(Dat, taxon = "t1", x_var = "group")$layers[[2]]
  expect_equal(pts$position$jitter.width, 0.1)
  expect_equal(pts$position$dodge.width, 0.9)
  expect_equal(pts$aes_params$size, 4)
  expect_equal(pts$aes_params$shape, 21)
})

test_that("col maps colour and point fill; without it there is no legend", {
  p <- plotgg(Dat, taxon = "t1", x_var = "group", col = "batch")
  expect_false(is.null(p$mapping$colour))
  expect_false(is.null(p$layers[[2]]$mapping$fill))

  p <- plotgg(Dat, taxon = "t1", x_var = "group")
  expect_null(p$mapping$colour)
  expect_null(p$layers[[2]]$mapping$fill)
  expect_identical(p$layers[[2]]$aes_params$fill, "black")
  expect_length(ggplot2::ggplot_build(p)$plot$scales$get_scales("fill"), 0)
})

test_that("invalid arguments give errors", {
  expect_error(plotgg(Dat), "exactly one of taxon or variable")
  expect_error(plotgg(Dat, taxon = "t1", variable = "ph"),
               "exactly one of taxon or variable")
  expect_error(plotgg(Dat, taxon = "t9"), "not found in the Dataset")
  expect_error(plotgg(Dat, taxon = c("t1", "t2")), "single taxon")
  expect_error(plotgg(Dat, variable = "nope"), "not found in Map")
  expect_error(plotgg(Dat, variable = "group"), "must be numeric")
  expect_error(plotgg(Dat, taxon = "t1", x_var = "nope"), "not found in Map")
  expect_error(plotgg(Dat, taxon = "t1", col = "nope"), "not found in Map")
  expect_error(plotgg(create_dataset(tab), taxon = "t1", x_var = "group"),
               "requires a Dataset with Map")
  expect_error(plotgg(tab, taxon = "t1"), "requires its sample metadata")
  expect_error(plotgg(list(1), taxon = "t1"), "no plotgg method")
  mat <- .tab_matrix(tab)
  rownames(mat) <- NULL
  expect_error(plotgg(mat, Map = map, taxon = "t1"), "row \\(taxa\\)")
  map2 <- map
  map2$t1 <- 1:4
  expect_error(plotgg(create_dataset(tab, map2), taxon = "t1"),
               "same name as a Map variable")
})

test_that("plotgg_taxon still works with a deprecation warning", {
  expect_warning(p <- plotgg_taxon(Dat, taxon = "t1", x = "group",
                                   col = "batch"),
                 "deprecated")
  expect_identical(p$data, plotgg(Dat, taxon = "t1", x_var = "group")$data)
  expect_identical(p$labels$y, "Abundance")
  expect_warning(p <- plotgg_taxon(Tab = tab, Map = map, taxon = "t1",
                                   x = "group"),
                 "plotgg")
  expect_identical(p$data, plotgg(Dat, taxon = "t1", x_var = "group")$data)
  expect_warning(p <- plotgg_taxon(Dat = Dat, taxon = "t1", x = "group",
                                   var.name = "Counts"))
  expect_identical(p$labels$y, "Counts")
})

test_that("plotgg_var still works with a deprecation warning", {
  expect_warning(p <- plotgg_var(Dat, var.name = "ph", x = "group"),
                 "deprecated")
  expect_identical(p$data, Dat$Map)
  expect_identical(p$labels$y, "ph")
  # With a metadata table alone
  expect_warning(p <- plotgg_var(map, var.name = "ph", x = "group",
                                 col = "batch"))
  expect_identical(p$data, map)
  expect_no_error(ggplot2::ggplot_build(p))
  expect_warning(expect_error(plotgg_var(map, var.name = "nope", x = "group"),
                              "not found"))
})
