# Building plots needs a graphics device; use a null one so no Rplots.pdf
# file is created. It is closed when this file finishes.
grDevices::pdf(NULL)
null_device <- grDevices::dev.cur()
withr::defer(grDevices::dev.off(null_device))

tab <- tibble::tibble(taxon_id = paste0("t", 1:4),
                      s1 = c(10, 0, 3, 5), s2 = c(8, 2, 1, 5),
                      s3 = c(1, 9, 4, 5), s4 = c(0, 12, 6, 5),
                      s5 = c(5, 5, 5, 5))
map <- tibble::tibble(sample_id = paste0("s", 1:5),
                      group = c("A", "A", "B", "B", "C"),
                      depth = c(1, 2, 3, 4, 5))
Dat <- create_dataset(tab, map)

test_that("PCA plots have scores, Map variables and variance labels", {
  pca <- PCA(Dat)
  p <- plotgg(pca, col = "group", shape = "group", point_size = 3)
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
  expect_identical(p$data$sample_id, samples(Dat))
  expect_identical(p$data$group, map$group)
  expect_equal(p$data$PC1, unname(pca$scores[, "PC1"]))
  v <- round(summary(pca)$vartab$Var.explained, 2)
  expect_identical(p$labels$x, paste0("PC1 (", v[1], "%)"))
  expect_identical(p$labels$y, paste0("PC2 (", v[2], "%)"))
  # Other components
  p <- plotgg(pca, components = c("PC2", "PC3"), fill = "depth")
  expect_identical(p$labels$x, paste0("PC2 (", v[2], "%)"))
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("PCA biplot adds the taxa loadings", {
  p <- plotgg(PCA(Dat), biplot = TRUE)
  expect_length(p$layers, 2)
  expect_s3_class(p$layers[[1]]$geom, "GeomSegment")
  expect_identical(p$layers[[1]]$data$taxon_id, taxa(Dat))
  expect_no_error(ggplot2::ggplot_build(p))
  expect_length(plotgg(PCA(Dat))$layers, 1)
})

test_that("Map variables are matched by sample_id", {
  # PCA from a Dataset whose Map was given in another order
  Dat2 <- create_dataset(tab, map[5:1, ])
  p <- plotgg(PCA(Dat2), col = "depth")
  expect_identical(p$data$depth, c(1, 2, 3, 4, 5))
  # Even if the Map of the result is reordered later
  pca <- PCA(Dat)
  pca$Map <- pca$Map[c(3, 1, 2, 5, 4), ]
  expect_identical(plotgg(pca)$data$depth, c(1, 2, 3, 4, 5))
})

test_that("PCO plots work", {
  pco <- PCO(Dat, dim = 3, distfun = beta_diversity)
  p <- plotgg(pco, col = "group", point_size = 2)
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
  expect_identical(p$data$group, map$group)
  v <- round(summary(pco)$vartab$Var.explained, 2)
  expect_identical(p$labels$x, paste0("PCo1 (", v[1], "%)"))
  p <- plotgg(pco, components = c("PCo3", "PCo1"))
  expect_identical(p$labels$y, paste0("PCo1 (", v[1], "%)"))
  # Without metadata
  expect_no_error(ggplot2::ggplot_build(plotgg(PCO(tab, dim = 2))))
})

test_that("invalid arguments are rejected", {
  pca <- PCA(Dat)
  expect_error(plotgg(pca, components = c("PC1", "PC9")), "components must")
  expect_error(plotgg(pca, components = "PC1"), "components must")
  expect_error(plotgg(pca, col = "treatment"), "not found in Map: treatment")
  expect_error(plotgg(PCA(tab), col = "group"), "has no Map")
  expect_error(plotgg(PCO(tab, dim = 2), shape = "group"), "has no Map")
})
