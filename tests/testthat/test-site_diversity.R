# Building plots needs a graphics device; use a null one so no Rplots.pdf
# file is created. It is closed when this file finishes.
grDevices::pdf(NULL)
null_device <- grDevices::dev.cur()
withr::defer(grDevices::dev.off(null_device))

tab <- tibble::tibble(taxon_id = paste0("t", 1:4),
                      s1 = c(1, 0, 0, 0), s2 = c(1, 1, 0, 0),
                      s3 = c(0, 0, 1, 0), s4 = c(2, 0, 0, 5),
                      s5 = c(0, 3, 0, 0))
map <- tibble::tibble(sample_id = paste0("s", 1:5),
                      site = c("A", "A", "A", "B", "B"),
                      fsite = factor(c("A", "A", "A", "B", "B"),
                                     levels = c("B", "A", "C")))
Dat <- create_dataset(tab, map)
m <- .tab_matrix(tab)

# Previous implementation of the permutations, for comparison
old_perms <- function(m, nperm, divfun){
  Perms <- matrix(ncol = ncol(m), nrow = nperm)
  for(i in 1:nperm){
    permutation <- sample(colnames(m))
    for(j in 1:length(permutation)){
      Perms[i, j] <- divfun(matrix(m[, permutation[1:j]], ncol = j))
    }
  }
  Perms
}

test_that("site_diversity returns one row per number of sites", {
  set.seed(1)
  res <- site_diversity(Dat, factor = "site", group = "A", nperm = 10)
  expect_s3_class(res, "site.diversity")
  expect_s3_class(res, "tbl_df")
  expect_identical(colnames(res), c("mean", "sd", "nsites", "group"))
  expect_identical(res$nsites, 1:3)
  expect_identical(res$group, rep("A", 3))
  # All samples of A have 3 taxa, always
  expect_equal(res$mean[3], 3)
  expect_equal(res$sd[3], 0)
  # Richness never decreases with more sites
  expect_true(all(diff(res$mean) >= 0))
})

test_that("results are reproducible and match the previous version", {
  set.seed(42)
  r1 <- site_diversity(Dat, nperm = 15)
  set.seed(42)
  r2 <- site_diversity(Dat, nperm = 15)
  expect_identical(r1, r2)
  set.seed(42)
  P <- old_perms(m, 15, total_richness)
  expect_equal(r1$mean, colMeans(P))
  expect_equal(r1$sd, apply(P, 2, sd))
  expect_identical(r1$group, rep("all", 5))
})

test_that("with one site, the mean is close to the mean richness", {
  set.seed(3)
  res <- site_diversity(Dat, nperm = 2000)
  expect_equal(res$mean[1], mean(colSums(m > 0)), tolerance = 0.05)
})

test_that("custom divfun gets a matrix and its value is used", {
  n_samples <- function(x){
    expect_true(is.matrix(x))
    ncol(x)
  }
  res <- site_diversity(Dat, divfun = n_samples, nperm = 3)
  expect_equal(res$mean, 1:5)
  expect_equal(res$sd, rep(0, 5))
  res <- site_diversity(Dat, divfun = "sum", nperm = 2)
  expect_equal(res$mean[5], sum(m))
})

test_that("Dataset, tibble and matrix inputs give the same results", {
  set.seed(5)
  res <- site_diversity(Dat, factor = "site", group = "B", nperm = 5)
  set.seed(5)
  expect_identical(site_diversity(tab, Map = map, factor = "site",
                                  group = "B", nperm = 5), res)
  set.seed(5)
  expect_identical(site_diversity(m, map, factor = "site", group = "B",
                                  nperm = 5), res)
  set.seed(5)
  expect_identical(site_diversity(Dat = Dat, nperm = 5),
                   {set.seed(5); site_diversity(m, nperm = 5)})
})

test_that("compare_site_diversity binds the groups", {
  set.seed(7)
  res <- compare_site_diversity(Dat, factor = "site", nperm = 5)
  expect_s3_class(res, "site.diversity")
  expect_identical(nrow(res), 5L)
  expect_identical(levels(res$group), c("A", "B"))
  set.seed(7)
  a <- site_diversity(Dat, factor = "site", group = "A", nperm = 5)
  b <- site_diversity(Dat, factor = "site", group = "B", nperm = 5)
  expect_equal(res$mean, c(a$mean, b$mean))
  expect_equal(res$sd, c(a$sd, b$sd))

  # Factor columns keep their level order and drop unused levels
  set.seed(7)
  res <- compare_site_diversity(Dat, factor = "fsite", nperm = 5)
  expect_identical(levels(res$group), c("B", "A"))
  expect_identical(as.character(res$group), c("B", "B", "A", "A", "A"))

  # Default method
  set.seed(7)
  expect_identical(compare_site_diversity(tab, map, factor = "site",
                                          nperm = 5),
                   {set.seed(7); compare_site_diversity(Dat, factor = "site",
                                                        nperm = 5)})
})

test_that("compare_site_diversity skips missing groups", {
  map2 <- map
  map2$site[5] <- NA
  expect_message(res <- compare_site_diversity(create_dataset(tab, map2),
                                               factor = "site", nperm = 2),
                 "Skipping 1")
  expect_identical(nrow(res), 4L)
})

test_that("total_richness accepts matrices, tibbles, Datasets and vectors", {
  expect_identical(total_richness(m), 4L)
  expect_identical(total_richness(tab), 4L)
  expect_identical(total_richness(Dat), 4L)
  expect_identical(total_richness(m[, c("s1", "s3")]), 2L)
  expect_identical(total_richness(c(0, 3, 1)), 2L)
})

test_that("plotgg uses p for the intervals", {
  set.seed(9)
  res <- compare_site_diversity(Dat, factor = "site", nperm = 10)
  p <- plotgg(res)
  expect_s3_class(p, "ggplot")
  expect_equal(p$data$lower, res$mean + qnorm(0.025) * res$sd)
  expect_equal(p$data$upper, res$mean + qnorm(0.975) * res$sd)
  geoms <- unname(vapply(p$layers, function(l) class(l$geom)[1],
                         character(1)))
  expect_identical(geoms, c("GeomRibbon", "GeomLine"))
  expect_identical(p$labels$x, "Number of sites")
  expect_no_error(ggplot2::ggplot_build(p))

  p <- plotgg(res, p = c(0.1, 0.9))
  expect_equal(p$data$upper, res$mean + qnorm(0.9) * res$sd)
  expect_equal(p$data$lower, res$mean + qnorm(0.1) * res$sd)

  p <- plotgg(res, confints = FALSE)
  expect_length(p$layers, 1)
  expect_false("lower" %in% colnames(p$data))
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("invalid arguments give errors", {
  expect_error(site_diversity(Dat, factor = "nope", group = "A"),
               "not found in Map")
  expect_error(site_diversity(Dat, factor = "site", group = "Z"),
               "no samples with site = 'Z'")
  expect_error(site_diversity(Dat, factor = "site"), "both factor and group")
  expect_error(site_diversity(Dat, group = "A"), "both factor and group")
  expect_error(site_diversity(Dat, nperm = 0), "positive integer")
  expect_error(site_diversity(Dat, nperm = 2.5), "positive integer")
  expect_error(site_diversity(Dat, divfun = function(x) c(1, 2)),
               "single number")
  expect_error(site_diversity(tab, factor = "site", group = "A"),
               "requires a Dataset with Map")
  expect_error(compare_site_diversity(tab, factor = "site"),
               "needs the sample metadata")
  expect_error(compare_site_diversity(Dat), "one Map variable")
  expect_error(compare_site_diversity(Dat, factor = "nope"),
               "not found in Map")

  res <- site_diversity(Dat, nperm = 2)
  expect_error(plotgg(res, p = 0.9), "two increasing")
  expect_error(plotgg(res, p = c(0.9, 0.1)), "two increasing")
  expect_error(plotgg(res, p = c(0, 0.5)), "two increasing")
  bad <- structure(tibble::tibble(a = 1), class = c("site.diversity",
                                                     "tbl_df", "tbl",
                                                     "data.frame"))
  expect_error(plotgg(bad), "must have columns")
})
