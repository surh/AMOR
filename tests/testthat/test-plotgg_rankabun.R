# Building plots needs a graphics device; use a null one so no Rplots.pdf
# file is created. It is closed when this file finishes.
grDevices::pdf(NULL)
null_device <- grDevices::dev.cur()
withr::defer(grDevices::dev.off(null_device))

tab <- tibble::tibble(taxon_id = c("t1", "t2", "t3", "t4"),
                      s1 = c(0, 5, 1, 2), s2 = c(10, 0, 1, 0),
                      s3 = c(3, 3, 0, 1), s4 = c(1, 7, 0, 0))
map <- tibble::tibble(sample_id = c("s1", "s2", "s3", "s4"),
                      group = c("B", "A", "B", "A"))
Dat <- create_dataset(tab, map)
m <- .tab_matrix(tab)

# Values of one line, in rank order
line_of <- function(p, col, level, value = "Abundance"){
  d <- p$data[p$data[[col]] == level, ]
  d <- d[order(d$Rank), ]
  stats::setNames(d[[value]], as.character(d$Taxon))
}

test_that("Dataset, tibble + Map and matrix give the same plot data", {
  p <- plotgg_rankabun(Dat, groupby = "group")
  expect_s3_class(p, "ggplot")
  expect_identical(plotgg_rankabun(tab, map, groupby = "group")$data, p$data)
  map_df <- data.frame(group = map$group, row.names = map$sample_id)
  expect_message(p2 <- plotgg_rankabun(m, map_df, groupby = "group"),
                 "row names")
  expect_identical(p2$data, p$data)
  # A single table, as tibble or matrix
  expect_identical(plotgg_rankabun(m)$data, plotgg_rankabun(tab)$data)
  expect_identical(plotgg_rankabun(tab)$data, plotgg_rankabun(Dat)$data)
})

test_that("without groupby there is one line per sample with its values", {
  p <- plotgg_rankabun(Dat)
  expect_identical(colnames(p$data),
                   c("Rank", "Taxon", "sample_id", "Abundance"))
  expect_identical(nrow(p$data), 16L)
  expect_identical(levels(p$data$sample_id), c("s1", "s2", "s3", "s4"))
  # Means: t1 = 3.5, t2 = 3.75, t3 = 0.5, t4 = 0.75
  expect_identical(levels(p$data$Taxon), c("t2", "t1", "t4", "t3"))
  expect_equal(line_of(p, "sample_id", "s2"), m[c("t2", "t1", "t4", "t3"), "s2"])
  expect_null(p$mapping$colour)
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("ties keep the Dataset order", {
  tab2 <- tibble::tibble(taxon_id = c("b", "a", "c"),
                         s1 = c(1, 1, 2), s2 = c(1, 1, 0))
  expect_identical(levels(plotgg_rankabun(tab2)$data$Taxon),
                   c("b", "a", "c"))
})

test_that("groupby gives one line per group with FUN", {
  p <- plotgg_rankabun(Dat, groupby = "group")
  expect_identical(colnames(p$data), c("Rank", "Taxon", "group", "Abundance"))
  expect_identical(levels(p$data$group), c("A", "B"))
  ord <- levels(p$data$Taxon)
  expect_equal(line_of(p, "group", "A"),
               rowMeans(m[ord, c("s2", "s4")]))
  expect_equal(line_of(p, "group", "B"),
               rowMeans(m[ord, c("s1", "s3")]))
  expect_false(is.null(p$mapping$colour))

  p <- plotgg_rankabun(Dat, groupby = "group", FUN = max)
  ord <- levels(p$data$Taxon)
  expect_identical(ord, c("t1", "t2", "t4", "t3"))
  expect_equal(line_of(p, "group", "B"),
               apply(m[ord, c("s1", "s3")], 1, max))
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("sortby ranks by one group or sample", {
  # B means: t1 = 1.5, t2 = 4, t3 = 0.5, t4 = 1.5
  p <- plotgg_rankabun(Dat, groupby = "group", sortby = "B")
  expect_identical(levels(p$data$Taxon), c("t2", "t1", "t4", "t3"))
  # A means: t1 = 5.5, t2 = 3.5, t3 = 0.5, t4 = 0
  p <- plotgg_rankabun(Dat, groupby = "group", sortby = "A")
  expect_identical(levels(p$data$Taxon), c("t1", "t2", "t3", "t4"))
  # A sample without groupby
  p <- plotgg_rankabun(Dat, sortby = "s1")
  expect_identical(levels(p$data$Taxon), c("t2", "t4", "t3", "t1"))
  expect_equal(unname(line_of(p, "sample_id", "s1")), c(5, 2, 1, 0))
})

test_that("exact Poisson intervals match poisson.test", {
  p <- plotgg_rankabun(Dat, groupby = "group", poisson_ci = TRUE,
                       conf_level = 0.9)
  expect_identical(colnames(p$data),
                   c("Rank", "Taxon", "group", "Abundance", "lower", "upper"))
  for(i in seq_len(nrow(p$data))){
    row <- p$data[i, ]
    s <- map$sample_id[map$group == row$group]
    x <- sum(m[as.character(row$Taxon), s])
    ci <- stats::poisson.test(x, conf.level = 0.9)$conf.int / 2
    expect_equal(row$Abundance, x / 2)
    expect_equal(c(row$lower, row$upper), as.vector(ci))
  }
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_identical(unname(geoms), c("GeomRibbon", "GeomLine"))
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("normal Poisson intervals use the chosen level, truncated at 0", {
  p <- plotgg_rankabun(Dat, groupby = "group", poisson_ci = TRUE,
                       ci_method = "normal", conf_level = 0.99)
  z <- stats::qnorm(0.995)
  x <- 2 * p$data$Abundance
  expect_equal(p$data$upper, (x + z * sqrt(x)) / 2)
  expect_equal(p$data$lower, pmax(x - z * sqrt(x), 0) / 2)
  expect_true(all(p$data$lower >= 0))
  # t3 in group A has a total of 1, so its lower bound is truncated
  row <- p$data[p$data$Taxon == "t3" & p$data$group == "A", ]
  expect_identical(row$lower, 0)

  # Wider intervals with higher confidence
  p95 <- plotgg_rankabun(Dat, groupby = "group", poisson_ci = TRUE,
                         ci_method = "normal")
  expect_true(all(p$data$upper - p95$data$upper >= 0))
  expect_true(any(p$data$upper > p95$data$upper))
})

test_that("Poisson intervals without groupby are per sample", {
  p <- plotgg_rankabun(Dat, poisson_ci = TRUE)
  row <- p$data[p$data$Taxon == "t1" & p$data$sample_id == "s2", ]
  expect_equal(c(row$lower, row$upper),
               as.vector(stats::poisson.test(10)$conf.int))
  # A zero count has lower bound 0 and a positive upper bound
  row <- p$data[p$data$Taxon == "t1" & p$data$sample_id == "s1", ]
  expect_identical(row$lower, 0)
  expect_gt(row$upper, 0)
})

test_that("invalid arguments give errors", {
  expect_error(plotgg_rankabun(Dat, groupby = "nope"), "not found in Map")
  expect_error(plotgg_rankabun(tab, groupby = "group"),
               "requires a Dataset with Map")
  expect_error(plotgg_rankabun(Dat, groupby = c("group", "group")),
               "one Map variable")
  expect_error(plotgg_rankabun(Dat, groupby = "group", sortby = "C"),
               "values of 'group'")
  expect_error(plotgg_rankabun(Dat, sortby = "s9"), "sample IDs")
  expect_error(plotgg_rankabun(Dat, poisson_ci = TRUE, FUN = median),
               "FUN must be mean")
  expect_error(plotgg_rankabun(Dat, poisson_ci = TRUE, conf_level = 95),
               "conf_level")
  expect_error(plotgg_rankabun(Dat, poisson_ci = TRUE, ci_method = "wald"),
               "should be one of")
  expect_error(plotgg_rankabun(normalize(Dat), poisson_ci = TRUE),
               "counts")
  expect_error(plotgg_rankabun(Dat, variable.name = "Rank"),
               "must be different")
  expect_error(plotgg_rankabun(Dat, groupby = "group", value.name = "group"),
               "must be different")
  map_na <- map
  map_na$group[1] <- NA
  expect_error(plotgg_rankabun(tab, map_na, groupby = "group"),
               "missing values")
})

test_that("plotgg_rankabun2 still works with a deprecation warning", {
  expect_warning(p <- plotgg_rankabun2(Dat, groupby = "group", sortby = "A"),
                 "deprecated")
  expect_identical(p$data, plotgg_rankabun(Dat, groupby = "group",
                                           sortby = "A",
                                           poisson_ci = TRUE)$data)
  expect_warning(p <- plotgg_rankabun2(Tab = tab, Map = map,
                                       groupby = "group", sortby = "A",
                                       sample.id.name = "SAMPLEID"),
                 "poisson_ci")
  expect_identical(p$data, plotgg_rankabun(Dat, groupby = "group",
                                           sortby = "A",
                                           poisson_ci = TRUE)$data)
})
