# Building plots needs a graphics device; use a null one so no Rplots.pdf
# file is created. It is closed when this file finishes.
grDevices::pdf(NULL)
null_device <- grDevices::dev.cur()
withr::defer(grDevices::dev.off(null_device))

tab <- tibble::tibble(taxon_id = c("t1", "t2", "t3"),
                      s1 = c(0, 5, 1), s2 = c(10, 0, 1),
                      s3 = c(3, 3, 0), s4 = c(8, 1, 1))
map <- tibble::tibble(sample_id = paste0("s", 1:4),
                      group = c("B", "A", "B", "A"),
                      batch = c(2, 2, 1, 1))
Dat <- create_dataset(tab, map)

levels_of <- function(p, col) levels(p$data[[col]])
fill_name <- function(p) p$scales$get_scales("fill")$name

test_that("Dataset, tibble + Map and matrix + data.frame give the same data", {
  p <- heatgg(Dat = Dat)
  expect_s3_class(p, "ggplot")
  expect_identical(heatgg(Tab = tab, Map = map)$data, p$data)
  mat <- .tab_matrix(tab)
  map_df <- data.frame(group = map$group, batch = map$batch,
                       row.names = map$sample_id)
  expect_message(p2 <- heatgg(Tab = mat, Map = map_df), "row names")
  expect_identical(p2$data, p$data)
})

test_that("plot data has one row per taxon and sample, with Map variables", {
  p <- heatgg(Dat = Dat, col.name = "OTU", sample.id.var = "Sample",
              value.name = "Count")
  expect_identical(nrow(p$data), 12L)
  expect_setequal(colnames(p$data),
                  c("OTU", "Sample", "Count", "group", "batch"))
  row <- p$data[p$data$OTU == "t2" & p$data$Sample == "s1", ]
  expect_equal(row$Count, 5)
  expect_identical(row$group, "B")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("samples are ordered by Tab order or Map variables", {
  expect_identical(levels_of(heatgg(Dat = Dat), "sample_id"),
                   c("s1", "s2", "s3", "s4"))
  expect_identical(levels_of(heatgg(Dat = Dat, order.samples.by = "group"),
                             "sample_id"), c("s2", "s4", "s1", "s3"))
  expect_identical(levels_of(heatgg(Dat = Dat,
                                    order.samples.by = c("group", "batch")),
                             "sample_id"), c("s4", "s2", "s3", "s1"))
})

test_that("taxa are ordered by Tab order, abundance or prevalence", {
  expect_identical(levels_of(heatgg(Dat = Dat), "Taxon"), c("t1", "t2", "t3"))
  # totals: t1 = 21, t2 = 9, t3 = 3; prevalence: t1 = 3, t2 = 3, t3 = 3
  expect_identical(levels_of(heatgg(Dat = Dat, order.taxa.by = "abundance"),
                             "Taxon"), c("t1", "t2", "t3"))
  Dat2 <- create_dataset(tibble::tibble(taxon_id = c("a", "b", "c"),
                                        s1 = c(1, 50, 2), s2 = c(1, 0, 2)))
  expect_identical(levels_of(heatgg(Dat = Dat2, order.taxa.by = "abundance"),
                             "Taxon"), c("b", "c", "a"))
  expect_identical(levels_of(heatgg(Dat = Dat2, order.taxa.by = "prevalence"),
                             "Taxon"), c("c", "a", "b"))
})

test_that("works without Map and with facets", {
  p <- heatgg(Tab = tab)
  expect_setequal(colnames(p$data), c("Taxon", "sample_id", "Abundance"))
  expect_no_error(ggplot2::ggplot_build(p))
  p <- heatgg(Dat = Dat, facet = group ~ .)
  expect_s3_class(p$facet, "FacetGrid")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("legend shows the transformation and zeros do not warn", {
  expect_identical(fill_name(heatgg(Dat = Dat)), "Abundance (log1p)")
  expect_identical(fill_name(heatgg(Dat = Dat, trans = "sqrt",
                                    value.name = "Reads")), "Reads (sqrt)")
  expect_identical(fill_name(heatgg(Dat = Dat, trans = "identity")),
                   "Abundance")
  expect_no_warning(ggplot2::ggplot_build(heatgg(Dat = Dat)))
})

test_that("clustering returns a single buildable figure", {
  for(cl in list("both", "samples", "taxa", TRUE)){
    p <- heatgg(Dat = Dat, cluster = cl)
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
  }
  expect_s3_class(heatgg(Dat = Dat, cluster = "samples",
                         order.taxa.by = "abundance"), "ggplot")
  expect_s3_class(heatgg(Dat = Dat, cluster = "taxa",
                         order.samples.by = "group"), "ggplot")
  expect_identical(heatgg(Dat = Dat, cluster = FALSE)$data,
                   heatgg(Dat = Dat)$data)
})

test_that("invalid arguments are rejected", {
  expect_error(heatgg(Tab = tab, Map = map[1:3, ]), "Missing from Map: s4")
  expect_error(heatgg(Dat = Dat, order.samples.by = "treatment"),
               "not found in Map: treatment")
  expect_error(heatgg(Dat = Dat, facet = treatment ~ .), "not found in Map")
  expect_error(heatgg(Tab = tab, order.samples.by = "group"),
               "requires a Dataset with Map")
  expect_error(heatgg(Dat = Dat, col.name = "group"), "already exist")
  expect_error(heatgg(Dat = Dat, value.name = "Taxon"), "must be different")
  expect_error(heatgg(Dat = Dat, facet = group ~ ., cluster = "samples"),
               "clustering samples")
  expect_error(heatgg(Dat = Dat, facet = group ~ ., cluster = "both"),
               "clustering samples")
  expect_error(heatgg(Dat = Dat, facet = . ~ group, cluster = "taxa"),
               "by rows only")
  expect_error(heatgg(Dat = Dat, facet = batch ~ group, cluster = "taxa"),
               "by rows only")
  expect_error(heatgg(Dat = Dat, facet = ~ group, cluster = "taxa"),
               "by rows only")
  expect_error(heatgg(Dat = Dat, order.samples.by = "group",
                      cluster = "samples"), "clustering samples")
  expect_error(heatgg(Dat = Dat, order.taxa.by = "abundance",
                      cluster = "both"), "clustering taxa")
  expect_error(heatgg(Dat = Dat, cluster = "rows"), "should be one of")
  expect_error(heatgg(Dat = Dat, order.taxa.by = "name"), "should be one of")
  expect_error(heatgg(Tab = tab[1, ], cluster = "taxa"), "at least two taxa")
})

test_that("distfun can be beta_diversity", {
  m <- .tab_matrix(tab)
  hc <- .heatgg_hclust(m, beta_diversity, "complete", "taxa")
  ref <- hclust(beta_diversity(m, sample_dim = 1))
  expect_identical(hc$order, ref$order)
  expect_identical(hc$labels, taxa(Dat))
  hc <- .heatgg_hclust(t(m), beta_diversity, "complete", "samples")
  expect_equal(hc$height, hclust(beta_diversity(m))$height)
  # A wrapped function still works the same
  hc2 <- .heatgg_hclust(t(m), function(x) beta_diversity(x, sample_dim = 1),
                        "complete", "samples")
  expect_identical(hc$order, hc2$order)
  for(cl in c("both", "samples", "taxa")){
    expect_no_error(ggplot2::ggplot_build(heatgg(Dat = Dat, cluster = cl,
                                                 distfun = beta_diversity)))
  }
})

test_that("Bray-Curtis on taxa without counts gives a clear error", {
  # Bray-Curtis between two taxa without counts is 0/0
  Dat0 <- create_dataset(tibble::tibble(taxon_id = c("a", "b", "c", "d"),
                                        s1 = c(1, 0, 3, 0),
                                        s2 = c(2, 0, 1, 0)))
  expect_error(heatgg(Dat = Dat0, cluster = "taxa", distfun = beta_diversity),
               "missing or infinite")
  expect_no_error(heatgg(Dat = clean(Dat0, verbose = FALSE), cluster = "taxa",
                         distfun = beta_diversity))
})

test_that("hclust.method is passed to hclust", {
  m <- .tab_matrix(tab)
  for(method in c("complete", "average", "ward.D2")){
    hc <- .heatgg_hclust(m, dist, method, "taxa")
    expect_identical(hc$method, method)
    expect_identical(hc$order, hclust(dist(m), method = method)$order)
  }
  expect_no_error(heatgg(Dat = Dat, cluster = "both",
                         hclust.method = "average"))
  expect_error(heatgg(Dat = Dat, cluster = "both", hclust.method = "nope"),
               "invalid clustering method")
})

test_that("facets by rows can be combined with clustering taxa", {
  p <- heatgg(Dat = Dat, cluster = "taxa", facet = group ~ .)
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
  p <- heatgg(Dat = Dat, cluster = "taxa", facet = group + batch ~ .,
              order.samples.by = "batch")
  expect_no_error(ggplot2::ggplot_build(p))
})
