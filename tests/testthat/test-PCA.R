tab <- tibble::tibble(taxon_id = paste0("t", 1:4),
                      s1 = c(10, 0, 3, 5), s2 = c(8, 2, 1, 5),
                      s3 = c(1, 9, 4, 5), s4 = c(0, 12, 6, 5),
                      s5 = c(5, 5, 5, 5))
map <- tibble::tibble(sample_id = paste0("s", 1:5),
                      group = c("A", "A", "B", "B", "C"))
tax <- tibble::tibble(taxon_id = tab$taxon_id, Taxonomy = paste0("k;", 1:4))
Dat <- create_dataset(tab, map, tax)
m <- .tab_matrix(tab)

test_that("Dataset, tibble and matrix agree with prcomp", {
  ref <- prcomp(t(m), center = TRUE)
  res <- PCA(Dat)
  expect_s3_class(res, "PCA")
  expect_equal(res$scores, ref$x)
  expect_equal(res$loadings, ref$rotation)
  expect_equal(res$sdev, ref$sdev)
  expect_equal(res$totvar, sum(ref$sdev^2))
  for(other in list(PCA(tab), PCA(m))){
    expect_equal(other$scores, res$scores)
    expect_null(other$Map)
    expect_null(other$Tax)
  }
  expect_identical(res$Map, Dat$Map)
  expect_identical(res$Tax, Dat$Tax)
  expect_identical(rownames(res$scores), samples(Dat))
  expect_identical(rownames(res$loadings), taxa(Dat))
})

test_that("dim selects components and keeps matrices", {
  res <- PCA(Dat, dim = 1)
  expect_true(is.matrix(res$scores))
  expect_identical(colnames(res$scores), "PC1")
  expect_identical(dim(res$loadings), c(4L, 1L))
  expect_length(res$sdev, 1)
  expect_identical(ncol(PCA(Dat)$scores), 4L)
})

test_that("cor = TRUE scales taxa, and fails on constant taxa", {
  Dat2 <- create_dataset(tab[1:3, ], map)
  expect_equal(PCA(Dat2, cor = TRUE)$scores,
               prcomp(t(.tab_matrix(Dat2$Tab)), scale. = TRUE)$x)
  expect_error(PCA(Dat, cor = TRUE), "constant abundance")
})

test_that("summary and print", {
  s <- summary(PCA(Dat))
  expect_s3_class(s, "summary.PCA")
  expect_equal(sum(s$vartab$Var.explained), 100)
  expect_equal(tail(s$vartab$Cumulative, 1), 100)
  expect_output(print(s, n = 10), "PC4")
  expect_output(print(PCA(Dat)), "5 samples, 4 taxa, 4 components")
  expect_output(print(PCA(tab)), "Metadata \\(Map\\): no")
})

test_that("invalid inputs are rejected", {
  expect_error(PCA(Dat, dim = 0), "dim must be")
  expect_error(PCA(Dat, dim = 10), "dim must be")
  expect_error(PCA(matrix(letters[1:4], 2)), "numeric")
})
