tab <- tibble::tibble(taxon_id = paste0("t", 1:4),
                      s1 = c(10, 0, 3, 5), s2 = c(8, 2, 1, 5),
                      s3 = c(1, 9, 4, 5), s4 = c(0, 12, 6, 5),
                      s5 = c(5, 5, 5, 5))
map <- tibble::tibble(sample_id = paste0("s", 1:5),
                      group = c("A", "A", "B", "B", "C"))
Dat <- create_dataset(tab, map)
m <- .tab_matrix(tab)

test_that("dist, matrix, tibble and Dataset agree with cmdscale", {
  ref <- cmdscale(dist(t(m)), k = 2, eig = TRUE)
  res <- PCO(Dat, dim = 2)
  expect_s3_class(res, "PCO")
  expect_equal(unname(res$points), unname(ref$points))
  expect_identical(colnames(res$points), c("PCo1", "PCo2"))
  expect_identical(rownames(res$points), samples(Dat))
  expect_equal(res$eig, ref$eig)
  for(other in list(PCO(tab, dim = 2), PCO(m, dim = 2),
                    PCO(dist(t(m)), dim = 2))){
    expect_equal(other$points, res$points)
    expect_null(other$Map)
  }
  expect_identical(res$Map, Dat$Map)
})

test_that("distfun can be beta_diversity", {
  res <- PCO(Dat, dim = 2, distfun = beta_diversity)
  expect_equal(res$points, PCO(beta_diversity(m), dim = 2)$points)
  # Same as any function returning distances between rows
  res2 <- PCO(Dat, dim = 2,
              distfun = function(x) beta_diversity(x, sample_dim = 1))
  expect_equal(res2$points, res$points)
})

test_that("summary and print", {
  res <- PCO(Dat, dim = 3)
  s <- summary(res)
  expect_identical(s$ncomponents, 3L)
  expect_identical(s$vartab$Component, c("PCo1", "PCo2", "PCo3"))
  expect_true(all(diff(s$vartab$Cumulative) >= 0))
  expect_output(print(s), "PCo3")
  expect_output(print(res), "5 samples, 3 axes")
})

test_that("invalid inputs are rejected", {
  expect_error(PCO(Dat, dim = 5), "dim must be")
  expect_error(PCO(Dat, dim = 0), "dim must be")
  Dat0 <- create_dataset(tibble::tibble(taxon_id = c("a", "b"),
                                        s1 = c(1, 2), s2 = c(0, 0),
                                        s3 = c(0, 0), s4 = c(3, 1)))
  expect_error(PCO(Dat0, dim = 2, distfun = beta_diversity),
               "missing or infinite")
})
