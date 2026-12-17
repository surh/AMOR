x <- matrix(1:12, nrow = 4,
            dimnames = list(paste0("R", 1:4), paste0("C", 1:3)))

test_that("rows and columns are collapsed", {
  r <- collapse_matrix(x, groups = c("a", "b", "a", "b"), dim = 1)
  expect_identical(dimnames(r), list(c("a", "b"), colnames(x)))
  expect_equal(r["a", ], colSums(x[c(1, 3), ]))

  r <- collapse_matrix(x, groups = c("g1", "g1", "g2"), dim = 2, FUN = mean)
  expect_identical(dimnames(r), list(rownames(x), c("g1", "g2")))
  expect_equal(r[, "g1"], rowMeans(x[, 1:2]))
  expect_equal(r[, "g2"], x[, 3])
})

test_that("a single group keeps its name and matrix shape", {
  r <- collapse_matrix(x, groups = rep("all", 4), dim = 1)
  expect_true(is.matrix(r))
  expect_identical(dimnames(r), list("all", colnames(x)))
  expect_equal(r[1, ], colSums(x))

  r <- collapse_matrix(x, groups = rep("all", 3), dim = 2)
  expect_identical(dimnames(r), list(rownames(x), "all"))
})

test_that("one-column matrix and unused factor levels work", {
  r <- collapse_matrix(x[, 1, drop = FALSE], groups = c(1, 1, 2, 2), dim = 1)
  expect_identical(dimnames(r), list(c("1", "2"), "C1"))
  g <- factor(c("a", "b", "a", "b"), levels = c("z", "a", "b"))
  expect_identical(rownames(collapse_matrix(x, g, dim = 1)), c("a", "b"))
})

test_that("invalid inputs are rejected", {
  expect_error(collapse_matrix(as.data.frame(x), 1:4), "must be a matrix")
  expect_error(collapse_matrix(x, 1:3, dim = 1), "length of groups")
  expect_error(collapse_matrix(x, c("a", NA, "a", "b")), "missing values")
  expect_error(collapse_matrix(x, 1:4, dim = 3), "dim must be")
})
