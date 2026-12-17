# Building plots needs a graphics device; use a null one so no Rplots.pdf
# file is created. It is closed when this file finishes.
grDevices::pdf(NULL)
null_device <- grDevices::dev.cur()
withr::defer(grDevices::dev.off(null_device))

test_that("theme_blackbox draws a black panel border of the given width", {
  th <- theme_blackbox()
  expect_true(ggplot2::is_theme(th))
  expect_identical(th$panel.background$colour, "black")
  expect_equal(th$panel.background$linewidth, 3)
  expect_true(is.na(th$panel.background$fill))
  expect_equal(theme_blackbox(border.size = 1)$panel.background$linewidth, 1)
})

test_that("theme_blackbox removes the grid and legend key backgrounds", {
  th <- theme_blackbox()
  expect_s3_class(th$panel.grid, "element_blank")
  expect_s3_class(th$legend.key, "element_blank")
  expect_identical(th$axis.text$colour, "black")
  expect_identical(th$axis.title$face, "bold")
})

test_that("theme_blackbox can be added to a plot", {
  p <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3, g = c("a", "b", "c")),
                       ggplot2::aes(x = .data$x, y = .data$y,
                                    colour = .data$g)) +
    ggplot2::geom_point() +
    theme_blackbox()
  expect_no_warning(ggplot2::ggplot_build(p))
  expect_no_warning(ggplot2::ggplotGrob(p))
})
