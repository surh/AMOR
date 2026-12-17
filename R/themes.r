#' Blackbox theme
#'
#' A ggplot2 theme that draws a thick black border around every panel. It
#' also removes the grid lines, uses black axis text and bold axis titles,
#' and draws legend keys without a background.
#'
#' It is the default theme of several AMOR plotting functions, and can be
#' added to any ggplot2 plot with \code{+}. Its settings can be changed by
#' adding \code{\link[ggplot2]{theme}} after it.
#'
#' @param border.size Line width of the panel border, in ggplot2
#' \code{linewidth} units.
#'
#' @return A ggplot2 theme object, to add to a plot with \code{+}.
#'
#' @seealso \code{\link{plotgg.Dataset}}, \code{\link{plotgg.PCA}},
#' \code{\link{plotgg.PCO}}, \code{\link{plotgg.site.diversity}},
#' \code{\link{plotgg_rankabun}}
#'
#' @author Sur Herrera Paredes
#'
#' @importFrom ggplot2 theme element_text element_rect element_blank
#' @export
#'
#' @examples
#' library(ggplot2)
#' p <- ggplot(mtcars, aes(x = wt, y = mpg, colour = factor(cyl))) +
#'   geom_point()
#'
#' p + theme_blackbox()
#'
#' # A thinner border
#' p + theme_blackbox(border.size = 1)
#'
#' # Other settings can be changed afterwards
#' p + theme_blackbox() + theme(legend.position = "bottom")
theme_blackbox <- function(border.size = 3){
  theme(axis.text = element_text(color="black"),
        axis.title = element_text(face="bold"),
        panel.background = element_rect(color = "black",
                                        linewidth = border.size,
                                        fill = NA),
        panel.grid = element_blank(),
        legend.key = element_blank())
}
  
  