#' Principal Component Analysis
#'
#' Performs principal component analysis (PCA) of the samples in an
#' abundance table.
#'
#' The abundances can be given as a Dataset object (see
#' \code{\link{create_dataset}}), a tibble with a \code{taxon_id} column and
#' one numeric column per sample (the \code{Tab} element of a Dataset), or a
#' numeric matrix with taxa as rows and samples as columns. Samples are the
#' observations and taxa the variables of the PCA, which is computed with
#' \code{\link[stats]{prcomp}} on centered data. It is equivalent to
#' \code{pca} from the \pkg{labdsv} package, which is not required.
#'
#' @param x A Dataset object, a Tab tibble, or a numeric matrix with samples
#' as columns and taxa as rows.
#' @param cor logical value indicating whether the correlation matrix should
#' be used instead of the covariance matrix, i.e. whether taxa are scaled to
#' unit variance. Taxa with constant abundance must be removed first (e.g.
#' with \code{\link{clean}} or \code{\link{filter_dataset}}).
#' @param dim Number of components to return. By default (\code{NULL}) all
#' of them.
#' @param ... Other arguments passed to the default method.
#'
#' @return A \code{PCA} object, a list with:
#' \describe{
#' \item{scores}{Matrix of sample scores (samples as rows, components
#' \code{PC1}, \code{PC2}, ... as columns).}
#' \item{loadings}{Matrix of taxon loadings (taxa as rows, components as
#' columns).}
#' \item{sdev}{Standard deviation of each component.}
#' \item{totvar}{Total variance.}
#' \item{Map}{The sample metadata (\code{Map}) of the Dataset, or
#' \code{NULL}.}
#' \item{Tax}{The taxonomy (\code{Tax}) of the Dataset, or \code{NULL}.}
#' }
#' There are \code{print}, \code{summary} and \code{\link{plotgg.PCA}}
#' methods for it.
#'
#' @author Sur Herrera Paredes
#'
#' @seealso \code{\link{plotgg.PCA}}, \code{\link{PCO}},
#' \code{\link{create_dataset}}, \code{\link[stats]{prcomp}}
#'
#' @export
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#' Dat <- create_dataset(Rhizo, Rhizo.map)
#'
#' Dat.pca <- PCA(Dat)
#' Dat.pca
#' summary(Dat.pca)
#' plotgg(Dat.pca, col = "accession", shape = "fraction", point_size = 4,
#'        biplot = TRUE)
#'
#' # From a Tab tibble or a matrix (no metadata attached)
#' pca2 <- PCA(Rhizo, dim = 5)
#' pca2
#' all.equal(pca2$scores, Dat.pca$scores[, 1:5])
#'
#' # Using the correlation matrix requires removing constant taxa
#' summary(PCA(clean(Dat, verbose = FALSE), cor = TRUE))
PCA <- function(x, ...) UseMethod("PCA")

#' @rdname PCA
#' @method PCA default
#' @importFrom stats prcomp
#' @export
PCA.default <- function(x, cor = FALSE, dim = NULL, ...){
  m <- .abundance_matrix(x)
  if(cor && any(apply(m, 1, stats::var) == 0)){
    stop("ERROR: some taxa have constant abundance, so cor = TRUE cannot ",
         "scale them. Remove them first, e.g. with clean() or ",
         "filter_dataset().", call. = TRUE)
  }

  # Taken from labdsv
  temp <- prcomp(t(m), retx = TRUE, center = TRUE, scale. = cor)
  ncomp <- length(temp$sdev)
  if(is.null(dim)){
    dim <- ncomp
  }
  if(length(dim) != 1 || !is.numeric(dim) || is.na(dim) || dim < 1 ||
     dim > ncomp || dim != round(dim)){
    stop("ERROR: dim must be a whole number between 1 and the number of ",
         "components (", ncomp, ").", call. = TRUE)
  }

  res <- list(scores = temp$x[, 1:dim, drop = FALSE],
              loadings = temp$rotation[, 1:dim, drop = FALSE],
              sdev = temp$sdev[1:dim],
              totvar = sum(temp$sdev^2),
              Map = NULL,
              Tax = NULL)
  class(res) <- "PCA"
  res
}

#' @rdname PCA
#' @method PCA Dataset
#' @export
PCA.Dataset <- function(x, cor = FALSE, dim = NULL, ...){
  res <- PCA.default(.tab_matrix(x$Tab), cor = cor, dim = dim)
  res$Map <- x$Map
  res$Tax <- x$Tax
  res
}

#' @export
summary.PCA <- function(object, ...){
  ncomponents <- length(object$sdev)
  components <- paste("PC", 1:ncomponents, sep = "")
  percvar <- 100 * (object$sdev^2) / object$totvar
  cumvar <- cumsum(percvar)

  vartab <- data.frame(Component = components,
                       Var.explained = percvar,
                       Cumulative = cumvar)

  sum.pca <- list(vartab = vartab,
                  ncomponents = ncomponents)
  class(sum.pca) <- "summary.PCA"

  return(sum.pca)
}

#' @export
print.summary.PCA <- function(x, digits = 2, n = 5, ...){
  .print_ordination_summary(x, "Principal Component Analysis",
                            digits = digits, n = n)
}

# Print the summary of a PCA or PCO object: a title, the number of
# components and the variance explained by the first n
.print_ordination_summary <- function(x, title, digits, n){
  cat(title, ":\n", sep = "")
  cat("\t", x$ncomponents, " Components\n\n")

  tab <- x$vartab[1:min(n, nrow(x$vartab)), ]
  tab[, 2:3] <- round(tab[, 2:3], digits = digits)
  print(tab)
  invisible(x)
}

#' @export
print.PCA <- function(x, ...){
  vartab <- summary(x)$vartab
  n <- min(3, nrow(vartab))
  cat("A PCA object:\n")
  cat("  ", nrow(x$scores), " samples, ", nrow(x$loadings), " taxa, ",
      ncol(x$scores), " components\n", sep = "")
  cat("  Variance explained: ",
      paste0(vartab$Component[1:n], " ",
             round(vartab$Var.explained[1:n], 2), "%", collapse = ", "),
      if(nrow(vartab) > n) ", ..." else "", "\n", sep = "")
  cat("  Metadata (Map): ", if(is.null(x$Map)) "no" else "yes",
      "; taxonomy (Tax): ", if(is.null(x$Tax)) "no" else "yes", "\n",
      sep = "")
  invisible(x)
}

#' Plot a PCA
#'
#' Method of \code{\link{plotgg}} for plotting the results of
#' \code{\link{PCA}}: the scores of the samples in two components, and
#' optionally the loadings of the taxa (biplot).
#'
#' The aesthetics \code{shape}, \code{col} and \code{fill} map variables of
#' the sample metadata (the \code{Map} of the Dataset given to
#' \code{\link{PCA}}).
#'
#' @param x A \code{PCA} object.
#' @param components Vector of length 2 indicating which components to plot.
#' @param shape String indicating which variable to use as aesthetics
#' mapping for shape. Must correspond to a column header in the Map element
#' of the PCA object.
#' @param col String indicating which variable to use as aesthetics mapping
#' for color. Must correspond to a column header in the Map element of the
#' PCA object.
#' @param fill String indicating which variable to use as aesthetics mapping
#' for fill. Must correspond to a column header in the Map element of the
#' PCA object.
#' @param biplot Logical indicating whether the loadings should be plotted
#' as well. They are scaled to the range of the scores.
#' @param biplot_color Color to use for the loadings in a biplot
#' @param point_size size for the points in the plot
#' @param ... Ignored.
#'
#' @return A ggplot2 object of the PCA plot. The axis titles show the
#' percentage of variance explained by each component.
#'
#' @author Sur Herrera Paredes
#'
#' @export
#'
#' @seealso \code{\link{PCA}}, \code{\link{plotgg}}
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#' Dat <- create_dataset(Rhizo, Rhizo.map)
#' Dat.pca <- PCA(Dat)
#'
#' plotgg(PCA(Dat$Tab), point_size = 4)
#' plotgg(Dat.pca, shape = "fraction", point_size = 3)
#' plotgg(Dat.pca, col = "accession")
#' plotgg(Dat.pca, col = "accession", shape = "fraction", point_size = 4,
#'        biplot = TRUE)
#' plotgg(Dat.pca, col = "accession", components = c("PC2", "PC3"),
#'        shape = "fraction", biplot = TRUE, biplot_color = "pink",
#'        point_size = 6)
plotgg.PCA <- function(x, components = c("PC1", "PC2"), shape = NULL,
                       col = NULL, fill = NULL, biplot = FALSE,
                       biplot_color = "grey21", point_size = 2, ...){
  scores <- .ordination_data(x$scores, components, x$Map,
                             list(shape = shape, col = col, fill = fill),
                             "PCA")
  x.sum <- summary(x)
  p1 <- ggplot(scores, aes(x = .data[[components[1]]],
                           y = .data[[components[2]]]))
  if(biplot){
    loadings <- as.data.frame(x$loadings[, components, drop = FALSE])
    biplot_ratio <- max(abs(scores[[components[1]]])) /
      max(abs(loadings[[components[1]]]))
    loadings <- loadings * biplot_ratio
    loadings$taxon_id <- rownames(x$loadings)
    p1 <- p1 + geom_segment(data = loadings,
                            aes(x = 0, y = 0,
                                xend = .data[[components[1]]],
                                yend = .data[[components[2]]]),
                            arrow = grid::arrow(length = unit(0.5, "cm")),
                            col = biplot_color)
  }
  .ordination_plot(p1, x.sum$vartab, components, point_size,
                   list(shape = shape, col = col, fill = fill))
}
