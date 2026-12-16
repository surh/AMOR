#' Principal Coordinates Analysis
#'
#' Performs Principal Coordinates Analysis (PCoA, classical multidimensional
#' scaling) of the samples in an abundance table, or of a distance matrix.
#'
#' The input can be:
#' \itemize{
#' \item A Dataset object (see \code{\link{create_dataset}}).
#' \item A tibble with a \code{taxon_id} column and one numeric column per
#' sample (the \code{Tab} element of a Dataset), or a numeric matrix with
#' taxa as rows and samples as columns.
#' \item A \code{dist} object with the distances between samples; then
#' \code{distfun} is not used.
#' }
#' For abundance tables, the distances between samples are calculated with
#' \code{distfun}. The ordination is computed with
#' \code{\link[stats]{cmdscale}}. It is equivalent to \code{pco} from the
#' \pkg{labdsv} package, which is not required.
#'
#' @param x A Dataset object, a Tab tibble, a numeric matrix with samples as
#' columns and taxa as rows, or a \code{dist} object.
#' @param dim Number of dimensions to return. Must be smaller than the
#' number of samples.
#' @param distfun Function that calculates the distances between samples.
#' It must take a matrix and return a \code{dist} object of its rows, like
#' \code{\link[stats]{dist}} (default, Euclidean distance). It can also be
#' \code{\link{beta_diversity}} to use Bray-Curtis dissimilarities; it is then
#' applied to the samples automatically.
#' @param ... Other arguments passed to the default method.
#'
#' @return A \code{PCO} object: the list returned by
#' \code{\link[stats]{cmdscale}} (with \code{eig = TRUE}), whose
#' \code{points} matrix has samples as rows and columns \code{PCo1},
#' \code{PCo2}, ..., plus elements \code{Map} and \code{Tax} with the sample
#' metadata and taxonomy of the Dataset (or \code{NULL}). There are
#' \code{print}, \code{summary} and \code{\link{plotgg.PCO}} methods for it.
#'
#' @author Sur Herrera Paredes
#'
#' @seealso \code{\link{plotgg.PCO}}, \code{\link{PCA}},
#' \code{\link{beta_diversity}}, \code{\link{create_dataset}},
#' \code{\link[stats]{cmdscale}}
#'
#' @export
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#' Dat <- create_dataset(Rhizo, Rhizo.map)
#'
#' # Euclidean distances
#' Dat.pco <- PCO(Dat, dim = 2)
#' Dat.pco
#' summary(Dat.pco)
#' plotgg(Dat.pco, shape = "fraction", col = "accession", point_size = 4)
#'
#' # Bray-Curtis dissimilarities
#' Dat.bc <- PCO(Dat, distfun = beta_diversity)
#' plotgg(Dat.bc, col = "fraction", point_size = 3)
#'
#' # From a Tab tibble, or from a distance matrix (no metadata attached)
#' PCO(Rhizo, distfun = beta_diversity)
#' PCO(beta_diversity(Dat))
PCO <- function(x, ...) UseMethod("PCO")

#' @rdname PCO
#' @method PCO default
#' @importFrom stats cmdscale
#' @export
PCO.default <- function(x, dim = 3, distfun = dist, ...){
  if(inherits(x, "dist")){
    d <- x
  }else{
    m <- .abundance_matrix(x)
    d <- .row_dist(t(m), distfun, "samples")
  }
  nsamples <- attr(d, "Size")
  if(length(dim) != 1 || !is.numeric(dim) || is.na(dim) || dim < 1 ||
     dim >= nsamples || dim != round(dim)){
    stop("ERROR: dim must be a whole number between 1 and the number of ",
         "samples minus one (", nsamples - 1, ").", call. = TRUE)
  }

  # Taken from labdsv
  res <- cmdscale(d, k = dim, eig = TRUE)
  colnames(res$points) <- paste("PCo", 1:ncol(res$points), sep = "")
  res$Map <- NULL
  res$Tax <- NULL
  class(res) <- "PCO"
  res
}

#' @rdname PCO
#' @method PCO Dataset
#' @export
PCO.Dataset <- function(x, dim = 3, distfun = dist, ...){
  res <- PCO.default(.tab_matrix(x$Tab), dim = dim, distfun = distfun)
  res$Map <- x$Map
  res$Tax <- x$Tax
  res
}

#' @export
summary.PCO <- function(object, ...){
  ncomponents <- ncol(object$points)
  components <- paste("PCo", 1:ncomponents, sep = "")
  percvar <- 100 * (object$eig[object$eig >= 0]) /
    sum(object$eig[object$eig >= 0])
  cumvar <- cumsum(percvar)

  vartab <- data.frame(Component = components,
                       Var.explained = percvar[1:ncomponents],
                       Cumulative = cumvar[1:ncomponents])

  sum.pco <- list(vartab = vartab,
                  ncomponents = ncomponents)
  class(sum.pco) <- "summary.PCO"

  return(sum.pco)
}

#' @export
print.summary.PCO <- function(x, digits = 2, n = 5, ...){
  cat("Principal Coordinate Analysis:\n")
  cat("\t", x$ncomponents, " Components\n\n")

  tab <- x$vartab[1:min(n, nrow(x$vartab)), ]
  tab[, 2:3] <- round(tab[, 2:3], digits = digits)
  print(tab)
  invisible(x)
}

#' @export
print.PCO <- function(x, ...){
  vartab <- summary(x)$vartab
  n <- min(3, nrow(vartab))
  cat("A PCO object:\n")
  cat("  ", nrow(x$points), " samples, ", ncol(x$points), " axes\n",
      sep = "")
  cat("  Variance explained: ",
      paste0(vartab$Component[1:n], " ",
             round(vartab$Var.explained[1:n], 2), "%", collapse = ", "),
      if(nrow(vartab) > n) ", ..." else "", "\n", sep = "")
  cat("  Metadata (Map): ", if(is.null(x$Map)) "no" else "yes",
      "; taxonomy (Tax): ", if(is.null(x$Tax)) "no" else "yes", "\n",
      sep = "")
  invisible(x)
}

#' Plot a PCoA
#'
#' Method of \code{\link{plotgg}} for plotting the results of
#' \code{\link{PCO}}: the samples in two axes of the ordination.
#'
#' The aesthetics \code{shape}, \code{col} and \code{fill} map variables of
#' the sample metadata (the \code{Map} of the Dataset given to
#' \code{\link{PCO}}).
#'
#' @param x A \code{PCO} object.
#' @param components Vector of length 2 indicating which components to plot.
#' @param shape String indicating which variable to use as aesthetics mapping
#' for shape. Must correspond to a column header in the Map element of the
#' PCO object.
#' @param col String indicating which variable to use as aesthetics mapping
#' for color. Must correspond to a column header in the Map element of the
#' PCO object.
#' @param fill String indicating which variable to use as aesthetics mapping
#' for fill. Must correspond to a column header in the Map element of the PCO
#' object.
#' @param point_size size for the points in the plot
#' @param ... Ignored.
#'
#' @return A ggplot2 object of the PCoA plot. The axis titles show the
#' percentage of variance explained by each axis.
#'
#' @author Sur Herrera Paredes
#'
#' @export
#'
#' @seealso \code{\link{PCO}}, \code{\link{plotgg}}
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#' Dat <- create_dataset(Rhizo, Rhizo.map)
#'
#' Dat.pco <- PCO(Dat, dim = 3, distfun = beta_diversity)
#' plotgg(Dat.pco)
#' plotgg(Dat.pco, shape = "fraction", point_size = 3)
#' plotgg(Dat.pco, shape = "fraction", col = "accession", point_size = 4)
#' plotgg(Dat.pco, components = c("PCo2", "PCo3"), col = "fraction")
plotgg.PCO <- function(x, components = c("PCo1", "PCo2"), shape = NULL,
                       col = NULL, fill = NULL, point_size = 2, ...){
  aesthetics <- list(shape = shape, col = col, fill = fill)
  d <- .ordination_data(x$points, components, x$Map, aesthetics, "PCO")
  p1 <- ggplot(d, aes(x = .data[[components[1]]],
                      y = .data[[components[2]]]))
  .ordination_plot(p1, summary(x)$vartab, components, point_size, aesthetics)
}
