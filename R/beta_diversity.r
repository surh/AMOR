#' Beta diversity
#'
#' Calculate beta diversity (pairwise dissimilarities between samples)
#' from an abundance table.
#'
#' The abundances can be given as:
#' \itemize{
#' \item A \code{Dataset} object (see \code{\link{create_dataset}}). The
#' dissimilarities are calculated between the samples in \code{X$Tab}.
#' \item A tibble (or data.frame) in the format of the \code{Tab} element
#' of a Dataset: a \code{taxon_id} column and one numeric column per sample.
#' Samples must be columns, so \code{sample_dim} must be 2.
#' \item A numeric matrix (or an object coercible into one), with samples
#' in the dimension indicated by \code{sample_dim}.
#' }
#'
#' @param X A Dataset object, a tibble with a \code{taxon_id} column and one
#' numeric column per sample, or a numeric matrix of abundances.
#' @param method Distance method to be used. One of: "Bray-Curtis"
#' @param sample_dim Dimension that contains samples, 1 for rows
#' and 2 for columns. The other dimension should contain the taxa.
#' Ignored for Dataset objects.
#' @param ... Other arguments passed to the default method.
#'
#' @return A \code{dist} object, labelled with the sample names.
#'
#' @seealso \link{dist}, \code{\link{create_dataset}}
#'
#' @importFrom stats as.dist
#' @export
#'
#' @author Sur Herrera Paredes
#'
#' @examples
#' # From a matrix, samples are columns
#' mat <- matrix(1:10, ncol = 2)
#' beta_diversity(mat)
#'
#' # From a Dataset
#' data(Rhizo)
#' data(Rhizo.map)
#' Dat <- create_dataset(Rhizo, Rhizo.map)
#' d <- beta_diversity(Dat)
#' as.matrix(d)[1:5, 1:5]
#'
#' # From a Tab tibble directly. Same result
#' all.equal(d, beta_diversity(Rhizo))
beta_diversity <- function(X, ...) UseMethod("beta_diversity")

#' @rdname beta_diversity
#' @export
beta_diversity.default <- function(X, method = "Bray-Curtis",
                                   sample_dim = 2, ...){
  if(is.data.frame(X) && "taxon_id" %in% colnames(X)){
    if(sample_dim != 2){
      stop("ERROR: sample_dim must be 2 when X is a tibble with a ",
           "'taxon_id' column (samples are columns).", call. = TRUE)
    }
    X <- .tab_matrix(X)
  }
  X <- as.matrix(X)
  if(!is.numeric(X)){
    stop("ERROR: X is not, or cannot be coerced into, a numeric matrix.",
         call. = TRUE)
  }

  if(method == "Bray-Curtis"){
    if(sample_dim == 1){
      X.t <- t(X)
    }else if(sample_dim == 2){
      X.t <- X
    }else{
      stop("Invalid sample_dim", call. = TRUE)
    }
    X.d <- apply(X, sample_dim, function(vec, X.t){
      num <- colSums(abs(vec - X.t))
      den <- colSums(vec + X.t)
      d <- num/den
      d
    }, X.t = X.t)

    X.d <- as.dist(X.d)
  }else{
    stop("Unknown method", call. = TRUE)
  }

  return(X.d)
}

#' @rdname beta_diversity
#' @export
beta_diversity.Dataset <- function(X, method = "Bray-Curtis", ...){
  beta_diversity.default(.tab_matrix(X$Tab), method = method, sample_dim = 2)
}
