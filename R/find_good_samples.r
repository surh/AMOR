#' Find good samples
#'
#' Find samples with a minimum number of reads.
#'
#' A sample is "good" if its total count (sum over all taxa) is at least
#' \code{min_counts}. This is a utility that only returns a logical index;
#' use \code{\link{filter_dataset}} to obtain a Dataset with only the good
#' samples.
#'
#' @param x A Dataset object (see \code{\link{create_dataset}}), a tibble
#' with a \code{taxon_id} column and one numeric column per sample, or an
#' abundance matrix with samples as columns.
#' @param min_counts Minimum total count per sample to keep. Samples with
#' \code{colSums >= min_counts} are good. The default (1) only rejects
#' samples without counts.
#' @param ... Other arguments passed to the default method.
#'
#' @return A logical vector, named by sample when sample names are
#' available, specifying which samples to keep.
#'
#' @seealso \code{\link{find_measurable_taxa}}, \code{\link{filter_dataset}}
#' @export
#' @author Sur Herrera Paredes
#'
#' @examples
#' # From a matrix
#' mat <- matrix(rep(c(2,0,1),each = 10), ncol = 3)
#' find_good_samples(mat, min_counts = 10)
#' mat[ , find_good_samples(mat, min_counts = 10)]
#'
#' # From a Tab tibble or a Dataset
#' data(Rhizo)
#' data(Rhizo.map)
#' Dat <- create_dataset(Rhizo, Rhizo.map)
#' good <- find_good_samples(Dat, min_counts = 400)
#' sum(good)
#' identical(good, find_good_samples(Rhizo, min_counts = 400))
#' names(good)[!good]
find_good_samples <- function(x, ...) UseMethod("find_good_samples")

#' @rdname find_good_samples
#' @export
find_good_samples.default <- function(x, min_counts = 1, ...){
  if(length(min_counts) != 1 || !is.numeric(min_counts) ||
     is.na(min_counts) || min_counts < 0){
    stop("ERROR: min_counts must be a single non-negative number.",
         call. = TRUE)
  }
  x <- .abundance_matrix(x)
  colSums(x) >= min_counts
}

#' @rdname find_good_samples
#' @export
find_good_samples.Dataset <- function(x, min_counts = 1, ...){
  find_good_samples.default(.tab_matrix(x$Tab), min_counts = min_counts)
}
