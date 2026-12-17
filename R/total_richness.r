#' Total richness of an abundance table
#'
#' Calculates the total richness (number of taxa) of a group of samples,
#' i.e. the number of taxa with counts in at least one of them.
#'
#' This is the default diversity function (\code{divfun}) of
#' \code{\link{site_diversity}} and \code{\link{compare_site_diversity}}.
#' A \code{divfun} must take a numeric matrix with taxa as rows and samples
#' as columns, and return a single number; see the examples for another
#' one.
#'
#' @param Tab Abundances: a numeric matrix with taxa as rows and samples as
#' columns, a Tab tibble (with a \code{taxon_id} column), a Dataset, or a
#' numeric vector with the abundances of one sample.
#'
#' @return The number of taxa with abundance greater than zero in at least
#' one sample.
#'
#' @author Sur Herrera Paredes
#'
#' @seealso \code{\link{site_diversity}}, \code{\link{compare_site_diversity}}
#'
#' @export
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#' Dat <- create_dataset(Rhizo, Rhizo.map)
#'
#' # Taxa observed in the whole Dataset and in one sample
#' total_richness(Dat)
#' total_richness(Dat$Tab$D1)
#'
#' # Another diversity function: Shannon diversity of the pooled samples
#' shannon <- function(x){
#'   p <- rowSums(x) / sum(x)
#'   p <- p[p > 0]
#'   -sum(p * log(p))
#' }
#' shannon(as.matrix(Dat$Tab[, samples(Dat)]))
total_richness <- function(Tab){
  if(is.numeric(Tab) && is.null(dim(Tab))){
    return(sum(Tab > 0))
  }
  sum(rowSums(.abundance_matrix(Tab, arg_name = "Tab")) > 0)
}
