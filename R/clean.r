#' Remove samples and taxons from a Dataset
#'
#' Functions that will take a Dataset object, and
#' remove samples and/or taxons with different criteria
#'
#' clean will remove any sample (column of \code{Dat$Tab}) or taxon (row of
#' \code{Dat$Tab}) from your Dataset that has no observations. The
#' corresponding rows of \code{Dat$Map} (matched by \code{sample_id}) and
#' \code{Dat$Tax} (matched by \code{taxon_id}) are removed as well.
#' Some functions like PCA and some linear models
#' won't work if one of the rows or columns of the matrix are all zero,
#' and so it is always a good idea to "clean" your dataset.
#'
#' remove_samples and remove_taxons take respectively a list of samples or
#' taxons to remove from the Dataset.
#'
#' @param Dat A Dataset object
#' @param verbose logical indicating whether to print info about the results.
#'
#' @return A Dataset object
#' @author Sur Herrera Paredes
#' @seealso \link{remove_taxons}, \link{remove_samples},
#' \link{create_dataset}
#' @export
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#'
#' # Keep only a few taxa and samples. Some of them have no counts left
#' Tab <- Rhizo[116:129, c(1, 52:70)]
#' Map <- Rhizo.map[Rhizo.map$sample_id %in% colnames(Tab), ]
#' Dat <- create_dataset(Tab, Map)
#' Dat
#'
#' Dat.clean <- clean(Dat)
#' Dat.clean
#' setdiff(samples(Dat), samples(Dat.clean))
#' setdiff(taxa(Dat), taxa(Dat.clean))
clean <- function(Dat, verbose = TRUE){
  # Remove samples and OTUs with zero reads
  if(!inherits(Dat, "Dataset"))
    stop("ERROR: An object of class Dataset must be provided.", call. = TRUE)

  tab <- .tab_matrix(Dat$Tab) != 0

  samples_to_keep <- colSums(tab) > 0
  taxons_to_keep <- rowSums(tab) > 0

  # Map and Tax follow the order of Tab (enforced by create_dataset)
  Tab <- Dat$Tab[taxons_to_keep,
                 c("taxon_id", samples(Dat)[samples_to_keep]), drop = FALSE]
  Map <- Dat$Map[samples_to_keep, , drop = FALSE]
  Tax <- Dat$Tax[taxons_to_keep, , drop = FALSE]

  res <- create_dataset(Tab = Tab, Map = Map, Tax = Tax)

  if(verbose){
    cat(sum(!samples_to_keep), "samples removed\n")
    cat(sum(!taxons_to_keep), "taxons removed\n")
  }

  return(res)
}
