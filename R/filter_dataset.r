#' Filter a Dataset
#'
#' Creates a new Dataset with only the good samples and/or the measurable
#' taxa of a Dataset.
#'
#' The filters are applied in this order:
#' \enumerate{
#' \item If \code{filter_samples = TRUE}, samples that do not pass
#' \code{\link{find_good_samples}} (with \code{min_counts}) are removed.
#' \item If \code{filter_taxa = TRUE}, taxa that do not pass
#' \code{\link{find_measurable_taxa}} (with \code{min_reads_otu},
#' \code{min_samples_otu} and \code{method}) are removed. Measurable taxa
#' are determined using only the samples kept in the previous step.
#' \item If \code{clean = TRUE}, \code{\link{clean}} removes any sample or
#' taxon left without counts.
#' }
#' The \code{Map} and \code{Tax} elements are subset accordingly. If a filter
#' removes every sample or every taxon, an error is raised.
#'
#' @param Dat A Dataset object (see \code{\link{create_dataset}}).
#' @param filter_samples Logical, whether to remove samples that are not good
#' (see \code{\link{find_good_samples}}).
#' @param filter_taxa Logical, whether to remove taxa that are not
#' measurable (see \code{\link{find_measurable_taxa}}).
#' @param min_counts Passed to \code{\link{find_good_samples}}.
#' @param min_reads_otu,min_samples_otu,method Passed to
#' \code{\link{find_measurable_taxa}}.
#' @param clean Logical, whether to apply \code{\link{clean}} to the result.
#' @param verbose Logical, whether to print how many samples and taxa each
#' step removed.
#'
#' @return A Dataset object.
#'
#' @seealso \code{\link{find_good_samples}},
#' \code{\link{find_measurable_taxa}}, \code{\link{clean}}
#' @author Sur Herrera Paredes
#' @export
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#' data(Rhizo.tax)
#' Dat <- create_dataset(Rhizo, Rhizo.map, Rhizo.tax)
#'
#' # Samples with at least 1 read, and taxa with at least 25 reads in
#' # at least 5 samples (the defaults)
#' Dat.filt <- filter_dataset(Dat, verbose = TRUE)
#' Dat.filt
#'
#' # Only remove samples with fewer than 400 reads
#' Dat.samples <- filter_dataset(Dat, filter_taxa = FALSE, min_counts = 400)
#' length(samples(Dat.samples))
#'
#' # Only keep taxa with at least 100 reads present in half of the samples
#' Dat.taxa <- filter_dataset(Dat, filter_samples = FALSE,
#'                            min_reads_otu = 100, min_samples_otu = 0.5,
#'                            method = "AbsProp")
#' length(taxa(Dat.taxa))
#'
#' # Both filters, with custom thresholds
#' filter_dataset(Dat, min_counts = 300, min_reads_otu = 10,
#'                min_samples_otu = 3, verbose = TRUE)
filter_dataset <- function(Dat, filter_samples = TRUE, filter_taxa = TRUE,
                           min_counts = 1,
                           min_reads_otu = 25, min_samples_otu = 5,
                           method = c("absolute", "AbsProp"),
                           clean = TRUE, verbose = FALSE){
  if(!inherits(Dat, "Dataset")){
    stop("ERROR: Dat must be a Dataset object.", call. = TRUE)
  }
  method <- match.arg(method)

  if(filter_samples){
    keep <- find_good_samples(Dat, min_counts = min_counts)
    if(!any(keep)){
      stop("ERROR: no sample has at least min_counts = ", min_counts,
           " counts.", call. = TRUE)
    }
    if(verbose){
      cat(sum(!keep), "samples removed by find_good_samples\n")
    }
    Dat <- .subset_dataset(Dat, keep_samples = keep)
  }

  if(filter_taxa){
    keep <- find_measurable_taxa(Dat, min_reads_otu = min_reads_otu,
                                 min_samples_otu = min_samples_otu,
                                 method = method)
    if(!any(keep)){
      stop("ERROR: no taxon passes find_measurable_taxa with min_reads_otu = ",
           min_reads_otu, ", min_samples_otu = ", min_samples_otu,
           " and method = '", method, "'.", call. = TRUE)
    }
    if(verbose){
      cat(sum(!keep), "taxa removed by find_measurable_taxa\n")
    }
    Dat <- .subset_dataset(Dat, keep_taxa = keep)
  }

  if(clean){
    if(verbose){
      cat("Cleaning:\n")
    }
    Dat <- clean(Dat, verbose = verbose)
  }

  Dat
}
