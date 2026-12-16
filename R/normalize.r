#' Normalize
#'
#' Takes a Dataset object and normalizes the abundances of each sample, by
#' dividing them by a normalization value per sample.
#'
#' The normalization value of each sample is:
#' \itemize{
#' \item If \code{norm} is \code{NULL} (default), the total abundance of the
#' sample in \code{Dat$Tab}. The result are relative frequencies: the
#' abundances of each sample sum to 1 (or to \code{scale}).
#' \item If \code{norm} is a single character string, the value of that
#' numeric variable in the sample metadata (\code{Dat$Map}, also accessible
#' as \code{Dat$Meta}), e.g. a DNA yield or a spike-in count.
#' \item If \code{norm} is a numeric vector, its value for the sample.
#' It must have one value per sample, in the order of
#' \code{\link{samples}(Dat)}.
#' }
#' Normalization values must be positive and not missing. Samples without
#' counts cannot be normalized by their total; remove them first, e.g. with
#' \code{\link{clean}} or \code{\link{filter_dataset}}.
#'
#' The normalized abundances are multiplied by \code{scale}. Before AMOR
#' 0.3-0 they were always multiplied by 100; use \code{scale = 100} to obtain
#' percentages.
#'
#' @param Dat A Dataset object (see \code{\link{create_dataset}}).
#' @param norm \code{NULL} (default) to normalize by the total abundance of
#' each sample; a string indicating the numeric variable name from Map to use
#' for normalization; or a numeric vector with one normalization value per
#' sample.
#' @param scale A positive number by which the normalized abundances are
#' multiplied. E.g. 100 for percentages, or 1e6 for "per million".
#'
#' @return A Dataset object whose \code{Tab} has the normalized abundances.
#' Its \code{Map} and \code{Tax} are the same as in \code{Dat}.
#'
#' @seealso \code{\link{create_dataset}}, \code{\link{clean}},
#' \code{\link{filter_dataset}}
#' @author Sur Herrera Paredes
#' @export
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#' Dat <- create_dataset(Rhizo, Rhizo.map)
#'
#' # Relative frequencies: each sample sums to 1
#' Dat.rel <- normalize(Dat)
#' Dat.rel$Tab[1:5, 1:5]
#' summary(colSums(Dat.rel$Tab[, -1]))
#'
#' # Percentages
#' Dat.pct <- normalize(Dat, scale = 100)
#' summary(colSums(Dat.pct$Tab[, -1]))
#'
#' # Normalize by a numeric variable in Map, e.g. a (made-up) DNA yield
#' Map <- Rhizo.map
#' Map$dna_ng <- seq(10, 50, length.out = nrow(Map))
#' Dat2 <- create_dataset(Rhizo, Map)
#' Dat2.dna <- normalize(Dat2, norm = "dna_ng")
#' Dat2.dna$Tab[1:5, 1:5]
normalize <- function(Dat, norm = NULL, scale = 1){
  if(!inherits(Dat, "Dataset")){
    stop("ERROR: Dat must be of class Dataset", call. = TRUE)
  }
  if(length(scale) != 1 || !is.numeric(scale) || is.na(scale) ||
     scale <= 0){
    stop("ERROR: scale must be a single positive number.", call. = TRUE)
  }

  m <- .tab_matrix(Dat$Tab)
  nsamples <- ncol(m)

  if(is.null(norm)){
    norm <- colSums(m)
    what <- "total abundance"
    hint <- " Remove samples without counts first, e.g. with clean()."
  }else if(length(norm) == 1 && is.character(norm)){
    if(is.null(Dat$Map)){
      stop("ERROR: norm refers to a Map variable, but the Dataset has no ",
           "Map.", call. = TRUE)
    }
    if(!(norm %in% variables(Dat))){
      stop("ERROR: variable '", norm, "' not found in Map.", call. = TRUE)
    }
    what <- paste0("value of '", norm, "'")
    norm <- Dat$Map[[norm]]
    if(!is.numeric(norm)){
      stop("ERROR: the Map variable used for normalization must be numeric.",
           call. = TRUE)
    }
    hint <- ""
  }else if(is.numeric(norm) && length(norm) == nsamples){
    what <- "normalization value"
    hint <- ""
  }else{
    stop("ERROR: norm must be NULL, a numeric vector of length equal to the ",
         "number of samples (", nsamples, "), or a character string ",
         "indicating the Map variable to use as normalization factor.",
         call. = TRUE)
  }

  bad <- is.na(norm) | norm <= 0
  if(any(bad)){
    stop("ERROR: the ", what, " must be positive and not missing. ",
         "Offending samples: ", .format_ids(samples(Dat)[bad]), ".", hint,
         call. = TRUE)
  }

  m <- sweep(m, 2, norm, "/") * scale
  create_dataset(Tab = .matrix_to_tab(m), Map = Dat$Map, Tax = Dat$Tax)
}
