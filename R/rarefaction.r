#' Rarefaction
#'
#' Rarefies the counts of each sample to a fixed sequencing depth, by
#' randomly subsampling its reads without replacement.
#'
#' For each sample, \code{sample} reads are drawn at random, without
#' replacement, from all its reads (one per count), and the rarefied count of
#' each taxon is the number of its reads drawn. Modified from the
#' \code{rrarefy} function of vegan-2.0-4.
#'
#' The result is random: set a seed with \code{\link{set.seed}} before
#' calling \code{rarefaction} (and record it) to make it reproducible. The
#' same seed gives the same result as in previous versions of AMOR.
#'
#' Every sample must have at least as many counts as its sample size.
#' Remove the samples with fewer counts first, e.g. with
#' \code{\link{filter_dataset}} and \code{min_counts}. Taxa may end up
#' without counts in any sample; remove them with \code{\link{clean}}.
#'
#' The Dataset method does the work. The default method takes an abundance
#' table (a tibble with a \code{taxon_id} column, or a matrix with taxa as
#' rows and samples as columns), and optional \code{Map} and \code{Tax}. It
#' builds a Dataset with \code{\link{create_dataset}}, which checks that they
#' are consistent, and calls the Dataset method.
#'
#' @param x A Dataset object (see \code{\link{create_dataset}}) or, for the
#' default method, an abundance table: a tibble with a \code{taxon_id}
#' column and one numeric column per sample, or a numeric matrix with taxa
#' as rows and samples as columns, with row and column names. Abundances
#' must be counts (non-negative integers).
#' @param sample Sample size (number of reads to keep): either a single
#' non-negative integer used for all samples, or one per sample.
#' @param Map Optional sample metadata for the default method: a tibble
#' with a \code{sample_id} column.
#' @param Tax Optional taxonomy for the default method: a tibble with a
#' \code{taxon_id} column.
#' @param ... Arguments passed to the Dataset method.
#'
#' @return A Dataset object whose \code{Tab} has the rarefied counts, with
#' the same \code{Map} and \code{Tax} as \code{x}. The default method also
#' returns a Dataset (previously a matrix).
#'
#' @seealso \code{\link{filter_dataset}}, \code{\link{find_good_samples}},
#' \code{\link{clean}}, \code{\link{normalize}}
#'
#' @author Sur Herrera Paredes
#'
#' @export
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#' Dat <- create_dataset(Rhizo, Rhizo.map)
#'
#' # Always specify and save the seed before rarefaction
#' set.seed(712)
#' Dat.rare <- rarefaction(Dat, sample = 100)
#' colSums(Dat.rare$Tab[, samples(Dat.rare)])
#'
#' # Samples need at least 'sample' counts: remove the others first,
#' # and the taxa left without counts afterwards
#' range(colSums(Dat$Tab[, samples(Dat)]))
#' Dat.filt <- filter_dataset(Dat, min_counts = 400, filter_taxa = FALSE)
#' set.seed(712)
#' Dat.rare <- clean(rarefaction(Dat.filt, sample = 400))
#' Dat.rare
#'
#' # A different depth per sample, e.g. half of its counts
#' depths <- floor(colSums(Dat$Tab[, samples(Dat)]) / 2)
#' set.seed(712)
#' Dat.half <- rarefaction(Dat, sample = depths)
#'
#' # The default method takes the tables directly and returns a Dataset;
#' # Tab can be a tibble ...
#' set.seed(712)
#' rarefaction(Rhizo, sample = 100, Map = Rhizo.map)
#'
#' # ... or a matrix with taxa as rows
#' mat <- as.matrix(Rhizo[, -1])
#' rownames(mat) <- Rhizo$taxon_id
#' set.seed(712)
#' rarefaction(mat, sample = 100)
rarefaction <- function(x, ...) UseMethod("rarefaction")

#' @rdname rarefaction
#' @method rarefaction default
#' @export
rarefaction.default <- function(x, sample, Map = NULL, Tax = NULL, ...){
  if(is.matrix(x)){
    if(is.null(rownames(x)) || is.null(colnames(x))){
      stop("ERROR: a matrix x must have row (taxa) and column (samples) ",
           "names.", call. = FALSE)
    }
    x <- .matrix_to_tab(x)
  }
  Dat <- create_dataset(Tab = x, Map = Map, Tax = Tax)
  rarefaction.Dataset(Dat, sample = sample, ...)
}

#' @rdname rarefaction
#' @method rarefaction Dataset
#' @export
rarefaction.Dataset <- function(x, sample, ...){
  m <- .tab_matrix(x$Tab)
  if(any(is.na(m)) || any(m < 0) || any(m != round(m))){
    stop("ERROR: rarefaction is only meaningful for counts (non-negative ",
         "integers).", call. = FALSE)
  }
  if(!is.numeric(sample) || any(is.na(sample)) || any(sample < 0) ||
     any(sample != round(sample))){
    stop("ERROR: sample must contain non-negative integers.", call. = FALSE)
  }
  if(length(sample) != 1 && length(sample) != ncol(m)){
    stop("ERROR: sample must be a single number or have one value per ",
         "sample (", ncol(m), ").", call. = FALSE)
  }
  sample <- rep(sample, length.out = ncol(m))

  too_small <- colSums(m) < sample
  if(any(too_small)){
    stop("ERROR: ", sum(too_small), " sample(s) have fewer counts than ",
         "their sample size: ", .format_ids(colnames(m)[too_small]),
         ". Remove them first, e.g. with filter_dataset(x, min_counts = ",
         "sample).", call. = FALSE)
  }

  nm <- rownames(m)
  for(i in seq_len(ncol(m))){
    reads <- sample(rep(nm, times = m[, i]), sample[i])
    counts <- table(reads)
    m[, i] <- 0
    m[names(counts), i] <- counts
  }

  create_dataset(Tab = .matrix_to_tab(m), Map = x$Map, Tax = x$Tax)
}
