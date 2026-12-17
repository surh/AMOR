#' Subset a Dataset by its samples and taxa
#'
#' Keeps the samples that meet a condition on their metadata (\code{Map})
#' and/or the taxa that meet a condition on their taxonomy (\code{Tax}).
#' Inverting a condition removes the samples or taxa that meet it.
#'
#' \code{samples} is evaluated in \code{Map}, and \code{taxa} in
#' \code{Tax}, so their columns can be used by name, as in
#' \code{\link[base]{subset}}. Objects that are not columns are taken from
#' the environment where the function is called. The ID columns
#' \code{sample_id} and \code{taxon_id} are always available, even when the
#' Dataset has no \code{Map} or \code{Tax}.
#'
#' Each condition must give either:
#' \itemize{
#' \item a logical vector with one value per sample (or taxon), in the
#' order of the Dataset, or a single value. Samples (or taxa) with
#' \code{TRUE} are kept, and \code{NA} counts as \code{FALSE}; or
#' \item a character vector with the IDs of the samples (or taxa) to keep.
#' }
#' Leaving \code{samples} or \code{taxa} out keeps all of them. To remove
#' samples or taxa, invert the condition, e.g.
#' \code{samples = !(fraction == "Soil")} or
#' \code{taxa = !taxon_id \%in\% ids}.
#'
#' This function selects samples and taxa by their annotations. To remove
#' them according to their counts use \code{\link{filter_dataset}}, or pass
#' the result of \code{\link{find_good_samples}} or
#' \code{\link{find_measurable_taxa}} as the condition. To remove samples and
#' taxa left without counts, use \code{clean = TRUE} (see
#' \code{\link{clean}}).
#'
#' The Dataset method does the work. The default method takes an abundance
#' table (a tibble with a \code{taxon_id} column, or a matrix with taxa as
#' rows and samples as columns), and optional \code{Map} and \code{Tax},
#' builds a Dataset with \code{\link{create_dataset}}, and subsets it.
#' \code{subset.Dataset} is the method of the base \code{\link[base]{subset}}
#' function, so \code{subset(Dat, ...)} also works.
#'
#' \code{subset_dataset} replaces \code{remove_samples} and
#' \code{remove_taxons}, which still work but are deprecated (see
#' \code{\link{AMOR-deprecated}}).
#'
#' @param x A Dataset object (see \code{\link{create_dataset}}) or, for the
#' default method, an abundance table: a tibble with a \code{taxon_id}
#' column and one numeric column per sample, or a numeric matrix with taxa
#' as rows and samples as columns, with row and column names.
#' @param samples Condition on the columns of \code{Map} selecting the
#' samples to keep. See Details.
#' @param taxa Condition on the columns of \code{Tax} selecting the taxa to
#' keep. See Details.
#' @param Map Optional sample metadata for the default method: a tibble
#' with a \code{sample_id} column.
#' @param Tax Optional taxonomy for the default method: a tibble with a
#' \code{taxon_id} column.
#' @param drop Logical. Whether to drop unused factor levels from \code{Map}
#' and \code{Tax}.
#' @param clean Logical. Whether to remove samples and taxa without counts
#' after subsetting, with \code{\link{clean}}.
#' @param ... For \code{subset.Dataset}, \code{subset} is accepted as the
#' old name of \code{samples}. Otherwise ignored.
#'
#' @return A Dataset object with the selected samples and taxa.
#'
#' @seealso \code{\link{filter_dataset}}, \code{\link{clean}},
#' \code{\link{create_dataset}}
#'
#' @author Sur Herrera Paredes
#'
#' @export
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#' data(Rhizo.tax)
#' Dat <- create_dataset(Rhizo, Rhizo.map, Rhizo.tax)
#'
#' # Keep the endophytic compartment samples of Col plants
#' Dat.E <- subset_dataset(Dat, samples = fraction == "E" & accession == "Col")
#' Dat.E
#'
#' # Remove the soil samples (inverting the condition)
#' Dat.plant <- subset_dataset(Dat, samples = !(fraction == "Soil"),
#'                             drop = TRUE)
#' levels(Dat.plant$Map$fraction)
#'
#' # Remove some samples by their IDs
#' bad <- c("D1", "D2", "D3")
#' Dat2 <- subset_dataset(Dat, samples = !sample_id %in% bad)
#' setdiff(samples(Dat), samples(Dat2))
#'
#' # Keep the Proteobacteria, and remove the samples left without counts
#' Dat.prot <- subset_dataset(Dat, taxa = grepl("p__Proteobacteria", Taxonomy),
#'                            clean = TRUE)
#' Dat.prot
#'
#' # Samples and taxa at once
#' subset_dataset(Dat, samples = fraction == "R",
#'                taxa = grepl("p__Actinobacteria", Taxonomy))
#'
#' # Count-based conditions work too
#' subset_dataset(Dat, taxa = find_measurable_taxa(Dat))
#'
#' # Base subset() calls the Dataset method
#' subset(Dat, fraction == "E")
#'
#' # The default method takes the tables directly and returns a Dataset
#' subset_dataset(Rhizo, samples = soil == "M21", Map = Rhizo.map)
subset_dataset <- function(x, ...) UseMethod("subset_dataset")

#' @rdname subset_dataset
#' @method subset_dataset Dataset
#' @export
subset_dataset.Dataset <- function(x, samples, taxa, drop = FALSE,
                                   clean = FALSE, ...){
  .subset_exprs(x,
                samples = if(missing(samples)) NULL else substitute(samples),
                taxa = if(missing(taxa)) NULL else substitute(taxa),
                env = parent.frame(), drop = drop, clean = clean)
}

#' @rdname subset_dataset
#' @method subset_dataset default
#' @export
subset_dataset.default <- function(x, samples, taxa, Map = NULL, Tax = NULL,
                                   drop = FALSE, clean = FALSE, ...){
  if(is.matrix(x)){
    if(is.null(rownames(x)) || is.null(colnames(x))){
      stop("ERROR: a matrix x must have row (taxa) and column (samples) ",
           "names.", call. = FALSE)
    }
    x <- .matrix_to_tab(x)
  }
  Dat <- create_dataset(Tab = x, Map = Map, Tax = Tax)
  .subset_exprs(Dat,
                samples = if(missing(samples)) NULL else substitute(samples),
                taxa = if(missing(taxa)) NULL else substitute(taxa),
                env = parent.frame(), drop = drop, clean = clean)
}

#' @rdname subset_dataset
#' @method subset Dataset
#' @export
subset.Dataset <- function(x, samples, taxa, drop = FALSE, clean = FALSE,
                           ...){
  samples <- if(missing(samples)) NULL else substitute(samples)
  dots <- as.list(substitute(list(...)))[-1]
  if("subset" %in% names(dots)){
    if(!is.null(samples)){
      stop("ERROR: pass only one of samples or subset (its old name).",
           call. = FALSE)
    }
    samples <- dots[["subset"]]
  }
  .subset_exprs(x, samples = samples,
                taxa = if(missing(taxa)) NULL else substitute(taxa),
                env = parent.frame(), drop = drop, clean = clean)
}

#### Internal ####

# Subset a Dataset with quoted conditions on Map (samples) and Tax (taxa),
# evaluated with env as enclosure. NULL keeps everything.
.subset_exprs <- function(Dat, samples, taxa, env, drop, clean){
  if(!inherits(Dat, "Dataset")){
    stop("ERROR: x must be a Dataset.", call. = FALSE)
  }
  keep_samples <- .eval_selection(samples, Dat$Map, samples(Dat),
                                  "sample_id", "samples", env)
  keep_taxa <- .eval_selection(taxa, Dat$Tax, taxa(Dat), "taxon_id",
                               "taxa", env)
  if(!any(keep_samples)){
    stop("ERROR: no samples meet the condition.", call. = FALSE)
  }
  if(!any(keep_taxa)){
    stop("ERROR: no taxa meet the condition.", call. = FALSE)
  }

  res <- .subset_dataset(Dat, keep_samples = keep_samples,
                         keep_taxa = keep_taxa)
  if(drop){
    res <- create_dataset(Tab = res$Tab,
                          Map = if(is.null(res$Map)) NULL else
                            droplevels(res$Map),
                          Tax = if(is.null(res$Tax)) NULL else
                            droplevels(res$Tax))
  }
  if(clean){
    res <- clean(res, verbose = FALSE)
  }
  res
}

# Evaluate a quoted condition in df (or a tibble with just the IDs) and
# return a logical vector over ids
.eval_selection <- function(expr, df, ids, id_col, what, env){
  if(is.null(expr)){
    return(rep(TRUE, length(ids)))
  }
  if(is.null(df)){
    df <- tibble::tibble(id = ids)
    colnames(df) <- id_col
  }
  r <- eval(expr, df, env)
  if(is.factor(r)){
    r <- as.character(r)
  }
  if(is.character(r)){
    unknown <- setdiff(r, ids)
    if(length(unknown) > 0){
      stop("ERROR: ", what, " not in the Dataset: ", .format_ids(unknown),
           call. = FALSE)
    }
    return(ids %in% r)
  }
  if(!is.logical(r)){
    stop("ERROR: the condition for ", what, " must give a logical vector ",
         "or a character vector of IDs.", call. = FALSE)
  }
  if(length(r) == 1){
    r <- rep(r, length(ids))
  }
  if(length(r) != length(ids)){
    stop("ERROR: the condition for ", what, " gives ", length(r),
         " values, but there are ", length(ids), " ", what, ".",
         call. = FALSE)
  }
  r & !is.na(r)
}
