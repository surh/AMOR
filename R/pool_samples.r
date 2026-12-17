#' Pool samples
#'
#' Pools the abundances of groups of samples, e.g. all samples of the same
#' treatment, into one sample per group.
#'
#' This is the complement of \code{\link{collapse_by_taxonomy}}: that
#' function pools taxa (rows of the abundance table), while
#' \code{pool_samples} pools samples (columns). Both are built on
#' \code{\link{collapse_matrix}}.
#'
#' The Dataset method does the work. Samples are grouped by:
#' \itemize{
#' \item If \code{groups} is a single column name or number, that column of
#' \code{x$Map}. Column numbers count the \code{sample_id} column.
#' \item Otherwise \code{groups} is a vector or factor, of length equal to
#' the number of samples, giving the group of each sample. In this case
#' \code{x$Map} is not required.
#' }
#' The abundances of each taxon in the samples of a group are combined with
#' \code{FUN}. Groups cannot contain missing values, and are returned in the
#' order of the levels of \code{factor(groups)}.
#'
#' The default method takes an abundance table (a tibble with a
#' \code{taxon_id} column, or a matrix with taxa as rows and samples as
#' columns), and optional \code{Map} and \code{Tax}. It builds a Dataset with
#' \code{\link{create_dataset}}, which checks that they are consistent, and
#' calls the Dataset method.
#'
#' @param x A Dataset object (see \code{\link{create_dataset}}) or, for the
#' default method, an abundance table: a tibble with a \code{taxon_id}
#' column and one numeric column per sample, or a numeric matrix with taxa
#' as rows and samples as columns, with row and column names.
#' @param groups A single column name or number of the Map, or a vector or
#' factor with one element per sample, indicating how to group samples.
#' @param FUN Function to apply when pooling. Defaults to \code{sum}, which
#' is ideal for count data. For proportional data \code{mean} or
#' \code{median} might be more appropriate. Any function that takes a
#' numeric vector and returns a single number can be used.
#' @param Map Optional sample metadata for the default method: a tibble
#' with a \code{sample_id} column.
#' @param Tax Optional taxonomy for the default method: a tibble with a
#' \code{taxon_id} column.
#' @param ... Arguments passed to the Dataset method. The old
#' \code{return.dataset} argument is ignored, with a warning.
#'
#' @return A Dataset object with one sample per group:
#' \describe{
#' \item{Tab}{The pooled abundances, with one column per group.}
#' \item{Map}{A \code{sample_id} column with the group names, plus every
#' column of the original Map that has a single value within each group
#' (e.g. the grouping variable). \code{NULL} if \code{x} had no Map.}
#' \item{Tax}{The same as in \code{x}.}
#' }
#'
#' @seealso \code{\link{collapse_by_taxonomy}}, \code{\link{collapse_matrix}},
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
#' # Total counts per fraction
#' Dat.fraction <- pool_samples(Dat, groups = "fraction")
#' Dat.fraction
#' Dat.fraction$Map
#'
#' # Mean per accession (the 3rd column of Map, counting sample_id)
#' colnames(Dat$Map)
#' Dat.acc <- pool_samples(Dat, groups = 3, FUN = mean)
#' Dat.acc$Map
#'
#' # A custom grouping vector, e.g. all samples into one, to get the
#' # total counts per taxon
#' Dat.all <- pool_samples(Dat, groups = rep("all", length(samples(Dat))))
#' Dat.all$Tab
#'
#' # Combine fraction and accession
#' Dat.both <- pool_samples(Dat, groups = paste(Dat$Map$fraction,
#'                                              Dat$Map$accession,
#'                                              sep = "."))
#' Dat.both$Map
#'
#' # Pooled datasets can be used with any other function, e.g. to plot
#' # phyla per fraction
#' taxogram(Dat.fraction, level = 4, ntaxa = 5)
#'
#' # The default method takes the tables directly and returns a Dataset;
#' # Tab can be a tibble ...
#' pool_samples(Rhizo, groups = "fraction", Map = Rhizo.map)
#'
#' # ... or a matrix with taxa as rows
#' mat <- as.matrix(Rhizo[, -1])
#' rownames(mat) <- Rhizo$taxon_id
#' pool_samples(mat, groups = Rhizo.map$fraction)
pool_samples <- function(x, ...) UseMethod("pool_samples")

#' @rdname pool_samples
#' @method pool_samples default
#' @export
pool_samples.default <- function(x, groups, FUN = sum, Map = NULL,
                                 Tax = NULL, ...){
  if(is.matrix(x)){
    if(is.null(rownames(x)) || is.null(colnames(x))){
      stop("ERROR: a matrix x must have row (taxa) and column (samples) ",
           "names.", call. = FALSE)
    }
    x <- .matrix_to_tab(x)
  }
  Dat <- create_dataset(Tab = x, Map = Map, Tax = Tax)
  pool_samples.Dataset(Dat, groups = groups, FUN = FUN, ...)
}

#' @rdname pool_samples
#' @method pool_samples Dataset
#' @export
pool_samples.Dataset <- function(x, groups, FUN = sum, ...){
  if("return.dataset" %in% names(list(...))){
    warning("Argument 'return.dataset' is ignored: pool_samples always ",
            "returns a Dataset.", call. = FALSE)
  }
  groups <- .resolve_group(groups, df = x$Map, n = length(samples(x)),
                           df_name = "Map")

  Tab <- collapse_matrix(.tab_matrix(x$Tab), groups = groups, dim = 2,
                         FUN = FUN)
  Map <- .collapse_annotation(x$Map, groups = groups, id_col = "sample_id")

  create_dataset(Tab = .matrix_to_tab(Tab), Map = Map, Tax = x$Tax)
}
