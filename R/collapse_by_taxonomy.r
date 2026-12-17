#' Collapse by taxonomy
#'
#' Collapses taxa according to the taxonomy or a given grouping factor.
#'
#' The Dataset method does the work. Taxa are grouped by:
#' \itemize{
#' \item If \code{Group} is \code{NULL}, their taxonomy truncated at
#' \code{level} (see \code{\link{get_tax_level}}), from the
#' \code{Taxonomy} column of \code{Dat$Tax}.
#' \item If \code{Group} is a single column name or number, that column of
#' \code{Dat$Tax}. Column numbers count the \code{taxon_id} column.
#' \item Otherwise \code{Group} is a vector or factor, of length equal to
#' the number of taxa, giving the group of each taxon. In this case
#' \code{Dat$Tax} is not required.
#' }
#' Abundances of the taxa in each group are combined with \code{FUN} (see
#' \code{\link{collapse_matrix}}). Groups cannot contain missing values.
#'
#' This is the complement of \code{\link{pool_samples}}: that function pools
#' samples (columns of the abundance table), while
#' \code{collapse_by_taxonomy} pools taxa (rows).
#'
#' The default method takes an abundance table and an optional taxonomy
#' table, builds a Dataset with \code{\link{create_dataset}} (which checks
#' that they are consistent), and calls the Dataset method.
#'
#' @param Dat A Dataset object (see \code{\link{create_dataset}}).
#' @param Tab An abundance table: either a tibble with a \code{taxon_id}
#' column and one numeric column per sample, or a numeric matrix with taxa
#' as rows and samples as columns, with row and column names.
#' @param Tax A Taxonomy tibble as defined by \link{create_dataset}, with a
#' \code{taxon_id} column. Required unless \code{Group} is a vector.
#' @param Group If NULL, then the "Taxonomy" column of the Taxonomy tibble
#' will be used. If not NULL, it can be either a column number or name
#' (i.e. character string), indicating which column of the Taxonomy tibble
#' to use as grouping factor. It can also be a factor or vector that can be
#' coerced into factor, with one element per taxon.
#' @param level If Group is NULL, the taxonomy level to use from the
#' Taxonomy column.
#' @param FUN Which function to use to aggregate
#' @param sepchar Separator character for taxonomy levels.
#' @param ... Arguments passed to methods.
#'
#' @return The Dataset method returns a Dataset object, with one taxon per
#' group. Its \code{Map} is the same as in \code{Dat}. Its \code{Tax} has
#' a \code{taxon_id} column with the group names, plus every column of the
#' original \code{Tax} that has a single value within each group. When
#' collapsing by taxonomy level, the \code{Taxonomy} column contains the
#' truncated taxonomy strings. \code{Tax} is \code{NULL} if \code{Dat} had
#' no \code{Tax}.
#'
#' The default method returns the collapsed abundance table in the same
#' format as \code{Tab}: a numeric matrix if \code{Tab} was a matrix, or a
#' tibble with a \code{taxon_id} column otherwise.
#'
#' @seealso \link{create_dataset}, \link{get_tax_level},
#' \link{collapse_matrix}, \link{pool_samples}
#'
#' @author Sur Herrera Paredes
#'
#' @rdname collapse_by_taxonomy
#' @export
#'
#' @examples
#' library(AMOR)
#' data(Rhizo)
#' data(Rhizo.map)
#' data(Rhizo.tax)
#'
#' Dat <- create_dataset(Tab = Rhizo, Map = Rhizo.map, Tax = Rhizo.tax)
#'
#' # Collapse to the phylum level (4th level in the Rhizo.tax strings)
#' Dat.phyl <- collapse_by_taxonomy(Dat = Dat, level = 4)
#' Dat.phyl
#' Dat.phyl$Tax
#'
#' # Collapse by a column of the Tax tibble
#' Tax <- Rhizo.tax
#' Tax$Phylum <- sub(".*p__", "", get_tax_level(Tax, level = 4))
#' Dat2 <- create_dataset(Rhizo, Rhizo.map, Tax)
#' Dat2.phyl <- collapse_by_taxonomy(Dat = Dat2, Group = "Phylum")
#' Dat2.phyl$Tax
#'
#' # Collapse by a custom grouping vector: most abundant taxa vs the rest
#' top <- taxa(Dat) %in% Rhizo$taxon_id[order(-rowSums(Rhizo[, -1]))[1:5]]
#' Dat.top <- collapse_by_taxonomy(Dat = Dat,
#'                                 Group = ifelse(top, taxa(Dat), "other"))
#' taxa(Dat.top)
#'
#' # The default method takes the abundance table and returns it collapsed,
#' # a tibble from a tibble ...
#' collapse_by_taxonomy(Rhizo, Rhizo.tax, level = 5)
#'
#' # ... or a matrix from a matrix
#' mat <- as.matrix(Rhizo[, -1])
#' rownames(mat) <- Rhizo$taxon_id
#' collapse_by_taxonomy(mat, Rhizo.tax, level = 5)[, 1:5]
collapse_by_taxonomy <- function(...) UseMethod("collapse_by_taxonomy")

#' @rdname collapse_by_taxonomy
#' @method collapse_by_taxonomy default
#' @export
collapse_by_taxonomy.default <- function(Tab, Tax = NULL, Group = NULL,
                                         level = 4, FUN = sum,
                                         sepchar = ";", ...){
  is_mat <- is.matrix(Tab)
  if(is_mat){
    if(is.null(rownames(Tab)) || is.null(colnames(Tab))){
      stop("ERROR: a matrix Tab must have row (taxa) and column (samples) ",
           "names.", call. = TRUE)
    }
    Tab <- .matrix_to_tab(Tab)
  }

  Dat <- create_dataset(Tab = Tab, Tax = Tax)
  res <- collapse_by_taxonomy.Dataset(Dat = Dat, Group = Group,
                                      level = level, FUN = FUN,
                                      sepchar = sepchar)

  if(is_mat){
    return(.tab_matrix(res$Tab))
  }
  res$Tab
}

#' @rdname collapse_by_taxonomy
#' @method collapse_by_taxonomy Dataset
#' @export
collapse_by_taxonomy.Dataset <- function(Dat, Group = NULL, level = 4,
                                         FUN = sum, sepchar = ";", ...){
  ntaxa <- length(taxa(Dat))

  by_level <- is.null(Group)
  if(by_level){
    if(is.null(Dat$Tax)){
      stop("ERROR: collapsing by taxonomy level requires a Dataset with ",
           "Tax, or a Group vector.", call. = TRUE)
    }
    groups <- get_tax_level(Dat, level = level, sepchar = sepchar)
  }else{
    groups <- .resolve_group(Group, df = Dat$Tax, n = ntaxa,
                             df_name = "Tax")
  }

  Tab <- collapse_matrix(.tab_matrix(Dat$Tab), groups = groups,
                         dim = 1, FUN = FUN)
  Tab <- .matrix_to_tab(Tab)

  Tax <- .collapse_annotation(Dat$Tax, groups = groups, id_col = "taxon_id")
  if(by_level){
    Tax$Taxonomy <- Tax$taxon_id
  }

  create_dataset(Tab = Tab, Map = Dat$Map, Tax = Tax)
}
