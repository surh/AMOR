#' Create Dataset object
#'
#' Takes an abundance table, and optionally a sample metadata table and a
#' taxonomy table, checks that they are consistent with each other, and
#' creates a Dataset object.
#'
#' All three tables are stored as tibbles and identify their rows through
#' an explicit ID column instead of row names:
#' \itemize{
#' \item \code{Tab} must have a \code{taxon_id} column.
#' \item \code{Map} (or \code{Meta}) must have a \code{sample_id} column.
#' \item \code{Tax} must have a \code{taxon_id} column.
#' }
#' ID columns must be character (factors are converted), and cannot contain
#' missing or duplicated values. The ID column is always moved to be the
#' first column.
#'
#' The samples in \code{Map} must be exactly the sample columns of
#' \code{Tab}, and the taxa in \code{Tax} exactly the taxa in \code{Tab}.
#' If they are the same IDs but in a different order, the rows of \code{Map}
#' and \code{Tax} are reordered to follow the order in \code{Tab}.
#'
#' For backwards compatibility, a numeric matrix with row names (for
#' \code{Tab}), or data.frames with row names but without the corresponding
#' ID column, are accepted: their row names are moved into the ID column
#' and a message is emitted.
#'
#' \code{Meta} is a synonym of \code{Map}. Only one of them can be passed.
#' The metadata is stored once, in the \code{Map} element, but it can be
#' accessed (and replaced) as either \code{Dat$Map} or \code{Dat$Meta}.
#'
#' @param Tab A tibble (or data.frame) of S rows and N + 1 columns, where S
#' is the number of different taxa (OTUs, taxonomic levels, etc.) and N is
#' the number of samples. It must have a \code{taxon_id} column with the
#' taxon IDs; every other column must be numeric and is named by its
#' sample ID.
#' @param Map Optional tibble (or data.frame) of N rows, where N is the
#' number of samples. It must have a \code{sample_id} column whose values
#' correspond to the sample columns in \code{Tab}. Every other column is a
#' metadata variable.
#' @param Tax Optional tibble (or data.frame) of S rows, where S is the
#' number of taxa. It must have a \code{taxon_id} column whose values
#' correspond to \code{Tab$taxon_id}. Usually it also contains a
#' \code{Taxonomy} column with the taxonomy string in the RDP classifier
#' format.
#' @param Meta Synonym of \code{Map}.
#'
#' @return Returns a list of class Dataset with the following elements:
#' \describe{
#' \item{Tab}{ A tibble with a \code{taxon_id} column and one numeric column
#' of counts per sample. }
#' \item{Map}{ Optional tibble with a \code{sample_id} column, containing the
#' metadata for the samples in Tab, in the same order. Also accessible as
#' \code{Meta}. }
#' \item{Tax}{ Optional tibble with a \code{taxon_id} column, containing the
#' taxonomic annotation of the taxa in Tab, in the same order. }
#' }
#'
#' @seealso \code{\link{samples}}, \code{\link{taxa}},
#' \code{\link{variables}}, \code{\link{Rhizo}}
#'
#' @author Sur Herrera Paredes
#' @export
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#' data(Rhizo.tax)
#'
#' # Full Dataset
#' Dat <- create_dataset(Tab = Rhizo, Map = Rhizo.map, Tax = Rhizo.tax)
#' Dat
#'
#' # Meta is a synonym of Map; the metadata is stored only once
#' Dat2 <- create_dataset(Rhizo, Meta = Rhizo.map)
#' identical(Dat2$Meta, Dat2$Map)
#'
#' # Building a Dataset from scratch. Map rows are reordered to match the
#' # order of the samples in Tab
#' Tab <- tibble::tibble(taxon_id = c("OTU1", "OTU2", "OTU3"),
#'                       S1 = c(10, 0, 4),
#'                       S2 = c(3, 5, 0))
#' Map <- tibble::tibble(sample_id = c("S2", "S1"),
#'                       treatment = c("A", "B"))
#' Dat3 <- create_dataset(Tab, Map)
#' Dat3$Map
#' samples(Dat3)
#' taxa(Dat3)
#' variables(Dat3)
create_dataset <- function(Tab = NULL, Map = NULL, Tax = NULL, Meta = NULL){

  # Meta is a synonym for Map
  if(!is.null(Meta)){
    if(!is.null(Map)){
      stop("ERROR: pass only one of Map or Meta (they are synonyms).",
           call. = FALSE)
    }
    Map <- Meta
  }

  # Abundance table
  if(is.null(Tab)){
    stop("ERROR: Tab is required.", call. = FALSE)
  }
  Tab <- .as_id_tibble(Tab, id_col = "taxon_id", arg_name = "Tab")
  sample_ids <- setdiff(colnames(Tab), "taxon_id")
  if(length(sample_ids) == 0){
    stop("ERROR: Tab must have at least one sample column besides ",
         "'taxon_id'.", call. = FALSE)
  }
  is_num <- vapply(Tab[, sample_ids, drop = FALSE], is.numeric, logical(1))
  if(!all(is_num)){
    stop("ERROR: all columns in Tab other than 'taxon_id' must be numeric. ",
         "Non-numeric columns: ", .format_ids(sample_ids[!is_num]),
         call. = FALSE)
  }

  # Sample metadata
  if(!is.null(Map)){
    Map <- .as_id_tibble(Map, id_col = "sample_id", arg_name = "Map")
    ii <- .match_ids(Map$sample_id, sample_ids, what = "Samples",
                     arg_name = "Map", ref_name = "Tab")
    Map <- Map[ii, , drop = FALSE]
  }

  # Taxonomy
  if(!is.null(Tax)){
    Tax <- .as_id_tibble(Tax, id_col = "taxon_id", arg_name = "Tax")
    ii <- .match_ids(Tax$taxon_id, Tab$taxon_id, what = "Taxa",
                     arg_name = "Tax", ref_name = "Tab")
    Tax <- Tax[ii, , drop = FALSE]
  }

  Dataset <- list(Tab = Tab, Map = Map, Tax = Tax)
  class(Dataset) <- "Dataset"
  return(Dataset)
}

#### ELEMENT ACCESS ####
# 'Meta' is an alias of 'Map'. These methods translate the name so that
# the metadata is stored only once.
.dataset_name <- function(name){
  if(is.character(name) && length(name) == 1 && name == "Meta"){
    name <- "Map"
  }
  name
}

#' @rdname create_dataset
#' @param x A Dataset object.
#' @param name,i Name of the element to extract or replace. \code{"Meta"}
#' is translated to \code{"Map"}.
#' @param value Replacement value.
#' @export
`$.Dataset` <- function(x, name){
  .subset2(x, .dataset_name(name))
}

#' @rdname create_dataset
#' @export
`[[.Dataset` <- function(x, i){
  .subset2(x, .dataset_name(i))
}

#' @rdname create_dataset
#' @export
`$<-.Dataset` <- function(x, name, value){
  cl <- oldClass(x)
  x <- unclass(x)
  x[[.dataset_name(name)]] <- value
  class(x) <- cl
  x
}

#' @rdname create_dataset
#' @export
`[[<-.Dataset` <- function(x, i, value){
  cl <- oldClass(x)
  x <- unclass(x)
  x[[.dataset_name(i)]] <- value
  class(x) <- cl
  x
}

#### UTILS ####
#' @rdname create_dataset
#' @param ... Ignored.
#' @export
print.Dataset <- function(x, ...){
  if(!inherits(x, "Dataset")){
    stop("ERROR: Must pass a Dataset object.", call. = TRUE)
  }
  cat("A Dataset object:\n")

  nsamples <- length(samples(x))
  ntaxa <- length(taxa(x))
  nvars <- length(variables(x))

  cat("  There are ", ntaxa, " taxa in ", nsamples, " samples\n", sep = "")
  if(nvars > 0){
    cat("  There are ", nvars, " metadata variables\n", sep = "")
  }

  cat("\n  Samples: ", paste(samples(x)[1:min(5, nsamples)], collapse = ","),
      "...\n", sep = "")
  cat("  Taxa: ", paste(taxa(x)[1:min(5, ntaxa)], collapse = ","),
      "...\n", sep = "")
  if(nvars > 0){
    cat("  Variables: ", paste(variables(x)[1:min(5, nvars)], collapse = ","),
        "...\n", sep = "")
  }

  # Most relevant taxa
  tab <- .tab_matrix(x$Tab)
  abun <- rowSums(tab)
  prev <- rowSums(tab > 0)
  mos.abun <- which(abun == max(abun))
  mos.prev <- which(prev == max(prev))

  cat("\n  The most abundant taxon is (are): ",
      paste(taxa(x)[mos.abun], collapse = ","), "\n", sep = "")
  cat("  The highest abundance is: ", max(abun), "\n", sep = "")

  cat("\n  The most prevalent taxon is (are): ",
      paste(taxa(x)[mos.prev], collapse = ","), "\n", sep = "")
  cat("  The highest prevalence is: ", max(prev), "\n", sep = "")

  invisible(x)
}

#' Get sample names
#'
#' Get names of samples in Dataset, i.e. the columns of \code{Dat$Tab}
#' other than \code{taxon_id}.
#'
#' @param Dat A dataset object
#'
#' @return A character vector of sample names
#' @seealso \code{\link{create_dataset}}, \code{\link{taxa}},
#' \code{\link{variables}}
#' @export
samples <- function(Dat){
  if(!inherits(Dat, "Dataset")){
    stop("ERROR: You must pass a Dataset object", call. = TRUE)
  }
  setdiff(colnames(Dat$Tab), "taxon_id")
}

#' Get metadata variables
#'
#' Get names of variables in metadata, i.e. the columns of \code{Dat$Map}
#' other than \code{sample_id}.
#'
#' @param Dat A dataset object
#'
#' @return A character vector of variable names. Empty if the Dataset has
#' no metadata.
#'
#' @seealso \code{\link{create_dataset}}, \code{\link{taxa}},
#' \code{\link{samples}}
#' @export
variables <- function(Dat){
  if(!inherits(Dat, "Dataset")){
    stop("ERROR: You must pass a Dataset object", call. = TRUE)
  }
  setdiff(colnames(Dat$Map), "sample_id")
}

#' Get taxa names
#'
#' Get names of taxa in Dataset, i.e. \code{Dat$Tab$taxon_id}.
#'
#' @param Dat A dataset object
#'
#' @return A character vector of taxa names
#' @seealso \code{\link{create_dataset}}, \code{\link{variables}},
#' \code{\link{samples}}
#' @export
taxa <- function(Dat){
  if(!inherits(Dat, "Dataset")){
    stop("ERROR: You must pass a Dataset object", call. = TRUE)
  }
  Dat$Tab$taxon_id
}
