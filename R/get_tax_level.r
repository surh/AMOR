#' Get tax level
#'
#' Processes taxonomy strings and returns them truncated at the
#' specified level.
#'
#' It splits each taxonomy string according to separator and
#' returns the specified level. If there are fewer levels
#' than the specified number, or the taxonomy is missing (\code{NA}),
#' it returns the value 'unclassified'.
#'
#' The taxonomy strings can be given as:
#' \itemize{
#' \item A Dataset object (see \code{\link{create_dataset}}); the
#' \code{Taxonomy} column of its \code{Tax} element is used.
#' \item A Tax tibble (or data.frame) with a \code{Taxonomy} column.
#' \item A character vector (or factor) of taxonomy strings.
#' }
#'
#' @param Tax A Dataset object, a tibble (or data.frame) with a column named
#' 'Taxonomy' which contains taxonomy strings, or a character vector of
#' taxonomy strings.
#' @param level The level to return. A single positive integer.
#' @param sepchar The separator of each level in the
#' taxonomy string
#' @param ... Other arguments passed to the default method.
#'
#' @return A character vector of taxonomy strings truncated at the
#' specified level, in the same order as the input (i.e. the rows of
#' \code{Tax}, or the taxa of the Dataset).
#'
#' @author Sur Herrera Paredes
#' @seealso \code{\link{collapse_by_taxonomy}}, \code{\link{Rhizo.tax}}
#' @export
#'
#' @examples
#' tax <- tibble::tibble(taxon_id = letters[1:4],
#'                       Taxonomy = c('a;b;c;d','a;b','A;B;C','A;B;C;D'))
#' get_tax_level(tax, level = 2)
#' get_tax_level(tax, level = 3)
#'
#' # A character vector of taxonomy strings
#' get_tax_level(tax$Taxonomy, level = 1)
#'
#' # From a Dataset
#' data(Rhizo)
#' data(Rhizo.tax)
#' Dat <- create_dataset(Rhizo, Tax = Rhizo.tax)
#' table(get_tax_level(Dat, level = 4))
get_tax_level <- function(Tax, ...) UseMethod("get_tax_level")

#' @rdname get_tax_level
#' @export
get_tax_level.default <- function(Tax, level = 4, sepchar = ";", ...){
  if(is.data.frame(Tax)){
    if(!("Taxonomy" %in% colnames(Tax))){
      stop("ERROR: Tax must have a 'Taxonomy' column.", call. = TRUE)
    }
    tax <- Tax$Taxonomy
  }else if(is.character(Tax) || is.factor(Tax) || all(is.na(Tax))){
    tax <- Tax
  }else{
    stop("ERROR: Tax must be a Dataset, a tibble with a 'Taxonomy' column, ",
         "or a character vector of taxonomy strings.", call. = TRUE)
  }
  if(length(level) != 1 || !is.numeric(level) || is.na(level) ||
     level < 1 || level != round(level)){
    stop("ERROR: level must be a single positive integer.", call. = TRUE)
  }

  tax <- strsplit(as.character(tax), split = sepchar, fixed = TRUE)
  vapply(tax, function(vector){
    if(length(vector) >= level && !anyNA(vector)){
      paste(vector[1:level], collapse = sepchar)
    }else{
      "unclassified"
    }
  }, character(1))
}

#' @rdname get_tax_level
#' @export
get_tax_level.Dataset <- function(Tax, ...){
  if(is.null(Tax$Tax)){
    stop("ERROR: the Dataset has no Tax element.", call. = TRUE)
  }
  get_tax_level.default(Tax$Tax, ...)
}
