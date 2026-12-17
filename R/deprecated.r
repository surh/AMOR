#' Deprecated functions in AMOR
#'
#' These functions still work but will be removed in a future version.
#' Each one emits a deprecation warning.
#'
#' \describe{
#' \item{\code{measurable_taxa}}{Use \code{\link{find_measurable_taxa}} to
#' get the logical index of measurable taxa, and \code{\link{filter_dataset}}
#' (with \code{filter_samples = FALSE}) to get the filtered Dataset. It keeps
#' its old behaviour: with \code{table = TRUE} (default) it returns the
#' filtered table (same class as the input) or Dataset; with
#' \code{table = FALSE} it returns the logical index.}
#' \item{\code{findGoodOTUs}}{Same as \code{measurable_taxa}.}
#' \item{\code{findGoodSamples}}{Use \code{\link{find_good_samples}}.}
#' \item{\code{phylogram}}{Renamed to \code{\link{taxogram}}. All its
#' arguments are passed to \code{taxogram}, which has the same arguments as
#' \code{phylogram} plus some new ones.}
#' \item{\code{plotgg_rankabun2}}{Merged into
#' \code{\link{plotgg_rankabun}}. It calls \code{plotgg_rankabun} with
#' \code{poisson_ci = TRUE}, passing all other arguments. Its
#' \code{sample.id.name} argument is ignored.}
#' \item{\code{plotgg_taxon}}{Use \code{\link{plotgg.Dataset}}, i.e.
#' \code{plotgg(Dat, taxon = , x_var = , col = )}. The old \code{x}
#' argument is passed as \code{x_var}, and \code{var.name} as the y-axis
#' label.}
#' \item{\code{plotgg_var}}{Use \code{\link{plotgg.Dataset}}, i.e.
#' \code{plotgg(Dat, variable = , x_var = , col = )}. It also still
#' accepts a metadata table (\code{Map}) alone.}
#' \item{\code{read.am}}{Use \code{\link{read_dataset}}. Format "am" is
#' read as "tsv" and "qiime" as "qiime". \code{taxonomy} keeps its old
#' meaning (\code{FALSE} by default, and column numbers do not count the
#' taxon ID column). With \code{simplify = TRUE} it returns the abundance
#' matrix.}
#' \item{\code{write.qiime}}{Use \code{\link{write_dataset}}, which writes
#' the "qiime" format by default.}
#' \item{\code{remove_samples}}{Use \code{\link{subset_dataset}} with an
#' inverted condition, e.g.
#' \code{subset_dataset(Dat, samples = !sample_id \%in\% ids)}.}
#' \item{\code{remove_taxons}}{Use \code{\link{subset_dataset}}, e.g.
#' \code{subset_dataset(Dat, taxa = !taxon_id \%in\% ids)}.}
#' }
#'
#' @param Tab,Dat The abundance data: a Dataset, a Tab tibble or a
#' matrix. \code{Tab} and \code{Dat} are the argument names used by the old
#' \code{measurable_taxa} methods.
#' @param min_reads_otu,min_samples_otu,method See
#' \code{\link{find_measurable_taxa}}.
#' @param table Logical. If \code{TRUE} return the filtered data, otherwise
#' the logical index.
#' @param clean Logical. For Datasets with \code{table = TRUE}, whether to
#' apply \code{\link{clean}} to the result.
#' @param sample.id.name Ignored.
#' @param Map For \code{plotgg_taxon}, the sample metadata of \code{Tab}.
#' For \code{plotgg_var}, a metadata table (or a Dataset) with the variable
#' to plot.
#' @param taxon,col,theme See \code{\link{plotgg.Dataset}}.
#' @param file For \code{read.am}, the file to read; for
#' \code{write.qiime}, the file to write.
#' @param format For \code{read.am}, "am" or "qiime".
#' @param taxonomy For \code{read.am}, \code{FALSE} or the taxonomy
#' column (name, or number not counting the taxon ID column).
#' @param simplify For \code{read.am}, whether to return only the
#' abundance matrix.
#' @param samples For \code{remove_samples}, the IDs of the samples to
#' remove.
#' @param taxons For \code{remove_taxons}, the IDs of the taxa to remove.
#' @param droplevels For \code{remove_samples}, whether to drop unused
#' factor levels from Map.
#' @param x For \code{measurable_taxa} and \code{findGoodOTUs}, the
#' abundance data: a Dataset, a Tab tibble or a matrix. For
#' \code{plotgg_taxon} and \code{plotgg_var}, the Map variable for the
#' x-axis (\code{x_var} in \code{\link{plotgg.Dataset}}). For
#' \code{write.qiime}, the Dataset or abundance table to write.
#' @param var.name For \code{plotgg_taxon}, the y-axis label. For
#' \code{plotgg_var}, the variable to plot.
#' @param ... Arguments passed to the replacement function.
#'
#' @name AMOR-deprecated
#' @aliases measurable_taxa findGoodOTUs findGoodSamples phylogram plotgg_rankabun2 plotgg_taxon plotgg_var read.am write.qiime remove_samples remove_taxons
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#' Dat <- create_dataset(Rhizo, Rhizo.map)
#'
#' # Old
#' Dat.old <- suppressWarnings(measurable_taxa(Dat))
#' # New
#' Dat.new <- filter_dataset(Dat, filter_samples = FALSE)
#' identical(Dat.old, Dat.new)
#'
#' # Old
#' p.old <- suppressWarnings(phylogram(Dat, ntaxa = 5))
#' # New
#' p.new <- taxogram(Dat, ntaxa = 5)
#'
#' # Old
#' p.old <- suppressWarnings(plotgg_rankabun2(Dat, groupby = "fraction",
#'                                            sortby = "E"))
#' # New
#' p.new <- plotgg_rankabun(Dat, groupby = "fraction", sortby = "E",
#'                          poisson_ci = TRUE)
#'
#' # Old
#' p.old <- suppressWarnings(plotgg_taxon(Dat, taxon = "OTU_14834",
#'                                        x = "fraction"))
#' # New
#' p.new <- plotgg(Dat, taxon = "OTU_14834", x_var = "fraction")
#'
#' # Old
#' Dat.old <- suppressWarnings(remove_samples(Dat, c("D1", "D2")))
#' # New
#' Dat.new <- subset_dataset(Dat, samples = !sample_id %in% c("D1", "D2"),
#'                           drop = TRUE)
#' identical(Dat.old, Dat.new)
NULL

#' @rdname AMOR-deprecated
#' @export
measurable_taxa <- function(x, Tab, Dat, min_reads_otu = 25,
                            min_samples_otu = 5,
                            method = c("absolute", "AbsProp"),
                            table = TRUE, clean = TRUE){
  .Deprecated("find_measurable_taxa", package = "AMOR",
              msg = paste("'measurable_taxa' is deprecated and will be",
                          "removed in a future version. Use",
                          "'find_measurable_taxa' (logical index) or",
                          "'filter_dataset' (filtered Dataset) instead."))
  .measurable_taxa(x, Tab, Dat, min_reads_otu = min_reads_otu,
                   min_samples_otu = min_samples_otu, method = method,
                   table = table, clean = clean)
}

#' @rdname AMOR-deprecated
#' @export
findGoodOTUs <- function(x, Tab, Dat, min_reads_otu = 25,
                         min_samples_otu = 5,
                         method = c("absolute", "AbsProp"),
                         table = TRUE, clean = TRUE){
  .Deprecated("find_measurable_taxa", package = "AMOR",
              msg = paste("'findGoodOTUs' is deprecated and will be",
                          "removed in a future version. Use",
                          "'find_measurable_taxa' (logical index) or",
                          "'filter_dataset' (filtered Dataset) instead."))
  .measurable_taxa(x, Tab, Dat, min_reads_otu = min_reads_otu,
                   min_samples_otu = min_samples_otu, method = method,
                   table = table, clean = clean)
}

#' @rdname AMOR-deprecated
#' @export
findGoodSamples <- function(...){
  .Deprecated("find_good_samples", package = "AMOR",
              msg = paste("'findGoodSamples' is deprecated and will be",
                          "removed in a future version. Use",
                          "'find_good_samples' instead."))
  find_good_samples(...)
}

#' @rdname AMOR-deprecated
#' @export
phylogram <- function(...){
  .Deprecated("taxogram", package = "AMOR",
              msg = paste("'phylogram' is deprecated and will be removed in",
                          "a future version. Use 'taxogram' instead."))
  taxogram(...)
}

#' @rdname AMOR-deprecated
#' @export
plotgg_rankabun2 <- function(..., sample.id.name = NULL){
  .Deprecated("plotgg_rankabun", package = "AMOR",
              msg = paste("'plotgg_rankabun2' is deprecated and will be",
                          "removed in a future version. Use",
                          "'plotgg_rankabun(..., poisson_ci = TRUE)'",
                          "instead."))
  plotgg_rankabun(..., poisson_ci = TRUE)
}

#' @rdname AMOR-deprecated
#' @export
plotgg_taxon <- function(Tab, Map = NULL, taxon, x, col = NULL,
                         var.name = "Abundance", theme = theme_blackbox(),
                         Dat){
  .Deprecated("plotgg", package = "AMOR",
              msg = paste("'plotgg_taxon' is deprecated and will be removed",
                          "in a future version. Use 'plotgg(Dat, taxon = ,",
                          "x_var = )' instead."))
  if(!missing(Dat)){
    Tab <- Dat
  }
  plotgg(Tab, Map = Map, taxon = taxon, x_var = x, col = col,
         ylab = var.name, theme = theme)
}

#' @rdname AMOR-deprecated
#' @export
plotgg_var <- function(Map, var.name, x, col = NULL,
                       theme = theme_blackbox(), Dat){
  .Deprecated("plotgg", package = "AMOR",
              msg = paste("'plotgg_var' is deprecated and will be removed",
                          "in a future version. Use 'plotgg(Dat, variable",
                          "= , x_var = )' instead."))
  if(!missing(Dat)){
    Map <- Dat
  }
  if(inherits(Map, "Dataset")){
    return(plotgg(Map, variable = var.name, x_var = x, col = col,
                  theme = theme))
  }
  if(!is.data.frame(Map)){
    stop("ERROR: Map must be a Dataset or a data.frame.", call. = FALSE)
  }
  .plotgg_values(Map, y = var.name, x_var = x, col = col, theme = theme)
}

#' @rdname AMOR-deprecated
#' @export
read.am <- function(file, format = "am", taxonomy = FALSE,
                    simplify = FALSE){
  .Deprecated("read_dataset", package = "AMOR",
              msg = paste("'read.am' is deprecated and will be removed in a",
                          "future version. Use 'read_dataset' instead."))
  if(!(format %in% c("am", "qiime"))){
    stop("Unknown format\n", call. = TRUE)
  }
  if(is.numeric(taxonomy)){
    taxonomy <- taxonomy + 1
  }
  Dat <- read_dataset(file, format = if(format == "am") "tsv" else "qiime",
                      taxonomy = taxonomy)
  if(simplify){
    return(.tab_matrix(Dat$Tab))
  }
  Dat
}

#' @rdname AMOR-deprecated
#' @export
write.qiime <- function(x, file){
  .Deprecated("write_dataset", package = "AMOR",
              msg = paste("'write.qiime' is deprecated and will be removed",
                          "in a future version. Use 'write_dataset'",
                          "instead."))
  write_dataset(x, file, format = "qiime")
}

#' @rdname AMOR-deprecated
#' @export
remove_samples <- function(Dat, samples, droplevels = TRUE){
  .Deprecated("subset_dataset", package = "AMOR",
              msg = paste("'remove_samples' is deprecated and will be removed",
                          "in a future version. Use 'subset_dataset(Dat,",
                          "samples = !sample_id %in% ids)' instead."))
  .check_remove_ids(Dat, samples, samples(Dat), "samples")
  .subset_exprs(Dat, samples = !(samples(Dat) %in% samples), taxa = NULL,
                env = environment(), drop = droplevels, clean = FALSE)
}

#' @rdname AMOR-deprecated
#' @export
remove_taxons <- function(Dat, taxons){
  .Deprecated("subset_dataset", package = "AMOR",
              msg = paste("'remove_taxons' is deprecated and will be removed",
                          "in a future version. Use 'subset_dataset(Dat,",
                          "taxa = !taxon_id %in% ids)' instead."))
  .check_remove_ids(Dat, taxons, taxa(Dat), "taxons")
  .subset_exprs(Dat, samples = NULL, taxa = !(taxa(Dat) %in% taxons),
                env = environment(), drop = FALSE, clean = FALSE)
}

# Old checks of remove_samples and remove_taxons
.check_remove_ids <- function(Dat, ids, all_ids, what){
  if(!inherits(Dat, "Dataset")){
    stop("ERROR: An object of class Dataset must be provided.", call. = TRUE)
  }
  if(!is.character(ids)){
    stop("ERROR: ", what, " must be a character vector", call. = TRUE)
  }
  if(!all(ids %in% all_ids)){
    stop("ERROR: some of the elements in ", what, " are not in the Dataset",
         call. = TRUE)
  }
  invisible(TRUE)
}

# Old behaviour of measurable_taxa, implemented with the new functions
.measurable_taxa <- function(x, Tab, Dat, min_reads_otu, min_samples_otu,
                             method, table, clean){
  if(missing(x)){
    if(!missing(Dat)){
      x <- Dat
    }else if(!missing(Tab)){
      x <- Tab
    }else{
      stop("ERROR: no abundance data given.", call. = FALSE)
    }
  }
  method <- match.arg(method, c("absolute", "AbsProp"))

  if(!table){
    return(find_measurable_taxa(x, min_reads_otu = min_reads_otu,
                                min_samples_otu = min_samples_otu,
                                method = method))
  }
  if(inherits(x, "Dataset")){
    return(filter_dataset(x, filter_samples = FALSE, filter_taxa = TRUE,
                          min_reads_otu = min_reads_otu,
                          min_samples_otu = min_samples_otu,
                          method = method, clean = clean))
  }
  index <- find_measurable_taxa(x, min_reads_otu = min_reads_otu,
                                min_samples_otu = min_samples_otu,
                                method = method)
  x[index, , drop = FALSE]
}
