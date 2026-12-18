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
#' taxon IDs; every other column must be numeric, without missing values,
#' and is named by its sample ID.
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
#' \code{\link{variables}}, \code{\link{Rhizo}};
#' \code{\link{plotgg.Dataset}} to plot a taxon or variable of a Dataset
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
#'
#' # Plot one taxon (or a numeric Map variable) per group of samples
#' plotgg(Dat3, taxon = "OTU1", x_var = "treatment")
#' plotgg(Dat, taxon = "OTU_14834", x_var = "fraction", col = "accession")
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
  has_na <- vapply(Tab[, sample_ids, drop = FALSE], anyNA, logical(1))
  if(any(has_na)){
    stop("ERROR: Tab contains missing values (NA) in sample(s): ",
         .format_ids(sample_ids[has_na]), call. = FALSE)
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
  cat("A Dataset object:\n")

  nsamples <- length(samples(x))
  ntaxa <- length(taxa(x))
  nvars <- length(variables(x))

  cat("  There are ", ntaxa, " taxa in ", nsamples, " samples\n", sep = "")
  if(nvars > 0){
    cat("  There are ", nvars, " metadata variables\n", sep = "")
  }

  # First IDs, with "..." when there are more
  first_ids <- function(ids){
    paste0(paste(utils::head(ids, 5), collapse = ","),
           if(length(ids) > 5) "..." else "")
  }
  cat("\n  Samples: ", first_ids(samples(x)), "\n", sep = "")
  if(ntaxa > 0){
    cat("  Taxa: ", first_ids(taxa(x)), "\n", sep = "")
  }
  if(nvars > 0){
    cat("  Variables: ", first_ids(variables(x)), "\n", sep = "")
  }
  if(ntaxa == 0){
    return(invisible(x))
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

#' Plot one taxon or variable of a Dataset
#'
#' Makes a box (or violin) plot of one value per sample: the abundance of a
#' taxon, or a numeric metadata variable. Samples can be grouped on the
#' x-axis and coloured by metadata variables, and are shown as jittered
#' points on top of the boxes.
#'
#' This is the \code{\link{plotgg}} method for Dataset objects. Pass exactly
#' one of \code{taxon} or \code{variable}. The default method takes an
#' abundance table (a tibble with a \code{taxon_id} column, or a matrix with
#' taxa as rows and samples as columns) and a \emph{required} sample
#' metadata table, builds a Dataset with \code{\link{create_dataset}}, which
#' checks that they are consistent, and calls the Dataset method.
#'
#' Points are jittered horizontally with
#' \code{\link[ggplot2]{position_jitterdodge}}. When \code{col} is given,
#' boxes and points of each colour are dodged side by side; otherwise points
#' are filled in black. Outliers are not drawn by the boxplot, since all
#' samples are shown as points.
#'
#' This method replaces \code{plotgg_taxon} and \code{plotgg_var}, which
#' still work but are deprecated (see \code{\link{AMOR-deprecated}}).
#'
#' @param x A Dataset object (see \code{\link{create_dataset}}) or, for the
#' default method, an abundance table: a tibble with a \code{taxon_id}
#' column and one numeric column per sample, or a numeric matrix with taxa
#' as rows and samples as columns, with row and column names.
#' @param Map Sample metadata: a tibble with a \code{sample_id} column (see
#' \code{\link{create_dataset}}). Required by the default method.
#' @param taxon ID of the taxon whose abundances are plotted.
#' @param variable Name of the numeric Map variable to plot.
#' @param x_var Name of the Map variable used to group samples on the
#' x-axis. If \code{NULL}, all samples are shown in a single group.
#' @param col Name of the Map variable used to colour the boxes and points.
#' Can be the same as \code{x_var} or different.
#' @param geom "boxplot" (default) or "violin".
#' @param points Logical. Whether to show each sample as a point.
#' @param jitter.width Width of the horizontal jitter of the points, as in
#' \code{\link[ggplot2]{position_jitterdodge}} (it is divided among the
#' dodged groups).
#' @param dodge.width Width by which boxes and points of different colours
#' are dodged.
#' @param point.size,point.shape Size and shape of the points. The default
#' shape (21) is a circle filled by \code{col} with a black outline.
#' @param ylab y-axis label. By default the taxon ID or the variable name.
#' @param theme ggplot2 theme to add to the plot.
#' @param ... Arguments passed to the Dataset method.
#'
#' @return A ggplot2 object. Its data is the Map (just \code{sample_id}
#' if the Dataset has no Map) and, when plotting a taxon, a column named
#' after the taxon with its abundances.
#'
#' @seealso \code{\link{plotgg}}, \code{\link{create_dataset}},
#' \code{\link{taxogram}}
#'
#' @author Sur Herrera Paredes
#'
#' @rdname plotgg.Dataset
#' @method plotgg Dataset
#' @importFrom ggplot2 ggplot aes .data geom_boxplot geom_violin geom_point
#'   position_dodge position_jitterdodge labs
#' @export
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#' Dat <- create_dataset(Rhizo, Rhizo.map)
#'
#' # Abundance of one taxon per fraction
#' plotgg(Dat, taxon = "OTU_14834", x_var = "fraction")
#'
#' # Coloured by accession
#' plotgg(Dat, taxon = "OTU_14834", x_var = "fraction", col = "accession")
#'
#' # Violin plot without points
#' plotgg(Dat, taxon = "OTU_14834", x_var = "fraction", geom = "violin",
#'        points = FALSE)
#'
#' # Wider jitter, smaller points of another shape
#' plotgg(Dat, taxon = "OTU_14834", x_var = "fraction", col = "accession",
#'        jitter.width = 0.3, point.size = 2, point.shape = 24)
#'
#' # A numeric Map variable, e.g. the number of taxa observed per sample
#' Dat$Map$Richness <- colSums(Dat$Tab[, samples(Dat)] > 0)
#' plotgg(Dat, variable = "Richness", x_var = "fraction", col = "accession")
#'
#' # All samples in one group, with a custom y-axis label
#' plotgg(Dat, taxon = "OTU_14834", ylab = "OTU_14834 (counts)")
#'
#' # The default method takes the abundance table and a required Map;
#' # the table can be a tibble ...
#' plotgg(Rhizo, Map = Rhizo.map, taxon = "OTU_14834", x_var = "fraction")
#'
#' # ... or a matrix with taxa as rows
#' mat <- as.matrix(Rhizo[, -1])
#' rownames(mat) <- Rhizo$taxon_id
#' plotgg(mat, Map = Rhizo.map, taxon = "OTU_14834", x_var = "fraction")
plotgg.Dataset <- function(x, taxon = NULL, variable = NULL, x_var = NULL,
                           col = NULL, geom = c("boxplot", "violin"),
                           points = TRUE, jitter.width = 0.1,
                           dodge.width = 0.9, point.size = 4,
                           point.shape = 21, ylab = NULL,
                           theme = theme_blackbox(), ...){
  Dat <- x
  geom <- match.arg(geom)
  if(is.null(taxon) == is.null(variable)){
    stop("ERROR: pass exactly one of taxon or variable.", call. = FALSE)
  }
  for(arg in c("x_var", "col")){
    v <- get(arg)
    if(!is.null(v)){
      if(!is.character(v) || length(v) != 1){
        stop("ERROR: ", arg, " must be the name of one Map variable.",
             call. = FALSE)
      }
      .check_map_vars(Dat, v, arg)
    }
  }

  df <- if(is.null(Dat$Map)){
    tibble::tibble(sample_id = samples(Dat))
  }else{
    Dat$Map
  }
  if(!is.null(taxon)){
    if(!is.character(taxon) || length(taxon) != 1){
      stop("ERROR: taxon must be a single taxon ID.", call. = FALSE)
    }
    i <- match(taxon, taxa(Dat))
    if(is.na(i)){
      stop("ERROR: taxon '", taxon, "' not found in the Dataset.",
           call. = FALSE)
    }
    if(taxon %in% colnames(df)){
      stop("ERROR: taxon '", taxon, "' has the same name as a Map ",
           "variable.", call. = FALSE)
    }
    abun <- unlist(Dat$Tab[i, samples(Dat)], use.names = TRUE)
    df[[taxon]] <- unname(abun[df$sample_id])
    y <- taxon
  }else{
    if(!is.character(variable) || length(variable) != 1){
      stop("ERROR: variable must be the name of one Map variable.",
           call. = FALSE)
    }
    .check_map_vars(Dat, variable, "variable")
    y <- variable
  }

  .plotgg_values(df, y = y, ylab = ylab, x_var = x_var, col = col,
                 geom = geom, points = points, jitter.width = jitter.width,
                 dodge.width = dodge.width, point.size = point.size,
                 point.shape = point.shape, theme = theme)
}

#' @rdname plotgg.Dataset
#' @method plotgg default
#' @export
plotgg.default <- function(x, Map = NULL, ...){
  if(!is.matrix(x) && !is.data.frame(x)){
    stop("ERROR: no plotgg method for an object of class '",
         paste(class(x), collapse = "/"), "'. See ?plotgg for the classes ",
         "that can be plotted.", call. = FALSE)
  }
  if(is.null(Map)){
    stop("ERROR: plotting an abundance table requires its sample metadata ",
         "(Map).", call. = FALSE)
  }
  Dat <- .tab_to_dataset(x, Map = Map)
  plotgg.Dataset(Dat, ...)
}

# Box/violin plot of the numeric column y of df, optionally grouped by the
# columns x_var (x-axis) and col (colour), with jittered points
.plotgg_values <- function(df, y, ylab = NULL, x_var = NULL, col = NULL,
                           geom = "boxplot", points = TRUE,
                           jitter.width = 0.1, dodge.width = 0.9,
                           point.size = 4, point.shape = 21,
                           theme = theme_blackbox()){
  if(!(y %in% colnames(df))){
    stop("ERROR: variable '", y, "' not found.", call. = FALSE)
  }
  if(!is.numeric(df[[y]])){
    stop("ERROR: '", y, "' must be numeric.", call. = FALSE)
  }
  missing <- setdiff(c(x_var, col), colnames(df))
  if(length(missing) > 0){
    stop("ERROR: variable(s) not found: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }

  mapping <- aes(y = .data[[y]])
  if(is.null(x_var)){
    mapping$x <- aes(x = "")$x
  }else{
    mapping$x <- aes(x = .data[[x_var]])$x
  }
  if(!is.null(col)){
    mapping$colour <- aes(colour = .data[[col]])$colour
  }
  p1 <- ggplot(df, mapping)

  if(geom == "boxplot"){
    p1 <- p1 + geom_boxplot(fill = NA, outlier.colour = NA, linewidth = 2,
                            position = position_dodge(width = dodge.width))
  }else{
    p1 <- p1 + geom_violin(fill = NA, linewidth = 2,
                           position = position_dodge(width = dodge.width))
  }

  if(points){
    pos <- position_jitterdodge(jitter.width = jitter.width,
                                jitter.height = 0, dodge.width = dodge.width)
    if(is.null(col)){
      p1 <- p1 + geom_point(position = pos, size = point.size,
                            shape = point.shape, colour = "black",
                            fill = "black")
    }else{
      p1 <- p1 + geom_point(aes(fill = .data[[col]]), position = pos,
                            size = point.size, shape = point.shape,
                            colour = "black")
    }
  }

  p1 + labs(x = if(is.null(x_var)) NULL else x_var,
            y = if(is.null(ylab)) y else ylab) +
    theme
}
