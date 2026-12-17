#' Taxogram: stacked barplot of taxon relative abundances
#'
#' Makes a stacked barplot with one bar per sample, showing the relative
#' abundance of each taxon (or taxonomic group) in that sample. Bars are
#' scaled to sum to one, so samples with different sequencing depth can be
#' compared. Samples can be split into panels according to their metadata.
#'
#' The Dataset method does the work. The default method takes an abundance
#' table (a tibble with a \code{taxon_id} column, or a matrix with taxa as
#' rows and samples as columns), and optional sample metadata (\code{Map})
#' and taxonomy (\code{Tax}). It builds a Dataset with
#' \code{\link{create_dataset}}, which checks that they are consistent, and
#' calls the Dataset method.
#'
#' The steps are:
#' \enumerate{
#' \item If \code{level} or \code{Group} is given, taxa are collapsed with
#' \code{\link{collapse_by_taxonomy}}, e.g. \code{level = 4} plots phyla
#' with the taxonomy strings of the example data. This requires \code{Tax}
#' unless \code{Group} is a vector.
#' \item If \code{ntaxa} is given, the \code{ntaxa} taxa with the highest
#' total abundance are kept and the rest are collapsed (again with
#' \code{\link{collapse_by_taxonomy}}) into a single taxon called
#' \code{other_name}.
#' \item Taxa are stacked and listed in the legend in decreasing order of
#' total abundance, with \code{other_name} last. Samples are shown in the
#' order of the Dataset.
#' }
#'
#' All Map variables are added to the plot data, so the plot can be faceted
#' after it is made (e.g. \code{p + facet_grid(~ fraction)}). Samples without
#' counts are drawn as empty bars.
#'
#' \code{taxogram} replaces \code{phylogram}, which still works but is
#' deprecated (see \code{\link{AMOR-deprecated}}).
#'
#' @param Tab An abundance table: either a tibble with a \code{taxon_id}
#' column and one numeric column per sample, or a numeric matrix with taxa
#' as rows and samples as columns, with row and column names.
#' @param Map Optional sample metadata: a tibble with a \code{sample_id}
#' column (see \code{\link{create_dataset}}). Needed for \code{facet}.
#' @param Tax Optional taxonomy: a tibble with a \code{taxon_id} column (see
#' \code{\link{create_dataset}}). Needed to collapse by \code{level}.
#' @param Dat A Dataset object (see \code{\link{create_dataset}}).
#' @param level If not \code{NULL}, the taxonomy level at which to collapse
#' taxa before plotting. See \code{\link{collapse_by_taxonomy}}.
#' @param Group If not \code{NULL}, a column name or number of \code{Tax},
#' or a vector with one element per taxon, giving the groups into which taxa
#' are collapsed before plotting. Takes precedence over \code{level}. See
#' \code{\link{collapse_by_taxonomy}}.
#' @param sepchar Separator character for taxonomy levels, used with
#' \code{level}.
#' @param ntaxa Number of taxa to plot. If not \code{NULL}, the
#' \code{ntaxa} taxa with the highest total abundance are plotted and the
#' rest are collapsed into one category.
#' @param other_name Name to give to the collapsed taxa when \code{ntaxa}
#' is used.
#' @param facet A faceting formula for \code{\link[ggplot2]{facet_grid}},
#' e.g. \code{~ fraction}. Its variables must be variables of Map.
#' @param colname Name of the sample column in the plot data, used as the
#' x-axis label.
#' @param variable.name Name of the taxon column in the plot data, used as
#' the legend title.
#' @param value.name Name of the abundance column in the plot data, used as
#' the y-axis label.
#' @param scales,space \code{scales} and \code{space} options of
#' \code{\link[ggplot2]{facet_grid}}. The default \code{"free_x"} gives each
#' panel only its own samples, with bars of the same width.
#' @param nrow.legend Maximum number of rows in the legend.
#' @param ... Arguments passed to the Dataset method.
#'
#' @return A ggplot2 object. Its data has one row per sample and taxon,
#' with columns \code{colname}, \code{variable.name}, \code{value.name}
#' (the abundance, before scaling to one) and the Map variables.
#'
#' @seealso \code{\link{collapse_by_taxonomy}}, \code{\link{heatgg}},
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
#' # Phyla (level 4 in the Rhizo.tax strings), one panel per fraction
#' taxogram(Dat, level = 4, facet = ~ fraction)
#'
#' # The 5 most abundant phyla, the rest grouped as "other"
#' taxogram(Dat, level = 4, ntaxa = 5, facet = ~ fraction)
#'
#' # The 10 most abundant taxa, without collapsing by taxonomy
#' taxogram(Dat, ntaxa = 10, facet = ~ fraction + accession)
#'
#' # Collapsing first gives the same plot
#' Dat.phyl <- collapse_by_taxonomy(Dat, level = 4)
#' taxogram(Dat.phyl, ntaxa = 5, facet = ~ fraction)
#'
#' # The default method takes the tables directly; Tab can be a tibble ...
#' taxogram(Tab = Rhizo, Map = Rhizo.map, Tax = Rhizo.tax, level = 4,
#'          facet = ~ fraction)
#'
#' # ... or a matrix with taxa as rows
#' mat <- as.matrix(Rhizo[, -1])
#' rownames(mat) <- Rhizo$taxon_id
#' taxogram(Tab = mat, Tax = Rhizo.tax, level = 4)
#'
#' # The result is a ggplot2 object that can be modified
#' taxogram(Dat, level = 4, ntaxa = 5) +
#'   ggplot2::facet_grid(~ accession, scales = "free_x", space = "free_x") +
#'   ggplot2::scale_fill_brewer(palette = "Set2")
taxogram <- function(...) UseMethod("taxogram")

#' @rdname taxogram
#' @method taxogram default
#' @export
taxogram.default <- function(Tab, Map = NULL, Tax = NULL, ...){
  if(is.matrix(Tab)){
    if(is.null(rownames(Tab)) || is.null(colnames(Tab))){
      stop("ERROR: a matrix Tab must have row (taxa) and column (samples) ",
           "names.", call. = TRUE)
    }
    Tab <- .matrix_to_tab(Tab)
  }
  Dat <- create_dataset(Tab = Tab, Map = Map, Tax = Tax)
  taxogram.Dataset(Dat = Dat, ...)
}

#' @rdname taxogram
#' @method taxogram Dataset
#' @importFrom ggplot2 ggplot aes .data geom_col facet_grid guides
#'   guide_legend labs theme element_text
#' @importFrom tidyr pivot_longer
#' @export
taxogram.Dataset <- function(Dat, level = NULL, Group = NULL, sepchar = ";",
                             ntaxa = NULL, other_name = "other",
                             facet = NULL, colname = "Sample",
                             variable.name = "Taxon",
                             value.name = "Abundance", scales = "free_x",
                             space = "free_x", nrow.legend = 20, ...){
  # Check arguments before doing any work
  if(!is.null(ntaxa)){
    if(!is.numeric(ntaxa) || length(ntaxa) != 1 || is.na(ntaxa) ||
       ntaxa < 1 || ntaxa != round(ntaxa)){
      stop("ERROR: ntaxa must be a single positive integer.", call. = FALSE)
    }
  }
  if(!is.null(facet)){
    if(!inherits(facet, "formula")){
      stop("ERROR: facet must be a formula, e.g. ~ fraction.", call. = FALSE)
    }
    .check_map_vars(Dat, setdiff(all.vars(facet), "."), "facet")
  }
  plot_cols <- c(colname, variable.name, value.name)
  if(anyDuplicated(plot_cols)){
    stop("ERROR: colname, variable.name and value.name must be different.",
         call. = FALSE)
  }
  clash <- intersect(plot_cols, variables(Dat))
  if(length(clash) > 0){
    stop("ERROR: colname, variable.name and value.name cannot be names of ",
         "Map variables: ", paste(clash, collapse = ", "), call. = FALSE)
  }

  # Collapse by taxonomy or by a grouping
  if(!is.null(Group) || !is.null(level)){
    Dat <- collapse_by_taxonomy(Dat, Group = Group, level = level,
                                sepchar = sepchar)
  }

  # Order taxa by decreasing total abundance, and keep the top ntaxa
  totals <- rowSums(.tab_matrix(Dat$Tab))
  if(!is.null(ntaxa) && length(totals) > ntaxa){
    top <- names(sort(totals, decreasing = TRUE))[seq_len(ntaxa)]
    groups <- ifelse(taxa(Dat) %in% top, taxa(Dat), other_name)
    Dat <- collapse_by_taxonomy(Dat, Group = groups)
    totals <- rowSums(.tab_matrix(Dat$Tab))
  }
  taxon_order <- names(sort(totals, decreasing = TRUE))
  if(other_name %in% taxon_order && !is.null(ntaxa)){
    taxon_order <- c(setdiff(taxon_order, other_name), other_name)
  }

  # Long format: one row per sample and taxon
  dat <- pivot_longer(Dat$Tab, cols = -"taxon_id",
                      names_to = colname, values_to = value.name)
  dat <- dat[, c(colname, "taxon_id", value.name)]
  colnames(dat)[2] <- variable.name
  dat[[colname]] <- factor(dat[[colname]], levels = samples(Dat))
  dat[[variable.name]] <- factor(dat[[variable.name]], levels = taxon_order)
  if(!is.null(Dat$Map)){
    i <- match(as.character(dat[[colname]]), Dat$Map$sample_id)
    for(v in variables(Dat)){
      dat[[v]] <- Dat$Map[[v]][i]
    }
  }

  # Plot
  p1 <- ggplot(dat, aes(x = .data[[colname]], y = .data[[value.name]],
                        fill = .data[[variable.name]])) +
    geom_col(position = "fill", width = 1) +
    labs(x = colname, y = value.name, fill = variable.name) +
    guides(fill = guide_legend(nrow = min(nrow.legend,
                                          length(taxon_order)))) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

  if(!is.null(facet)){
    p1 <- p1 + facet_grid(facet, scales = scales, space = space)
  }

  p1
}
