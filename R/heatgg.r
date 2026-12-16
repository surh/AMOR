#' Heatmap with ggplot2
#'
#' Heatmap of the abundance table of a Dataset, with ggplot2. Samples can
#' be ordered and faceted according to their metadata, taxa can be ordered by
#' abundance or prevalence, and samples and/or taxa can be clustered
#' hierarchically and shown with their dendrograms.
#'
#' Taxa are shown on the x-axis and samples on the y-axis.
#'
#' The Dataset method does the work. The default method takes an abundance
#' table (a tibble with a \code{taxon_id} column, or a matrix with taxa as
#' rows and samples as columns) and an optional sample metadata table, builds
#' a Dataset with \code{\link{create_dataset}} (which checks that they are
#' consistent), and calls the Dataset method.
#'
#' The metadata (\code{Map}) is optional; it is only needed to order samples
#' with \code{order.samples.by} or to use \code{facet}.
#'
#' By default the abundances are shown in a \code{"log1p"} scale, i.e.
#' log(1 + x), so taxa with zero counts get the lowest colour of the scale.
#' The legend title indicates the transformation, e.g. "Abundance (log1p)".
#' Use \code{trans = "identity"} for untransformed values.
#'
#' @param Tab An abundance table: either a tibble with a \code{taxon_id}
#' column and one numeric column per sample, or a numeric matrix with taxa
#' as rows and samples as columns, with row and column names.
#' @param Map Optional sample metadata: a tibble with a \code{sample_id}
#' column (see \code{\link{create_dataset}}).
#' @param Dat A \code{Dataset} object.
#' @param order.samples.by If passed, a character vector with the name(s) of
#' variable(s) in Map. Samples will be ordered according to these
#' variables (ties are broken by the following variables). By default samples
#' are shown in the order of the Dataset. Cannot be combined with clustering
#' of samples.
#' @param order.taxa.by How to order taxa when they are not clustered.
#' \code{NULL} (default) keeps the order of the Dataset; "abundance" orders
#' by decreasing total abundance, and "prevalence" by decreasing number of
#' samples where the taxon is present (ties broken by abundance).
#' @param facet A faceting formula. If passed, samples will be arranged in
#' panels according to \code{\link[ggplot2]{facet_grid}}. The variable
#' names must be variables of Map. It cannot be combined with clustering of
#' samples. When clustering only taxa, it must facet by rows only (e.g.
#' \code{fraction ~ .}), so that every panel shares the taxon axis under the
#' dendrogram.
#' @param sample.id.var Name of the sample column in the plot data.
#' @param col.name Name of the taxon column in the plot data, used as the
#' x-axis name.
#' @param value.name Name of the abundance column in the plot data. It is
#' used in the legend title.
#' @param trans Transformation to apply to the data during plotting.
#' Any continuous transformation supported by ggplot2 can be used, e.g.
#' "log1p" (default), "log10", "sqrt" or "identity". Note that "log" and
#' "log10" make zero counts infinite, and they will be shown as blank tiles.
#' @param guide Type of legend to use. This will be passed to the guide
#' option of \code{\link[ggplot2]{scale_fill_gradientn}}. Can be a string
#' like "colourbar" or a function like \code{\link[ggplot2]{guide_colourbar}}.
#' @param gradientn.colours Colour range to use in the heatmap.
#' @param facet.scales Argument to pass to the scales option of
#' \code{\link[ggplot2]{facet_grid}}. Only used if option facet is not NULL.
#' @param cluster Which dimensions to cluster hierarchically: "none"
#' (default), "both", "samples" or "taxa". \code{TRUE} and \code{FALSE} are
#' accepted as "both" and "none" respectively.
#' @param distfun Distance function to use in the hierarchical clustering.
#' It must take a matrix and return a \code{dist} object of its rows, like
#' \code{\link[stats]{dist}} (default, Euclidean distance). It can also be
#' \code{\link{beta_diversity}}, to cluster with Bray-Curtis
#' dissimilarities; it is then applied to the rows (\code{sample_dim = 1})
#' automatically. Only relevant when clustering.
#' @param hclust.method Agglomeration method passed to the \code{method}
#' argument of \code{\link[stats]{hclust}}, e.g. "complete" (default),
#' "average", "ward.D2". Only relevant when clustering.
#' @param row.width Relative width of the sample dendrogram when clustering
#' samples.
#' @param col.width Relative height of the taxon dendrogram when clustering
#' taxa.
#' @param ... Arguments passed to the Dataset method.
#'
#' @return If no clustering is done, a ggplot2 object that can be further
#' manipulated and plotted.
#'
#' When clustering, a single figure, combined with
#' \code{\link[cowplot]{plot_grid}}, with the heatmap, the dendrogram(s) and
#' the legend. It can be printed or saved with
#' \code{\link[ggplot2]{ggsave}}.
#'
#' @author Sur Herrera Paredes
#'
#' @references A lot of code and ideas was borrowed from these places:
#'
#' \url{https://github.com/chr1swallace/random-functions/blob/master/R/ggplot-heatmap.R}
#' \url{http://stackoverflow.com/questions/6673162/reproducing-lattice-dendrogram-graph-with-ggplot2}
#'
#' @seealso \code{\link{create_dataset}}, \code{\link{filter_dataset}}
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#' data(Rhizo.tax)
#' Dat <- create_dataset(Rhizo, Rhizo.map, Rhizo.tax)
#' # Keep the most abundant taxa so the plots are readable
#' Dat <- filter_dataset(Dat, min_reads_otu = 10, min_samples_otu = 5)
#'
#' # Samples ordered by fraction
#' heatgg(Dat = Dat, order.samples.by = "fraction")
#'
#' # Panels by fraction, ordered by accession, taxa ordered by abundance
#' heatgg(Dat = Dat, facet = fraction ~ ., order.samples.by = "accession",
#'        order.taxa.by = "abundance")
#'
#' # Other transformation and colours
#' heatgg(Dat = Dat, facet = fraction + accession ~ ., trans = "sqrt",
#'        gradientn.colours = c("white", "black"))
#'
#' # Cluster both samples and taxa
#' heatgg(Dat = Dat, cluster = "both")
#'
#' # Cluster only samples, and order taxa by prevalence
#' heatgg(Dat = Dat, cluster = "samples", order.taxa.by = "prevalence")
#'
#' # Cluster taxa with Bray-Curtis and average linkage, with samples in
#' # panels by fraction
#' heatgg(Dat = Dat, cluster = "taxa", facet = fraction ~ .,
#'        distfun = beta_diversity, hclust.method = "average")
#'
#' # The default method takes a Tab tibble (or matrix), with or without Map
#' heatgg(Tab = Dat$Tab, Map = Dat$Map, order.samples.by = "fraction")
#' heatgg(Tab = Dat$Tab, cluster = "taxa")
#'
#' @export
heatgg <- function(...) UseMethod("heatgg")

#' @rdname heatgg
#' @method heatgg default
#' @export
heatgg.default <- function(Tab, Map = NULL, ...){
  if(is.matrix(Tab)){
    if(is.null(rownames(Tab)) || is.null(colnames(Tab))){
      stop("ERROR: a matrix Tab must have row (taxa) and column (samples) ",
           "names.", call. = TRUE)
    }
    Tab <- .matrix_to_tab(Tab)
  }
  Dat <- create_dataset(Tab = Tab, Map = Map)
  heatgg.Dataset(Dat = Dat, ...)
}

#' @rdname heatgg
#' @method heatgg Dataset
#' @importFrom ggplot2 ggplot aes .data geom_tile facet_grid
#'   scale_fill_gradientn scale_x_discrete scale_y_discrete theme
#'   element_blank element_text
#' @importFrom grid unit
#' @importFrom ggplot2 geom_segment scale_x_continuous scale_y_continuous
#'   theme_void
#' @importFrom ggdendro dendro_data segment
#' @importFrom stats dist hclust as.dendrogram
#' @export
heatgg.Dataset <- function(Dat, order.samples.by = NULL, order.taxa.by = NULL,
                           facet = NULL, sample.id.var = "sample_id",
                           col.name = "Taxon", value.name = "Abundance",
                           trans = "log1p", guide = "colourbar",
                           gradientn.colours = c("white", "#67001F"),
                           facet.scales = "free", cluster = "none",
                           distfun = dist, hclust.method = "complete",
                           row.width = 0.2, col.width = 0.2, ...){
  # Check arguments
  if(isTRUE(cluster)){
    cluster <- "both"
  }else if(isFALSE(cluster)){
    cluster <- "none"
  }
  cluster <- match.arg(cluster, c("none", "both", "samples", "taxa"))
  cluster_samples <- cluster %in% c("both", "samples")
  cluster_taxa <- cluster %in% c("both", "taxa")
  if(!is.null(order.taxa.by)){
    order.taxa.by <- match.arg(order.taxa.by, c("abundance", "prevalence"))
  }

  plot_names <- c(col.name, sample.id.var, value.name)
  if(anyDuplicated(plot_names)){
    stop("ERROR: col.name, sample.id.var and value.name must be different.",
         call. = TRUE)
  }
  clash <- intersect(plot_names, variables(Dat))
  if(length(clash) > 0){
    stop("ERROR: ", paste(clash, collapse = ", "), " already exist(s) as ",
         "variable(s) in Map. Choose different col.name, sample.id.var or ",
         "value.name.", call. = TRUE)
  }
  if(!is.null(order.samples.by)){
    .check_map_vars(Dat, order.samples.by, "order.samples.by")
    if(cluster_samples){
      stop("ERROR: order.samples.by cannot be used when clustering samples.",
           call. = TRUE)
    }
  }
  if(!is.null(order.taxa.by) && cluster_taxa){
    stop("ERROR: order.taxa.by cannot be used when clustering taxa.",
         call. = TRUE)
  }
  if(!is.null(facet)){
    .check_map_vars(Dat, setdiff(all.vars(facet), "."), "facet")
    if(cluster_samples){
      stop("ERROR: faceting is not supported when clustering samples.",
           call. = TRUE)
    }
    if(cluster_taxa && length(.facet_col_vars(facet)) > 0){
      stop("ERROR: when clustering taxa, facet must split samples by rows ",
           "only (e.g. var ~ .), so all panels share the taxon axis.",
           call. = TRUE)
    }
  }

  # Orders of samples and taxa
  m <- .tab_matrix(Dat$Tab)
  sample_levels <- samples(Dat)
  taxon_levels <- taxa(Dat)
  if(!is.null(order.samples.by)){
    ord <- do.call(order, unname(as.list(Dat$Map[order.samples.by])))
    sample_levels <- sample_levels[ord]
  }
  if(!is.null(order.taxa.by)){
    abun <- rowSums(m)
    if(order.taxa.by == "abundance"){
      ord <- order(-abun)
    }else{
      ord <- order(-rowSums(m > 0), -abun)
    }
    taxon_levels <- taxon_levels[ord]
  }
  if(cluster_samples){
    sample.hc <- .heatgg_hclust(t(m), distfun, hclust.method, "samples")
    sample_levels <- sample.hc$labels[sample.hc$order]
  }
  if(cluster_taxa){
    taxon.hc <- .heatgg_hclust(m, distfun, hclust.method, "taxa")
    taxon_levels <- taxon.hc$labels[taxon.hc$order]
  }

  # Long format data for plotting
  d <- tidyr::pivot_longer(Dat$Tab, cols = -"taxon_id",
                           names_to = sample.id.var,
                           values_to = value.name)
  colnames(d)[colnames(d) == "taxon_id"] <- col.name
  for(v in variables(Dat)){
    d[[v]] <- Dat$Map[[v]][match(d[[sample.id.var]], Dat$Map$sample_id)]
  }
  d[[col.name]] <- factor(d[[col.name]], levels = taxon_levels)
  d[[sample.id.var]] <- factor(d[[sample.id.var]], levels = sample_levels)

  # Heatmap tiles
  p1 <- ggplot(d, aes(x = .data[[col.name]], y = .data[[sample.id.var]])) +
    geom_tile(aes(fill = .data[[value.name]]))
  if(!is.null(facet)){
    p1 <- p1 + facet_grid(facet, scales = facet.scales)
  }
  p1 <- p1 +
    scale_fill_gradientn(name = .heatgg_legend_title(value.name, trans),
                         colours = gradientn.colours, guide = guide,
                         transform = trans,
                         breaks = .heatgg_breaks(trans),
                         na.value = NA) +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    theme(panel.background = element_blank(),
          axis.title.y = element_blank(),
          axis.text.y = element_text(face = "bold", colour = "black",
                                     size = 7),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          legend.position = "right",
          legend.key.size = unit(0.02, units = "npc"))

  if(cluster == "none"){
    return(p1)
  }

  # Combine tiles, dendrogram(s) and legend
  legend <- cowplot::get_legend(p1)
  p1 <- p1 + theme(legend.position = "none",
                   plot.margin = unit(c(0, 0, 0, 0), "mm"))
  if(cluster_samples){
    sample.dd.plot <- .heatgg_dendrogram(sample.hc, side = "right")
  }
  if(cluster_taxa){
    p1 <- p1 + theme(axis.title.x = element_blank())
    taxon.dd.plot <- .heatgg_dendrogram(taxon.hc, side = "top")
  }

  if(cluster == "both"){
    p <- cowplot::plot_grid(taxon.dd.plot, NULL, p1, sample.dd.plot,
                            ncol = 2, align = "hv", axis = "tblr",
                            rel_widths = c(1 - row.width, row.width),
                            rel_heights = c(col.width, 1 - col.width))
  }else if(cluster == "samples"){
    p <- cowplot::plot_grid(p1, sample.dd.plot, ncol = 2, align = "h",
                            axis = "tb",
                            rel_widths = c(1 - row.width, row.width))
  }else{
    p <- cowplot::plot_grid(taxon.dd.plot, p1, ncol = 1, align = "v",
                            axis = "lr",
                            rel_heights = c(col.width, 1 - col.width))
  }
  cowplot::plot_grid(p, legend, ncol = 2, rel_widths = c(1, 0.3))
}

#### Internal ####

# Check that variables exist in the Map of a Dataset
.check_map_vars <- function(Dat, vars, arg_name){
  if(is.null(Dat$Map)){
    stop("ERROR: ", arg_name, " requires a Dataset with Map.", call. = FALSE)
  }
  missing <- setdiff(vars, variables(Dat))
  if(length(missing) > 0){
    stop("ERROR: variable(s) in ", arg_name, " not found in Map: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

# Legend title indicating the transformation
.heatgg_legend_title <- function(value.name, trans){
  trans_name <- if(is.character(trans)) trans else trans$name
  if(is.null(trans_name) || identical(trans_name, "identity")){
    return(value.name)
  }
  paste0(value.name, " (", trans_name, ")")
}

# Legend breaks. For log1p use 0 and powers of 10, which are roughly evenly
# spread in that scale; otherwise use the ggplot2 defaults.
.heatgg_breaks <- function(trans){
  trans_name <- if(is.character(trans)) trans else trans$name
  if(!identical(trans_name, "log1p")){
    return(ggplot2::waiver())
  }
  function(limits){
    top <- max(limits[2], 1, na.rm = TRUE)
    # 0 and 1 are too close in log1p scale; skip 1 when 10 is shown
    b <- if(top >= 10) c(0, 10^(1:floor(log10(top)))) else c(0, 1)
    b[b >= limits[1] & b <= limits[2]]
  }
}

# Column (right-hand side) variables of a facet_grid formula
.facet_col_vars <- function(facet){
  rhs <- if(length(facet) == 3) facet[[3]] else facet[[2]]
  setdiff(all.vars(rhs), ".")
}

# Hierarchical clustering of the rows of m
.heatgg_hclust <- function(m, distfun, method, what){
  if(nrow(m) < 2){
    stop("ERROR: at least two ", what, " are needed for clustering.",
         call. = FALSE)
  }
  if(identical(distfun, beta_diversity)){
    d <- beta_diversity(m, sample_dim = 1)
  }else{
    d <- distfun(m)
  }
  if(any(!is.finite(d))){
    stop("ERROR: the distances between ", what, " contain missing or ",
         "infinite values (e.g. Bray-Curtis between two ", what,
         " without counts). Remove them first, e.g. with clean().",
         call. = FALSE)
  }
  hclust(d, method = method)
}

# Dendrogram plot aligned with the heatmap tiles. Leaves are at positions
# 1..n, like the discrete axis of the tiles, and face the heatmap.
.heatgg_dendrogram <- function(hc, side = c("top", "right")){
  side <- match.arg(side)
  n <- length(hc$order)
  seg <- segment(dendro_data(as.dendrogram(hc)))
  leaf_limits <- c(0.5, n + 0.5)
  if(side == "top"){
    p <- ggplot(seg) +
      geom_segment(aes(x = .data$x, y = .data$y,
                       xend = .data$xend, yend = .data$yend)) +
      scale_x_continuous(limits = leaf_limits, expand = c(0, 0)) +
      scale_y_continuous(expand = c(0, 0))
  }else{
    p <- ggplot(seg) +
      geom_segment(aes(x = .data$y, y = .data$x,
                       xend = .data$yend, yend = .data$xend)) +
      scale_y_continuous(limits = leaf_limits, expand = c(0, 0)) +
      scale_x_continuous(expand = c(0, 0))
  }
  p + theme_void() + theme(plot.margin = unit(c(0, 0, 0, 0), "mm"))
}
