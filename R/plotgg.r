#' Make ggplot2 plot
#'
#' Generic function to plot AMOR objects with ggplot2. Call
#' \code{plotgg(x, ...)} on an object, and the method for its class is used.
#' See the help page of each method for its arguments.
#'
#' @section Methods:
#' \describe{
#' \item{\code{\link{plotgg.Dataset}}}{One value per sample, the abundance
#' of a taxon or a numeric metadata variable, as a box or violin plot with
#' points, grouped and coloured by metadata. For Dataset objects from
#' \code{\link{create_dataset}}; an abundance table plus its metadata are
#' also accepted (default method).}
#' \item{\code{\link{plotgg.PCA}}}{Samples (and optionally taxa loadings,
#' as a biplot) in two components of a principal component analysis, as
#' returned by \code{\link{PCA}}.}
#' \item{\code{\link{plotgg.PCO}}}{Samples in two axes of a principal
#' coordinates analysis, as returned by \code{\link{PCO}}.}
#' \item{\code{\link{plotgg.site.diversity}}}{Diversity as a function of the
#' number of sites (samples), as returned by \code{\link{site_diversity}}
#' and \code{\link{compare_site_diversity}}.}
#' }
#'
#' @param x An object of a class with a \code{plotgg} method (see Methods).
#' @param ... Arguments passed to the method.
#'
#' @return A ggplot2 object.
#'
#' @author Sur Herrera Paredes
#'
#' @seealso \code{\link{plotgg.Dataset}}, \code{\link{plotgg.PCA}}, \code{\link{plotgg.PCO}},
#' \code{\link{plotgg.site.diversity}}, \code{\link{heatgg}}
#' @importFrom ggplot2 geom_point xlab ylab element_rect
#' @export
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#' Dat <- create_dataset(Rhizo, Rhizo.map)
#' plotgg(Dat, taxon = "OTU_14834", x_var = "fraction")
#' plotgg(PCA(Dat), col = "fraction")
#' plotgg(PCO(Dat, distfun = beta_diversity), col = "fraction")
plotgg <- function(x, ...) UseMethod("plotgg")

#### Internal helpers for ordination plots (PCA, PCO) ####

# Data for plotting sample coordinates: a tibble with sample_id, the
# coordinates and the Map variables. Checks the components and the
# variables used as aesthetics.
.ordination_data <- function(coords, components, Map, aesthetics, what){
  if(length(components) != 2 || !all(components %in% colnames(coords))){
    stop("ERROR: components must be two of: ",
         .format_ids(colnames(coords), n = 10), ".", call. = FALSE)
  }
  vars <- unlist(aesthetics)
  if(length(vars) > 0){
    if(is.null(Map)){
      stop("ERROR: shape, col and fill need sample metadata, but the ", what,
           " object has no Map. Run ", what, " on a Dataset with Map.",
           call. = FALSE)
    }
    missing <- setdiff(vars, colnames(Map))
    if(length(missing) > 0){
      stop("ERROR: variable(s) not found in Map: ",
           paste(missing, collapse = ", "), call. = FALSE)
    }
  }

  d <- tibble::as_tibble(as.data.frame(coords), rownames = "sample_id")
  if(!is.null(Map)){
    ii <- match(d$sample_id, Map$sample_id)
    for(v in setdiff(colnames(Map), c("sample_id", colnames(d)))){
      d[[v]] <- Map[[v]][ii]
    }
  }
  d
}

# Add sample points, axis titles with % variance and theme to an ordination
# plot
.ordination_plot <- function(p, vartab, components, point_size, aesthetics){
  mapping <- aes()
  if(!is.null(aesthetics$shape)){
    mapping$shape <- aes(shape = .data[[aesthetics$shape]])$shape
  }
  if(!is.null(aesthetics$col)){
    mapping$colour <- aes(colour = .data[[aesthetics$col]])$colour
  }
  if(!is.null(aesthetics$fill)){
    mapping$fill <- aes(fill = .data[[aesthetics$fill]])$fill
  }
  var <- round(vartab$Var.explained[match(components, vartab$Component)], 2)

  p + geom_point(mapping = mapping, size = point_size) +
    xlab(paste0(components[1], " (", var[1], "%)")) +
    ylab(paste0(components[2], " (", var[2], "%)")) +
    theme(axis.text = element_text(color = "black"),
          axis.title = element_text(face = "bold"),
          panel.background = element_rect(color = "black", linewidth = 3,
                                          fill = NA),
          panel.grid = element_blank(),
          legend.key = element_blank())
}
