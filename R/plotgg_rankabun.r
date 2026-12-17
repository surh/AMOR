#' Rank abundance plot
#'
#' Plots the abundance of taxa against their rank, with one line per sample
#' or per group of samples, optionally with Poisson confidence intervals.
#'
#' The Dataset method does the work. The default method takes an abundance
#' table (a tibble with a \code{taxon_id} column, or a matrix with taxa as
#' rows and samples as columns) and optional sample metadata (\code{Map}),
#' builds a Dataset with \code{\link{create_dataset}}, which checks that they
#' are consistent, and calls the Dataset method.
#'
#' \strong{Lines.} Without \code{groupby} there is one line per sample,
#' showing its abundances. With \code{groupby}, samples are grouped by that
#' Map variable and there is one line per group, showing \code{FUN} (the
#' mean by default) of the abundances of the samples in the group (see
#' \code{\link{collapse_matrix}}).
#'
#' \strong{Ranks.} All lines share one ranking of the taxa, shown on the
#' x-axis (1 is the most abundant). If \code{sortby} is given, taxa are
#' ranked by decreasing value in that group (or in that sample when there is
#' no \code{groupby}); otherwise by decreasing \code{FUN} over all samples.
#' Ties keep the Dataset order. The taxon names are kept in the plot data, in
#' the column \code{variable.name}.
#'
#' \strong{Poisson intervals.} With \code{poisson_ci = TRUE} each line shows
#' the mean abundance of its group, and a ribbon shows a confidence interval
#' for it, assuming that the total count of a taxon in a group follows a
#' Poisson distribution. For a group of \eqn{N} samples with total count
#' \eqn{x}, and \eqn{a = 1 -} \code{conf_level}, the interval is:
#' \describe{
#' \item{\code{"exact"}}{(default) the exact (Garwood) interval,
#' \eqn{[\chi^2_{a/2}(2x)/2, \chi^2_{1-a/2}(2x+2)/2] / N}, with lower bound
#' 0 when \eqn{x = 0}. The same as \code{\link[stats]{poisson.test}}.}
#' \item{\code{"normal"}}{the normal approximation
#' \eqn{(x \pm z_{1-a/2}\sqrt{x}) / N}, with the lower bound truncated at 0.
#' This is the interval of the old \code{plotgg_rankabun2} (which always used
#' 95\%).}
#' }
#' Intervals require counts (non-negative integers), and \code{FUN} must be
#' \code{mean}. IMPORTANT: there is no guarantee that the Poisson
#' distribution describes the data (counts are often overdispersed), so the
#' intervals are only descriptive and should not be used for inference.
#'
#' This function replaces \code{plotgg_rankabun2}, which still works but is
#' deprecated (see \code{\link{AMOR-deprecated}}).
#'
#' @param Tab An abundance table: either a tibble with a \code{taxon_id}
#' column and one numeric column per sample, or a numeric matrix with taxa
#' as rows and samples as columns, with row and column names.
#' @param Map Optional sample metadata: a tibble with a \code{sample_id}
#' column (see \code{\link{create_dataset}}). Needed for \code{groupby}.
#' @param Dat A Dataset object (see \code{\link{create_dataset}}).
#' @param groupby If not \code{NULL}, the name of a Map variable used to
#' group samples. There is one line per group.
#' @param sortby If not \code{NULL}, a group (a value of \code{groupby}) or,
#' without \code{groupby}, a sample ID. Taxa are ranked by their value in
#' it.
#' @param FUN Function used to summarize the abundances of the samples in
#' each group, and of all samples for the default ranking. It must take a
#' numeric vector and return a single value. Must be \code{mean} when
#' \code{poisson_ci = TRUE}.
#' @param poisson_ci Logical. Whether to add Poisson confidence intervals.
#' @param conf_level Confidence level of the intervals, between 0 and 1.
#' @param ci_method Interval method: "exact" (default) or "normal". See
#' Details.
#' @param alpha Transparency of the interval ribbons.
#' @param theme ggplot2 theme to add to the plot.
#' @param variable.name Name of the taxon column in the plot data.
#' @param value.name Name of the abundance column in the plot data, used as
#' the y-axis label.
#' @param ... Arguments passed to the Dataset method.
#'
#' @return A ggplot2 object. Its data has one row per taxon and line, with
#' columns \code{Rank}, \code{variable.name}, the group (named as
#' \code{groupby}, or \code{sample_id} without it), \code{value.name}, and
#' \code{lower} and \code{upper} when \code{poisson_ci = TRUE}.
#'
#' @seealso \code{\link{taxogram}}, \code{\link{collapse_matrix}},
#' \code{\link{create_dataset}}
#'
#' @author Sur Herrera Paredes
#'
#' @export
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#' Dat <- create_dataset(Rhizo, Rhizo.map)
#'
#' # One line per sample
#' plotgg_rankabun(Dat)
#'
#' # Mean per fraction, taxa ranked by their mean in soil
#' plotgg_rankabun(Dat, groupby = "fraction", sortby = "Soil")
#'
#' # With exact 95% Poisson intervals for the means
#' plotgg_rankabun(Dat, groupby = "fraction", sortby = "Soil",
#'                 poisson_ci = TRUE)
#'
#' # With 99% intervals from the normal approximation
#' plotgg_rankabun(Dat, groupby = "fraction", sortby = "E",
#'                 poisson_ci = TRUE, conf_level = 0.99,
#'                 ci_method = "normal")
#'
#' # Medians instead of means
#' plotgg_rankabun(Dat, groupby = "accession", FUN = median)
#'
#' # The default method takes the tables directly; Tab can be a tibble ...
#' plotgg_rankabun(Rhizo)
#' plotgg_rankabun(Rhizo, Rhizo.map, groupby = "fraction")
#'
#' # ... or a matrix with taxa as rows
#' mat <- as.matrix(Rhizo[, -1])
#' rownames(mat) <- Rhizo$taxon_id
#' plotgg_rankabun(mat)
#'
#' # The result is a ggplot2 object that can be modified, e.g. a log scale
#' # (log1p keeps zero abundances)
#' plotgg_rankabun(Dat, groupby = "fraction", poisson_ci = TRUE) +
#'   ggplot2::scale_y_continuous(transform = "log1p")
plotgg_rankabun <- function(...) UseMethod("plotgg_rankabun")

#' @rdname plotgg_rankabun
#' @method plotgg_rankabun default
#' @export
plotgg_rankabun.default <- function(Tab, Map = NULL, ...){
  if(is.matrix(Tab)){
    if(is.null(rownames(Tab)) || is.null(colnames(Tab))){
      stop("ERROR: a matrix Tab must have row (taxa) and column (samples) ",
           "names.", call. = TRUE)
    }
    Tab <- .matrix_to_tab(Tab)
  }
  Dat <- create_dataset(Tab = Tab, Map = Map)
  plotgg_rankabun.Dataset(Dat = Dat, ...)
}

#' @rdname plotgg_rankabun
#' @method plotgg_rankabun Dataset
#' @importFrom ggplot2 ggplot aes .data geom_line geom_ribbon labs
#' @importFrom tidyr pivot_longer
#' @importFrom stats qchisq qnorm
#' @export
plotgg_rankabun.Dataset <- function(Dat, groupby = NULL, sortby = NULL,
                                    FUN = mean, poisson_ci = FALSE,
                                    conf_level = 0.95,
                                    ci_method = c("exact", "normal"),
                                    alpha = 0.2, theme = theme_blackbox(),
                                    variable.name = "Taxon",
                                    value.name = "Abundance", ...){
  FUN <- match.fun(FUN)
  ci_method <- match.arg(ci_method)
  m <- .tab_matrix(Dat$Tab)

  # Groups of samples
  if(is.null(groupby)){
    grp_name <- "sample_id"
    groups <- factor(samples(Dat), levels = samples(Dat))
  }else{
    if(!is.character(groupby) || length(groupby) != 1){
      stop("ERROR: groupby must be the name of one Map variable.",
           call. = FALSE)
    }
    .check_map_vars(Dat, groupby, "groupby")
    grp_name <- groupby
    groups <- Dat$Map[[groupby]]
    if(any(is.na(groups))){
      stop("ERROR: Map variable '", groupby, "' has missing values.",
           call. = FALSE)
    }
    groups <- droplevels(factor(groups))
  }
  if(!is.null(sortby)){
    if(length(sortby) != 1 || !(as.character(sortby) %in% levels(groups))){
      stop("ERROR: sortby must be one of the ",
           if(is.null(groupby)) "sample IDs" else
             paste0("values of '", groupby, "'"),
           ": ", .format_ids(levels(groups)), call. = FALSE)
    }
  }

  # Check names of plot data columns
  plot_cols <- c("Rank", variable.name, grp_name, value.name)
  if(poisson_ci){
    plot_cols <- c(plot_cols, "lower", "upper")
  }
  if(anyDuplicated(plot_cols)){
    stop("ERROR: variable.name and value.name must be different from each ",
         "other and from: ", paste(setdiff(plot_cols, c(variable.name,
                                                        value.name)),
                                   collapse = ", "), call. = FALSE)
  }

  # Values of each line
  if(poisson_ci){
    if(!identical(FUN, mean)){
      stop("ERROR: Poisson intervals are for the mean; FUN must be mean ",
           "when poisson_ci = TRUE.", call. = FALSE)
    }
    if(!is.numeric(conf_level) || length(conf_level) != 1 ||
       is.na(conf_level) || conf_level <= 0 || conf_level >= 1){
      stop("ERROR: conf_level must be a single number between 0 and 1.",
           call. = FALSE)
    }
    if(any(is.na(m)) || any(m < 0) || any(m != round(m))){
      stop("ERROR: Poisson intervals require counts (non-negative ",
           "integers).", call. = FALSE)
    }
    totals <- collapse_matrix(m, groups = groups, dim = 2, FUN = sum)
    N <- as.vector(table(groups)[colnames(totals)])
    N <- matrix(N, nrow = nrow(totals), ncol = ncol(totals), byrow = TRUE)
    a <- 1 - conf_level
    if(ci_method == "exact"){
      lower <- ifelse(totals == 0, 0, qchisq(a / 2, 2 * totals) / 2)
      upper <- qchisq(1 - a / 2, 2 * (totals + 1)) / 2
    }else{
      z <- qnorm(1 - a / 2)
      lower <- pmax(totals - z * sqrt(totals), 0)
      upper <- totals + z * sqrt(totals)
    }
    values <- totals / N
    lower <- lower / N
    upper <- upper / N
  }else{
    values <- collapse_matrix(m, groups = groups, dim = 2, FUN = FUN)
  }

  # Ranks: by the sortby line, or by FUN over all samples
  if(is.null(sortby)){
    score <- apply(m, 1, FUN)
  }else{
    score <- values[, as.character(sortby)]
  }
  ranking <- order(score, decreasing = TRUE)
  taxon_order <- rownames(m)[ranking]

  # Long format: one row per taxon and line
  .long <- function(x, name){
    x <- tibble::as_tibble(x[ranking, , drop = FALSE])
    pivot_longer(x, cols = tidyr::everything(), names_to = grp_name,
                 values_to = name)
  }
  dat <- .long(values, value.name)
  ngroups <- ncol(values)
  dat <- tibble::tibble(Rank = rep(seq_along(ranking), each = ngroups),
                        taxon = factor(rep(taxon_order, each = ngroups),
                                       levels = taxon_order),
                        dat)
  colnames(dat)[2] <- variable.name
  dat[[grp_name]] <- factor(dat[[grp_name]], levels = levels(groups))
  if(poisson_ci){
    dat$lower <- .long(lower, "lower")$lower
    dat$upper <- .long(upper, "upper")$upper
  }

  # Plot
  mapping <- aes(x = .data$Rank, y = .data[[value.name]],
                 group = .data[[grp_name]])
  if(!is.null(groupby)){
    mapping$colour <- aes(colour = .data[[grp_name]])$colour
    mapping$fill <- aes(fill = .data[[grp_name]])$fill
  }
  p1 <- ggplot(dat, mapping)
  if(poisson_ci){
    p1 <- p1 + geom_ribbon(aes(ymin = .data$lower, ymax = .data$upper),
                           alpha = alpha, colour = NA)
  }
  p1 <- p1 + geom_line() +
    labs(x = "Rank", y = value.name) +
    theme

  p1
}
