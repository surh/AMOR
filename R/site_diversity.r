#' Diversity across sites
#'
#' Calculates a diversity measure as a function of the number of sites
#' (samples) pooled together, and uses random permutations of the order of
#' the samples to estimate its mean and standard deviation. With the default
#' \code{divfun}, this gives a species (taxon) accumulation curve.
#'
#' For each of \code{nperm} permutations, samples are put in a random order,
#' and \code{divfun} is applied to the first sample, the first two samples,
#' and so on until all samples are included. The result has the mean and
#' standard deviation, over permutations, of the diversity of each number of
#' sites. The result is random: set a seed with \code{\link{set.seed}} to
#' make it reproducible (the same seed gives the same result as in previous
#' versions of AMOR).
#'
#' \code{divfun} receives a numeric matrix with taxa as rows and the pooled
#' samples as columns (always a matrix, even with one sample), and must
#' return a single number. See \code{\link{total_richness}} (the default)
#' for an example.
#'
#' The Dataset method does the work. The default method takes an abundance
#' table (a tibble with a \code{taxon_id} column, or a matrix with taxa as
#' rows and samples as columns) and optional sample metadata, builds a
#' Dataset with \code{\link{create_dataset}}, and calls the Dataset method.
#'
#' @param Dat A Dataset object (see \code{\link{create_dataset}}).
#' @param Tab An abundance table: either a tibble with a \code{taxon_id}
#' column and one numeric column per sample, or a numeric matrix with taxa
#' as rows and samples as columns, with row and column names.
#' @param Map Sample metadata: a tibble with a \code{sample_id} column (see
#' \code{\link{create_dataset}}). Optional for \code{site_diversity}
#' (needed for \code{factor}), required for \code{compare_site_diversity}.
#' @param factor Name of the Map variable used to select samples. If
#' \code{NULL} (default), all samples are used.
#' @param group Value of \code{factor} whose samples are used. Required if
#' \code{factor} is given.
#' @param divfun Function that returns a diversity estimate given a matrix
#' of samples (see Details). Defaults to \code{\link{total_richness}}.
#' @param nperm Number of permutations to perform.
#' @param ... Arguments passed to the Dataset method.
#'
#' @return A tibble of class \code{site.diversity}, with one row per number
#' of sites and the following columns:
#' \describe{
#'   \item{mean}{Mean diversity over all permutations.}
#'   \item{sd}{Standard deviation of the diversity over permutations.}
#'   \item{nsites}{Number of sites (i.e. samples).}
#'   \item{group}{The value of \code{group}, or "all".}
#' }
#' It can be plotted with \code{\link{plotgg.site.diversity}}.
#'
#' @seealso \code{\link{compare_site_diversity}},
#' \code{\link{total_richness}}, \code{\link{plotgg.site.diversity}}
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
#' # Taxon accumulation in the soil samples and in all samples
#' set.seed(76)
#' soil.sitediv <- site_diversity(Dat, factor = "accession", group = "Soil")
#' soil.sitediv
#' plotgg(soil.sitediv)
#'
#' all.sitediv <- site_diversity(Dat, nperm = 50)
#' plotgg(all.sitediv, p = c(0.05, 0.95))
#'
#' # Any function that takes a matrix of samples and returns one number
#' # can be used, e.g. the Shannon diversity of the pooled samples
#' shannon <- function(x){
#'   p <- rowSums(x) / sum(x)
#'   p <- p[p > 0]
#'   -sum(p * log(p))
#' }
#' col.shannon <- site_diversity(Dat, factor = "accession", group = "Col",
#'                               divfun = shannon)
#' plotgg(col.shannon)
#'
#' # The default method takes the tables directly; Tab can be a tibble or a
#' # matrix
#' site_diversity(Rhizo, Map = Rhizo.map, factor = "fraction", group = "E")
site_diversity <- function(...) UseMethod("site_diversity")

#' @rdname site_diversity
#' @method site_diversity default
#' @export
site_diversity.default <- function(Tab, Map = NULL, ...){
  Dat <- .tab_to_dataset(Tab, Map)
  site_diversity.Dataset(Dat, ...)
}

#' @rdname site_diversity
#' @method site_diversity Dataset
#' @importFrom stats sd
#' @export
site_diversity.Dataset <- function(Dat, factor = NULL, group = NULL,
                                   divfun = total_richness, nperm = 20, ...){
  res <- .site_diversity(Dat, factor = factor, group = group,
                         divfun = divfun, nperm = nperm)
  class(res) <- c("site.diversity", class(res))
  res
}

#' Compare diversity across sites and groups of samples
#'
#' Runs \code{\link{site_diversity}} for each group of samples defined by a
#' Map variable, to compare how diversity accumulates with the number of
#' sites (samples) in each group.
#'
#' Groups are the levels of \code{factor} if it is a factor (unused levels
#' are dropped), or its sorted unique values otherwise. Samples with a
#' missing value are not used.
#'
#' The Dataset method does the work. The default method takes an abundance
#' table (a tibble with a \code{taxon_id} column, or a matrix with taxa as
#' rows and samples as columns) and its required sample metadata, builds a
#' Dataset with \code{\link{create_dataset}}, and calls the Dataset method.
#'
#' @inheritParams site_diversity
#' @param factor Name of the Map variable used to group samples.
#'
#' @return A tibble of class \code{site.diversity}, like the one returned by
#' \code{\link{site_diversity}}, with the rows of all groups. Its
#' \code{group} column is a factor with the groups as levels.
#'
#' @seealso \code{\link{site_diversity}}, \code{\link{total_richness}},
#' \code{\link{plotgg.site.diversity}}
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
#' set.seed(76)
#' sitediv.accession <- compare_site_diversity(Dat, factor = "accession",
#'                                             nperm = 20)
#' sitediv.accession
#' plotgg(sitediv.accession)
#'
#' # 90% intervals, other colours
#' plotgg(sitediv.accession, p = c(0.05, 0.95), alpha = 0.3) +
#'   ggplot2::scale_colour_brewer(palette = "Set2") +
#'   ggplot2::scale_fill_brewer(palette = "Set2")
#'
#' # Only the means
#' plotgg(compare_site_diversity(Dat, factor = "fraction"), confints = FALSE)
#'
#' # The default method takes the tables directly
#' compare_site_diversity(Rhizo, Map = Rhizo.map, factor = "fraction")
compare_site_diversity <- function(...) UseMethod("compare_site_diversity")

#' @rdname compare_site_diversity
#' @method compare_site_diversity default
#' @export
compare_site_diversity.default <- function(Tab, Map, ...){
  if(missing(Map) || is.null(Map)){
    stop("ERROR: compare_site_diversity needs the sample metadata (Map) ",
         "to group samples.", call. = FALSE)
  }
  Dat <- .tab_to_dataset(Tab, Map)
  compare_site_diversity.Dataset(Dat, ...)
}

#' @rdname compare_site_diversity
#' @method compare_site_diversity Dataset
#' @export
compare_site_diversity.Dataset <- function(Dat, factor,
                                           divfun = total_richness,
                                           nperm = 20, ...){
  if(missing(factor) || !is.character(factor) || length(factor) != 1){
    stop("ERROR: factor must be the name of one Map variable.",
         call. = FALSE)
  }
  .check_map_vars(Dat, factor, "factor")
  v <- Dat$Map[[factor]]
  if(any(is.na(v))){
    message("Skipping ", sum(is.na(v)), " sample(s) with missing ", factor,
            ".")
  }
  groups <- if(is.factor(v)) levels(droplevels(v)) else
    sort(unique(as.character(v[!is.na(v)])))

  res <- lapply(groups, function(g){
    .site_diversity(Dat, factor = factor, group = g, divfun = divfun,
                    nperm = nperm)
  })
  res <- do.call(rbind, res)
  res$group <- factor(res$group, levels = groups)
  class(res) <- c("site.diversity", class(res))
  res
}

#' Plot diversity across sites
#'
#' Method of \code{\link{plotgg}} for the results of
#' \code{\link{site_diversity}} and \code{\link{compare_site_diversity}}.
#' It plots the mean diversity as a function of the number of sites, with
#' one line per group, and optionally an interval around it.
#'
#' The interval goes from \code{mean + qnorm(p[1]) * sd} to
#' \code{mean + qnorm(p[2]) * sd}, i.e. it assumes that the diversity over
#' permutations is approximately normal. The default \code{p} gives a 95\%
#' interval. Because of this approximation, the interval can go beyond the
#' possible values (e.g. above the total richness of the group); use it as
#' a description of the variation between permutations.
#'
#' @param x A \code{site.diversity} object.
#' @param p Vector of two increasing probabilities, the lower and upper
#' quantiles of the interval.
#' @param alpha Transparency of the interval ribbons.
#' @param theme ggplot2 theme to add to the plot.
#' @param confints Logical. Whether to plot the intervals.
#' @param ... Ignored.
#'
#' @return A ggplot2 object. When \code{confints = TRUE}, its data has
#' \code{lower} and \code{upper} columns with the interval.
#'
#' @author Sur Herrera Paredes
#'
#' @importFrom ggplot2 ggplot aes .data geom_line geom_ribbon labs
#' @importFrom stats qnorm
#' @export
#'
#' @seealso \code{\link{site_diversity}}, \code{\link{compare_site_diversity}},
#' \code{\link{plotgg}}
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#' Dat <- create_dataset(Rhizo, Rhizo.map)
#' set.seed(76)
#' sitediv.accession <- compare_site_diversity(Dat, factor = "accession")
#'
#' # 95% (default) and 50% intervals
#' plotgg(sitediv.accession)
#' plotgg(sitediv.accession, p = c(0.25, 0.75))
#'
#' # Only the means
#' plotgg(sitediv.accession, confints = FALSE)
plotgg.site.diversity <- function(x, p = c(0.025, 0.975),
                                  alpha = 0.2, theme = theme_blackbox(),
                                  confints = TRUE, ...){
  needed <- c("mean", "sd", "nsites", "group")
  if(!all(needed %in% colnames(x))){
    stop("ERROR: x must have columns ", paste(needed, collapse = ", "),
         ", as returned by site_diversity.", call. = FALSE)
  }
  if(!is.numeric(p) || length(p) != 2 || any(is.na(p)) || any(p <= 0) ||
     any(p >= 1) || p[1] >= p[2]){
    stop("ERROR: p must be two increasing probabilities between 0 and 1.",
         call. = FALSE)
  }

  dat <- tibble::as_tibble(unclass(x))
  if(confints){
    dat$lower <- dat$mean + qnorm(p[1]) * dat$sd
    dat$upper <- dat$mean + qnorm(p[2]) * dat$sd
  }

  p1 <- ggplot(dat, aes(x = .data$nsites, y = .data$mean,
                        colour = .data$group, fill = .data$group,
                        group = .data$group))
  if(confints){
    p1 <- p1 + geom_ribbon(aes(ymin = .data$lower, ymax = .data$upper),
                           alpha = alpha, colour = NA)
  }
  p1 + geom_line() +
    labs(x = "Number of sites", y = "Diversity", colour = "group",
         fill = "group") +
    theme
}

#### Internal ####

# site_diversity without the class, so that results can be bound
.site_diversity <- function(Dat, factor, group, divfun, nperm){
  divfun <- match.fun(divfun)
  if(!is.numeric(nperm) || length(nperm) != 1 || is.na(nperm) ||
     nperm < 1 || nperm != round(nperm)){
    stop("ERROR: nperm must be a single positive integer.", call. = FALSE)
  }
  if(is.null(factor) != is.null(group)){
    stop("ERROR: pass both factor and group, or neither (to use all ",
         "samples).", call. = FALSE)
  }

  if(is.null(factor)){
    keep <- samples(Dat)
    group <- "all"
  }else{
    if(!is.character(factor) || length(factor) != 1){
      stop("ERROR: factor must be the name of one Map variable.",
           call. = FALSE)
    }
    .check_map_vars(Dat, factor, "factor")
    if(length(group) != 1){
      stop("ERROR: group must be a single value of ", factor, ".",
           call. = FALSE)
    }
    v <- as.character(Dat$Map[[factor]])
    keep <- Dat$Map$sample_id[v %in% as.character(group)]
    if(length(keep) == 0){
      stop("ERROR: no samples with ", factor, " = '", group, "'. Values ",
           "of ", factor, ": ", .format_ids(unique(v)), call. = FALSE)
    }
  }

  m <- .tab_matrix(Dat$Tab)[, keep, drop = FALSE]
  n <- length(keep)
  Perms <- matrix(NA_real_, nrow = nperm, ncol = n)
  for(i in seq_len(nperm)){
    permutation <- sample(keep)
    for(j in seq_len(n)){
      S <- divfun(m[, permutation[seq_len(j)], drop = FALSE])
      if(!is.numeric(S) || length(S) != 1){
        stop("ERROR: divfun must return a single number.", call. = FALSE)
      }
      Perms[i, j] <- S
    }
  }

  tibble::tibble(mean = colMeans(Perms),
                 sd = apply(Perms, 2, sd),
                 nsites = seq_len(n),
                 group = as.character(group))
}
