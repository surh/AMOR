#' Identify measurable taxa
#'
#' Identifies taxa above certain abundance and prevalence
#' thresholds, that can be quantitatively analyzed.
#'
#' Two methods are available:
#' \describe{
#' \item{"absolute"}{A taxon is measurable if it has at least
#' \code{min_reads_otu} reads in at least \code{min_samples_otu} samples.}
#' \item{"AbsProp"}{A taxon is measurable if it has at least
#' \code{min_reads_otu} reads in total, and is present (more than zero
#' reads) in at least a proportion \code{min_samples_otu} of the samples.}
#' }
#'
#' This is a utility that only returns a logical index; use
#' \code{\link{filter_dataset}} to obtain a Dataset with only the
#' measurable taxa. This function replaces \code{measurable_taxa}, which is
#' deprecated (see \code{\link{AMOR-deprecated}}).
#'
#' @param x A Dataset object (see \code{\link{create_dataset}}), a tibble
#' with a \code{taxon_id} column and one numeric column per sample, or a
#' count matrix with samples as columns and taxa as rows.
#' @param min_reads_otu Minimum number of reads. Per sample for method
#' "absolute", in total for method "AbsProp".
#' @param min_samples_otu Minimum number of samples (method "absolute") or
#' minimum proportion of samples, in [0, 1] (method "AbsProp").
#' @param method Either "absolute" (min absolute number of reads in min
#' number of sample) or "AbsProp" (absolute number if reads and proportion
#' of samples).
#' @param ... Other arguments passed to the default method.
#'
#' @details Implements abundance filters defined in Benson et al.(2010) &
#' Lundberg et al. (2012). It is recommended to threshold any Dataset before
#' any quantitative analysis.
#'
#' @return A logical vector, named by taxon when taxon names are available,
#' that shows which taxa pass the thresholds. It can be all \code{FALSE}.
#'
#' @author Sur Herrera Paredes
#'
#' @references
#' 1. Benson AK, Kelly S a, Legge R, Ma F, Low SJ, Kim J, et al. Individuality in gut microbiota
#' composition is a complex polygenic trait shaped by multiple environmental and host genetic
#' factors. Proc Natl Acad Sci U S A. 2010 Nov 2;107(44):18933–8. Available from:
#' \url{http://www.pubmedcentral.nih.gov/articlerender.fcgi?artid=2973891&tool=pmcentrez&rendertype=abstract}
#'
#' 2. Lundberg DS, Lebeis SL, Herrera Paredes S, Yourstone S, Gehring J, Malfatti S, et al.
#' Defining the core Arabidopsis thaliana root microbiome. Nature. Nature Publishing Group;
#' 2012 Aug 1;488(7409):86–90. Available from: \url{http://www.nature.com/doifinder/10.1038/nature11237}
#'
#' @seealso \code{\link{find_good_samples}}, \code{\link{filter_dataset}}
#' @export
#'
#' @examples
#' data(Rhizo)
#' data(Rhizo.map)
#' Dat <- create_dataset(Rhizo, Rhizo.map)
#'
#' # Taxa with at least 25 reads in at least 5 samples
#' measurable <- find_measurable_taxa(Dat, min_reads_otu = 25,
#'                                    min_samples_otu = 5)
#' sum(measurable)
#' head(names(measurable)[measurable])
#'
#' # Same result from the Tab tibble or a matrix
#' identical(measurable, find_measurable_taxa(Rhizo))
#' mat <- as.matrix(Rhizo[, -1])
#' rownames(mat) <- Rhizo$taxon_id
#' identical(measurable, find_measurable_taxa(mat))
#'
#' # Taxa with at least 100 reads in total, present in half of the samples
#' sum(find_measurable_taxa(Dat, min_reads_otu = 100, min_samples_otu = 0.5,
#'                          method = "AbsProp"))
find_measurable_taxa <- function(x, ...) UseMethod("find_measurable_taxa")

#' @rdname find_measurable_taxa
#' @export
find_measurable_taxa.default <- function(x, min_reads_otu = 25,
                                         min_samples_otu = 5,
                                         method = c("absolute", "AbsProp"),
                                         ...){
  method <- match.arg(method)
  for(arg in c("min_reads_otu", "min_samples_otu")){
    v <- get(arg)
    if(length(v) != 1 || !is.numeric(v) || is.na(v) || v < 0){
      stop("ERROR: ", arg, " must be a single non-negative number.",
           call. = TRUE)
    }
  }
  Tab <- .abundance_matrix(x)

  if(method == "absolute"){
    # Count samples where OTU is above threshold
    samples_per_otu <- rowSums(Tab >= min_reads_otu)
    index <- samples_per_otu >= min_samples_otu
  }else if(method == "AbsProp"){
    if(min_samples_otu > 1){
      stop("ERROR: Invalid proportion of samples. Must be in the range ",
           "[0,1]", call. = TRUE)
    }
    reads_per_otu <- rowSums(Tab)
    # Count samples in which OTU appears
    samples_per_otu <- rowSums(Tab > 0)
    # Convert proportion of samples to absolute number
    min_samples_otu <- min_samples_otu * ncol(Tab)
    index <- samples_per_otu >= min_samples_otu &
      reads_per_otu >= min_reads_otu
  }

  index
}

#' @rdname find_measurable_taxa
#' @export
find_measurable_taxa.Dataset <- function(x, min_reads_otu = 25,
                                         min_samples_otu = 5,
                                         method = c("absolute", "AbsProp"),
                                         ...){
  find_measurable_taxa.default(.tab_matrix(x$Tab),
                               min_reads_otu = min_reads_otu,
                               min_samples_otu = min_samples_otu,
                               method = method)
}
