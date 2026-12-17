#' Example rhizosphere abundance table
#'
#' OTU counts for 129 bacterial OTUs in 69 samples of soil, rhizosphere and
#' root endophytic compartment of \emph{Arabidopsis thaliana} grown in two
#' natural soils. Use it together with \code{\link{Rhizo.map}} and
#' \code{\link{Rhizo.tax}} to build a Dataset with
#' \code{\link{create_dataset}}.
#'
#' @format A tibble with 129 rows (taxa) and 70 columns:
#' \describe{
#' \item{taxon_id}{Character. OTU ID.}
#' \item{D1, D2, ...}{Numeric. One column of counts per sample, named by
#' sample ID. They match \code{Rhizo.map$sample_id}.}
#' }
#'
#' @seealso \code{\link{Rhizo.map}}, \code{\link{Rhizo.tax}},
#' \code{\link{create_dataset}}
#'
#' @examples
#' data(Rhizo)
#' Rhizo
"Rhizo"

#' Example rhizosphere sample metadata
#'
#' Metadata for the 69 samples in \code{\link{Rhizo}}.
#'
#' @format A tibble with 69 rows (samples) and 5 columns:
#' \describe{
#' \item{sample_id}{Character. Sample ID, matching the sample columns of
#' \code{Rhizo}.}
#' \item{soil}{Factor. Soil type (\code{C21}, \code{M21}).}
#' \item{accession}{Factor. Plant accession (\code{Col}, \code{Ler}), or
#' \code{Soil} for unplanted soil.}
#' \item{fraction}{Factor. Sample fraction: \code{Soil}, \code{R}
#' (rhizosphere) or \code{E} (endophytic compartment).}
#' \item{plate}{Factor. Sequencing plate.}
#' }
#'
#' @seealso \code{\link{Rhizo}}, \code{\link{Rhizo.tax}},
#' \code{\link{create_dataset}}
#'
#' @examples
#' data(Rhizo.map)
#' Rhizo.map
"Rhizo.map"

#' Example rhizosphere taxonomy
#'
#' Taxonomic annotation for the 129 OTUs in \code{\link{Rhizo}}.
#'
#' @format A tibble with 129 rows (taxa) and 2 columns:
#' \describe{
#' \item{taxon_id}{Character. OTU ID, matching \code{Rhizo$taxon_id}.}
#' \item{Taxonomy}{Character. Taxonomy string in the RDP classifier
#' format (levels separated by \code{;}).}
#' }
#'
#' @seealso \code{\link{Rhizo}}, \code{\link{Rhizo.map}},
#' \code{\link{create_dataset}}, \code{\link{get_tax_level}}
#'
#' @examples
#' data(Rhizo.tax)
#' Rhizo.tax
"Rhizo.tax"
