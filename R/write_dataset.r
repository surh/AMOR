#' Write a Dataset to files
#'
#' Writes the abundance table of a Dataset, and optionally its taxonomy and
#' sample metadata, to text files that can be used by QIIME 2, QIIME, mothur
#' or other software, and read back with \code{\link{read_dataset}}.
#'
#' Numbers are written in full (no scientific notation for whole numbers)
#' and missing values as "NA". Values cannot contain the separator (tab, or
#' comma for "csv", unless the value is quoted for "csv") or line breaks.
#' Factors are written as text, so they are read back as character.
#'
#' @section Formats:
#' \describe{
#' \item{\code{"qiime"} (default)}{Tab-separated table starting with the
#' line "# Constructed from biom file" and a header line starting with
#' "#OTU ID", the text format of BIOM tables. With \code{taxonomy = TRUE}
#' a final "taxonomy" column is added (QIIME 1 style).
#'
#' To import it into QIIME 2, convert it to BIOM first, e.g.:
#' \preformatted{
#' biom convert -i table.tsv -o table.biom --to-hdf5
#' qiime tools import --input-path table.biom \
#'   --type 'FeatureTable[Frequency]' --output-path table.qza
#' qiime tools import --input-path taxonomy.tsv \
#'   --type 'FeatureData[Taxonomy]' --output-path taxonomy.qza
#' }
#' The \code{tax_file} is written as a QIIME 2 \code{taxonomy.tsv}
#' (\code{Feature ID}, \code{Taxon} and the other Tax columns), and the
#' \code{map_file} as a QIIME 2 metadata file (first column
#' \code{sample-id}).}
#' \item{\code{"tsv"}, \code{"csv"}}{Plain tab- or comma-separated table
#' with a \code{taxon_id} column and one column per sample (plus
#' \code{Taxonomy} with \code{taxonomy = TRUE}). \code{tax_file} and
#' \code{map_file} are written as they are in the Dataset.}
#' \item{\code{"mothur"}}{A mothur \code{.shared} file, with one row per
#' sample and columns \code{label}, \code{Group}, \code{numOtus} and one per
#' taxon. \code{tax_file} is written as a \code{.cons.taxonomy} file
#' (\code{OTU}, \code{Size} = total counts, \code{Taxonomy} ending in ";");
#' other Tax columns are not written. \code{map_file} is written as it is in
#' the Dataset.}
#' }
#'
#' @param x A Dataset object (see \code{\link{create_dataset}}). An
#' abundance table (a tibble with a \code{taxon_id} column, or a matrix with
#' taxa as rows and samples as columns) is also accepted, and converted with
#' \code{create_dataset}.
#' @param file Path of the abundance table file to write.
#' @param format "qiime" (default), "tsv", "csv" or "mothur". See the
#' Formats section.
#' @param taxonomy Logical. For "qiime", "tsv" and "csv", whether to add
#' the \code{Taxonomy} column of \code{Tax} to the abundance table.
#' @param tax_file Optional path of a file to write \code{Tax} to.
#' @param map_file Optional path of a file to write \code{Map} to.
#' @param label For "mothur", the value of the \code{label} column.
#'
#' @return The path of the abundance table file, invisibly.
#'
#' @seealso \code{\link{read_dataset}}, \code{\link{create_dataset}}
#'
#' @author Sur Herrera Paredes
#'
#' @export
#'
#' @examples
#' \dontrun{
#' data(Rhizo)
#' data(Rhizo.map)
#' data(Rhizo.tax)
#' Dat <- create_dataset(Rhizo, Rhizo.map, Rhizo.tax)
#'
#' # For QIIME 2: table, taxonomy.tsv and metadata
#' write_dataset(Dat, "table.tsv", tax_file = "taxonomy.tsv",
#'               map_file = "metadata.tsv")
#'
#' # QIIME 1 style, with the taxonomy as a column
#' write_dataset(Dat, "otu_table.txt", taxonomy = TRUE)
#'
#' # Plain csv files
#' write_dataset(Dat, "counts.csv", format = "csv",
#'               tax_file = "taxonomy.csv", map_file = "samples.csv")
#'
#' # mothur
#' write_dataset(Dat, "rhizo.shared", format = "mothur",
#'               tax_file = "rhizo.cons.taxonomy")
#'
#' # Round trip
#' files <- c(tempfile(), tempfile(), tempfile())
#' write_dataset(Dat, files[1], tax_file = files[2], map_file = files[3])
#' Dat2 <- read_dataset(files[1], tax_file = files[2], map_file = files[3])
#' }
write_dataset <- function(x, file, format = c("qiime", "tsv", "csv",
                                              "mothur"),
                          taxonomy = FALSE, tax_file = NULL, map_file = NULL,
                          label = "userLabel"){
  format <- match.arg(format)
  if(!inherits(x, "Dataset")){
    if(is.matrix(x)){
      if(is.null(rownames(x)) || is.null(colnames(x))){
        stop("ERROR: a matrix x must have row (taxa) and column (samples) ",
             "names.", call. = FALSE)
      }
      x <- .matrix_to_tab(x)
    }
    x <- create_dataset(Tab = x)
  }
  if(!is.logical(taxonomy) || length(taxonomy) != 1 || is.na(taxonomy)){
    stop("ERROR: taxonomy must be TRUE or FALSE.", call. = FALSE)
  }
  if(taxonomy && format == "mothur"){
    stop("ERROR: mothur shared files have no taxonomy column; use ",
         "tax_file.", call. = FALSE)
  }
  needs_taxonomy <- taxonomy ||
    (!is.null(tax_file) && format %in% c("qiime", "mothur"))
  if(needs_taxonomy && !("Taxonomy" %in% colnames(x$Tax))){
    stop("ERROR: the Dataset has no Tax with a Taxonomy column.",
         call. = FALSE)
  }
  if(!is.null(tax_file) && is.null(x$Tax)){
    stop("ERROR: tax_file given, but the Dataset has no Tax.", call. = FALSE)
  }
  if(!is.null(map_file) && is.null(x$Map)){
    stop("ERROR: map_file given, but the Dataset has no Map.", call. = FALSE)
  }
  sep <- if(format == "csv") "," else "\t"

  # Abundance table
  if(format == "mothur"){
    m <- .tab_matrix(x$Tab)
    df <- tibble::tibble(label = label, Group = colnames(m),
                         numOtus = nrow(m))
    df <- cbind(df, t(m))
    .write_text_table(df, file, sep)
  }else{
    df <- x$Tab
    if(taxonomy){
      df$Taxonomy <- x$Tax$Taxonomy
    }
    if(format == "qiime"){
      colnames(df)[1] <- "#OTU ID"
      if(taxonomy){
        colnames(df)[ncol(df)] <- "taxonomy"
      }
      .write_text_table(df, file, sep,
                        first_lines = "# Constructed from biom file")
    }else{
      .write_text_table(df, file, sep)
    }
  }

  # Taxonomy
  if(!is.null(tax_file)){
    Tax <- x$Tax
    if(format == "qiime"){
      Tax <- Tax[, c("taxon_id", "Taxonomy",
                     setdiff(colnames(Tax), c("taxon_id", "Taxonomy")))]
      colnames(Tax)[1:2] <- c("Feature ID", "Taxon")
    }else if(format == "mothur"){
      Tax <- tibble::tibble(OTU = Tax$taxon_id,
                            Size = rowSums(.tab_matrix(x$Tab)),
                            Taxonomy = ifelse(is.na(Tax$Taxonomy), NA,
                                              paste0(Tax$Taxonomy, ";")))
    }
    .write_text_table(Tax, tax_file, sep = if(format == "csv") "," else "\t")
  }

  # Metadata
  if(!is.null(map_file)){
    Map <- x$Map
    if(format == "qiime"){
      colnames(Map)[1] <- "sample-id"
    }
    .write_text_table(Map, map_file, sep = if(format == "csv") "," else "\t")
  }

  invisible(file)
}

#### Internal helpers for writing ####

# Text representation of a column: whole numbers without scientific
# notation, other numbers with enough digits to be read back exactly
.format_column <- function(v){
  if(is.factor(v)){
    v <- as.character(v)
  }
  if(is.numeric(v)){
    out <- as.character(v)
    whole <- !is.na(v) & is.finite(v) & v == round(v) & abs(v) < 1e15
    out[whole] <- sprintf("%.0f", v[whole])
    other <- !is.na(v) & !whole
    out[other] <- vapply(v[other], function(z){
      s <- format(z, digits = 15)
      if(as.numeric(s) != z) s <- format(z, digits = 17)
      s
    }, character(1))
  }else{
    out <- as.character(v)
  }
  out[is.na(v)] <- "NA"
  out
}

# Write a data frame as a delimited text file with a header. For csv,
# values containing commas or quotes are quoted.
.write_text_table <- function(df, file, sep, first_lines = NULL){
  cols <- lapply(df, .format_column)
  header <- colnames(df)
  check <- function(v){
    bad <- grepl("[\r\n]", v) | (sep == "\t" & grepl("\t", v, fixed = TRUE))
    if(any(bad)){
      stop("ERROR: some values contain ",
           if(sep == "\t") "tabs or " else "", "line breaks and cannot be ",
           "written: ", .format_ids(unique(v[bad])), call. = FALSE)
    }
    if(sep == ","){
      q <- grepl("[,\"]", v)
      v[q] <- paste0("\"", gsub("\"", "\"\"", v[q]), "\"")
    }
    v
  }
  cols <- lapply(cols, check)
  header <- check(header)
  body <- if(nrow(df) > 0) do.call(paste, c(unname(cols), sep = sep)) else NULL
  writeLines(c(first_lines, paste(header, collapse = sep), body), file)
  invisible(file)
}
