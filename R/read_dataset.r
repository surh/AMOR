#' Read a Dataset from files
#'
#' Reads an abundance table, produced by QIIME, QIIME 2, mothur, DADA2 or
#' other software, and optionally its taxonomy and sample metadata, into a
#' Dataset object (see \code{\link{create_dataset}}).
#'
#' All IDs are read as character, so IDs like "001" are kept as they are.
#' Abundances are read as numbers (doubles). Other columns are converted to
#' numbers (doubles) or logicals when possible, with "NA" and empty values
#' read as missing; values that would change when converted, like the codes
#' "01" or "7.10", keep their columns as character.
#'
#' @section Formats:
#' \describe{
#' \item{\code{"qiime"} (default)}{Tab-separated OTU or feature table, as
#' written by QIIME 1 or by \code{biom convert --to-tsv}. It may start with
#' comment lines (e.g. "# Constructed from biom file" or "# QIIME v1.3.0 OTU
#' table"); the header line starts with "#OTU ID", and then there is one row
#' per taxon and one column per sample. QIIME 1 tables may have a taxonomy
#' column (see \code{taxonomy}).
#'
#' To read data from QIIME 2, export the artifacts and convert the feature
#' table to text first, e.g.:
#' \preformatted{
#' qiime tools export --input-path table.qza --output-path exported
#' biom convert -i exported/feature-table.biom -o feature-table.tsv --to-tsv
#' qiime tools export --input-path taxonomy.qza --output-path exported
#' }
#' and pass \code{exported/taxonomy.tsv} as \code{tax_file}, and the QIIME 2
#' metadata file as \code{map_file}.}
#' \item{\code{"tsv"}, \code{"csv"}}{Plain tab- or comma-separated table
#' with a header, taxon IDs in the first column and one column per sample.
#' \code{"am"} (the format of the old \code{read.am}) is a synonym of
#' \code{"tsv"}.}
#' \item{\code{"mothur"}}{A mothur \code{.shared} file: one row per sample,
#' with columns \code{label}, \code{Group} (sample IDs), \code{numOtus} and
#' one column per OTU. If it contains several labels (e.g. distance
#' cutoffs), choose one with \code{label}. The taxonomy can be read from a
#' \code{.cons.taxonomy} file with \code{tax_file}.}
#' \item{\code{"dada2"}}{The sequence table from DADA2's
#' \code{makeSequenceTable} (or \code{removeBimeraDenovo}): one row per
#' sample and one column per ASV, named by its sequence. It can be an
#' \code{.rds} file saved with \code{saveRDS}, or a tab- (or comma-, for
#' .csv files) separated table with sample IDs in the first column. ASV
#' sequences are used as taxon IDs. The taxonomy can be read from the output
#' of \code{assignTaxonomy} with \code{tax_file}.}
#' }
#'
#' @section Taxonomy file:
#' \code{tax_file} is read according to \code{format}. Its first column has
#' the taxon IDs and becomes \code{taxon_id}.
#' \describe{
#' \item{qiime}{QIIME 2 \code{taxonomy.tsv} (columns \code{Feature ID},
#' \code{Taxon}, \code{Confidence}). \code{Taxon} becomes \code{Taxonomy}.}
#' \item{mothur}{\code{.cons.taxonomy} (columns \code{OTU}, \code{Size},
#' \code{Taxonomy}). The confidence values in parentheses and the final ";"
#' are removed from the taxonomy strings.}
#' \item{dada2}{The output of \code{assignTaxonomy} (one column per rank),
#' as an \code{.rds} file or a table with the sequences in the first column.
#' A \code{Taxonomy} column is added, with the ranks that are not \code{NA}
#' separated by ";".}
#' \item{tsv, csv}{Any table with the taxon IDs in the first column.}
#' }
#' A column called \code{Taxon} or \code{taxonomy} is renamed
#' \code{Taxonomy}, and spaces after ";" in taxonomy strings are removed
#' (e.g. QIIME 2's "d__Bacteria; p__Firmicutes" becomes
#' "d__Bacteria;p__Firmicutes"), so they work with
#' \code{\link{get_tax_level}}. Taxa in the file but not in the abundance
#' table are dropped with a message (QIIME 2 taxonomies often include
#' features that were filtered out of the table).
#'
#' @section Metadata file:
#' \code{map_file} is a tab-separated table (comma-separated if its name
#' ends in .csv) with a header and one row per sample, whose first column
#' has the sample IDs and becomes \code{sample_id}, whatever its name (e.g.
#' \code{sample-id} or \code{id} in QIIME 2, \code{#SampleID} in QIIME 1).
#' Comment lines starting with "#" after the header, like QIIME 2's
#' "#q2:types" line, are skipped. Samples in the file but not in the
#' abundance table are dropped with a message.
#'
#' @param file Path to the abundance table file.
#' @param format Format of \code{file}: "qiime" (default), "tsv", "csv",
#' "mothur" or "dada2". See the Formats section.
#' @param taxonomy For "qiime", "tsv" and "csv" tables, the taxonomy column
#' of the abundance table. \code{NULL} (default) detects a column called
#' "taxonomy", "Taxon" or "Consensus Lineage" (ignoring case), if there is
#' one; \code{FALSE} means there is none; a name or number (counting the
#' taxon ID column) selects it. The column is moved to \code{Tax$Taxonomy}.
#' @param tax_file Optional path to a taxonomy file. See the Taxonomy file
#' section.
#' @param map_file Optional path to a sample metadata file. See the
#' Metadata file section.
#' @param label For "mothur" files with several labels, the label to read.
#'
#' @return A Dataset object, with \code{Tax} if there was a taxonomy column
#' or \code{tax_file}, and \code{Map} if \code{map_file} was given.
#'
#' @seealso \code{\link{write_dataset}}, \code{\link{create_dataset}}
#'
#' @author Sur Herrera Paredes
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # QIIME 2, after exporting (see the Formats section)
#' Dat <- read_dataset("feature-table.tsv",
#'                     tax_file = "exported/taxonomy.tsv",
#'                     map_file = "metadata.tsv")
#'
#' # QIIME 1 OTU table with a taxonomy column
#' Dat <- read_dataset("otu_table.txt")
#'
#' # Plain tables
#' Dat <- read_dataset("counts.csv", format = "csv",
#'                     tax_file = "taxonomy.csv", map_file = "samples.csv")
#'
#' # mothur
#' Dat <- read_dataset("final.opti_mcc.shared", format = "mothur",
#'                     tax_file = "final.opti_mcc.0.03.cons.taxonomy",
#'                     map_file = "samples.tsv")
#'
#' # DADA2, after saveRDS(seqtab.nochim, "seqtab.rds") and
#' # saveRDS(taxa, "taxa.rds")
#' Dat <- read_dataset("seqtab.rds", format = "dada2",
#'                     tax_file = "taxa.rds")
#'
#' # Round trip
#' data(Rhizo)
#' data(Rhizo.map)
#' data(Rhizo.tax)
#' Dat <- create_dataset(Rhizo, Rhizo.map, Rhizo.tax)
#' files <- c(tempfile(), tempfile(), tempfile())
#' write_dataset(Dat, files[1], tax_file = files[2], map_file = files[3])
#' Dat2 <- read_dataset(files[1], tax_file = files[2], map_file = files[3])
#' }
read_dataset <- function(file, format = c("qiime", "tsv", "csv", "mothur",
                                          "dada2"),
                         taxonomy = NULL, tax_file = NULL, map_file = NULL,
                         label = NULL){
  if(identical(format, "am")){
    format <- "tsv"
  }
  format <- match.arg(format)
  .check_file(file, "file")
  if(!is.null(tax_file)) .check_file(tax_file, "tax_file")
  if(!is.null(map_file)) .check_file(map_file, "map_file")
  if(!is.null(tax_file) && !is.null(taxonomy) && !isFALSE(taxonomy)){
    stop("ERROR: pass only one of taxonomy (a column of the table) or ",
         "tax_file.", call. = FALSE)
  }

  # Abundance table and, for some formats, an in-table taxonomy
  Tax <- NULL
  if(format %in% c("qiime", "tsv", "csv")){
    df <- .read_text_table(file, sep = if(format == "csv") "," else "\t",
                           qiime = format == "qiime")
    tax_col <- .find_tax_column(df, taxonomy)
    if(!is.null(tax_col)){
      if(!is.null(tax_file)){
        message("Ignoring the taxonomy column '", colnames(df)[tax_col],
                "' of the table; reading the taxonomy from tax_file.")
      }else{
        Tax <- tibble::tibble(taxon_id = df[[1]],
                              Taxonomy = .clean_taxonomy(df[[tax_col]]))
      }
      df <- df[, -tax_col, drop = FALSE]
    }
    colnames(df)[1] <- "taxon_id"
    Tab <- .numeric_samples(df, file)
  }else if(format == "mothur"){
    Tab <- .read_mothur_shared(file, label)
  }else{
    Tab <- .read_dada2_seqtab(file)
  }

  if(!is.null(tax_file)){
    Tax <- .read_tax_file(tax_file, format)
    Tax <- .drop_extra_rows(Tax, "taxon_id", Tab$taxon_id, "taxa",
                            "tax_file")
  }

  Map <- NULL
  if(!is.null(map_file)){
    Map <- .read_map_file(map_file)
    Map <- .drop_extra_rows(Map, "sample_id",
                            setdiff(colnames(Tab), "taxon_id"), "samples",
                            "map_file")
  }

  create_dataset(Tab = Tab, Map = Map, Tax = Tax)
}

#### Internal helpers for reading ####

.check_file <- function(file, arg_name){
  if(!is.character(file) || length(file) != 1 || !file.exists(file)){
    stop("ERROR: ", arg_name, " '", file, "' does not exist.", call. = FALSE)
  }
  invisible(TRUE)
}

# Separator from the file extension: comma for .csv, tab otherwise
.sep_from_ext <- function(file){
  if(grepl("\\.csv$", file, ignore.case = TRUE)) "," else "\t"
}

# Read a delimited table with a header as a tibble of character columns.
# Leading "#" lines are skipped; with qiime = TRUE the last of them is the
# header (e.g. "#OTU ID ..."). With skip_comments = TRUE, "#" lines after
# the header are skipped as well (e.g. "#q2:types").
.read_text_table <- function(file, sep = "\t", qiime = FALSE,
                             skip_comments = FALSE){
  lines <- readLines(file, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  comment <- startsWith(lines, "#")
  first <- which(!comment)[1]
  if(is.na(first)){
    stop("ERROR: no data found in '", file, "'.", call. = FALSE)
  }
  header <- 1
  if(qiime){
    # The header is the last comment line if it has several fields
    # (e.g. "#OTU ID\tS1"), otherwise the first non-comment line
    header <- if(first > 1 && grepl("\t", lines[first - 1])) first - 1 else first
  }
  lines <- lines[header:length(lines)]
  if(skip_comments){
    lines <- lines[c(TRUE, !startsWith(lines[-1], "#"))]
  }
  if(length(lines) < 2){
    stop("ERROR: '", file, "' has a header but no data.", call. = FALSE)
  }
  df <- utils::read.table(text = lines, sep = sep, header = FALSE,
                          colClasses = "character",
                          quote = if(sep == ",") "\"" else "",
                          comment.char = "", na.strings = character(0),
                          check.names = FALSE, strip.white = TRUE)
  names <- unlist(df[1, ], use.names = FALSE)
  names[1] <- sub("^#", "", names[1])
  df <- df[-1, , drop = FALSE]
  colnames(df) <- names
  rownames(df) <- NULL
  tibble::as_tibble(df, .name_repair = "minimal")
}

# Convert every column but the first from character to its natural type.
# Numbers are read as doubles, and only when they are written back exactly
# the same (so codes like "01" stay character).
.convert_columns <- function(df){
  for(j in seq_len(ncol(df))[-1]){
    v <- df[[j]]
    conv <- utils::type.convert(v, as.is = TRUE, na.strings = c("NA", ""))
    if(is.numeric(conv)){
      conv <- as.numeric(conv)
      ok <- is.na(conv) | .format_column(conv) == v
      if(!all(ok)){
        conv <- v
        conv[conv %in% c("NA", "")] <- NA
      }
    }
    df[[j]] <- conv
  }
  df
}

# Convert the sample columns of a Tab (taxon_id first) to numbers
.numeric_samples <- function(df, file){
  for(j in seq_len(ncol(df))[-1]){
    df[[j]] <- utils::type.convert(df[[j]], as.is = TRUE,
                                   na.strings = c("NA", ""))
    if(is.numeric(df[[j]])){
      df[[j]] <- as.numeric(df[[j]])
    }
  }
  bad <- colnames(df)[-1][!vapply(df[-1], is.numeric, logical(1))]
  if(length(bad) > 0){
    stop("ERROR: non-numeric sample column(s) in '", file, "': ",
         .format_ids(bad), ". If it is a taxonomy column, pass its name ",
         "as taxonomy.", call. = FALSE)
  }
  df
}

# Position of the taxonomy column of a table, or NULL
.find_tax_column <- function(df, taxonomy){
  if(isFALSE(taxonomy)){
    return(NULL)
  }
  if(is.null(taxonomy)){
    i <- which(tolower(colnames(df))[-1] %in%
                 c("taxonomy", "taxon", "consensus lineage"))
    if(length(i) == 0){
      return(NULL)
    }
    return(i[1] + 1)
  }
  if(length(taxonomy) != 1){
    stop("ERROR: taxonomy must be NULL, FALSE, or one column name or ",
         "number.", call. = FALSE)
  }
  if(is.character(taxonomy)){
    i <- match(taxonomy, colnames(df))
  }else if(is.numeric(taxonomy) && taxonomy >= 2 &&
           taxonomy <= ncol(df) && taxonomy == round(taxonomy)){
    i <- taxonomy
  }else{
    i <- NA
  }
  if(is.na(i) || i == 1){
    stop("ERROR: taxonomy column '", taxonomy, "' not found in the table ",
         "(numbers count the taxon ID column).", call. = FALSE)
  }
  i
}

# Remove spaces after ";" (QIIME 2) and confidence values in parentheses
# and the final ";" (mothur) from taxonomy strings
.clean_taxonomy <- function(x){
  x <- gsub("\\([0-9.]+\\)", "", x)
  x <- gsub(";\\s+", ";", x)
  x <- sub(";$", "", x)
  x[x %in% c("", "NA")] <- NA
  x
}

.read_mothur_shared <- function(file, label){
  df <- .read_text_table(file, sep = "\t")
  if(!all(c("label", "Group", "numOtus") %in% colnames(df)[1:3])){
    stop("ERROR: '", file, "' is not a mothur shared file: its first ",
         "columns must be label, Group and numOtus.", call. = FALSE)
  }
  labels <- unique(df$label)
  if(is.null(label)){
    if(length(labels) > 1){
      stop("ERROR: '", file, "' has several labels (",
           paste(labels, collapse = ", "), "). Choose one with label.",
           call. = FALSE)
    }
    label <- labels
  }
  if(!(as.character(label) %in% labels)){
    stop("ERROR: label '", label, "' not found. Labels in the file: ",
         paste(labels, collapse = ", "), call. = FALSE)
  }
  df <- df[df$label == as.character(label), , drop = FALSE]
  counts <- .numeric_samples(df[, -c(1, 3), drop = FALSE], file)
  m <- t(as.matrix(counts[, -1]))
  colnames(m) <- counts$Group
  .matrix_to_tab(m)
}

.read_dada2_seqtab <- function(file){
  if(grepl("\\.rds$", file, ignore.case = TRUE)){
    m <- readRDS(file)
    if(!is.matrix(m) || !is.numeric(m) || is.null(rownames(m)) ||
       is.null(colnames(m))){
      stop("ERROR: '", file, "' must contain a numeric matrix with samples ",
           "as row names and ASV sequences as column names.", call. = FALSE)
    }
  }else{
    df <- .numeric_samples(.read_text_table(file, sep = .sep_from_ext(file)),
                           file)
    m <- as.matrix(df[, -1])
    rownames(m) <- df[[1]]
  }
  .matrix_to_tab(t(m))
}

.read_tax_file <- function(file, format){
  .check_file(file, "tax_file")
  if(format == "dada2" && grepl("\\.rds$", file, ignore.case = TRUE)){
    m <- readRDS(file)
    if(!is.matrix(m) || is.null(rownames(m))){
      stop("ERROR: '", file, "' must contain a matrix with the ASV ",
           "sequences as row names.", call. = FALSE)
    }
    Tax <- tibble::as_tibble(m, rownames = "taxon_id")
  }else{
    Tax <- .convert_columns(.read_text_table(file,
                                             sep = .sep_from_ext(file)))
    colnames(Tax)[1] <- "taxon_id"
  }

  if(!("Taxonomy" %in% colnames(Tax))){
    i <- which(tolower(colnames(Tax)) %in% c("taxon", "taxonomy"))
    if(length(i) > 0){
      colnames(Tax)[i[1]] <- "Taxonomy"
    }else if(format == "dada2"){
      ranks <- as.matrix(Tax[, -1])
      Tax$Taxonomy <- apply(ranks, 1, function(r){
        r <- r[!is.na(r)]
        if(length(r) == 0) NA_character_ else paste(r, collapse = ";")
      })
    }
  }
  if("Taxonomy" %in% colnames(Tax)){
    Tax$Taxonomy <- .clean_taxonomy(as.character(Tax$Taxonomy))
  }
  Tax
}

.read_map_file <- function(file){
  .check_file(file, "map_file")
  Map <- .convert_columns(.read_text_table(file, sep = .sep_from_ext(file),
                                           skip_comments = TRUE))
  colnames(Map)[1] <- "sample_id"
  Map
}

# Keep the rows of df whose id_col is in ids, with a message if any is
# dropped
.drop_extra_rows <- function(df, id_col, ids, what, arg_name){
  extra <- !(df[[id_col]] %in% ids)
  if(any(extra)){
    message("Dropping ", sum(extra), " ", what, " of ", arg_name,
            " that are not in the abundance table: ",
            .format_ids(df[[id_col]][extra]))
    df <- df[!extra, , drop = FALSE]
  }
  df
}
