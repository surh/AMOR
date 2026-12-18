# Internal helpers for handling tibble-based Dataset objects

# Format a vector of IDs for error messages, truncating long lists
.format_ids <- function(x, n = 5){
  x <- as.character(x)
  out <- paste(utils::head(x, n), collapse = ", ")
  if(length(x) > n){
    out <- paste0(out, ", ... (", length(x) - n, " more)")
  }
  out
}

# Convert x into a tibble with an ID column called id_col.
#
# Legacy inputs (matrices with row names, or data.frames that lack id_col
# but have row names) are converted by moving the row names into id_col,
# with a message. The ID column is coerced to character and checked for
# missing and duplicated values.
.as_id_tibble <- function(x, id_col, arg_name){
  if(is.matrix(x)){
    if(is.null(rownames(x))){
      stop("ERROR: ", arg_name, " is a matrix without row names. Pass a ",
           "tibble with a '", id_col, "' column instead.", call. = FALSE)
    }
    message(arg_name, " is a matrix: moving its row names into a '",
            id_col, "' column.")
    x <- tibble::as_tibble(x, rownames = id_col)
  }else if(is.data.frame(x)){
    if(!(id_col %in% colnames(x))){
      if(!tibble::has_rownames(x)){
        stop("ERROR: ", arg_name, " must have a '", id_col, "' column.",
             call. = FALSE)
      }
      message(arg_name, " has no '", id_col, "' column: moving its row ",
              "names into a '", id_col, "' column.")
      x <- tibble::rownames_to_column(x, var = id_col)
    }
    x <- tibble::as_tibble(x)
  }else{
    stop("ERROR: ", arg_name, " must be a tibble (or data.frame) with a '",
         id_col, "' column.", call. = FALSE)
  }

  ids <- x[[id_col]]
  if(is.factor(ids)){
    ids <- as.character(ids)
  }
  if(!is.character(ids)){
    stop("ERROR: column '", id_col, "' in ", arg_name,
         " must be character (or factor).", call. = FALSE)
  }
  if(any(is.na(ids))){
    stop("ERROR: column '", id_col, "' in ", arg_name,
         " contains missing values.", call. = FALSE)
  }
  if(anyDuplicated(ids)){
    stop("ERROR: column '", id_col, "' in ", arg_name,
         " contains duplicated IDs: ", .format_ids(unique(ids[duplicated(ids)])),
         call. = FALSE)
  }
  x[[id_col]] <- ids

  # Put ID column first
  x[, c(id_col, setdiff(colnames(x), id_col))]
}

# Check that ids contains exactly the IDs in ref and return the row order
# that matches ref
.match_ids <- function(ids, ref, what, arg_name, ref_name){
  missing <- setdiff(ref, ids)
  extra <- setdiff(ids, ref)
  if(length(missing) > 0 || length(extra) > 0){
    msg <- paste0("ERROR: ", what, " in ", ref_name, " and ", arg_name,
                  " do not match.")
    if(length(missing) > 0){
      msg <- paste0(msg, "\n  Missing from ", arg_name, ": ",
                    .format_ids(missing))
    }
    if(length(extra) > 0){
      msg <- paste0(msg, "\n  Not in ", ref_name, ": ", .format_ids(extra))
    }
    stop(msg, call. = FALSE)
  }
  match(ref, ids)
}

# Convert a Tab tibble (taxon_id + numeric sample columns) into a numeric
# matrix with taxa as row names and samples as column names
.tab_matrix <- function(Tab){
  m <- as.matrix(Tab[, setdiff(colnames(Tab), "taxon_id"), drop = FALSE])
  rownames(m) <- Tab$taxon_id
  m
}

# Inverse of .tab_matrix: a numeric matrix with row (taxa) and column
# (samples) names into a Tab tibble
.matrix_to_tab <- function(m){
  tibble::as_tibble(m, rownames = "taxon_id")
}

# Get a numeric abundance matrix (taxa as rows, samples as columns) from a
# Dataset, a Tab tibble (taxon_id column) or a matrix-like object
.abundance_matrix <- function(x, arg_name = "x"){
  if(inherits(x, "Dataset")){
    m <- .tab_matrix(x$Tab)
  }else if(is.data.frame(x) && "taxon_id" %in% colnames(x)){
    m <- .tab_matrix(x)
  }else{
    m <- as.matrix(x)
  }
  if(!is.numeric(m)){
    stop("ERROR: ", arg_name, " must be a Dataset, a tibble with a ",
         "'taxon_id' column and numeric sample columns, or a numeric matrix.",
         call. = FALSE)
  }
  m
}

# Subset a Dataset with logical vectors over its samples and taxa. Map and
# Tax follow the order of Tab (enforced by create_dataset), so their rows
# are subset with the same vectors.
.subset_dataset <- function(Dat, keep_samples = TRUE, keep_taxa = TRUE){
  keep_samples <- rep_len(keep_samples, length(samples(Dat)))
  keep_taxa <- rep_len(keep_taxa, length(taxa(Dat)))
  Tab <- Dat$Tab[keep_taxa, c("taxon_id", samples(Dat)[keep_samples]),
                 drop = FALSE]
  Map <- Dat$Map[keep_samples, , drop = FALSE]
  Tax <- Dat$Tax[keep_taxa, , drop = FALSE]
  create_dataset(Tab = Tab, Map = Map, Tax = Tax)
}

# Distances between the rows of m with distfun, which must return a dist
# object of the rows of a matrix (like stats::dist). beta_diversity is also
# accepted and applied to the rows. Errors on missing or infinite distances.
.row_dist <- function(m, distfun, what){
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
  d
}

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

# Convert a Tab (tibble or matrix with taxa as rows) and optional Map and
# Tax into a Dataset
.tab_to_dataset <- function(Tab, Map = NULL, Tax = NULL){
  if(is.matrix(Tab)){
    if(is.null(rownames(Tab)) || is.null(colnames(Tab))){
      stop("ERROR: an abundance matrix must have row (taxa) and column ",
           "(samples) names.", call. = FALSE)
    }
    Tab <- .matrix_to_tab(Tab)
  }
  create_dataset(Tab = Tab, Map = Map, Tax = Tax)
}
