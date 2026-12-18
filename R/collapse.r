#' Collapse matrix
#'
#' Takes a two-dimensional matrix and collapses row or columns
#' according to a specified function.
#'
#' The elements (rows or columns) of \code{x} that belong to the same group
#' are combined with \code{FUN}, using \code{\link{tapply}}. Groups are
#' returned in the order of the levels of \code{factor(groups)}; unused
#' levels are dropped. This is a low-level utility that works on plain
#' matrices; for Dataset objects see \code{\link{collapse_by_taxonomy}},
#' which pools taxa (rows), and its complement \code{\link{pool_samples}},
#' which pools samples (columns).
#'
#' @param x A \code{matrix} object.
#' @param groups A vector or factor of the same length as the rows or
#' columns of x, which indicates which elements to collapse. Cannot contain
#' missing values.
#' @param dim Which dimension to collapse. 1 for rows and 2 for columns
#' @param FUN Function (or function name) to apply to elements per groups.
#' It must take a numeric vector and return a single value.
#'
#' @return Returns a \code{matrix} object. If \code{dim = 1}, it has one row
#' per group and the same columns as \code{x}; if \code{dim = 2}, the same
#' rows as \code{x} and one column per group.
#'
#' @author Sur Herrera Paredes
#'
#' @seealso \code{\link{collapse_by_taxonomy}}, \code{\link{pool_samples}}
#'
#' @export
#'
#' @examples
#' x <- cbind(rbind(matrix(0,2,2),matrix(1,2,2)),
#'            rbind(matrix(1,2,2),matrix(0,2,2)))
#' colnames(x) <- c("C1","C2","C3","C4")
#' row.names(x) <- c("R1","R2","R3","R4")
#'
#' x
#' collapse_matrix(x=x,groups = rep(c(1,2),each=2),dim=1,FUN=sum)
#' collapse_matrix(x=x,groups = rep(c(1,2),each=2),dim=2,FUN=mean)
#'
#' # Collapsing everything into a single group
#' collapse_matrix(x = x, groups = rep("all", 4), dim = 1)
collapse_matrix <- function(x, groups, dim = 1, FUN = sum){

  if(!is.matrix(x)){
    # From documentation, this checks that object is 2d matrix.
    # If ever there is extension to more dims, need to change, maybe with inherits or isa.
    stop("ERROR: x must be a matrix ", call. = TRUE)
  }
  if(length(dim) != 1 || !(dim %in% c(1, 2))){
    stop("ERROR: dim must be 1 (rows) or 2 (columns)", call. = TRUE)
  }
  .check_groups(groups, n = dim(x)[dim],
                what = if(dim == 1) "rows of x" else "columns of x")

  FUN <- match.fun(FUN)
  groups <- droplevels(factor(groups))
  other <- (dim %% 2) + 1

  if(identical(FUN, sum) && is.numeric(x)){
    # Fast path for the default: rowsum gives the same result, with groups
    # in the order of their levels
    if(dim == 1){
      return(rowsum(x, groups))
    }
    return(t(rowsum(t(x), groups)))
  }

  Tab.collapsed <- apply(x, other, function(v) tapply(v, INDEX = groups, FUN = FUN))
  # apply simplifies to a vector when there is a single group, so we
  # always rebuild the matrix with explicit dimensions
  Tab.collapsed <- matrix(Tab.collapsed, nrow = nlevels(groups),
                          dimnames = list(levels(groups),
                                          dimnames(x)[[other]]))

  if(dim == 2){
    Tab.collapsed <- t(Tab.collapsed)
  }

  return(Tab.collapsed)
}

#### Internal helpers for collapse functions ####

# Check that a grouping vector has length n and no missing values
.check_groups <- function(groups, n, what){
  if(length(groups) != n){
    stop("ERROR: length of groups (", length(groups), ") does not match ",
         "the number of ", what, " (", n, ").", call. = FALSE)
  }
  if(any(is.na(groups))){
    stop("ERROR: groups contain missing values (NA). Replace them before ",
         "collapsing.", call. = FALSE)
  }
  invisible(TRUE)
}

# Obtain a grouping vector. Group can be a single column name or number of
# df (number is the column position, ID column included), or a vector of
# length n that is returned as is.
.resolve_group <- function(Group, df, n, df_name){
  is_column <- length(Group) == 1 &&
    (n != 1 || (is.character(Group) && Group %in% colnames(df)))
  if(is_column){
    if(is.null(df)){
      stop("ERROR: Group refers to a column of ", df_name, ", but the ",
           "Dataset has no ", df_name, ".", call. = FALSE)
    }
    if(is.character(Group)){
      if(!(Group %in% colnames(df))){
        stop("ERROR: column '", Group, "' not found in ", df_name, ".",
             call. = FALSE)
      }
    }else if(is.numeric(Group)){
      if(Group < 1 || Group > ncol(df) || Group != round(Group)){
        stop("ERROR: column number ", Group, " out of range for ", df_name,
             ".", call. = FALSE)
      }
    }else{
      stop("ERROR: a single Group value must be a column name or number ",
           "of ", df_name, ".", call. = FALSE)
    }
    Group <- df[[Group]]
  }
  .check_groups(Group, n = n, what = paste("rows of", df_name))
  Group
}

# Build the annotation table (Tax or Map) for collapsed groups: id_col with
# the group levels, plus every other column of df that is constant within
# all groups.
.collapse_annotation <- function(df, groups, id_col){
  if(is.null(df)){
    return(NULL)
  }
  groups <- droplevels(factor(groups))
  first <- match(levels(groups), groups)

  idx <- split(seq_along(groups), groups)

  res <- tibble::tibble(id = levels(groups))
  colnames(res) <- id_col
  for(col in setdiff(colnames(df), id_col)){
    v <- df[[col]]
    constant <- all(vapply(idx, function(i){
      length(unique(v[i])) == 1
    }, logical(1)))
    if(constant){
      res[[col]] <- v[first]
    }
  }
  res
}
