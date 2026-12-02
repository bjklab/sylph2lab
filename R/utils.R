# Internal helpers -----------------------------------------------------------

# Column names to snake_case, e.g. "ANI_5-95_percentile" -> "ani_5_95_percentile"
snake_case <- function(x) {
  x <- tolower(gsub("[^A-Za-z0-9]+", "_", x))
  gsub("^_+|_+$", "", x)
}

check_data <- function(data, arg = "data") {
  if (!is.data.frame(data)) {
    stop("`", arg, "` must be a data frame.", call. = FALSE)
  }
  invisible(data)
}

check_cols <- function(data, cols, arg = "data") {
  cols <- cols[!vapply(cols, is.null, logical(1))]
  cols <- unlist(cols)
  missing <- setdiff(cols, names(data))
  if (length(missing) > 0) {
    stop("Column", if (length(missing) > 1) "s", " not found in `", arg,
         "`: ", paste0("`", missing, "`", collapse = ", "), ".",
         call. = FALSE)
  }
  invisible(cols)
}

check_string <- function(x, arg, null_ok = FALSE) {
  if (null_ok && is.null(x)) return(invisible(x))
  if (!is.character(x) || length(x) != 1 || is.na(x) || !nzchar(x)) {
    stop("`", arg, "` must be a single string", if (null_ok) " or NULL",
         ".", call. = FALSE)
  }
  invisible(x)
}

check_flag <- function(x, arg) {
  if (!is.logical(x) || length(x) != 1 || is.na(x)) {
    stop("`", arg, "` must be TRUE or FALSE.", call. = FALSE)
  }
  invisible(x)
}

# Read a delimited table: .csv(.gz) as CSV, anything else as TSV.
read_table <- function(path, ...) {
  if (grepl("\\.csv(\\.gz)?$", path, ignore.case = TRUE)) {
    readr::read_csv(path, show_col_types = FALSE, progress = FALSE, ...)
  } else {
    readr::read_tsv(path, show_col_types = FALSE, progress = FALSE, ...)
  }
}

# Coerce dates given as Date, POSIXt or character (ISO 8601, YYYY/MM/DD or
# MM/DD/YYYY) to Date. Values that cannot be parsed become NA.
as_date <- function(x) {
  if (inherits(x, "Date")) return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  if (is.numeric(x)) {
    stop("Numeric dates are ambiguous; convert them to Date first ",
         "(for Excel serial dates, janitor::excel_numeric_to_date()).",
         call. = FALSE)
  }
  x <- trimws(as.character(x))
  out <- rep(as.Date(NA), length(x))
  for (fmt in c("%Y-%m-%d", "%Y/%m/%d", "%m/%d/%Y")) {
    todo <- is.na(out) & !is.na(x)
    if (!any(todo)) break
    ok <- grepl(switch(fmt,
      "%Y-%m-%d" = "^\\d{4}-\\d{1,2}-\\d{1,2}",
      "%Y/%m/%d" = "^\\d{4}/\\d{1,2}/\\d{1,2}",
      "%m/%d/%Y" = "^\\d{1,2}/\\d{1,2}/\\d{4}"
    ), x)
    todo <- todo & ok
    out[todo] <- as.Date(substr(x[todo], 1, 10), format = fmt)
  }
  out
}

# Centred log-ratio of each row of a non-negative matrix. Zeros are replaced
# by `pseudocount` first.
clr_rows <- function(m, pseudocount) {
  m[m <= 0 | is.na(m)] <- pseudocount
  lm <- log(m)
  lm - rowMeans(lm)
}

# Default pseudocount: half the smallest non-zero abundance.
default_pseudocount <- function(x) {
  x <- x[!is.na(x) & x > 0]
  if (length(x) == 0) {
    stop("No non-zero abundances to set a pseudocount from.", call. = FALSE)
  }
  min(x) / 2
}

# Wide samples x features matrix from long data, zeros where a feature was
# not detected.
long_to_matrix <- function(data, sample, feature, value) {
  samples <- unique(as.character(data[[sample]]))
  features <- unique(as.character(data[[feature]]))
  m <- matrix(0, nrow = length(samples), ncol = length(features),
              dimnames = list(samples, features))
  agg <- stats::aggregate(
    data[[value]],
    by = list(s = as.character(data[[sample]]),
              f = as.character(data[[feature]])),
    FUN = sum, na.rm = TRUE
  )
  m[cbind(agg$s, agg$f)] <- agg$x
  m
}

# "collection_date" -> "Collection date"
pretty_name <- function(x) {
  x <- gsub("_+", " ", x)
  paste0(toupper(substr(x, 1, 1)), substring(x, 2))
}

# Markdown-escaped text in italics, for ggtext labels.
md_italic <- function(x) paste0("*", x, "*")

# Wraps labels longer than `width` characters onto two lines (or
# `max_lines`), breaking at spaces or after semicolons, so that GTDB
# lineages ("d__Bacteria;p__Bacillota;...") break between ranks; the
# semicolon stays at the end of the line. Labels that would need more lines
# at `width` are wrapped more widely instead, so no label has more than
# `max_lines` lines. A label with nowhere to break is left whole.
wrap_label <- function(x, width = 40, max_lines = 2) {
  vapply(x, function(s) {
    if (is.na(s) || nchar(s) <= width) return(s)
    # pieces ending in a space or semicolon (the last one may end in neither)
    pieces <- strsplit(s, "(?<=[ ;])", perl = TRUE)[[1]]
    if (length(pieces) == 1) return(s)
    w <- width
    repeat {
      lines <- greedy_lines(pieces, w)
      if (length(lines) <= max_lines) break
      w <- w + 1
    }
    paste(lines, collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}

# Fills lines of at most `width` characters (ignoring trailing spaces) with
# `pieces`, in order; a piece longer than `width` gets a line of its own.
greedy_lines <- function(pieces, width) {
  lines <- character()
  line <- ""
  for (piece in pieces) {
    candidate <- paste0(line, piece)
    if (nzchar(line) && nchar(sub(" +$", "", candidate)) > width) {
      lines <- c(lines, sub(" +$", "", line))
      line <- sub("^ +", "", piece)
    } else {
      line <- candidate
    }
  }
  c(lines, sub(" +$", "", line))
}
