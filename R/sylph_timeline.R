#' Plot a cohort's sampling timeline
#'
#' Draws one row per subject and one point per sample, placed at the sample's
#' collection day, so you can see at a glance how many samples each subject
#' gave, and when. Each row is labelled with the subject and its number of
#' samples.
#'
#' `data` is usually the output of [sylph_aggregate()] with run metadata
#' joined (one row per sample and genome); it is reduced to one row per
#' sample first. Any data frame with one or more rows per sample works, for
#' example the run table from `sra2lab::get_bioproject_runs()`, to show
#' every sample in a BioProject, profiled or not.
#'
#' Collection dates can be `Date`s or text in `YYYY-MM-DD`, `YYYY/MM/DD` or
#' `MM/DD/YYYY` form. Samples whose date is missing or cannot be read (for
#' example SRA's `"missing"` or a bare year) are left out, with a warning.
#'
#' @param data A data frame with sample, subject and collection date columns.
#' @param subject Column identifying the subject (e.g. patient or donor).
#'   Defaults to `"host_subject_id"`, the BioSample attribute in sra2lab run
#'   tables.
#' @param date Column with the collection date. Defaults to
#'   `"collection_date"`.
#' @param sample Column identifying the sample. Defaults to `"sample_id"`,
#'   as made by [sylph_aggregate()]; use `"run_accession"` for an sra2lab run
#'   table.
#' @param site Optional column with the sampling site or another sample
#'   category (e.g. `"isolation_source"`). With `color_var = "site"` (the
#'   default), points are coloured by site, with a legend; without `site`,
#'   each subject has its own colour.
#' @param color_var What the point colours show:
#'   \describe{
#'     \item{`"site"` (the default)}{the `site` column, or the subject when
#'       `site` is not given.}
#'     \item{a column name}{a subject feature: a column of `data` with one
#'       value per subject, such as treatment arm, outcome or age.}
#'     \item{a vector}{a subject feature given directly, one value per row of
#'       `data` (e.g. `ifelse(profiles$host_subject_id %in% cases, "case",
#'       "control")`).}
#'   }
#'   A subject feature must have the same value in all of a subject's rows.
#'   Numeric features get a continuous colour scale, others a discrete one;
#'   missing values are grey.
#' @param color_label Legend title for a subject feature. Defaults to the
#'   column name, tidied (`"treatment_arm"` becomes "Treatment arm"), or
#'   "Subject feature" for a vector.
#' @param facet_var Optional variable to split the timeline into panels, one
#'   above the other in a single column, with one panel per value. It takes
#'   the same options as `color_var`: `"site"` for the `site` column (a
#'   subject sampled at several sites then has a row in each site's panel),
#'   a subject-level column of `data`, or a vector with one value per row of
#'   `data`. Each panel shows only its own subjects, and its height follows
#'   their number (with ggplot2 3.5.2 or later). Factor levels set the panel
#'   order; other values are sorted, with missing values last. `NULL` (the
#'   default) gives a single panel.
#' @param x_axis What the x axis shows:
#'   \describe{
#'     \item{`"subject-day"` (the default)}{days since each subject's first
#'       sample, so every subject starts at day 0. Best for comparing the
#'       spacing of samples across subjects.}
#'     \item{`"study-day"`}{days since the first sample in `data`, across all
#'       subjects, so day 0 is the study's first contact and each subject
#'       starts on the day they entered. Shows enrollment and follow-up on
#'       one scale.}
#'     \item{`"calendar-day"`}{calendar dates.}
#'   }
#'   Can be abbreviated, e.g. `"study"`.
#' @param show_counts If `TRUE` (the default), each subject's label includes
#'   its number of samples.
#' @param sample_noun Word for samples in the labels, e.g. `"donations"`.
#' @param point_size Size of the points.
#' @param palette A viridis palette option (`"turbo"`, `"viridis"`,
#'   `"magma"`, ...) for the point colours.
#' @param relative Deprecated; use `x_axis`. `relative = TRUE` is
#'   `x_axis = "subject-day"` and `relative = FALSE` is
#'   `x_axis = "calendar-day"`.
#'
#' @return A ggplot object. Add to or modify it as usual, and save it with
#'   [ggplot2::ggsave()].
#' @seealso [sylph_aggregate()] to make `data`.
#' @export
#' @examples
#' profiles <- sylph_aggregate(sylph_example("profiles"),
#'                             metadata = sylph_example("runs"))
#' sylph_timeline(profiles, site = "isolation_source")
#'
#' # every run in the BioProject, from the run table alone
#' runs <- read.csv(sylph_example("runs"))
#' sylph_timeline(runs, sample = "run_accession", site = "isolation_source")
#'
#' # days since the cohort's first sample: shows when subjects entered
#' sylph_timeline(runs, sample = "run_accession", x_axis = "study-day")
#'
#' # calendar dates, one colour per subject
#' sylph_timeline(runs, sample = "run_accession", x_axis = "calendar-day")
#'
#' # colour by a subject feature, given as a vector
#' repeat_sampled <- c("GOL_003", "GOL_015", "GOL_016", "GOL_017", "GOL_019")
#' sylph_timeline(
#'   profiles,
#'   color_var = ifelse(profiles$host_subject_id %in% repeat_sampled,
#'                      "repeat", "single visit"),
#'   color_label = "Follow-up"
#' )
#'
#' # one panel per site, coloured by site
#' sylph_timeline(profiles, site = "isolation_source", facet_var = "site")
sylph_timeline <- function(data, subject = "host_subject_id",
                           date = "collection_date", sample = "sample_id",
                           site = NULL, color_var = "site", color_label = NULL,
                           facet_var = NULL,
                           x_axis = c("subject-day", "study-day",
                                      "calendar-day"),
                           show_counts = TRUE, sample_noun = "samples",
                           point_size = 3, palette = "turbo",
                           relative = NULL) {
  check_data(data)
  check_string(subject, "subject")
  check_string(date, "date")
  check_string(sample, "sample")
  check_string(site, "site", null_ok = TRUE)
  if (!is.null(relative)) {
    check_flag(relative, "relative")
    if (!missing(x_axis)) {
      stop("Give `x_axis` or `relative`, not both.", call. = FALSE)
    }
    warning("`relative` is deprecated; use `x_axis = \"",
            if (relative) "subject-day" else "calendar-day", "\"` instead.",
            call. = FALSE)
    x_axis <- if (relative) "subject-day" else "calendar-day"
  }
  x_axis <- match.arg(x_axis)
  check_flag(show_counts, "show_counts")
  check_cols(data, list(subject, date, sample, site))
  check_string(color_label, "color_label", null_ok = TRUE)
  feature <- timeline_var(data, color_var, "color_var")
  if (is.null(feature) && !is.null(color_label)) {
    warning("`color_label` is ignored with `color_var = \"site\"`.",
            call. = FALSE)
  }
  if (!is.null(feature)) {
    feature$label <- color_label %||% feature$label
  }
  facet <- if (!is.null(facet_var)) {
    timeline_var(data, facet_var, "facet_var")
  }
  if (identical(facet_var, "site")) {
    if (is.null(site)) {
      stop("`facet_var = \"site\"` needs a `site` column.", call. = FALSE)
    }
    facet <- list(values = data[[site]], subject_level = FALSE)
  }

  d <- tibble::tibble(
    sample = as.character(data[[sample]]),
    subject = as.character(data[[subject]]),
    date = as_date(data[[date]]),
    site = if (is.null(site)) NA_character_ else as.character(data[[site]]),
    feature = if (is.null(feature)) NA else feature$values,
    facet = if (is.null(facet)) "all" else facet$values
  )
  d <- dplyr::distinct(d)
  check_subject_level(d, "feature", "color_var", !is.null(feature))
  check_subject_level(d, "facet", "facet_var",
                      !is.null(facet) && facet$subject_level)
  if (anyDuplicated(d$sample)) {
    stop("Some samples have more than one subject, date, site or facet in ",
         "`data`.", call. = FALSE)
  }
  dropped <- is.na(d$date) | is.na(d$subject)
  if (any(dropped)) {
    warning(sum(dropped), " sample(s) with a missing subject or unreadable ",
            "date were left out.", call. = FALSE)
    d <- d[!dropped, ]
  }
  if (nrow(d) == 0) {
    stop("No samples with both a subject and a readable date.", call. = FALSE)
  }
  d$facet <- facet_factor(d$facet)

  d <- dplyr::mutate(
    d,
    first = min(.data$date),
    n = dplyr::n(),
    day = as.numeric(.data$date - .data$first),
    .by = "subject"
  )
  d$label <- if (show_counts) {
    # "1 sample", "2 samples"
    noun <- ifelse(d$n == 1, sub("s$", "", sample_noun), sample_noun)
    paste0(d$subject, "<br>(", d$n, " ", noun, ")")
  } else {
    d$subject
  }
  d$x <- switch(x_axis,
    "subject-day" = d$day,
    "study-day" = as.numeric(d$date - min(d$date)),
    "calendar-day" = d$date
  )

  # One row per subject and facet panel. Rows are numbered from the bottom
  # of the last panel up, so that within each panel subjects run top to
  # bottom by first sample, then name; with free y scales each panel shows
  # only its own rows.
  rows <- dplyr::distinct(d, .data$facet, .data$label, .data$first,
                          .data$subject)
  rows <- rows[order(rows$facet, rows$first, rows$subject), ]
  rows$row <- rev(seq_len(nrow(rows)))
  d <- dplyr::left_join(d, rows[c("facet", "label", "row")],
                        by = c("facet", "label"))
  # Spread samples from the same subject and day (e.g. several sites)
  # vertically, so they do not hide each other.
  d <- d[order(-d$row, d$x, d$site, d$sample), ]
  d <- dplyr::mutate(
    d,
    y = .data$row +
      (dplyr::row_number() - (dplyr::n() + 1) / 2) *
      min(0.15, 0.6 / dplyr::n()),
    .by = c("row", "x")
  )
  # Half a row of space above and below each panel's rows.
  bounds <- tibble::tibble(
    facet = rep(rows$facet, 2),
    y = c(rows$row - 0.5, rows$row + 0.5)
  )

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_blank(data = bounds, ggplot2::aes(y = .data$y),
                        inherit.aes = FALSE) +
    ggplot2::scale_y_continuous(breaks = rows$row, labels = rows$label,
                                expand = c(0, 0))
  if (!is.null(facet)) {
    p <- p + facet_rows(length(levels(d$facet)))
  }
  colour_by <- if (!is.null(feature)) "feature" else if (is.null(site)) "subject" else "site"
  p <- p + ggplot2::geom_point(ggplot2::aes(fill = .data[[colour_by]]),
                               shape = 21, colour = "black", size = point_size)
  p <- p + switch(colour_by,
    subject = {
      subjects <- sort(unique(d$subject))
      ggplot2::scale_fill_manual(
        values = stats::setNames(scales_viridis(length(subjects), palette),
                                 subjects),
        guide = "none"
      )
    },
    site = ggplot2::scale_fill_viridis_d(option = palette, end = 0.9,
                                         na.value = "grey60"),
    feature = if (is.numeric(d$feature)) {
      ggplot2::scale_fill_viridis_c(option = palette, end = 0.9,
                                    na.value = "grey60")
    } else {
      ggplot2::scale_fill_viridis_d(option = palette, end = 0.9,
                                    na.value = "grey60")
    }
  )
  p +
    ggplot2::labs(
      x = switch(x_axis,
        "subject-day" = "Days since subject's first sample",
        "study-day" = "Days since study's first sample",
        "calendar-day" = "Collection date"
      ),
      y = NULL,
      fill = switch(colour_by, subject = NULL, site = pretty_name(site),
                    feature = feature$label)
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      legend.position = if (colour_by == "subject") "none" else "bottom",
      panel.grid.major.y = ggplot2::element_line(linewidth = 1,
                                                 colour = "grey"),
      panel.grid.minor.y = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor.x = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      axis.line.x = ggplot2::element_line(linewidth = 0.5, colour = "black"),
      axis.ticks.x = ggplot2::element_line(linewidth = 0.5, colour = "black"),
      axis.ticks.y = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(colour = "black"),
      axis.text.y = ggtext::element_markdown(colour = "black"),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(colour = "black", hjust = 0,
                                         face = "bold")
    )
}

# A `color_var` or `facet_var`: NULL for "site", otherwise a list of the
# values (one per row of `data`), a default label, and `subject_level = TRUE`.
timeline_var <- function(data, var, arg) {
  bad <- function(why) {
    stop("`", arg, "` must be \"site\", a column of `data`, or a vector ",
         "with one value per row of `data`; ", why, call. = FALSE)
  }
  if (is.character(var) && length(var) == 1 &&
      (var == "site" || var %in% names(data) || nrow(data) != 1)) {
    if (var == "site") return(NULL)
    if (!var %in% names(data)) {
      bad(paste0("column `", var, "` not found."))
    }
    values <- data[[var]]
    label <- pretty_name(var)
  } else {
    if (!is.atomic(var) || is.null(var) || length(var) != nrow(data)) {
      bad(paste0("got ", length(var), " value(s) for ", nrow(data),
                 " row(s)."))
    }
    values <- var
    label <- "Subject feature"
  }
  # dates are shown as categories
  if (inherits(values, c("Date", "POSIXt"))) values <- as.character(values)
  list(values = values, label = label, subject_level = TRUE)
}

# Stop if column `col` of the per-sample table `d` varies within a subject.
check_subject_level <- function(d, col, arg, check = TRUE) {
  if (!check) return(invisible())
  varies <- unique(d$subject[!is.na(d$subject) & duplicated(d$subject) &
    !duplicated(d[c("subject", col)])])
  if (length(varies) > 0) {
    stop("`", arg, "` must be a subject feature, with one value per ",
         "subject, but it varies within ", length(varies), " subject(s): ",
         paste(utils::head(varies, 5), collapse = ", "),
         if (length(varies) > 5) ", ...", ".", call. = FALSE)
  }
  invisible()
}

# Facet values as a factor: factor levels kept, other values sorted, and
# missing values last, as "(missing)".
facet_factor <- function(x) {
  f <- if (is.factor(x)) droplevels(x) else factor(x)
  if (anyNA(f)) {
    levels(f) <- c(levels(f), "(missing)")
    f[is.na(f)] <- "(missing)"
  }
  f
}

# One column of panels, one per facet value, with free y scales. Where
# ggplot2 supports it (>= 3.5.2), panel heights follow their number of rows.
facet_rows <- function(n) {
  args <- list(facets = ggplot2::vars(.data$facet), ncol = 1,
               scales = "free_y")
  if ("space" %in% names(formals(ggplot2::facet_wrap))) {
    args$space <- "free_y"
  }
  do.call(ggplot2::facet_wrap, args)
}

# n colours from a viridis palette option, via ggplot2's own scale.
scales_viridis <- function(n, option) {
  pal <- ggplot2::scale_fill_viridis_d(option = option)$palette
  pal(n)
}
