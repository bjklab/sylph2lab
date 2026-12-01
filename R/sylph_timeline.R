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
#'   category (e.g. `"isolation_source"`). If given, points are coloured by
#'   site, with a legend; otherwise each subject has its own colour.
#' @param relative If `TRUE` (the default), the x axis shows days since each
#'   subject's first sample; if `FALSE`, calendar dates.
#' @param show_counts If `TRUE` (the default), each subject's label includes
#'   its number of samples.
#' @param sample_noun Word for samples in the labels, e.g. `"donations"`.
#' @param point_size Size of the points.
#' @param palette A viridis palette option (`"turbo"`, `"viridis"`,
#'   `"magma"`, ...) for the point colours.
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
#' # calendar dates, one colour per subject
#' sylph_timeline(runs, sample = "run_accession", relative = FALSE)
sylph_timeline <- function(data, subject = "host_subject_id",
                           date = "collection_date", sample = "sample_id",
                           site = NULL, relative = TRUE, show_counts = TRUE,
                           sample_noun = "samples", point_size = 3,
                           palette = "turbo") {
  check_data(data)
  check_string(subject, "subject")
  check_string(date, "date")
  check_string(sample, "sample")
  check_string(site, "site", null_ok = TRUE)
  check_flag(relative, "relative")
  check_flag(show_counts, "show_counts")
  check_cols(data, list(subject, date, sample, site))

  d <- tibble::tibble(
    sample = as.character(data[[sample]]),
    subject = as.character(data[[subject]]),
    date = as_date(data[[date]]),
    site = if (is.null(site)) NA_character_ else as.character(data[[site]])
  )
  d <- dplyr::distinct(d)
  if (anyDuplicated(d$sample)) {
    stop("Some samples have more than one subject, date or site in `data`.",
         call. = FALSE)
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
  # subjects top to bottom by first sample, then name
  ord <- unique(d$label[order(d$first, d$subject)])
  d$label <- factor(d$label, levels = rev(ord))
  d$x <- if (relative) d$day else d$date
  # Spread samples from the same subject and day (e.g. several sites)
  # vertically, so they do not hide each other.
  d <- d[order(d$label, d$x, d$site, d$sample), ]
  d <- dplyr::mutate(
    d,
    y = as.numeric(.data$label) +
      (dplyr::row_number() - (dplyr::n() + 1) / 2) *
      min(0.15, 0.6 / dplyr::n()),
    .by = c("label", "x")
  )

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::scale_y_continuous(breaks = seq_along(levels(d$label)),
                                labels = levels(d$label),
                                limits = c(0.5, length(levels(d$label)) + 0.5),
                                expand = c(0, 0))
  if (is.null(site)) {
    subjects <- sort(unique(d$subject))
    cols <- stats::setNames(
      scales_viridis(length(subjects), palette), subjects
    )
    p <- p +
      ggplot2::geom_point(ggplot2::aes(fill = .data$subject), shape = 21,
                          colour = "black", size = point_size) +
      ggplot2::scale_fill_manual(values = cols, guide = "none")
  } else {
    p <- p +
      ggplot2::geom_point(ggplot2::aes(fill = .data$site), shape = 21,
                          colour = "black", size = point_size) +
      ggplot2::scale_fill_viridis_d(option = palette, end = 0.9,
                                    na.value = "grey60")
  }
  p +
    ggplot2::labs(
      x = if (relative) "Days since first sample" else "Collection date",
      y = NULL, fill = if (is.null(site)) NULL else pretty_name(site)
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      legend.position = if (is.null(site)) "none" else "bottom",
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
      axis.text.y = ggtext::element_markdown(colour = "black")
    )
}

# n colours from a viridis palette option, via ggplot2's own scale.
scales_viridis <- function(n, option) {
  pal <- ggplot2::scale_fill_viridis_d(option = option)$palette
  pal(n)
}
