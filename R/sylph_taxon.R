#' Abundance of one taxon in each sample
#'
#' Sums the abundance of the genomes matching `taxon` in each sample,
#' optionally as a centred log-ratio (CLR). Samples where the taxon was not
#' detected get an abundance of 0. This is the table behind
#' [sylph_taxon_plot()], and is useful for modelling on its own.
#'
#' Genomes match when `taxon` is found in their `rank` column, a regular
#' expression match ignoring case unless `fixed = TRUE`. With `rank =
#' "species"`, `taxon = "Clostridioides difficile"` matches *C. difficile*;
#' with `rank = "gtdb_taxonomy"` (after [sylph_aggregate()] with
#' `taxonomy`), `taxon = "g__Clostridioides"` matches the whole genus.
#'
#' **CLR.** With `clr = TRUE`, each sample's composition is first built from
#' the matching genomes, added together into one part, and every other
#' feature at `clr_rank` (by default each genome, `"accession"`); features
#' not detected in a sample are 0 there. Zeros are replaced with
#' `pseudocount`, and the CLR of the taxon is
#' \deqn{\log(x_{taxon}) - \frac{1}{D}\sum_{j=1}^{D} \log(x_j)}
#' over the sample's \eqn{D} parts. Because sylph reports only genomes
#' detected in at least one sample, \eqn{D} is the number of features
#' detected anywhere in `data`, and the CLR depends on which samples are
#' included and on the pseudocount; report both.
#'
#' @inheritParams sylph_heatmap
#' @param taxon Text (a regular expression unless `fixed = TRUE`) to look for
#'   in `rank`, e.g. `"Clostridioides difficile"`.
#' @param rank Column to search for `taxon`. Defaults to `"species"`. Any
#'   column works, e.g. `"genus"`, `"organism"`, `"gtdb_taxonomy"` or
#'   `"contig_name"`.
#' @param fixed If `TRUE`, match `taxon` exactly as written (case-sensitive,
#'   not a regular expression).
#' @param clr If `TRUE`, also return the CLR-transformed abundance; see
#'   Details.
#' @param clr_rank Column defining the other features of the composition for
#'   the CLR. Defaults to `"accession"` (each genome).
#' @param pseudocount Value that replaces zeros before the CLR. Defaults to
#'   half the smallest non-zero abundance in `data`.
#' @param keep Other columns to carry into the result, e.g. subject, group or
#'   date. They must have one value per sample.
#'
#' @return A tibble with one row per sample: the `sample` column, the `keep`
#'   columns, `abundance` (the summed abundance, %), `n_genomes` (the number
#'   of matching genomes detected), and with `clr = TRUE`, `clr`.
#' @seealso [sylph_taxon_plot()] to plot it.
#' @export
#' @examples
#' profiles <- sylph_aggregate(sylph_example("profiles"),
#'                             metadata = sylph_example("runs"))
#'
#' sylph_taxon_abundance(profiles, "Staphylococcus", rank = "genus",
#'                       keep = c("host_subject_id", "isolation_source"),
#'                       clr = TRUE)
sylph_taxon_abundance <- function(data, taxon, rank = "species",
                                  abundance = "taxonomic_abundance",
                                  sample = "sample_id", fixed = FALSE,
                                  clr = FALSE, clr_rank = "accession",
                                  pseudocount = NULL, keep = NULL) {
  check_data(data)
  for (arg in c("taxon", "rank", "abundance", "sample")) {
    check_string(get(arg), arg)
  }
  check_flag(fixed, "fixed")
  check_flag(clr, "clr")
  if (clr) check_string(clr_rank, "clr_rank")
  if (!is.null(keep) && !is.character(keep)) {
    stop("`keep` must be a character vector of column names.", call. = FALSE)
  }
  keep <- setdiff(keep, sample)
  check_cols(data, list(rank, abundance, sample, if (clr) clr_rank, keep))

  d <- tibble::tibble(
    sample = as.character(data[[sample]]),
    abundance = as.numeric(data[[abundance]]),
    match = grepl(taxon, data[[rank]], fixed = fixed,
                  ignore.case = !fixed),
    feature = if (clr) as.character(data[[clr_rank]]) else NA_character_
  )
  d$match[is.na(data[[rank]])] <- FALSE
  if (!any(d$match)) {
    warning("`taxon` \"", taxon, "\" matched no genomes in `", rank, "`.",
            call. = FALSE)
  }

  samples <- unique(d$sample[!is.na(d$sample)])
  out <- tibble::tibble(sample = samples)
  if (length(keep) > 0) {
    info <- dplyr::distinct(dplyr::bind_cols(
      tibble::tibble(sample = d$sample),
      tibble::as_tibble(data[keep])
    ))
    if (anyDuplicated(info$sample)) {
      stop("Each `keep` column must have one value per sample.",
           call. = FALSE)
    }
    out <- dplyr::left_join(out, info, by = "sample")
  }
  hits <- dplyr::summarise(
    d[d$match, ],
    abundance = sum(.data$abundance, na.rm = TRUE),
    n_genomes = dplyr::n(),
    .by = "sample"
  )
  out <- dplyr::left_join(out, hits, by = "sample")
  out$abundance[is.na(out$abundance)] <- 0
  out$n_genomes[is.na(out$n_genomes)] <- 0L

  if (clr) {
    if (is.null(pseudocount)) pseudocount <- default_pseudocount(d$abundance)
    target <- "..taxon.."
    d$feature[d$match] <- target
    d$feature[is.na(d$feature)] <- "..unclassified.."
    d <- d[!is.na(d$sample), ]
    m <- long_to_matrix(d, "sample", "feature", "abundance")
    if (!target %in% colnames(m)) {
      m <- cbind(m, stats::setNames(rep(0, nrow(m)), target))
      colnames(m)[ncol(m)] <- target
    }
    clr_m <- clr_rows(m, pseudocount)
    out$clr <- unname(clr_m[out$sample, target])
  }
  names(out)[1] <- sample
  out
}

#' Plot the abundance of one taxon
#'
#' Focused plots of the abundance of a single taxon (for example
#' *Clostridioides difficile*) across samples, as raw relative abundance (%)
#' or CLR-transformed (see [sylph_taxon_abundance()] for how it is computed).
#'
#' What is drawn depends on whether repeated samples are linked by `subject`:
#' \describe{
#'   \item{Without `subject`}{a box plot of the samples' abundance in each
#'     `group` (or all together), with the samples as points.}
#'   \item{With `subject`, `type = "trajectory"`}{each subject's samples
#'     joined by a line, in order. The x axis is `time` (a date or number,
#'     e.g. days since first sample) when given, otherwise the sample's
#'     position in the subject's series ("Sample 1", "Sample 2", ...),
#'     ordered by `time` or else by `sample`. With `group`, one panel per
#'     group.}
#'   \item{With `subject`, `type = "change"`}{the change in abundance from
#'     each subject's first to last sample, per `group`. Subjects with a
#'     single sample are left out.}
#'   \item{With `subject`, `type = "both"`}{the trajectory and change plots
#'     side by side (combined with patchwork).}
#' }
#'
#' @inheritParams sylph_taxon_abundance
#' @param subject Optional column identifying the subject, to link a
#'   subject's repeated samples.
#' @param group Optional column of subject or sample groups (e.g. cases and
#'   controls, or sampling sites), for colours and panels.
#' @param time Optional column giving each sample's time (a `Date`, date
#'   text, or number), used to order and place a subject's samples.
#' @param type With `subject`: `"trajectory"`, `"change"` or `"both"`. Ignored
#'   without `subject`.
#' @param taxon_label Name of the taxon for the axis title. Defaults to
#'   `taxon`.
#' @param italic If `TRUE` (the default), `taxon_label` is set in italics.
#' @param palette A viridis palette option for the group colours.
#'
#' @return A ggplot object (for `type = "both"`, a patchwork object). The
#'   per-sample values are in the `data` element of the (first) plot.
#' @seealso [sylph_taxon_abundance()] for the values, and [sylph_heatmap()]
#'   for many taxa at once.
#' @export
#' @examples
#' profiles <- sylph_aggregate(sylph_example("profiles"),
#'                             metadata = sylph_example("runs"))
#'
#' # Staphylococcus epidermidis by swab type
#' sylph_taxon_plot(profiles, "Staphylococcus epidermidis",
#'                  group = "isolation_source")
#'
#' # CLR-transformed, genus level
#' sylph_taxon_plot(profiles, "Escherichia", rank = "genus", clr = TRUE,
#'                  group = "isolation_source")
#'
#' # repeated samples per subject, over time
#' sylph_taxon_plot(profiles, "Staphylococcus", rank = "genus",
#'                  subject = "host_subject_id", time = "collection_date",
#'                  type = "both")
#'
#' \dontrun{
#' # recurrent vs cleared C. difficile infection, two tests per subject
#' sylph_taxon_plot(profiles, "Clostridioides difficile",
#'                  subject = "rcdi_subject_id", group = "subject_category",
#'                  time = "collection_date", clr = TRUE, type = "both")
#' }
sylph_taxon_plot <- function(data, taxon, rank = "species",
                             abundance = "taxonomic_abundance",
                             sample = "sample_id", subject = NULL,
                             group = NULL, time = NULL,
                             type = c("trajectory", "change", "both"),
                             clr = FALSE, clr_rank = "accession",
                             pseudocount = NULL, fixed = FALSE,
                             taxon_label = taxon, italic = TRUE,
                             palette = "turbo") {
  check_string(subject, "subject", null_ok = TRUE)
  check_string(group, "group", null_ok = TRUE)
  check_string(time, "time", null_ok = TRUE)
  check_string(taxon_label, "taxon_label")
  check_flag(italic, "italic")
  type <- match.arg(type)

  vals <- sylph_taxon_abundance(
    data, taxon = taxon, rank = rank, abundance = abundance, sample = sample,
    fixed = fixed, clr = clr, clr_rank = clr_rank, pseudocount = pseudocount,
    keep = unique(c(subject, group, time))
  )
  vals$.sample <- vals[[sample]]
  vals$.y <- if (clr) vals$clr else vals$abundance
  vals$.group <- if (is.null(group)) "All samples" else
    as.character(vals[[group]])

  name <- if (italic) md_italic(taxon_label) else taxon_label
  y_lab <- if (clr) {
    paste0(name, " abundance<br>(CLR-transformed)")
  } else {
    paste0(name, " ", tolower(abundance_label(abundance)), " (%)")
  }
  colour_scale <- ggplot2::scale_colour_viridis_d(option = palette,
                                                  begin = 0.1, end = 0.9)

  if (is.null(subject)) {
    p <- ggplot2::ggplot(vals, ggplot2::aes(x = .data$.group, y = .data$.y,
                                            colour = .data$.group)) +
      ggplot2::geom_boxplot(outlier.shape = NA, width = 0.5) +
      ggplot2::geom_point(position = ggplot2::position_jitter(
        width = 0.15, height = 0, seed = 16
      )) +
      colour_scale +
      ggplot2::labs(x = NULL, y = y_lab)
    return(taxon_theme(p))
  }

  vals$.subject <- as.character(vals[[subject]])
  vals <- vals[!is.na(vals$.subject), ]
  if (!is.null(time)) {
    vals$.time <- vals[[time]]
    if (!is.numeric(vals$.time)) vals$.time <- as_date(vals$.time)
  } else {
    vals$.time <- NA
  }
  vals <- dplyr::arrange(vals, .data$.subject, .data$.time, .data$.sample)
  vals <- dplyr::mutate(vals, .order = dplyr::row_number(),
                        .n = dplyr::n(), .by = ".subject")
  groups_per_subject <- dplyr::summarise(
    vals, n = dplyr::n_distinct(.data$.group), .by = ".subject"
  )
  if (any(groups_per_subject$n > 1)) {
    warning("Some subjects have samples in more than one `group`; the ",
            "change plot uses each subject's first sample's group.",
            call. = FALSE)
  }

  # trajectory
  use_time <- !is.null(time) && !all(is.na(vals$.time))
  traj_data <- vals
  traj_data$.x <- if (use_time) traj_data$.time else
    factor(paste("Sample", traj_data$.order),
           levels = paste("Sample", seq_len(max(traj_data$.order))))
  p_traj <- ggplot2::ggplot(
    traj_data,
    ggplot2::aes(x = .data$.x, y = .data$.y, colour = .data$.group)
  ) +
    ggplot2::geom_line(ggplot2::aes(group = .data$.subject), alpha = 0.3) +
    ggplot2::geom_point() +
    colour_scale +
    ggplot2::labs(x = if (use_time) pretty_name(time) else NULL, y = y_lab)
  if (!is.null(group)) {
    p_traj <- p_traj + ggplot2::facet_wrap(ggplot2::vars(.data$.group))
  }
  p_traj <- taxon_theme(p_traj)
  if (type == "trajectory") return(p_traj)

  # change, first to last sample
  change <- dplyr::summarise(
    vals[vals$.n > 1, ],
    .group = dplyr::first(.data$.group),
    .change = dplyr::last(.data$.y) - dplyr::first(.data$.y),
    .by = ".subject"
  )
  n_single <- length(unique(vals$.subject[vals$.n == 1]))
  if (n_single > 0) {
    message(n_single, " subject(s) with a single sample were left out of ",
            "the change plot.")
  }
  if (nrow(change) == 0) {
    stop("No subject has more than one sample, so there is no change to ",
         "plot. Use `type = \"trajectory\"`.", call. = FALSE)
  }
  change_lab <- paste0("Change in ", y_lab)
  if (!clr) change_lab <- sub(" \\(%\\)$", "<br>(percentage points)",
                              change_lab)
  p_change <- ggplot2::ggplot(
    change, ggplot2::aes(x = .data$.group, y = .data$.change,
                         colour = .data$.group)
  ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                        colour = "grey50") +
    change_points() +
    colour_scale +
    ggplot2::labs(x = NULL, y = change_lab)
  p_change <- taxon_theme(p_change)
  if (type == "change") return(p_change)

  patchwork::wrap_plots(p_traj, p_change, widths = c(2, 1))
}

change_points <- function() {
  if (requireNamespace("ggbeeswarm", quietly = TRUE)) {
    ggbeeswarm::geom_beeswarm(shape = 21, size = 2)
  } else {
    ggplot2::geom_point(
      shape = 21, size = 2,
      position = ggplot2::position_jitter(width = 0.15, height = 0, seed = 16)
    )
  }
}

taxon_theme <- function(p) {
  p +
    ggplot2::theme_bw() +
    ggplot2::theme(
      legend.position = "none",
      axis.title.y = ggtext::element_markdown(colour = "black"),
      axis.title.x = ggtext::element_markdown(colour = "black"),
      axis.text = ggplot2::element_text(colour = "black"),
      strip.background = ggplot2::element_rect(fill = "white")
    )
}
