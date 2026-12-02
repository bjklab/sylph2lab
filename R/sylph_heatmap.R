#' Plot a heatmap of sylph abundances
#'
#' Draws a samples x taxa heatmap with [ggplot2::geom_tile()]. Abundances
#' are first summed within each sample at the chosen taxonomic `rank` (so,
#' for example, all genomes of a genus are added together), and the `top_n`
#' taxa with the highest mean abundance across samples are shown.
#'
#' `transform` sets what the tiles show:
#' \describe{
#'   \item{`"none"`}{the abundance (%). Taxa not detected in a sample are
#'     drawn in grey.}
#'   \item{`"log10"`}{log10 of the abundance. Taxa not detected in a sample
#'     are drawn in grey.}
#'   \item{`"clr"`}{the centred log-ratio (CLR) of the abundance, computed
#'     per sample over *all* taxa at `rank` (not only the `top_n` shown),
#'     after replacing zeros with `pseudocount`. Undetected taxa get a
#'     (low) CLR value rather than grey.}
#' }
#'
#' @param data A data frame from [sylph_aggregate()], or any data frame with
#'   sample, taxon and abundance columns, one row per sample and genome.
#' @param rank Column to aggregate and label taxa by, e.g. `"species"`
#'   (the default), `"genus"`, `"family"`, `"organism"` or `"accession"`.
#'   Missing values are shown as `"Unclassified"`.
#' @param abundance Abundance column: `"taxonomic_abundance"` (the default)
#'   or `"sequence_abundance"`.
#' @param sample Column identifying the sample. Defaults to `"sample_id"`.
#' @param group Optional column of sample groups (e.g. `"isolation_source"`
#'   or `"host_subject_id"`). Samples are split into side-by-side panels by
#'   group.
#' @param sample_label Optional column to label the samples with on the x
#'   axis, instead of `sample`. It must have one value per sample.
#' @param feature_label_wrap If `TRUE` (the default), taxon labels on the y
#'   axis that are longer than 40 characters are wrapped onto two lines, at
#'   about 40 characters, or wider for labels too long to fit two lines of
#'   40. Labels break at spaces (e.g. "Faecaligallichristensenella" /
#'   "faecipullorum") or after semicolons, so GTDB lineages
#'   (`rank = "gtdb_taxonomy"`) break between ranks, with the semicolon at
#'   the end of the first line. A label with nowhere to break is left whole.
#'   Wrapping leaves more of the plot's width for the tiles, so that narrow
#'   panels and sample labels fit, but two-line labels need taller rows: if
#'   neighbouring labels overlap, make the plot taller. `FALSE` keeps each
#'   label on one line.
#' @param top_n Number of taxa to show, those with the highest mean
#'   abundance across samples. `Inf` shows all.
#' @param transform `"none"`, `"log10"` or `"clr"`; see Details.
#' @param pseudocount Value that replaces zeros before the CLR transform.
#'   Defaults to half the smallest non-zero abundance in `data`.
#' @param cluster Order taxa and/or samples by hierarchical clustering
#'   ([stats::hclust()] on Euclidean distances of the plotted values):
#'   `"none"` (the default), `"taxa"`, `"samples"` or `"both"`. Unclustered
#'   taxa are ordered by mean abundance, and unclustered samples as they
#'   appear in `data`. With `group`, samples are clustered within each
#'   panel.
#' @param palette A viridis palette option for the fill scale.
#' @param italic If `TRUE`, taxon labels are set in italics. Defaults to
#'   `TRUE` for `rank` `"genus"`, `"species"` or `"organism"`.
#'
#' @return A ggplot object. The plotted values are in its `data` element,
#'   with columns `sample`, `taxon`, `abundance` and `value`.
#' @seealso [sylph_aggregate()] to make `data`, and [sylph_taxon_plot()] to
#'   focus on a single taxon.
#' @export
#' @examples
#' profiles <- sylph_aggregate(sylph_example("profiles"),
#'                             metadata = sylph_example("runs"))
#'
#' sylph_heatmap(profiles, group = "isolation_source")
#'
#' # genus level, log10 scale, clustered taxa
#' sylph_heatmap(profiles, rank = "genus", top_n = 15, transform = "log10",
#'               cluster = "taxa", group = "isolation_source")
#'
#' # CLR-transformed species abundances, samples labelled by subject
#' profiles$label <- paste(profiles$host_subject_id, profiles$sample_id)
#' sylph_heatmap(profiles, transform = "clr", sample_label = "label",
#'               cluster = "both")
sylph_heatmap <- function(data, rank = "species",
                          abundance = "taxonomic_abundance",
                          sample = "sample_id", group = NULL,
                          sample_label = NULL, feature_label_wrap = TRUE,
                          top_n = 30,
                          transform = c("none", "log10", "clr"),
                          pseudocount = NULL,
                          cluster = c("none", "taxa", "samples", "both"),
                          palette = "viridis", italic = NULL) {
  check_data(data)
  for (arg in c("rank", "abundance", "sample")) {
    check_string(get(arg), arg)
  }
  check_string(group, "group", null_ok = TRUE)
  check_string(sample_label, "sample_label", null_ok = TRUE)
  check_cols(data, list(rank, abundance, sample, group, sample_label))
  transform <- match.arg(transform)
  cluster <- match.arg(cluster)
  if (!is.numeric(top_n) || length(top_n) != 1 || is.na(top_n) || top_n < 1) {
    stop("`top_n` must be a positive number.", call. = FALSE)
  }
  if (is.null(italic)) italic <- rank %in% c("genus", "species", "organism")
  check_flag(italic, "italic")
  check_flag(feature_label_wrap, "feature_label_wrap")

  long <- tibble::tibble(
    sample = as.character(data[[sample]]),
    taxon = as.character(data[[rank]]),
    abundance = as.numeric(data[[abundance]])
  )
  long$taxon[is.na(long$taxon) | !nzchar(long$taxon)] <- "Unclassified"
  long <- long[!is.na(long$sample), ]
  if (nrow(long) == 0) stop("`data` has no rows to plot.", call. = FALSE)

  m <- long_to_matrix(long, "sample", "taxon", "abundance")

  # values to plot, over all taxa
  values <- switch(transform,
    none = replace(m, m <= 0, NA),
    log10 = replace(log10(m), m <= 0, NA),
    clr = {
      if (is.null(pseudocount)) pseudocount <- default_pseudocount(m)
      clr_rows(m, pseudocount)
    }
  )

  means <- colMeans(m)
  taxa <- names(sort(means, decreasing = TRUE))
  taxa <- utils::head(taxa, min(top_n, length(taxa)))
  m <- m[, taxa, drop = FALSE]
  values <- values[, taxa, drop = FALSE]

  # sample groups and labels, one per sample
  sample_info <- tibble::tibble(sample = rownames(m))
  extra <- unique(c(group, sample_label))
  if (length(extra) > 0) {
    info <- dplyr::distinct(tibble::tibble(
      sample = as.character(data[[sample]]),
      !!!lapply(stats::setNames(extra, extra),
                function(col) as.character(data[[col]]))
    ))
    if (anyDuplicated(info$sample)) {
      stop("`group` and `sample_label` must have one value per sample.",
           call. = FALSE)
    }
    sample_info <- dplyr::left_join(sample_info, info, by = "sample")
  }

  # orders
  filled <- values
  filled[is.na(filled)] <- if (transform == "clr") 0 else
    min(values, na.rm = TRUE) - 1
  taxon_order <- if (cluster %in% c("taxa", "both") && ncol(m) > 2) {
    taxa[stats::hclust(stats::dist(t(filled)))$order]
  } else {
    taxa
  }
  sample_order <- rownames(m)
  if (cluster %in% c("samples", "both")) {
    groups <- if (is.null(group)) rep("all", nrow(m)) else
      sample_info[[group]]
    sample_order <- unlist(lapply(split(rownames(m), groups), function(s) {
      if (length(s) > 2) {
        s[stats::hclust(stats::dist(filled[s, , drop = FALSE]))$order]
      } else {
        s
      }
    }), use.names = FALSE)
  }

  plot_data <- tibble::tibble(
    sample = rep(rownames(m), times = ncol(m)),
    taxon = rep(colnames(m), each = nrow(m)),
    abundance = as.vector(m),
    value = as.vector(values)
  )
  plot_data <- dplyr::left_join(plot_data, sample_info, by = "sample")
  plot_data$taxon <- factor(plot_data$taxon, levels = rev(taxon_order))
  plot_data$sample <- factor(plot_data$sample, levels = sample_order)

  x_labels <- ggplot2::waiver()
  if (!is.null(sample_label)) {
    x_labels <- stats::setNames(sample_info[[sample_label]],
                                sample_info$sample)
  }
  y_labels <- if (feature_label_wrap) {
    function(x) wrap_label(x, width = 40)
  } else {
    ggplot2::waiver()
  }
  fill_label <- switch(transform,
    none = paste0(abundance_label(abundance), " (%)"),
    log10 = paste0("log10 ", tolower(abundance_label(abundance))),
    clr = paste0(abundance_label(abundance), "\n(CLR)")
  )

  p <- ggplot2::ggplot(plot_data,
                       ggplot2::aes(x = .data$sample, y = .data$taxon,
                                    fill = .data$value)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.2) +
    ggplot2::scale_fill_viridis_c(option = palette, na.value = "grey92") +
    ggplot2::scale_x_discrete(labels = x_labels, expand = c(0, 0)) +
    ggplot2::scale_y_discrete(labels = y_labels, expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL, fill = fill_label) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5,
                                          colour = "black"),
      axis.text.y = ggplot2::element_text(
        face = if (italic) "italic" else "plain", colour = "black"
      ),
      strip.background = ggplot2::element_rect(fill = "white"),
      legend.position = "right"
    )
  if (!is.null(group)) {
    p <- p + ggplot2::facet_grid(
      cols = ggplot2::vars(.data[[group]]), scales = "free_x",
      space = "free_x"
    )
  }
  p
}

abundance_label <- function(abundance) {
  switch(abundance,
    taxonomic_abundance = "Taxonomic abundance",
    sequence_abundance = "Sequence abundance",
    abundance
  )
}
