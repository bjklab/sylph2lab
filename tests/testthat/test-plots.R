test_that("sylph_timeline() plots one point per sample", {
  p <- example_profiles()
  g <- sylph_timeline(p, site = "isolation_source")
  expect_s3_class(g, "ggplot")
  expect_equal(nrow(g$data), 18)
  expect_silent(ggplot2::ggplot_build(g))

  runs <- utils::read.csv(sylph_example("runs"))
  g <- sylph_timeline(runs, sample = "run_accession", x_axis = "calendar-day")
  expect_equal(nrow(g$data), nrow(runs))
  expect_s3_class(g$data$x, "Date")
  # same-day samples are spread vertically, not stacked
  expect_equal(anyDuplicated(g$data[c("subject", "x", "y")]), 0)
  expect_true(any(grepl("GOL_001<br>\\(6 samples\\)", g$data$label)))
  expect_true(any(grepl("GOL_034<br>\\(1 sample\\)", g$data$label)))
  expect_silent(ggplot2::ggplot_build(g))
})

test_that("sylph_timeline() x_axis sets day 0 per subject or per study", {
  d <- toy_cohort()   # A: Jan 1, Jan 8; B: Feb 1, Mar 1; C: Jan 15
  x_of <- function(g) {
    x <- unique(g$data[c("sample", "x")])
    stats::setNames(x$x, x$sample)
  }

  g <- sylph_timeline(d, subject = "subject")
  expect_equal(x_of(g)[c("a1", "a2", "b1", "b2", "c1")],
               c(a1 = 0, a2 = 7, b1 = 0, b2 = 28, c1 = 0))
  expect_equal(g$labels$x, "Days since subject's first sample")

  g <- sylph_timeline(d, subject = "subject", x_axis = "study-day")
  expect_equal(x_of(g)[c("a1", "a2", "b1", "b2", "c1")],
               c(a1 = 0, a2 = 7, b1 = 31, b2 = 59, c1 = 14))
  expect_equal(g$labels$x, "Days since study's first sample")
  expect_silent(ggplot2::ggplot_build(g))

  g <- sylph_timeline(d, subject = "subject", x_axis = "calendar")
  expect_s3_class(g$data$x, "Date")
  expect_equal(g$labels$x, "Collection date")

  expect_error(sylph_timeline(d, subject = "subject", x_axis = "week"),
               "should be one of")
})

test_that("sylph_timeline() colours by site, subject or a subject feature", {
  d <- toy_cohort()
  d$site <- rep(c("stool", "skin", "stool", "skin", "stool"), each = 2)
  d$age <- c(a = 40, b = 65, c = 52)[substr(d$sample_id, 1, 1)]

  # default: the site column, or the subject without one
  g <- sylph_timeline(d, subject = "subject", site = "site")
  expect_equal(rlang::as_label(g$layers[[2]]$mapping$fill), "site")
  expect_equal(g$labels$fill, "Site")
  g <- sylph_timeline(d, subject = "subject")
  expect_equal(rlang::as_label(g$layers[[2]]$mapping$fill), "subject")

  # a subject-level column
  g <- sylph_timeline(d, subject = "subject", site = "site",
                      color_var = "group")
  expect_equal(rlang::as_label(g$layers[[2]]$mapping$fill), "feature")
  expect_equal(g$labels$fill, "Group")
  fs <- unique(g$data[c("subject", "feature")])
  expect_equal(fs$feature[order(fs$subject)], c("case", "control", "control"))
  expect_silent(ggplot2::ggplot_build(g))

  # numeric features get a continuous scale
  g <- sylph_timeline(d, subject = "subject", color_var = "age",
                      color_label = "Age (years)")
  expect_equal(g$labels$fill, "Age (years)")
  expect_true(inherits(g$scales$get_scales("fill"), "ScaleContinuous"))
  expect_silent(ggplot2::ggplot_build(g))

  # a vector, one value per row
  arm <- ifelse(d$subject == "A", "drug", "placebo")
  g <- sylph_timeline(d, subject = "subject", color_var = arm)
  expect_equal(g$labels$fill, "Subject feature")
  expect_equal(unique(g$data$feature[g$data$subject == "A"]), "drug")
  g <- sylph_timeline(d, subject = "subject", color_var = arm,
                      color_label = "Arm")
  expect_equal(g$labels$fill, "Arm")

  # errors and warnings
  expect_error(sylph_timeline(d, subject = "subject", color_var = "site"),
               NA)
  expect_error(sylph_timeline(d, subject = "subject", color_var = "nope"),
               "not found")
  expect_error(sylph_timeline(d, subject = "subject", color_var = arm[-1]),
               "one value per row")
  expect_error(sylph_timeline(d, subject = "subject", color_var = "accession"),
               "varies within 3 subject")
  expect_warning(sylph_timeline(d, subject = "subject", color_label = "X"),
                 "ignored")
})

test_that("sylph_timeline() facets by site or a subject feature", {
  d <- toy_cohort()   # A: case; B, C: control
  d$site <- rep(c("stool", "skin", "stool", "skin", "stool"), each = 2)
  panels <- function(g) {
    b <- ggplot2::ggplot_build(g)
    as.character(b$layout$layout$facet)
  }
  rows_in <- function(g, panel) {
    r <- unique(g$data[g$data$facet == panel, c("subject", "row")])
    r$subject[order(-r$row)]
  }

  # no facets by default
  g <- sylph_timeline(d, subject = "subject")
  expect_s3_class(g$facet, "FacetNull")

  # a subject-level column: one panel per value, one column
  g <- sylph_timeline(d, subject = "subject", facet_var = "group")
  expect_s3_class(g$facet, "FacetWrap")
  expect_equal(g$facet$params$ncol, 1)
  expect_equal(panels(g), c("case", "control"))
  expect_equal(rows_in(g, "case"), "A")
  expect_equal(rows_in(g, "control"), c("C", "B"))   # by first sample
  expect_s3_class(g$theme$strip.background, "element_blank")
  expect_silent(ggplot2::ggplot_build(g))

  # "site": a subject sampled at two sites appears in both panels
  g <- sylph_timeline(d, subject = "subject", site = "site",
                      facet_var = "site")
  expect_equal(panels(g), c("skin", "stool"))
  expect_equal(rows_in(g, "skin"), c("A", "B"))
  expect_equal(rows_in(g, "stool"), c("A", "C", "B"))
  expect_equal(nrow(g$data), 5)
  expect_error(sylph_timeline(d, subject = "subject", facet_var = "site"),
               "needs a `site`")

  # a vector, with factor levels setting the panel order and NA last
  arm <- factor(ifelse(d$subject == "A", "drug", "placebo"),
                levels = c("placebo", "drug"))
  arm[d$subject == "C"] <- NA
  g <- sylph_timeline(d, subject = "subject", facet_var = arm,
                      color_var = "group")
  expect_equal(panels(g), c("placebo", "drug", "(missing)"))
  expect_equal(rows_in(g, "(missing)"), "C")
  expect_silent(ggplot2::ggplot_build(g))

  # errors
  expect_error(sylph_timeline(d, subject = "subject", facet_var = "nope"),
               "`facet_var`.*not found")
  expect_error(sylph_timeline(d, subject = "subject", facet_var = "accession"),
               "`facet_var` must be a subject feature")
  expect_error(sylph_timeline(d, subject = "subject", facet_var = 1:3),
               "one value per row")
})

test_that("sylph_timeline() still accepts the deprecated `relative`", {
  d <- toy_cohort()
  expect_warning(g <- sylph_timeline(d, subject = "subject", relative = FALSE),
                 "deprecated")
  expect_s3_class(g$data$x, "Date")
  expect_warning(g <- sylph_timeline(d, subject = "subject", relative = TRUE),
                 "subject-day")
  expect_equal(max(g$data$x), 28)
  expect_error(sylph_timeline(d, subject = "subject", relative = TRUE,
                              x_axis = "study-day"), "not both")
})

test_that("sylph_timeline() drops undated samples with a warning", {
  d <- toy_cohort()
  d$collection_date[d$sample_id == "c1"] <- "missing"
  expect_warning(g <- sylph_timeline(d, subject = "subject"), "left out")
  expect_false("c1" %in% g$data$sample)
  expect_equal(g$data$day[g$data$sample == "a2"], 7)
  expect_error(sylph_timeline(d, subject = "nope"), "not found")
})

test_that("sylph_heatmap() aggregates, ranks and transforms", {
  p <- example_profiles()
  g <- sylph_heatmap(p, group = "isolation_source", top_n = 10)
  expect_s3_class(g, "ggplot")
  expect_equal(nlevels(g$data$taxon), 10)
  expect_equal(nrow(g$data), 18 * 10)
  expect_true(anyNA(g$data$value))      # undetected taxa
  expect_silent(ggplot2::ggplot_build(g))

  g <- sylph_heatmap(p, rank = "genus", transform = "clr", cluster = "both",
                     group = "isolation_source")
  expect_false(anyNA(g$data$value))
  expect_silent(ggplot2::ggplot_build(g))

  g <- sylph_heatmap(p, transform = "log10", top_n = Inf)
  expect_equal(nlevels(g$data$taxon), length(unique(p$species)))

  d <- toy_cohort()
  g <- sylph_heatmap(d)
  ab <- g$data$abundance[g$data$sample == "a1" &
                           g$data$taxon == "Escherichia coli"]
  expect_equal(ab, 90)
  expect_error(sylph_heatmap(d, group = "nope"), "not found")
})

test_that("sylph_taxon_abundance() sums matches and fills zeros", {
  d <- toy_cohort()
  d <- d[!(d$sample_id == "b1" & d$species == "Clostridioides difficile"), ]
  out <- sylph_taxon_abundance(d, "difficile", keep = c("subject", "group"),
                               clr = TRUE, pseudocount = 0.1)
  expect_equal(out$sample_id, c("a1", "a2", "b1", "b2", "c1"))
  expect_equal(out$abundance, c(10, 0.5, 0, 1, 20))
  expect_equal(out$n_genomes, c(1, 1, 0, 1, 1))
  expect_equal(out$clr[1], log(10) - mean(log(c(10, 90))))
  expect_equal(out$clr[3], log(0.1) - mean(log(c(0.1, 50))))
  expect_warning(sylph_taxon_abundance(d, "Nothing"), "matched no genomes")
  expect_error(sylph_taxon_abundance(d, "coli", keep = "accession"),
               "one value per sample")
})

test_that("sylph_taxon_plot() draws each layout", {
  d <- toy_cohort()
  g <- sylph_taxon_plot(d, "difficile", group = "group")
  expect_s3_class(g, "ggplot")
  expect_silent(ggplot2::ggplot_build(g))

  g <- sylph_taxon_plot(d, "difficile", subject = "subject", group = "group")
  expect_equal(levels(g$data$.x), c("Sample 1", "Sample 2"))
  expect_silent(ggplot2::ggplot_build(g))

  expect_message(
    g <- sylph_taxon_plot(d, "difficile", subject = "subject",
                          group = "group", time = "collection_date",
                          type = "change"),
    "single sample"
  )
  expect_equal(sort(g$data$.change), c(-49, -9.5))

  expect_message(
    g <- sylph_taxon_plot(d, "difficile", subject = "subject",
                          group = "group", clr = TRUE, type = "both"),
    "single sample"
  )
  expect_s3_class(g, "patchwork")

  single <- d[d$sample_id %in% c("a1", "c1"), ]
  expect_error(
    suppressMessages(sylph_taxon_plot(single, "difficile",
                                      subject = "subject", type = "change")),
    "No subject has more than one sample"
  )
})

test_that("sylph_heatmap() wraps long labels unless feature_label_wrap = FALSE", {
  long <- "Faecaligallichristensenella faecipullorum"
  d <- tibble::tibble(sample_id = c("A", "A", "B"),
                      species = c(long, "Escherichia coli", "Escherichia coli"),
                      taxonomic_abundance = c(40, 60, 100))
  y_labels <- function(p) {
    sc <- ggplot2::ggplot_build(p)$layout$panel_scales_y[[1]]
    sc$get_labels()
  }

  labs <- y_labels(sylph_heatmap(d))
  expect_true("Faecaligallichristensenella\nfaecipullorum" %in% labs)
  expect_true("Escherichia coli" %in% labs)
  expect_true(all(nchar(unlist(strsplit(labs, "\n"))) <= 40))
  expect_true(all(lengths(strsplit(labs, "\n")) <= 2))

  labs <- y_labels(sylph_heatmap(d, feature_label_wrap = FALSE))
  expect_true(long %in% labs)

  # GTDB lineages break after a semicolon, between ranks
  lineage <- paste0("d__Bacteria;p__Bacillota;c__Bacilli;",
                    "o__Staphylococcales;f__Staphylococcaceae;",
                    "g__Staphylococcus;s__Staphylococcus epidermidis")
  d$gtdb_taxonomy <- c(lineage, "d__Bacteria;s__Escherichia coli",
                       "d__Bacteria;s__Escherichia coli")
  labs <- y_labels(sylph_heatmap(d, rank = "gtdb_taxonomy"))
  wrapped <- labs[grepl("Staphylococcus", labs)]
  expect_equal(gsub("\n", "", wrapped), lineage)
  expect_length(strsplit(wrapped, "\n")[[1]], 2)
  expect_match(wrapped, ";\n")
  expect_true("d__Bacteria;s__Escherichia coli" %in% labs)

  expect_error(sylph_heatmap(d, feature_label_wrap = NA), "TRUE or FALSE")
})
