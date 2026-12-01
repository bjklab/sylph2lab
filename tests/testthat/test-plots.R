test_that("sylph_timeline() plots one point per sample", {
  p <- example_profiles()
  g <- sylph_timeline(p, site = "isolation_source")
  expect_s3_class(g, "ggplot")
  expect_equal(nrow(g$data), 18)
  expect_silent(ggplot2::ggplot_build(g))

  runs <- utils::read.csv(sylph_example("runs"))
  g <- sylph_timeline(runs, sample = "run_accession", relative = FALSE)
  expect_equal(nrow(g$data), nrow(runs))
  expect_s3_class(g$data$x, "Date")
  # same-day samples are spread vertically, not stacked
  expect_equal(anyDuplicated(g$data[c("subject", "x", "y")]), 0)
  expect_true(any(grepl("GOL_001<br>\\(6 samples\\)", g$data$label)))
  expect_true(any(grepl("GOL_034<br>\\(1 sample\\)", g$data$label)))
  expect_silent(ggplot2::ggplot_build(g))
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
