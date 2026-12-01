example_profiles <- function() {
  suppressWarnings(sylph_aggregate(sylph_example("profiles"),
                                   metadata = sylph_example("runs")))
}

# A tiny two-test-per-subject cohort, in the shape of sylph_aggregate()'s
# output.
toy_cohort <- function() {
  tibble::tibble(
    sample_id = rep(c("a1", "a2", "b1", "b2", "c1"), each = 2),
    subject = rep(c("A", "A", "B", "B", "C"), each = 2),
    group = rep(c("case", "case", "control", "control", "control"), each = 2),
    collection_date = rep(c("2025-01-01", "2025-01-08", "2025-02-01",
                            "2025-03-01", "2025-01-15"), each = 2),
    accession = rep(c("GCF_1.1", "GCF_2.1"), 5),
    species = rep(c("Clostridioides difficile", "Escherichia coli"), 5),
    taxonomic_abundance = c(10, 90, 0.5, 99.5, 50, 50, 1, 99, 20, 80)
  )
}
