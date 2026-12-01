test_that("profiles are read and combined from a directory", {
  p <- sylph_aggregate(sylph_example("profiles"))
  expect_s3_class(p, "tbl_df")
  expect_equal(nrow(p), 1280)
  expect_equal(length(unique(p$sample_id)), 18)
  expect_true(all(c("sample_id", "accession", "organism", "genus", "species",
                    "taxonomic_abundance", "adjusted_ani", "contig_name",
                    "ani_5_95_percentile") %in% names(p)))
  expect_type(p$taxonomic_abundance, "double")
  expect_true(all(grepl("^GC[AF]_[0-9]+\\.[0-9]+$", p$accession)))
  expect_equal(p$organism[p$accession == "GCF_006742205.1"][1],
               "Staphylococcus epidermidis")
  expect_true(all(p$taxonomy_source == "contig_name"))
})

test_that("file vectors and data frames give the same result", {
  files <- list.files(sylph_example("profiles"), full.names = TRUE)
  from_dir <- sylph_aggregate(sylph_example("profiles"))
  expect_equal(sylph_aggregate(files), from_dir)
  raw <- do.call(rbind, lapply(files, utils::read.delim, check.names = FALSE,
                               colClasses = "character"))
  expect_equal(sylph_aggregate(raw), from_dir)
})

test_that("metadata is joined by run accession", {
  p <- sylph_aggregate(sylph_example("profiles"),
                       metadata = sylph_example("runs"))
  expect_false(anyNA(p$host_subject_id))
  expect_true("organism_metadata" %in% names(p))  # clash with run table
  expect_equal(unique(p$isolation_source[p$sample_id == "SRR41520873"]),
               "Groin Swab")
})

test_that("unmatched samples are kept with a warning", {
  runs <- utils::read.csv(sylph_example("runs"))
  runs <- runs[runs$run_accession != "SRR41520873", ]
  expect_warning(
    p <- sylph_aggregate(sylph_example("profiles"), metadata = runs),
    "1 sample\\(s\\) have no row"
  )
  expect_true(all(is.na(p$host_subject_id[p$sample_id == "SRR41520873"])))
})

test_that("duplicated metadata rows are an error", {
  runs <- utils::read.csv(sylph_example("runs"))
  expect_error(sylph_aggregate(sylph_example("profiles"),
                               metadata = rbind(runs, runs[1, ])),
               "one row per sample")
  expect_error(sylph_aggregate(sylph_example("profiles"),
                               metadata = runs, metadata_id = "nope"),
               "not found")
})

test_that("GTDB taxonomy is joined, with RS_/GB_ prefixes removed", {
  expect_message(
    p <- sylph_aggregate(sylph_example("profiles"),
                         taxonomy = test_path("fixtures", "taxonomy.tsv.gz")),
    "not found in `taxonomy`"
  )
  epi <- p[p$accession == "GCF_006742205.1", ]
  expect_true(all(epi$taxonomy_source == "gtdb"))
  expect_equal(unique(epi$family), "Staphylococcaceae")
  expect_equal(unique(epi$species), "Staphylococcus epidermidis")
  other <- p[p$accession != "GCF_006742205.1", ]
  expect_true(all(other$taxonomy_source == "contig_name"))
  expect_equal(other$species, other$organism)

  tax <- sylph2lab:::read_gtdb_taxonomy(test_path("fixtures",
                                                  "taxonomy.tsv.gz"))
  expect_equal(tax$accession, c("GCF_006742205.1", "GCA_000000001.1"))
  expect_true(is.na(tax$species[2]))  # empty "s__"
  expect_equal(tax$genus[2], "Clostridioides")
})

test_that("sample IDs are cleaned or extracted", {
  id <- sylph2lab:::sylph_sample_id
  expect_equal(id(c("SRR1", "demux/S-01_R1.fastq.gz", "x/S-02.paired.sylsp",
                    "S-03_S12_R1_001.fq.gz")),
               c("SRR1", "S-01", "S-02", "S-03_S12"))
  expect_equal(id("a/demux/demux/S.1_R1.fastq.gz",
                  "(?<=demux/demux/).*?(?=_R1)"), "S.1")
  expect_warning(out <- id("nomatch", "^zzz"), "did not match")
  expect_true(is.na(out))
})

test_that("organism labels are cleaned from contig names", {
  org <- sylph2lab:::organism_from_contig(c(
    "NZ_AP019721.1 Staphylococcus epidermidis strain NBRC 100911",
    "CAJ1.1 MAG: Candidatus Foo bar",
    "X1.1 uncultured [Clostridium] innocuum isolate"
  ))
  expect_equal(org, c("Staphylococcus epidermidis", "Foo bar",
                      "Clostridium innocuum"))
})

test_that("bad input is reported", {
  expect_error(sylph_aggregate(tempdir()), "No sylph profiles")
  expect_error(sylph_aggregate("no/such/file.tsv"), "not found")
  expect_error(sylph_aggregate(data.frame(x = 1)), "Columns? not found")
})

test_that("the example GTDB taxonomy assigns bacteria and archaea", {
  tax <- sylph_example("taxonomy")
  expect_length(tax, 2)
  expect_true(all(file.exists(tax)))

  p <- sylph_aggregate(sylph_example("profiles"), taxonomy = tax)
  expect_true(all(p$taxonomy_source == "gtdb"))
  expect_setequal(unique(p$domain), c("Bacteria", "Archaea"))

  arc <- p[p$domain == "Archaea", ]
  expect_true(nrow(arc) >= 1)
  expect_true(all(grepl("^d__Archaea;", arc$gtdb_taxonomy)))
  expect_true(all(arc$accession == "GCF_000016525.1"))
  expect_equal(unique(arc$species), "Methanocatella smithii")

  bac <- p[p$domain == "Bacteria", ]
  expect_true(all(grepl("^d__Bacteria;", bac$gtdb_taxonomy)))
  expect_true("Staphylococcus epidermidis" %in% bac$species)

  # each file on its own assigns only its own domain
  p_bac <- suppressMessages(sylph_aggregate(sylph_example("profiles"),
                                            taxonomy = tax[1]))
  expect_equal(sum(p_bac$taxonomy_source == "contig_name"), nrow(arc))
})
