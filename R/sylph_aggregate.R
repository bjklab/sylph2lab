#' Combine sylph profiles and join sample metadata and taxonomy
#'
#' Reads sylph profiles (one `<id>_profiling.tsv` file per sample, as written
#' by `sra2lab::sylph_runs()`, `sylph_stream()` and `sylph_local()`, or one
#' combined `sylph profile` output), combines them into one tibble with a row
#' per sample and detected genome, and joins sample metadata and, optionally,
#' GTDB taxonomy.
#'
#' The steps are:
#' \enumerate{
#'   \item **Read.** Every profile is read and the tables are stacked. Column
#'     names are converted to snake_case (`Taxonomic_abundance` becomes
#'     `taxonomic_abundance`, `ANI_5-95_percentile` becomes
#'     `ani_5_95_percentile`). Profiles with no detections (header only)
#'     contribute no rows.
#'   \item **Sample IDs.** A `sample_id` column is made from `sample_file`.
#'     By default, the directory and the read or sketch file extension are
#'     removed (`demux/S-01_R1.fastq.gz` and `S-01.paired.sylsp` both become
#'     `S-01`); profiles from sra2lab already hold just the run accession or
#'     specimen ID. Give `sample_pattern`, a regular expression, to extract
#'     the ID instead, e.g. `"(?<=demux/).*?(?=_R1)"`.
#'   \item **Genome labels.** `accession` (the NCBI assembly accession,
#'     e.g. `GCF_006742205.1`) is taken from `genome_file`, and `organism`
#'     (e.g. `Staphylococcus epidermidis`) from `contig_name`, after dropping
#'     the contig accession and prefixes such as `MAG:`, `uncultured` and
#'     `Candidatus`. `organism` is only a rough label: NCBI names can differ
#'     from GTDB's.
#'   \item **Taxonomy.** With `taxonomy`, the GTDB taxonomy is joined by
#'     `accession` and split into `domain`, `phylum`, `class`, `order`,
#'     `family`, `genus` and `species` (without the `d__`, `p__`, ...
#'     prefixes); the full string is kept as `gtdb_taxonomy`. GTDB lists
#'     accessions with an `RS_` or `GB_` prefix, which is removed before the
#'     join. Use the taxonomy files of the GTDB release your sylph database
#'     was built from. Without `taxonomy`, or for genomes not found in it,
#'     `genus` and `species` come from `organism`; `taxonomy_source` says
#'     which (`"gtdb"` or `"contig_name"`).
#'   \item **Metadata.** With `metadata`, sample metadata is left-joined by
#'     `sample_id` = `metadata[[metadata_id]]`, so every detection carries its
#'     sample's subject, collection date, site, and so on. Samples without a
#'     metadata row are kept (with `NA`s) and reported with a warning.
#' }
#'
#' @param profiles The sylph profiles: a directory (all files in it matching
#'   `pattern` are read), a character vector of profile files, or a data frame
#'   already read from them.
#' @param metadata Optional sample metadata: a data frame, or the path to a
#'   CSV or TSV file, with one row per sample. The run table from
#'   `sra2lab::get_bioproject_runs()` works directly.
#' @param metadata_id Column of `metadata` holding the sample IDs that match
#'   `sample_id`. Defaults to `"run_accession"`, as in an sra2lab run table;
#'   for `sra2lab::sylph_local()` profiles, use the specimen ID column.
#' @param taxonomy Optional GTDB taxonomy: paths to GTDB taxonomy files
#'   (e.g. `bac120_taxonomy_r232.tsv.gz` and `ar53_taxonomy_r232.tsv.gz`;
#'   two columns, accession and taxonomy string, no header), or a data frame
#'   whose first two columns are those.
#' @param sample_pattern Optional regular expression (Perl-compatible) that
#'   extracts the sample ID from `sample_file`. Samples where it does not
#'   match get `sample_id` `NA`, with a warning.
#' @param pattern Regular expression for the profile files when `profiles` is
#'   a directory. Defaults to files ending in `_profiling.tsv` or
#'   `_profiles.tsv`.
#'
#' @return A tibble with one row per sample and genome. It holds `sample_id`,
#'   `accession`, `organism`, `genus`, `species`, `taxonomy_source`, all of
#'   sylph's columns (snake_case; e.g. `taxonomic_abundance`,
#'   `sequence_abundance`, `adjusted_ani`, `eff_cov`, `contig_name`), the
#'   GTDB ranks when `taxonomy` is given, and the `metadata` columns.
#' @seealso [sylph_timeline()], [sylph_heatmap()] and [sylph_taxon_plot()],
#'   which plot the result.
#' @export
#' @examples
#' profiles <- sylph_aggregate(sylph_example("profiles"),
#'                             metadata = sylph_example("runs"))
#' profiles
#'
#' # genomes detected per sample
#' table(profiles$sample_id)
#'
#' \dontrun{
#' # with GTDB taxonomy (download from https://gtdb.ecogenomic.org/downloads)
#' profiles <- sylph_aggregate(
#'   "data/sylph",
#'   metadata = "data/PRJNA1556220_runs.csv",
#'   taxonomy = c("data/gtdb/bac120_taxonomy_r232.tsv.gz",
#'                "data/gtdb/ar53_taxonomy_r232.tsv.gz")
#' )
#'
#' # a combined sylph profile, with sample IDs taken from the read file names
#' profiles <- sylph_aggregate(
#'   "data/sylph/sylph_profiles.tsv",
#'   metadata = "tabs/sample_metadata.csv", metadata_id = "sample",
#'   sample_pattern = "(?<=demux/demux/).*?(?=_R1)"
#' )
#' }
sylph_aggregate <- function(profiles, metadata = NULL,
                            metadata_id = "run_accession", taxonomy = NULL,
                            sample_pattern = NULL,
                            pattern = "_(profiling|profiles)\\.tsv$") {
  check_string(metadata_id, "metadata_id")
  check_string(sample_pattern, "sample_pattern", null_ok = TRUE)

  out <- read_sylph_profiles(profiles, pattern)
  out$sample_id <- sylph_sample_id(out$sample_file, sample_pattern)
  out$accession <- regmatches_first(out$genome_file,
                                    "GC[AF]_[0-9]+\\.[0-9]+")
  out$organism <- organism_from_contig(out$contig_name)

  out <- join_gtdb_taxonomy(out, taxonomy)

  if (!is.null(metadata)) {
    out <- join_metadata(out, metadata, metadata_id)
  }

  first <- intersect(
    c("sample_id", "accession", "organism", "domain", "phylum", "class",
      "order", "family", "genus", "species", "taxonomy_source",
      "taxonomic_abundance", "sequence_abundance", "adjusted_ani",
      "eff_cov"),
    names(out)
  )
  out <- dplyr::relocate(out, dplyr::all_of(first))
  out <- dplyr::distinct(out)
  dplyr::arrange(out, .data$sample_id, dplyr::desc(.data$taxonomic_abundance))
}

# Internal helpers ---------------------------------------------------------

sylph_numeric_cols <- c(
  "taxonomic_abundance", "sequence_abundance", "adjusted_ani", "eff_cov",
  "median_cov", "mean_cov_geq1", "naive_ani", "kmers_reassigned"
)

read_sylph_profiles <- function(profiles, pattern) {
  if (is.data.frame(profiles)) {
    tab <- tibble::as_tibble(profiles)
  } else {
    if (!is.character(profiles) || length(profiles) == 0 ||
        anyNA(profiles)) {
      stop("`profiles` must be a directory, profile file paths, or a data ",
           "frame.", call. = FALSE)
    }
    files <- if (length(profiles) == 1 && dir.exists(profiles)) {
      list.files(profiles, pattern = pattern, full.names = TRUE)
    } else {
      profiles
    }
    if (length(files) == 0) {
      stop("No sylph profiles matching `pattern` found in ", profiles, ".",
           call. = FALSE)
    }
    missing <- files[!file.exists(files)]
    if (length(missing) > 0) {
      stop("Profile file", if (length(missing) > 1) "s", " not found: ",
           paste(missing, collapse = ", "), call. = FALSE)
    }
    tabs <- lapply(files, readr::read_tsv,
                   col_types = readr::cols(.default = readr::col_character()),
                   show_col_types = FALSE, progress = FALSE)
    tab <- dplyr::bind_rows(tabs)
  }
  names(tab) <- snake_case(names(tab))
  check_cols(tab, c("sample_file", "genome_file", "taxonomic_abundance",
                    "contig_name"), "profiles")
  for (col in intersect(sylph_numeric_cols, names(tab))) {
    tab[[col]] <- suppressWarnings(as.numeric(tab[[col]]))
  }
  tab
}

sylph_sample_id <- function(sample_file, sample_pattern = NULL) {
  if (!is.null(sample_pattern)) {
    id <- regmatches_first(sample_file, sample_pattern, perl = TRUE)
    if (anyNA(id[!is.na(sample_file)])) {
      warning("`sample_pattern` did not match ",
              length(unique(sample_file[is.na(id)])),
              " sample file(s); their `sample_id` is NA.", call. = FALSE)
    }
    return(id)
  }
  id <- basename(sample_file)
  id <- sub("(\\.paired)?\\.sylsp$", "", id)
  id <- sub("\\.(fastq|fq|fasta|fa|fna)(\\.gz)?$", "", id, ignore.case = TRUE)
  sub("_R[12](_001)?$", "", id)
}

regmatches_first <- function(x, pattern, perl = FALSE) {
  m <- regexpr(pattern, x, perl = perl)
  out <- rep(NA_character_, length(x))
  out[!is.na(m) & m > 0] <- regmatches(x, m)
  out
}

organism_from_contig <- function(contig_name) {
  org <- sub("^\\S+\\s+", "", contig_name)                    # contig accession
  org <- sub("^(MAG( TPA_asm)?: )?(TPA_asm: )?", "", org)
  org <- sub("^(uncultured )?(Candidatus )?", "", org)
  org <- gsub("\\[|\\]", "", org)                             # [Clostridium]
  words <- strsplit(org, "\\s+")
  vapply(words, function(w) {
    w <- w[nzchar(w)]
    if (length(w) == 0) return(NA_character_)
    paste(utils::head(w, 2), collapse = " ")
  }, character(1))
}

gtdb_ranks <- c("domain", "phylum", "class", "order", "family", "genus",
                "species")

read_gtdb_taxonomy <- function(taxonomy) {
  if (is.data.frame(taxonomy)) {
    if (ncol(taxonomy) < 2) {
      stop("`taxonomy` must have two columns: accession and taxonomy.",
           call. = FALSE)
    }
    tax <- tibble::tibble(accession = as.character(taxonomy[[1]]),
                          gtdb_taxonomy = as.character(taxonomy[[2]]))
  } else if (is.character(taxonomy)) {
    missing <- taxonomy[!file.exists(taxonomy)]
    if (length(missing) > 0) {
      stop("Taxonomy file", if (length(missing) > 1) "s", " not found: ",
           paste(missing, collapse = ", "), call. = FALSE)
    }
    tax <- dplyr::bind_rows(lapply(
      taxonomy, readr::read_tsv,
      col_names = c("accession", "gtdb_taxonomy"),
      col_types = "cc", show_col_types = FALSE, progress = FALSE
    ))
  } else {
    stop("`taxonomy` must be GTDB taxonomy file paths or a data frame.",
         call. = FALSE)
  }
  tax$accession <- sub("^(RS_|GB_)", "", tax$accession)
  tax <- tax[!duplicated(tax$accession), ]

  parts <- strsplit(tax$gtdb_taxonomy, ";", fixed = TRUE)
  for (i in seq_along(gtdb_ranks)) {
    value <- vapply(parts, function(p) {
      if (length(p) < i) NA_character_ else sub("^[a-z]__", "", trimws(p[i]))
    }, character(1))
    value[!is.na(value) & !nzchar(value)] <- NA_character_
    tax[[gtdb_ranks[i]]] <- value
  }
  tax
}

join_gtdb_taxonomy <- function(out, taxonomy) {
  fallback_genus <- vapply(strsplit(out$organism, " "), `[`, character(1), 1)
  if (is.null(taxonomy)) {
    out$genus <- fallback_genus
    out$species <- out$organism
    out$taxonomy_source <- ifelse(is.na(out$organism), NA_character_,
                                  "contig_name")
    return(out)
  }
  tax <- read_gtdb_taxonomy(taxonomy)
  clash <- setdiff(intersect(names(tax), names(out)), "accession")
  if (length(clash) > 0) out <- out[setdiff(names(out), clash)]
  out <- dplyr::left_join(out, tax, by = "accession")

  matched <- !is.na(out$gtdb_taxonomy)
  n_unmatched <- length(unique(out$accession[!matched]))
  if (n_unmatched > 0) {
    message(n_unmatched, " genome(s) not found in `taxonomy`; their genus ",
            "and species are taken from `contig_name`. Check that the GTDB ",
            "release matches the sylph database.")
  }
  out$taxonomy_source <- ifelse(matched, "gtdb", "contig_name")
  out$genus[!matched] <- fallback_genus[!matched]
  out$species[!matched] <- out$organism[!matched]
  out
}

join_metadata <- function(out, metadata, metadata_id) {
  if (is.character(metadata) && length(metadata) == 1) {
    if (!file.exists(metadata)) {
      stop("Metadata file not found: ", metadata, call. = FALSE)
    }
    metadata <- read_table(metadata)
  }
  check_data(metadata, "metadata")
  check_cols(metadata, metadata_id, "metadata")
  metadata <- tibble::as_tibble(metadata)
  metadata[[metadata_id]] <- as.character(metadata[[metadata_id]])
  if (anyDuplicated(metadata[[metadata_id]][!is.na(metadata[[metadata_id]])])) {
    stop("`metadata` has more than one row for some `", metadata_id,
         "` values; it must have one row per sample.", call. = FALSE)
  }
  # Keep sylph's columns when names clash, except for the join key.
  clash <- setdiff(intersect(names(metadata), names(out)), metadata_id)
  if (length(clash) > 0) {
    names(metadata)[match(clash, names(metadata))] <-
      paste0(clash, "_metadata")
  }
  if (metadata_id != "sample_id") {
    metadata <- dplyr::rename(metadata, sample_id = dplyr::all_of(metadata_id))
  }
  unmatched <- setdiff(unique(out$sample_id), metadata$sample_id)
  if (length(unmatched) > 0) {
    warning(length(unmatched), " sample(s) have no row in `metadata`: ",
            paste(utils::head(unmatched, 5), collapse = ", "),
            if (length(unmatched) > 5) ", ...", call. = FALSE)
  }
  dplyr::left_join(out, metadata, by = "sample_id")
}
