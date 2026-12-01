#' sylph2lab: aggregate and visualize sylph metagenomic profiles
#'
#' sylph2lab picks up where the sylph functions of
#' [sra2lab](https://github.com/bjklab/sra2lab) (`sylph_runs()`,
#' `sylph_stream()`, `sylph_local()`) leave off. Its four core functions are:
#' \describe{
#'   \item{[sylph_aggregate()]}{read and combine the per-sample
#'     `*_profiling.tsv` files, and join them to sample metadata (such as the
#'     run table from `sra2lab::get_bioproject_runs()`) and GTDB taxonomy.}
#'   \item{[sylph_timeline()]}{plot the cohort's sampling timeline: one row
#'     per subject, one point per sample.}
#'   \item{[sylph_heatmap()]}{plot a samples x taxa abundance heatmap.}
#'   \item{[sylph_taxon_plot()]}{plot the abundance of one taxon across
#'     samples, subjects and groups, optionally CLR-transformed. The values
#'     behind it come from [sylph_taxon_abundance()].}
#' }
#'
#' Example profiles from 18 SRA runs of BioProject PRJNA1556220, the
#' BioProject's run table, and the GTDB r232 taxonomy of the detected genomes
#' are installed with the package; see
#' [sylph_example()].
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom rlang .data %||%
NULL

#' Paths to the example data installed with sylph2lab
#'
#' sylph2lab ships the sylph profiles of 18 SRA runs from BioProject
#' [PRJNA1556220](https://www.ncbi.nlm.nih.gov/sra/PRJNA1556220) (skin, stool
#' and perirectal swabs from 7 subjects, five of them sampled 2 to 6 times;
#' profiled with `sra2lab::sylph_runs()` against the GTDB r232
#' database), and the run table for all 67 runs of the BioProject, as made
#' by `sra2lab::get_bioproject_runs()`.
#'
#' It also ships the GTDB r232 taxonomy (the release the profiles were made
#' with) for the genomes detected in those profiles: the rows of
#' `bac120_taxonomy_r232.tsv.gz` and `ar53_taxonomy_r232.tsv.gz`, from
#' <https://data.gtdb.ecogenomic.org/releases/release232/232.0/>, whose
#' accessions appear in the example profiles. They are in the same format as
#' the full files, so they stand in for them in examples; for your own data,
#' download the full files.
#'
#' @param which `"profiles"` for the directory of `*_profiling.tsv` files,
#'   `"runs"` for the run table (CSV), or `"taxonomy"` for the bacterial and
#'   archaeal GTDB taxonomy files (two paths).
#' @return A file path (two for `"taxonomy"`).
#' @export
#' @examples
#' sylph_example("profiles")
#' list.files(sylph_example("profiles"))
#' sylph_example("runs")
#' sylph_example("taxonomy")
sylph_example <- function(which = c("profiles", "runs", "taxonomy")) {
  which <- match.arg(which)
  switch(which,
    profiles = system.file("extdata", "sylph", package = "sylph2lab",
                           mustWork = TRUE),
    runs = system.file("extdata", "PRJNA1556220_runs.csv",
                       package = "sylph2lab", mustWork = TRUE),
    taxonomy = vapply(
      c("bac120_taxonomy_r232_example.tsv.gz",
        "ar53_taxonomy_r232_example.tsv.gz"),
      function(f) system.file("extdata", "gtdb", f, package = "sylph2lab",
                              mustWork = TRUE),
      character(1), USE.NAMES = FALSE
    )
  )
}
