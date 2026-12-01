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
#' Example profiles from 8 SRA runs of BioProject PRJNA1556220, and the
#' BioProject's run table, are installed with the package; see
#' [sylph_example()].
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom rlang .data
NULL

#' Paths to the example data installed with sylph2lab
#'
#' sylph2lab ships the sylph profiles of 8 SRA runs from BioProject
#' [PRJNA1556220](https://www.ncbi.nlm.nih.gov/sra/PRJNA1556220) (skin and
#' gut swabs, profiled with `sra2lab::sylph_runs()` against the GTDB r232
#' database), and the run table for all 67 runs of the BioProject, as made
#' by `sra2lab::get_bioproject_runs()`.
#'
#' @param which `"profiles"` for the directory of `*_profiling.tsv` files, or
#'   `"runs"` for the run table (CSV).
#' @return A file path.
#' @export
#' @examples
#' sylph_example("profiles")
#' list.files(sylph_example("profiles"))
#' sylph_example("runs")
sylph_example <- function(which = c("profiles", "runs")) {
  which <- match.arg(which)
  switch(which,
    profiles = system.file("extdata", "sylph", package = "sylph2lab",
                           mustWork = TRUE),
    runs = system.file("extdata", "PRJNA1556220_runs.csv",
                       package = "sylph2lab", mustWork = TRUE)
  )
}
