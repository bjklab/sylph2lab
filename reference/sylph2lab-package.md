# sylph2lab: aggregate and visualize sylph metagenomic profiles

sylph2lab picks up where the sylph functions of
[sra2lab](https://github.com/bjklab/sra2lab) (`sylph_runs()`,
`sylph_stream()`, `sylph_local()`) leave off. Its four core functions
are:

- [`sylph_aggregate()`](https://bjklab.github.io/sylph2lab/reference/sylph_aggregate.md):

  read and combine the per-sample `*_profiling.tsv` files, and join them
  to sample metadata (such as the run table from
  `sra2lab::get_bioproject_runs()`) and GTDB taxonomy.

- [`sylph_timeline()`](https://bjklab.github.io/sylph2lab/reference/sylph_timeline.md):

  plot the cohort's sampling timeline: one row per subject, one point
  per sample.

- [`sylph_heatmap()`](https://bjklab.github.io/sylph2lab/reference/sylph_heatmap.md):

  plot a samples x taxa abundance heatmap.

- [`sylph_taxon_plot()`](https://bjklab.github.io/sylph2lab/reference/sylph_taxon_plot.md):

  plot the abundance of one taxon across samples, subjects and groups,
  optionally CLR-transformed. The values behind it come from
  [`sylph_taxon_abundance()`](https://bjklab.github.io/sylph2lab/reference/sylph_taxon_abundance.md).

## Details

Example profiles from 18 SRA runs of BioProject PRJNA1556220, the
BioProject's run table, and the GTDB r232 taxonomy of the detected
genomes are installed with the package; see
[`sylph_example()`](https://bjklab.github.io/sylph2lab/reference/sylph_example.md).

## See also

Useful links:

- <https://bjklab.github.io/sylph2lab/>

- <https://github.com/bjklab/sylph2lab>

- Report bugs at <https://github.com/bjklab/sylph2lab/issues>

## Author

**Maintainer**: Brendan J. Kelly <brendank@upenn.edu>

Authors:

- Brendan J. Kelly <brendank@upenn.edu>
