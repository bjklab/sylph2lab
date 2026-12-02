# Changelog

## sylph2lab 0.3.2

- [`sylph_heatmap()`](https://bjklab.github.io/sylph2lab/reference/sylph_heatmap.md)
  gains `feature_label_wrap` (`TRUE` by default), which wraps taxon
  labels longer than 40 characters onto two lines, as in rgi2lab and
  funprofiler2lab. Labels break at spaces or, unlike in those packages,
  after semicolons, so that GTDB lineages (`rank = "gtdb_taxonomy"`)
  break between ranks. This leaves more of the plot’s width for the
  tiles, so that narrow panels’ labels and the sample labels fit. Set it
  to `FALSE` to keep each label on one line.

## sylph2lab 0.3.1

- New pkgdown website, <https://bjklab.github.io/sylph2lab/>, with the
  function reference, the four vignettes as articles and this changelog.
  It is rebuilt and deployed to the `gh-pages` branch by a GitHub
  Actions workflow on every push to `main`.
- The vignettes’ shared “Files you need” section moved to
  `vignettes/children/_files-you-need.Rmd`, so that pkgdown does not
  list it as an article.

## sylph2lab 0.3.0

- [`sylph_timeline()`](https://bjklab.github.io/sylph2lab/reference/sylph_timeline.md)
  gains `x_axis`, to choose the x axis: `"subject-day"` (days since each
  subject’s first sample, the default), `"study-day"` (days since the
  first sample across all subjects) or `"calendar-day"` (calendar
  dates). It replaces `relative`, which still works with a deprecation
  warning.
- [`sylph_timeline()`](https://bjklab.github.io/sylph2lab/reference/sylph_timeline.md)
  gains `color_var`, to colour points by a subject feature (a column of
  `data`, or a vector with one value per row) instead of the site, and
  `color_label` to title its legend.
- [`sylph_timeline()`](https://bjklab.github.io/sylph2lab/reference/sylph_timeline.md)
  gains `facet_var`, with the same options as `color_var`, to split the
  timeline into panels stacked in one column, one per site or
  subject-feature value.

## sylph2lab 0.2.0

- One vignette per core function, each with guidance on downloading the
  sylph database, the matching GTDB taxonomy and the run metadata.
- More example data
  ([`sylph_example()`](https://bjklab.github.io/sylph2lab/reference/sylph_example.md)):
  sylph profiles of 18 runs (up from
  8.  from 7 subjects, five of them sampled repeatedly, and the GTDB
      r232 bacterial and archaeal taxonomy rows for the 560 genomes
      detected (`sylph_example("taxonomy")`).
- [`sylph_timeline()`](https://bjklab.github.io/sylph2lab/reference/sylph_timeline.md)
  labels subjects with one sample “1 sample”, not “1 samples”.

## sylph2lab 0.1.0

- First version, with four core functions:
  [`sylph_aggregate()`](https://bjklab.github.io/sylph2lab/reference/sylph_aggregate.md),
  [`sylph_timeline()`](https://bjklab.github.io/sylph2lab/reference/sylph_timeline.md),
  [`sylph_heatmap()`](https://bjklab.github.io/sylph2lab/reference/sylph_heatmap.md)
  and
  [`sylph_taxon_plot()`](https://bjklab.github.io/sylph2lab/reference/sylph_taxon_plot.md)
  (with
  [`sylph_taxon_abundance()`](https://bjklab.github.io/sylph2lab/reference/sylph_taxon_abundance.md)
  for its values).
- Example sylph profiles and run table from BioProject PRJNA1556220
  ([`sylph_example()`](https://bjklab.github.io/sylph2lab/reference/sylph_example.md)).
