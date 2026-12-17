# transRNA Candidate Explorer

A read-only Shiny app for browsing transRNA pipeline outputs. It does not rerun the pipeline.
The data is unpublished: run it locally or on the cluster, never on public hosting.

Status: Phase 1 (existing summary files). Phase 2 (per-candidate table, threshold sliders) is not built.

## Run

```bash
cd apps/transrna_explorer
cp config.example.yml config.yml   # then set data_root and the file paths
Rscript -e 'shiny::runApp(".", launch.browser = TRUE)'
```

Packages: shiny, bslib, ggplot2, plotly, DT, yaml. `config.yml` is gitignored; another location can be
given with `TRANSRNA_EXPLORER_CONFIG=/path/to/config.yml`.

## Tabs

| Tab | Source files (keys in `config.yml`) | Level |
|---|---|---|
| Overview | `read_counts`, `dataset_summary`, `cascade` | sample and dataset |
| Taxonomy | `taxonomy_dir` (`<dataset>_combined_<Rank>_summary.tsv`) | dataset |
| Lengths | `length_hist_dir` (`<sample>_ge5_detected.hist`) | sample |
| Rfam biotypes | `rfam_breakdown`, `rfam_breakdown_norrna`, `rfam_hit_rate` | dataset; hit rate per sample |
| Overlap | `overlap` (MMseqs2 weighted overlap summary) | dataset |
| Core genera | `core_log2fc_rpm`, `core_log2fc_relpct` | dataset means |

A file that is missing or not set shows a warning in its tab instead of stopping the app.

## Add a run

Add an entry under `runs:` in `config.yml`, with its `dir` (relative to `data_root`), `label`,
`blast_rule`, `min_occ`, `min_len` and `files`. The run then appears in the sidebar.

## Tests

```bash
Rscript tests/run_tests.R
```

Fixture tests always run. With a `config.yml` present, the tests also check that every configured file loads,
that the top-10 taxa computed by the app match the deliverable `*_top10.tsv` files, and that every tab renders.
Taxon colours follow `workflow/transRNA_pipeline/bin/plot_top10_taxa_global_colors.py`; a test checks the two agree.
