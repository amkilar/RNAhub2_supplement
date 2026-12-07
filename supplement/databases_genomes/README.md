# Genome clustering threshold analysis

This script compares clustering thresholds across genome datasets and generates summary tables and plots.

## What it does

For each threshold, the script:

- reads the selected genome accession list
- joins it with a size/taxonomy table
- calculates:
  - number of genomes
  - total database size
  - difference from the original database size
  - difference from the selected threshold
- saves a `.txt` list of genomes for that threshold

It also produces:

- a summary CSV across thresholds
- a reference CSV for the selected threshold
- taxonomic representation plots for `new_threshold`
- an overview plot

## Required inputs

### Clustering files

In `clustering_dir`, files named like:

```text
RNaseMRP_one_per_cluster_0.60.accessions.txt
RNaseMRP_one_per_cluster_0.70.accessions.txt
RNaseMRP_one_per_cluster_0.90.accessions.txt
```
Each file should contain one accession per line.

## Size/taxonomy table

A CSV file with at least:

- `accession`
- `size_MB`

For taxonomic plots, also include columns such as:

- `class`
- `family`

## Key parameters

- `selected_threshold` — threshold corresponding to the currently used/original database
- `target_MB` — size of the original database in MB
- `new_threshold` — threshold used for taxonomic plots and comparison

## Outputs

Saved in `out_dir`:

- `genome_lists/<DB>_genomes_threshold_<threshold>.txt`
- `<DB>_summary_table.csv`
- `<DB>_reference_threshold_info.csv`
- `<DB>_class_<new_threshold>.*`
- `<DB>_family_<new_threshold>.*`
- `<DB>_overview.*`

## Example config

```r
fungi_cfg <- list(
  db = "Fungi",
  size_csv = "/path/to/Fungi_table_sizes_taxonomy.csv",
  clustering_dir = "/path/to/Fungi_clustering",
  out_dir = "/path/to/Fungi_results",
  target_MB = 128 * 1024,
  selected_threshold = "0.70",
  new_threshold = "0.90",
  plot_color = "#ffbc42",
  rank_cols = c("class", "family"),
  plot_formats = c("pdf"),
  overview_formats = c("pdf")
)
```

## Run

```r
do.call(run_genome_selection_analysis, fungi_cfg)
```

## Overview plot

The overview plot shows:

- number of genomes
- total size (GB)
- dashed horizontal line = original database size (`target_MB`)
- dotted horizontal line = size at `new_threshold`



