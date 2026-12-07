# Genome compression experiment

Here we compare five compression formats for storing the RNAhub genome databases. For each format we measure the file size and the runtime relative to uncompressed FASTA (`fna`). Results are shown in Supplementary Figure 3 ([`Figures/SFig.3-compression.pdf`](../../Figures/SFig.3-compression.pdf)).

## Design

We used 12 plant genomes (NCBI GenBank) in four groups of three:

| Group | Genomes |
|---|---|
| Smallest-sized | GCA_026284465.1, GCA_035236585.1, GCA_040581565.1 |
| Medium-sized | GCA_027576515.1, GCA_033807815.1, GCA_041138505.1 |
| Biggest-sized | GCA_001517045.1, GCA_037957365.1, GCA_032191745.1 |
| Repeats-rich (grasses) | GCA_033239045.1, GCA_040144145.1, GCA_023333625.1 |

We stored each genome in six forms: uncompressed `fna`, `gzip` (level 5, written as `gz_5` in the data), `lz4`, `xz`, `zstd` and `naf` (Nucleotide Archival Format).

We report two metrics:
- **Compression ratio:** `fna` size divided by the compressed size.
- **Runtime multiplier:** the time to uncompress the genome and search with `nhmmer` divided by the same time for running `nhmmer` with `fna` file.

## Files

| File | Description |
|---|---|
| `file_sizes.csv` | One row per genome × format: file size (bytes, Mb, Gb) and runtime in seconds |
| `Plants_taxonomy_table.tsv` | NCBI taxonomy for the plant genomes (accession, tax_id, rank, kingdom … family) |
| `compression_experiment.R` | Joins the tables and plots compression ratio and runtime multiplier |
| `compression_ratio_plot.pdf`, `runtime_plot.pdf` | The two plots the script produces |
| `compression_experiment.pdf` | Combined figure |

## Reproduce

Requires R with the tidyverse package. Run it from this folder:

```bash
Rscript compression_experiment.R
```

This rewrites `compression_ratio_plot.pdf` and `runtime_plot.pdf` and prints summary tables, both per format and per genome group.
