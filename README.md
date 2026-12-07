# RNAhub2: supplementary analyses

Data, scripts and figures for the supplementary analyses in
*RNAhub2: prefiltering and compression enable scalable structure-based RNA discovery* (Agata M Kilar, William Gao,  Nivedita Dutta,  Marcin Magnus,  Quentin Vicens,  Elena Rivas, BioRxiv 2026, doi:[10.64898/2026.11.24.768864](https://doi.org/10.64898/2026.11.24.768864)).
The RNAhub web server is at https://rnahub.org.

## Contents

| Figure | Analysis | Folder |
|---|---|---|
| Fig. 1–2 | Rebuilt genome databases: clustering thresholds, size and taxonomic coverage | [`databases_genomes/`](supplement/databases_genomes), [`estimate_databases/`](supplement/estimate_databases) |
| Fig. 3 | *C. elegans* benchmark: RNAhub vs RNAhub2 CaCoFold structures compared with Rfam (`esl-compstruct`) | [`C.elegans_benchmark/`](supplement/C.elegans_benchmark) |
| Fig. 4 | Human telomerase RNA: vertebrate alignment and structure | [`human_telomerase_RNA_example/`](supplement/human_telomerase_RNA_example) |
| Suppl. Fig. 2 | CASP15/16 RNA targets: RNAhub vs RNAhub2 jobs | [`CASP_benchmark/`](supplement/CASP_benchmark) |
| Suppl. Fig. 3 | Database compression: ratio and runtime | [`compression_experiment/`](supplement/compression_experiment) |

Final figure PDFs are in [`Figures/`](Figures).

## Reproducing

Each folder has its own README with the exact commands and inputs.
Tools used: Infernal 1.1.5, R-scape <ver>, Easel tools, R <ver> (tidyverse), Python 3.

Large intermediate files (full RNAhub search outputs, genome databases) are not included.
They can be regenerated from the `cmd.sh` and `log.log` files in each run folder,
or viewed through the linked RNAhub job pages.
