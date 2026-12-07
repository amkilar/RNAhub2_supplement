# RNAhub runs for the *C. elegans* benchmark

Each run starts from one *C. elegans* ncRNA locus in [`sequences/`](sequences): 5S, SSU, U1, U2, U4, tRNA, CD-box snoRNA or nuclear RNase P. The run searches an invertebrate genome database and builds a covariation-supported alignment and structure.

| Folder | Pipeline | Database | RNAs |
|---|---|---|---|
| `rnahub1_invert60_runs/` | RNAhub | invertebrate genomes clustered at 60% identity (`invertebrates_60.fna`) | all 8 |
| `rnahub2_invert_60_runs/` | RNAhub2 (`--minidb`) | same 60%-identity clustered database | all 8 |
| `rnahub2_invert_full_runs/` | RNAhub2 (`--minidb`) | RNAhub2 invertebrate database (80%-identity clustered) | all except SSU |

All runs used `--utot --evalue 1e-10 --evalue-final 1e-05`. The exact command is in each run's `cmd.sh`.

## Files in a run

| File | Content |
|---|---|
| `v3_rm.sto` | Final alignment: top hit per species after the last iteration |
| `rscape_output/`, `rscape_results.txt` | R-scape covariation and CaCoFold structure for `v3_rm.sto`, including the `*.power` files |
| `rscape_infernal/`, `infernal.sto` | The same R-scape analysis on the Infernal realignment |
| `invertebrates.fasta.gz`, `invertebrates_60.fasta.gz` | The run's mini-database (RNAhub2 only). RNAhub can be rerun on it alone |
| `v1–v3.sto`, `v1–v3.out` | Alignment and search output for each iteration |
| `cmd.sh`, `log.log`, `*_full_log.txt`, `v_last_stats.txt` | Command, logs and statistics for the last iteration |

## Compression

Each run folder is stored as one archive, `<RNA>.tar.gz`, made with `tar -czf <RNA>.tar.gz <RNA>/`. The mini-database inside it was gzipped separately first (`gzip -9`). To unpack a run:

```bash
tar -xzf U1.tar.gz
gunzip U1/invertebrates.fasta.gz   # only needed to rerun
```

**5S in `rnahub2_invert_full_runs/` is incomplete.** We removed the per-iteration files `v1–v3.sto` and `v1–v3.out` (about 9 GB), the uncompressed `invertebrates.fasta` and `v3_rm.fa` before archiving, to keep the archive under GitHub's 100 MB file limit. `v3_rm.sto`, the R-scape results and the mini-database (`invertebrates.fasta.gz`) are kept, so the run can be regenerated with `cmd.sh`.
