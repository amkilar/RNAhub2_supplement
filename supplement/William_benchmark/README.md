# Reproduce the plot

## Summary

CaCoFold-vs-Rfam structural agreement (`esl-compstruct`) for every *C. elegans* locus in `$DIR/chosen_sequences/`, across the two RNAhub invertebrate-database runs (60%- and 80%-identity clustered). Full reproduction commands for each family are below.

| RNA family | Rfam | 60%-clustered Sens | 60%-clustered PPV | 80%-clustered Sens | 80%-clustered PPV | Δ Sens (80%−60%, pp) | Δ PPV (80%−60%, pp) |
|---|---|---|---|---|---|---|---|
| RNase P (nuc) | RF00009 | 14.58% (7/48) | 26.92% (7/26) | 29.79% (14/47) | 66.67% (14/21) | +15.21 | +39.75 |
| U1 | RF00003 | 76.19% (32/42) | 72.73% (32/44) | 83.72% (36/43) | 83.72% (36/43) | +7.53 | +10.99 |
| U2 | RF00004 | 75.56% (34/45) | 75.56% (34/45) | 68.89% (31/45) | 65.96% (31/47) | −6.67 | −9.60 |
| U4 | RF00015 | 70.83% (17/24) | 58.62% (17/29) | 75.00% (18/24) | 69.23% (18/26) | +4.17 | +10.61 |
| 5S | RF00001 | 72.00% (18/25) | 64.29% (18/28) | 64.00% (16/25) | 80.00% (16/20) | −8.00 | +15.71 |
| SSU | RF01960 | 31.22% (138/442) | 51.30% (138/269) | *no run* | *no run* | n/a | n/a |
| tRNA | RF00005 | *no run* | *no run* | 61.54% (8/13) | 88.89% (8/9) | n/a | n/a |
| CD-box | *n/a* | excluded | excluded | excluded | excluded | n/a | n/a |

Δ is 80%-clustered minus 60%-clustered, in percentage points; positive means the larger, more phylogenetically diverse 80%-clustered database scored higher. It's a mixed picture: RNase P and U4 improve on both metrics with the 80%-clustered database, U2 gets worse on both, and U1/5S split (U1 improves on both but only slightly; 5S trades sensitivity for PPV). SSU and tRNA have no Δ since only one run produced output to grade.

Note the elegans copy used to build each family's "trusted" structure is whichever one RNAhub's search actually recovered in that run's own CaCoFold alignment (see each family's step 3) — for tandemly repeated families (5S, tRNA, U1) this can be a different genomic copy of the gene between the two database runs, not necessarily the exact locus named in `$DIR/chosen_sequences/`.

### RNase P

Structural agreement between the CaCoFold structure predicted by each RNAhub run and the Rfam consensus structure was assessed for the *C. elegans* nuclear RNase P locus (Rfam RF00009) with `esl-compstruct` (Infernal 1.1.5). Two RNAhub runs were compared, differing only in the sequence-identity clustering threshold of the input invertebrate database:

- **60%-identity clustered database at RNAhub** (`/mnt/disk/dbs/invertebrates_60.fna`) — `$DIR/rnahub1_invert60_runs/RNaseP_nuc/` (4 sequences aligned)
- **80%-identity clustered database at RNAhub2** (`/mnt/db2/dbs/invertebrates/`) — `$DIR/rnahub2_invert_full_runs/RNaseP_nuc/` (465 sequences aligned)

Both runs started from the same query locus, `$DIR/chosen_sequences/BX284601.5--13463958-13464204__elegans__RNaseP_nuc.fasta`.

```bash
DIR=/Users/agata/Desktop/RNAhub_extension/supplement/William_benchmark
cd $DIR/RNaseP
```

### 1. Get the Rfam RNase P nuclear CM (RF00009)
```bash
curl -s -L "https://rfam.org/family/RF00009/cm" -o RF00009.cm
```
Written to `$DIR/RNaseP/RF00009.cm`.

### 2. Check the model span covered by the elegans locus
```bash
cmsearch --tblout elegans_vs_RF00009.tbl -o elegans_vs_RF00009.out -A elegans_vs_RF00009.sto \
  RF00009.cm $DIR/chosen_sequences/BX284601.5--13463958-13464204__elegans__RNaseP_nuc.fasta
```
Written to `$DIR/RNaseP/elegans_vs_RF00009.{out,tbl,sto}`.

### 3. Build the "trusted" Rfam-consensus structure by aligning the elegans sequence to RF00009.cm

For the **80%-identity clustered database run**, `cmalign` was first tried on the original 247-nt locus fasta (`$DIR/chosen_sequences/BX284601.5--13463958-13464204__elegans__RNaseP_nuc.fasta`), which revealed a 1-nt length mismatch against that sequence's copy in `$DIR/rnahub2_invert_full_runs/RNaseP_nuc/rscape_infernal/infernal_1.cacofold.sto`. So the ungapped 246-nt elegans row was pulled out of that CaCoFold alignment first (reusing `parse_stockholm`/`project_individual` from `make_single_seq_struct.py`, see step 4), then aligned:
```bash
python3 - <<EOF
import sys
sys.path.insert(0, "$DIR/scripts")
from make_single_seq_struct import parse_stockholm, project_individual

seq, ss, _ = parse_stockholm(
    "$DIR/rnahub2_invert_full_runs/RNaseP_nuc/rscape_infernal/infernal_1.cacofold.sto",
    "NC_003279_8_13463958-13464204_1-246",
)
seq_i, _ = project_individual(seq, ss)
with open("test_seq.fasta", "w") as fh:
    fh.write(f">elegans_RNaseP\n{seq_i}\n")
EOF

cmalign -o trusted_full.sto RF00009.cm test_seq.fasta
```
Written to `$DIR/RNaseP/test_seq.fasta` and `$DIR/RNaseP/trusted_full.sto`. `cmalign` names the sequence in `trusted_full.sto` after the fasta header, i.e. `elegans_RNaseP` — that's the `trusted_prefix` to use in step 4, not the CaCoFold file's sequence name.

For the **60%-identity clustered database run**, no mismatch was found, so the original 247-nt fasta was used directly:
```bash
cmalign -o r1_trusted_full.sto RF00009.cm $DIR/chosen_sequences/BX284601.5--13463958-13464204__elegans__RNaseP_nuc.fasta
```
Written to `$DIR/RNaseP/r1_trusted_full.sto`. Here `cmalign` keeps the original fasta header as the sequence name, `BX284601.5/13463958-13464204__elegans__RNaseP_nuc` — that's the `trusted_prefix` to use in step 4 for this run.

### 4. Extract the elegans row + CaCoFold structure from each run, project onto its own ungapped sequence
`$DIR/scripts/make_single_seq_struct.py` (`parse_stockholm` + `project_individual`) pulls the target sequence's row from a Stockholm alignment, matches WUSS brackets against `SS_cons`, and drops columns that are gapped in that sequence — applied to both the trusted (RF00009-consensus) and test (CaCoFold) alignments in one call. The `trusted_prefix` argument must match the sequence name `cmalign` actually wrote in step 3, which differs between the two runs (see above) — it is **not** the CaCoFold sequence name.

```bash
# 80%-identity clustered database run (465 seqs)
python3 $DIR/scripts/make_single_seq_struct.py \
  trusted_full.sto elegans_RNaseP \
  $DIR/rnahub2_invert_full_runs/RNaseP_nuc/rscape_infernal/infernal_1.cacofold.sto NC_003279_8_13463958-13464204_1-246 \
  trusted.sto test.sto

# 60%-identity clustered database run (4 seqs)
python3 $DIR/scripts/make_single_seq_struct.py \
  r1_trusted_full.sto "BX284601.5/13463958-13464204__elegans__RNaseP_nuc" \
  $DIR/rnahub1_invert60_runs/RNaseP_nuc/rscape_infernal/infernal_1.cacofold.sto NC_003279_8_13463958-13464204 \
  r1_trusted.sto r1_test.sto
```
Written to `$DIR/RNaseP/{trusted,test,r1_trusted,r1_test}.sto`.

### 5. The actual `esl-compstruct` calls
```bash
# 80%-identity clustered database run (465 seqs)
esl-compstruct trusted.sto test.sto
# -> 14/47 sensitivity (29.79%), 14/21 PPV (66.67%)

# 60%-identity clustered database run (4 seqs)
esl-compstruct r1_trusted.sto r1_test.sto
# -> 7/48 sensitivity (14.58%), 7/26 PPV (26.92%)
```

`esl-compstruct` itself takes exactly two Stockholm files (`trusted`, `test`), each holding one sequence with its own `#=GR <name> SS` structure line — steps 1–4 exist just to build those two single-sequence files from the CaCoFold output of each RNAhub run and from the Rfam RF00009 model, in a common, gap-free coordinate frame.

### U2

Structural agreement between the CaCoFold structure predicted by each RNAhub run and the Rfam consensus structure was assessed for the *C. elegans* U2 spliceosomal RNA locus (Rfam RF00004) with `esl-compstruct` (Infernal 1.1.5). Same two RNAhub runs as above:

- **60%-identity clustered database at RNAhub** (`/mnt/disk/dbs/invertebrates_60.fna`) — `$DIR/rnahub1_invert60_runs/U2/` (154 sequences aligned)
- **80%-identity clustered database at RNAhub2** (`/mnt/db2/dbs/invertebrates/`) — `$DIR/rnahub2_invert_full_runs/U2/` (1854 sequences aligned)

Both runs started from the same query locus, `$DIR/chosen_sequences/BX284602.5--6716354-6716168__elegans__U2.fasta`.

```bash
DIR=/Users/agata/Desktop/RNAhub_extension/supplement/William_benchmark
cd $DIR/U2
```

### 1. Get the Rfam U2 spliceosomal RNA CM (RF00004)
```bash
curl -s -L "https://rfam.org/family/RF00004/cm" -o RF00004.cm
```
Written to `$DIR/U2/RF00004.cm`.

### 2. Check the model span covered by the elegans locus
```bash
cmsearch --tblout elegans_vs_RF00004.tbl -o elegans_vs_RF00004.out -A elegans_vs_RF00004.sto \
  RF00004.cm $DIR/chosen_sequences/BX284602.5--6716354-6716168__elegans__U2.fasta
```
Written to `$DIR/U2/elegans_vs_RF00004.{out,tbl,sto}`. Full-length hit: model 1–192/192, seq 1–187/187.

### 3. Build the "trusted" Rfam-consensus structure by aligning the elegans sequence to RF00004.cm

Unlike RNase P, the elegans U2 row differs from the original 187-nt locus fasta in *both* runs (190 nt in the 60%-clustered run, 186 nt in the 80%-clustered run — real indels picked up during the iterative nhmmer/cmalign search, not just boundary trimming), so for both runs the ungapped elegans row was pulled straight out of each run's own CaCoFold alignment (reusing `parse_stockholm`/`project_individual` from `make_single_seq_struct.py`, see step 4) and aligned from there:
```bash
python3 - <<EOF
import sys
sys.path.insert(0, "$DIR/scripts")
from make_single_seq_struct import parse_stockholm, project_individual

# 80%-identity clustered database run (1854 seqs)
seq, ss, _ = parse_stockholm(
    "$DIR/rnahub2_invert_full_runs/U2/rscape_infernal/infernal_1.cacofold.sto",
    "NC_003282_8_14765034-14764844_3-188",
)
seq_i, _ = project_individual(seq, ss)
with open("test_seq.fasta", "w") as fh:
    fh.write(f">elegans_U2\n{seq_i}\n")

# 60%-identity clustered database run (154 seqs)
seq, ss, _ = parse_stockholm(
    "$DIR/rnahub1_invert60_runs/U2/rscape_infernal/infernal_1.cacofold.sto",
    "NC_003282_8_14765034-14764845",
)
seq_i, _ = project_individual(seq, ss)
with open("r1_test_seq.fasta", "w") as fh:
    fh.write(f">elegans_U2\n{seq_i}\n")
EOF

cmalign -o trusted_full.sto RF00004.cm test_seq.fasta
cmalign -o r1_trusted_full.sto RF00004.cm r1_test_seq.fasta
```
Written to `$DIR/U2/{test_seq,r1_test_seq}.fasta` and `$DIR/U2/{trusted_full,r1_trusted_full}.sto`. `cmalign` names both sequences `elegans_U2` (from the fasta headers) — that's the `trusted_prefix` to use in step 4 for both runs.

### 4. Extract the elegans row + CaCoFold structure from each run, project onto its own ungapped sequence
```bash
# 80%-identity clustered database run (1854 seqs)
python3 $DIR/scripts/make_single_seq_struct.py \
  trusted_full.sto elegans_U2 \
  $DIR/rnahub2_invert_full_runs/U2/rscape_infernal/infernal_1.cacofold.sto NC_003282_8_14765034-14764844_3-188 \
  trusted.sto test.sto

# 60%-identity clustered database run (154 seqs)
python3 $DIR/scripts/make_single_seq_struct.py \
  r1_trusted_full.sto elegans_U2 \
  $DIR/rnahub1_invert60_runs/U2/rscape_infernal/infernal_1.cacofold.sto NC_003282_8_14765034-14764845 \
  r1_trusted.sto r1_test.sto
```
Written to `$DIR/U2/{trusted,test,r1_trusted,r1_test}.sto`.

### 5. The actual `esl-compstruct` calls
```bash
# 80%-identity clustered database run (1854 seqs)
esl-compstruct trusted.sto test.sto
# -> 31/45 sensitivity (68.89%), 31/47 PPV (65.96%)

# 60%-identity clustered database run (154 seqs)
esl-compstruct r1_trusted.sto r1_test.sto
# -> 34/45 sensitivity (75.56%), 34/45 PPV (75.56%)
```

Unlike RNase P, the smaller 60%-clustered run scores *higher* on both metrics here than the larger 80%-clustered run. The 80%-clustered alignment has far more average substitutions per base pair (123.0 vs 25.1, per each run's `rscape_infernal/infernal_1.cacofold.power`), consistent with it spanning much greater phylogenetic depth — plausibly enough divergence to erode alignment/covariation quality for this shorter, less structurally constrained snRNA, rather than purely adding power.

### U1

Structural agreement between the CaCoFold structure predicted by each RNAhub run and the Rfam consensus structure was assessed for *C. elegans* U1 spliceosomal RNA (Rfam RF00003) with `esl-compstruct`. Same two RNAhub runs as above:

- **60%-identity clustered database** — `$DIR/rnahub1_invert60_runs/U1/` (elegans copy recovered: chromosome V, `NC_003283.11:14463193-14463352`)
- **80%-identity clustered database** — `$DIR/rnahub2_invert_full_runs/U1/` (elegans copy recovered: chromosome V, `NC_003283.11:9090876-9091039`)

Both runs were queried with the same locus, `$DIR/chosen_sequences/BX284602.5--12944967-12944804__elegans__U1.fasta` (164 nt), but — as with several other tandemly repeated snRNA families here — each run's search recovered a *different* genomic copy of U1 as its best elegans hit, not the queried locus itself. As with U2, the trusted structure for each run is therefore built from that run's own recovered copy, pulled straight out of its CaCoFold alignment.

```bash
DIR=/Users/agata/Desktop/RNAhub_extension/supplement/William_benchmark
cd $DIR/U1
```

#### 1. Get the Rfam U1 spliceosomal RNA CM (RF00003)
```bash
curl -s -L "https://rfam.org/family/RF00003/cm" -o RF00003.cm
```

#### 2. Check the model span covered by the queried locus
```bash
cmsearch --tblout elegans_vs_RF00003.tbl -o elegans_vs_RF00003.out -A elegans_vs_RF00003.sto \
  RF00003.cm $DIR/chosen_sequences/BX284602.5--12944967-12944804__elegans__U1.fasta
```
Full-length hit: model 1–164/164, seq 1–164/164.

#### 3. Build the "trusted" Rfam-consensus structure for each run's recovered elegans copy
```bash
python3 - <<EOF
import sys
sys.path.insert(0, "$DIR/scripts")
from make_single_seq_struct import parse_stockholm, project_individual

seq, ss, _ = parse_stockholm(
    "$DIR/rnahub2_invert_full_runs/U1/rscape_infernal/infernal_1.cacofold.sto",
    "NC_003283_11_9090876-9091039_1-161",
)
seq_i, _ = project_individual(seq, ss)
open("test_seq.fasta", "w").write(f">elegans_U1\n{seq_i}\n")

seq, ss, _ = parse_stockholm(
    "$DIR/rnahub1_invert60_runs/U1/rscape_infernal/infernal_1.cacofold.sto",
    "NC_003283_11_14463352-14463193",
)
seq_i, _ = project_individual(seq, ss)
open("r1_test_seq.fasta", "w").write(f">elegans_U1\n{seq_i}\n")
EOF

cmalign -o trusted_full.sto RF00003.cm test_seq.fasta
cmalign -o r1_trusted_full.sto RF00003.cm r1_test_seq.fasta
```
`cmalign` names both sequences `elegans_U1` — the `trusted_prefix` for step 4 in both runs.

#### 4. Extract the elegans row + CaCoFold structure from each run
```bash
python3 $DIR/scripts/make_single_seq_struct.py \
  trusted_full.sto elegans_U1 \
  $DIR/rnahub2_invert_full_runs/U1/rscape_infernal/infernal_1.cacofold.sto NC_003283_11_9090876-9091039_1-161 \
  trusted.sto test.sto

python3 $DIR/scripts/make_single_seq_struct.py \
  r1_trusted_full.sto elegans_U1 \
  $DIR/rnahub1_invert60_runs/U1/rscape_infernal/infernal_1.cacofold.sto NC_003283_11_14463352-14463193 \
  r1_trusted.sto r1_test.sto
```

#### 5. The actual `esl-compstruct` calls
```bash
# 80%-identity clustered database run
esl-compstruct trusted.sto test.sto
# -> 36/43 sensitivity (83.72%), 36/43 PPV (83.72%)

# 60%-identity clustered database run
esl-compstruct r1_trusted.sto r1_test.sto
# -> 32/42 sensitivity (76.19%), 32/44 PPV (72.73%)
```

### U4

Structural agreement for *C. elegans* U4 spliceosomal RNA (Rfam RF00015):

- **60%-identity clustered database** — `$DIR/rnahub1_invert60_runs/U4/` (elegans copy: chromosome V, `NC_003283.11:11488304-11488434`)
- **80%-identity clustered database** — `$DIR/rnahub2_invert_full_runs/U4/` (elegans copy: chromosome V, `NC_003283.11:11488296-11488434`)

Both runs recovered essentially the same U4 locus as the query, `$DIR/chosen_sequences/BX284605.5--11391214-11391076__elegans__U4.fasta` (139 nt) — coordinates differ only at the boundary.

```bash
DIR=/Users/agata/Desktop/RNAhub_extension/supplement/William_benchmark
cd $DIR/U4
```

#### 1. Get the Rfam U4 spliceosomal RNA CM (RF00015)
```bash
curl -s -L "https://rfam.org/family/RF00015/cm" -o RF00015.cm
```

#### 2. Check the model span covered by the queried locus
```bash
cmsearch --tblout elegans_vs_RF00015.tbl -o elegans_vs_RF00015.out -A elegans_vs_RF00015.sto \
  RF00015.cm $DIR/chosen_sequences/BX284605.5--11391214-11391076__elegans__U4.fasta
```
Full-length hit: model 1–139/139, seq 1–139/139.

#### 3. Build the "trusted" Rfam-consensus structure for each run's recovered elegans copy
```bash
python3 - <<EOF
import sys
sys.path.insert(0, "$DIR/scripts")
from make_single_seq_struct import parse_stockholm, project_individual

seq, ss, _ = parse_stockholm(
    "$DIR/rnahub2_invert_full_runs/U4/rscape_infernal/infernal_1.cacofold.sto",
    "NC_003283_11_11488434-11488296_1-132",
)
seq_i, _ = project_individual(seq, ss)
open("test_seq.fasta", "w").write(f">elegans_U4\n{seq_i}\n")

seq, ss, _ = parse_stockholm(
    "$DIR/rnahub1_invert60_runs/U4/rscape_infernal/infernal_1.cacofold.sto",
    "NC_003283_11_11488434-11488304",
)
seq_i, _ = project_individual(seq, ss)
open("r1_test_seq.fasta", "w").write(f">elegans_U4\n{seq_i}\n")
EOF

cmalign -o trusted_full.sto RF00015.cm test_seq.fasta
cmalign -o r1_trusted_full.sto RF00015.cm r1_test_seq.fasta
```
`cmalign` names both sequences `elegans_U4` — the `trusted_prefix` for step 4 in both runs.

#### 4. Extract the elegans row + CaCoFold structure from each run
```bash
python3 $DIR/scripts/make_single_seq_struct.py \
  trusted_full.sto elegans_U4 \
  $DIR/rnahub2_invert_full_runs/U4/rscape_infernal/infernal_1.cacofold.sto NC_003283_11_11488434-11488296_1-132 \
  trusted.sto test.sto

python3 $DIR/scripts/make_single_seq_struct.py \
  r1_trusted_full.sto elegans_U4 \
  $DIR/rnahub1_invert60_runs/U4/rscape_infernal/infernal_1.cacofold.sto NC_003283_11_11488434-11488304 \
  r1_trusted.sto r1_test.sto
```

#### 5. The actual `esl-compstruct` calls
```bash
# 80%-identity clustered database run
esl-compstruct trusted.sto test.sto
# -> 18/24 sensitivity (75.00%), 18/26 PPV (69.23%)

# 60%-identity clustered database run
esl-compstruct r1_trusted.sto r1_test.sto
# -> 17/24 sensitivity (70.83%), 17/29 PPV (58.62%)
```

### 5S

Structural agreement for *C. elegans* 5S ribosomal RNA (Rfam RF00001):

- **60%-identity clustered database** — `$DIR/rnahub1_invert60_runs/5S/` (elegans copy: chromosome V, `NC_003283.11:17120980-17121082`)
- **80%-identity clustered database** — `$DIR/rnahub2_invert_full_runs/5S/` (elegans copy: chromosome V, `NC_003283.11:17115903-17116009`)

5S rRNA is tandemly repeated in the elegans genome, so — as with U1/U2 — each run recovered a different genomic copy from the query locus, `$DIR/chosen_sequences/BX284605.5--17118958-17118837__elegans__5S.fasta` (122 nt; the model only spans positions 9–119 of it, see step 2).

```bash
DIR=/Users/agata/Desktop/RNAhub_extension/supplement/William_benchmark
cd $DIR/5S
```

#### 1. Get the Rfam 5S ribosomal RNA CM (RF00001)
```bash
curl -s -L "https://rfam.org/family/RF00001/cm" -o RF00001.cm
```

#### 2. Check the model span covered by the queried locus
```bash
cmsearch --tblout elegans_vs_RF00001.tbl -o elegans_vs_RF00001.out -A elegans_vs_RF00001.sto \
  RF00001.cm $DIR/chosen_sequences/BX284605.5--17118958-17118837__elegans__5S.fasta
```
Hit: model 1–111/111, seq 9–119/122.

#### 3. Build the "trusted" Rfam-consensus structure for each run's recovered elegans copy
```bash
python3 - <<EOF
import sys
sys.path.insert(0, "$DIR/scripts")
from make_single_seq_struct import parse_stockholm, project_individual

seq, ss, _ = parse_stockholm(
    "$DIR/rnahub2_invert_full_runs/5S/rscape_infernal/infernal_1.cacofold.sto",
    "NC_003283_11_17116009-17115903_2-106",
)
seq_i, _ = project_individual(seq, ss)
open("test_seq.fasta", "w").write(f">elegans_5S\n{seq_i}\n")

seq, ss, _ = parse_stockholm(
    "$DIR/rnahub1_invert60_runs/5S/rscape_infernal/infernal_1.cacofold.sto",
    "NC_003283_11_17120980-17121082",
)
seq_i, _ = project_individual(seq, ss)
open("r1_test_seq.fasta", "w").write(f">elegans_5S\n{seq_i}\n")
EOF

cmalign -o trusted_full.sto RF00001.cm test_seq.fasta
cmalign -o r1_trusted_full.sto RF00001.cm r1_test_seq.fasta
```
`cmalign` names both sequences `elegans_5S` — the `trusted_prefix` for step 4 in both runs.

#### 4. Extract the elegans row + CaCoFold structure from each run
```bash
python3 $DIR/scripts/make_single_seq_struct.py \
  trusted_full.sto elegans_5S \
  $DIR/rnahub2_invert_full_runs/5S/rscape_infernal/infernal_1.cacofold.sto NC_003283_11_17116009-17115903_2-106 \
  trusted.sto test.sto

python3 $DIR/scripts/make_single_seq_struct.py \
  r1_trusted_full.sto elegans_5S \
  $DIR/rnahub1_invert60_runs/5S/rscape_infernal/infernal_1.cacofold.sto NC_003283_11_17120980-17121082 \
  r1_trusted.sto r1_test.sto
```

#### 5. The actual `esl-compstruct` calls
```bash
# 80%-identity clustered database run
esl-compstruct trusted.sto test.sto
# -> 16/25 sensitivity (64.00%), 16/20 PPV (80.00%)

# 60%-identity clustered database run
esl-compstruct r1_trusted.sto r1_test.sto
# -> 18/25 sensitivity (72.00%), 18/28 PPV (64.29%)
```

### SSU

Structural agreement for *C. elegans* nuclear SSU (18S) rRNA (Rfam RF01960). Only the **60%-identity clustered database run** (`$DIR/rnahub1_invert60_runs/SSU/`) produced a CaCoFold structure for this family — the 80%-clustered run's `rnahub2_invert_full_runs/` has no `SSU/` output at all, so there is nothing to grade for that run.

Query locus: `$DIR/chosen_sequences/BX284601.5--15062084-15063836__elegans__SSU.fasta` (1753 nt); the recovered elegans copy in the CaCoFold alignment is the same locus, chromosome I `NC_003279.8:15062084-15063834`.

```bash
DIR=/Users/agata/Desktop/RNAhub_extension/supplement/William_benchmark
cd $DIR/SSU
```

#### 1. Get the Rfam SSU eukaryotic rRNA CM (RF01960)
```bash
curl -s -L "https://rfam.org/family/RF01960/cm" -o RF01960.cm
```

#### 2. Check the model span covered by the queried locus
```bash
cmsearch --tblout elegans_vs_RF01960.tbl -o elegans_vs_RF01960.out -A elegans_vs_RF01960.sto \
  RF01960.cm $DIR/chosen_sequences/BX284601.5--15062084-15063836__elegans__SSU.fasta
```
Full-length hit: seq 1–1753/1753.

#### 3. Build the "trusted" Rfam-consensus structure
```bash
python3 - <<EOF
import sys
sys.path.insert(0, "$DIR/scripts")
from make_single_seq_struct import parse_stockholm, project_individual

seq, ss, _ = parse_stockholm(
    "$DIR/rnahub1_invert60_runs/SSU/rscape_infernal/infernal_1.cacofold.sto",
    "NC_003279_8_15062084-15063834",
)
seq_i, _ = project_individual(seq, ss)
open("r1_test_seq.fasta", "w").write(f">elegans_SSU\n{seq_i}\n")
EOF

cmalign -o r1_trusted_full.sto RF01960.cm r1_test_seq.fasta
```
`cmalign` names the sequence `elegans_SSU` — the `trusted_prefix` for step 4.

#### 4. Extract the elegans row + CaCoFold structure
```bash
python3 $DIR/scripts/make_single_seq_struct.py \
  r1_trusted_full.sto elegans_SSU \
  $DIR/rnahub1_invert60_runs/SSU/rscape_infernal/infernal_1.cacofold.sto NC_003279_8_15062084-15063834 \
  r1_trusted.sto r1_test.sto
```

#### 5. The actual `esl-compstruct` call
```bash
esl-compstruct r1_trusted.sto r1_test.sto
# -> 138/442 sensitivity (31.22%), 138/269 PPV (51.30%)
```

### tRNA

Structural agreement for *C. elegans* tRNA (Rfam RF00005, the general tRNA model). Only the **80%-identity clustered database run** (`$DIR/rnahub2_invert_full_runs/tRNA/`) produced a CaCoFold structure — the 60%-clustered run's `tRNA/` folder has no `rscape_infernal/` output (the pipeline never reached the CM-refinement stage for this family at that clustering depth), so there is nothing to grade for that run.

Query locus: `$DIR/chosen_sequences/BX284606.5--3994608-3994666__elegans__tRNA.fasta` (59 nt, chromosome X). tRNA genes are present in many nearly-identical copies genome-wide, and the 80%-clustered run's search recovered a different copy, chromosome IV `NC_003282.8:16684391-16684448`.

```bash
DIR=/Users/agata/Desktop/RNAhub_extension/supplement/William_benchmark
cd $DIR/tRNA
```

#### 1. Get the Rfam tRNA CM (RF00005)
```bash
curl -s -L "https://rfam.org/family/RF00005/cm" -o RF00005.cm
```

#### 2. Check the model span covered by the queried locus
```bash
cmsearch --tblout elegans_vs_RF00005.tbl -o elegans_vs_RF00005.out -A elegans_vs_RF00005.sto \
  RF00005.cm $DIR/chosen_sequences/BX284606.5--3994608-3994666__elegans__tRNA.fasta
```
Full-length hit: seq 1–59/59.

#### 3. Build the "trusted" Rfam-consensus structure for the recovered elegans copy
```bash
python3 - <<EOF
import sys
sys.path.insert(0, "$DIR/scripts")
from make_single_seq_struct import parse_stockholm, project_individual

seq, ss, _ = parse_stockholm(
    "$DIR/rnahub2_invert_full_runs/tRNA/rscape_infernal/infernal_1.cacofold.sto",
    "NC_003282_8_16684448-16684391_1-57",
)
seq_i, _ = project_individual(seq, ss)
open("test_seq.fasta", "w").write(f">elegans_tRNA\n{seq_i}\n")
EOF

cmalign -o trusted_full.sto RF00005.cm test_seq.fasta
```
`cmalign` names the sequence `elegans_tRNA` — the `trusted_prefix` for step 4.

#### 4. Extract the elegans row + CaCoFold structure
```bash
python3 $DIR/scripts/make_single_seq_struct.py \
  trusted_full.sto elegans_tRNA \
  $DIR/rnahub2_invert_full_runs/tRNA/rscape_infernal/infernal_1.cacofold.sto NC_003282_8_16684448-16684391_1-57 \
  trusted.sto test.sto
```

#### 5. The actual `esl-compstruct` call
```bash
esl-compstruct trusted.sto test.sto
# -> 8/13 sensitivity (61.54%), 8/9 PPV (88.89%)
```

### CD-box (excluded)

`$DIR/chosen_sequences/BX284605.5--11175713-11175529__elegans__CD-box.fasta` was **not** benchmarked against Rfam. RNAhub's CD-box run only ever builds its own de novo covariance model from the search hits (see the `NAME`/`COM` fields in `rscape_output/*.cacofold.cm`) — it is not tied to a specific named Rfam family, and "CD-box" (box C/D snoRNA) is a broad structural class covering thousands of distinct Rfam families, so there is no single accession to fetch and align against the way there is for the other families here. In addition, the 60%-clustered run's `CD-box/` folder has no `rscape_infernal/` output at all, so even a same-run comparison isn't possible. If the specific C/D-box snoRNA gene (and its Rfam accession, if one exists) is known, that can be substituted in and run through the same pipeline as the sections above.
