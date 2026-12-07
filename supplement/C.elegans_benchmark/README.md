# Reproduce the plot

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