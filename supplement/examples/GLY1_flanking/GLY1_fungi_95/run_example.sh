#!/usr/bin/env bash

conda activate base

QUERY="/home/akilar/GLY1_example/GLY1_query.fa"
FLANKED="/home/akilar/GLY1_example/GLY1_query_flanked.fa"

# per-sequence output dir
OUT_ROOT="/home/akilar/GLY1_fungi_95"

# point the pipeline at this seq
INPUT_GENOMES="/mnt/db2/dbs/fungi"
DB_NAME="Fungi_95"


EVAL_THRESH=10
PREP_SMK="/home/akilar/prepare_database_rnahub/prepare_db.py"
NHMMER="/usr/local/bin/nhmmer"
RNAHUB="/home/akilar/rnahub/rnahub/"

DB="$OUT_ROOT/${DB_NAME}.fasta"
RESULTS="$OUT_ROOT/rnahub"
mkdir -p "$RESULTS"

time snakemake --snakefile "$PREP_SMK" \
        --scheduler greedy \
        --rerun-incomplete \
        --cores 8 \
        --config DB_NAME=$DB_NAME EVAL_THRESH=$EVAL_THRESH \
                INPUT_DIR_GENOMES=$INPUT_GENOMES INPUT_QUERY="$FLANKED" \
                OUTPUT_DIR_DB="$OUT_ROOT" NHMMER=$NHMMER \
        > "$OUT_ROOT/prepare_db.log" 2>&1


python "$RNAHUB/rnahub.py" --cpus 8 --input "$QUERY" --db "$DB" --flanked "$FLANKED" --job-folder "$RESULTS" > "$RESULTS/rnahub.log"








#####

RESULTS="/home/akilar/GLY1_example/v4_eval_-10"
mkdir -p "$RESULTS"

python "$RNAHUB/rnahub.py" --cpus 2 --input "$QUERY" --iteractions 4 --db "$DB" --flanked "$FLANKED" --job-folder "$RESULTS" > "$RESULTS/rnahub.log"



RESULTS="/home/akilar/GLY1_example/v5_eval_-10"
mkdir -p "$RESULTS"

python "$RNAHUB/rnahub.py" --cpus 2 --input "$QUERY" --iteractions 5 --db "$DB" --flanked "$FLANKED" --job-folder "$RESULTS" > "$RESULTS/rnahub.log"


