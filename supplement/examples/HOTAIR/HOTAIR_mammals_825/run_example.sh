#!/usr/bin/env bash

conda activate base

QUERY="/home/akilar/rnahub_examples/HOTAIR_domain_1/HOTAIR_domain_1.fa"

# per-sequence output dir
OUT_ROOT="/home/akilar/rnahub_examples/HOTAIR_mammals_825"

# point the pipeline at this seq
INPUT_GENOMES="/mnt/db2/dbs/mammals_825"
DB_NAME="Mammals_825"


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
        --cores 2 \
        --config DB_NAME=$DB_NAME EVAL_THRESH=$EVAL_THRESH \
                INPUT_DIR_GENOMES=$INPUT_GENOMES INPUT_QUERY="$QUERY" \
                OUTPUT_DIR_DB="$OUT_ROOT" NHMMER=$NHMMER \
        > "$OUT_ROOT/prepare_db.log" 2>&1

python "$RNAHUB/rnahub.py" --cpus 2 --input "$QUERY" --db "$DB" --job-folder "$RESULTS" > "$RESULTS/rnahub.log"

