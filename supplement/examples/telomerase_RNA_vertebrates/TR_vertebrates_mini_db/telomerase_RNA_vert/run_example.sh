#!/bin/bash
#SBATCH --job-name=TR_vert
#SBATCH -c 4                             
#SBATCH -t 07-00:00          
#SBATCH -p eddy              
#SBATCH --mem=32G
#SBATCH --exclude holygpu8a[26504-26506],holygpu7c0522,holygpu7c0530,holygpu7c0920
#SBATCH -e /n/eddy_lab/users/akilar/telomerase_RNA_vert/%j.err
#SBATCH -o /n/eddy_lab/users/akilar/telomerase_RNA_vert/%j.out

module add Mambaforge
mamba activate /n/home10/akilar/software/env_snakemake

QUERY="/n/eddy_lab/users/akilar/telomerase_RNA_vert/telomerase_RNA_vert.fa"


# per-sequence output dir
OUT_ROOT="/n/eddy_lab/users/akilar/telomerase_RNA_vert"

# point the pipeline at this seq
INPUT_GENOMES="/n/eddy_lab/data/RNAhub_genomes/Vertebrate_reference_genomes/genomes_compressed/genomes_naf"
DB_NAME="Vertebrates"


EVAL_THRESH=10

PREP_SMK="/n/eddy_lab/users/akilar/nematoda_new/screened_sequences/prepare_db_nematoda_1_cpu_naf.py"
NHMMER="/n/home10/akilar/software/my_hmmer/hmmer/src/nhmmer"
RNAHUB="/n/eddy_lab/users/akilar/rnahub/rnahub"

DB="$OUT_ROOT/${DB_NAME}.fasta"
RESULTS="$OUT_ROOT/rnahub"
mkdir -p "$RESULTS"

snakemake --snakefile "$PREP_SMK" \
        --scheduler greedy \
        --rerun-incomplete \
        --cores 4 \
        --config DB_NAME=$DB_NAME EVAL_THRESH=$EVAL_THRESH \
                INPUT_DIR_GENOMES=$INPUT_GENOMES INPUT_QUERY="$QUERY" \
                OUTPUT_DIR_DB="$OUT_ROOT" NHMMER=$NHMMER \
        > "$OUT_ROOT/prepare_db.log" 2>&1


mamba activate base

python "$RNAHUB/rnahub.py" --cpus 4 --input "$QUERY" --db "$DB" --job-folder "$RESULTS" > "$RESULTS/rnahub.log"

