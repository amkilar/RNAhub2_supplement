#!/bin/bash
#SBATCH --job-name=TR_vert
#SBATCH -c 2                             
#SBATCH -t 07-00:00          
#SBATCH -p eddy              
#SBATCH --mem=16G
#SBATCH --exclude holygpu8a[26504-26506],holygpu7c0522,holygpu7c0530,holygpu7c0920
#SBATCH -e /n/eddy_lab/users/akilar/telomerase_RNA_vert/realign_Rfam_model/%j.err
#SBATCH -o /n/eddy_lab/users/akilar/telomerase_RNA_vert/realign_Rfam_model/%j.out



RFAM_model="/n/eddy_lab/users/akilar/telomerase_RNA/check/RF00024.cm"

#---------------- VERTEBRATES ------------------#

V3="/n/eddy_lab/users/akilar/telomerase_RNA_vert/rnahub/telomerase_RNA_vert/v3_rm.sto"

RESULT_DIR="/n/eddy_lab/users/akilar/telomerase_RNA_vert/realign_Rfam_model"
V3_fasta="${RESULT_DIR}/v3_rm.fasta"
TBLOUT="${RESULT_DIR}/cmsearch.tblout"
CMOUT="${RESULT_DIR}cmsearch.out"
REALIGNMENT="${RESULT_DIR}/realignment.sto"

mkdir -p ${RESULT_DIR}

esl-reformat fasta $V3 > $V3_fasta
cmsearch --tblout ${TBLOUT} ${RFAM_model} $V3_fasta > ${CMOUT}

cmalign $RFAM_model $V3_fasta > $REALIGNMENT
esl-alistat $REALIGNMENT > ${RESULT_DIR}/realignment_stats.txt

mkdir -p "${RESULT_DIR}/rscape"
R-scape --outdir ${RESULT_DIR}/rscape --cacofold --outtree $REALIGNMENT | tee "${RESULT_DIR}/rscape/rscape_results.txt"


### R-scape --r2rall 
mkdir -p "${RESULT_DIR}/rscape_r2rall"

R-scape --outdir ${RESULT_DIR}/rscape_r2rall \
    --cacofold --r2rall --outtree $REALIGNMENT \
    | tee "${RESULT_DIR}/rscape_r2rall/rscape_results.txt"




