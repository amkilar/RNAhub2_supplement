


RFAM="/Users/agata/Desktop/RNAhub_extension/supplement/examples/telomerase_RNA_vertebrates/TR_plot_experiment/RF00024.cm"
V3="/Users/agata/Desktop/RNAhub_extension/supplement/examples/telomerase_RNA_vertebrates/TR_plot_experiment/original_RNAhub/v3_rm.sto"

cd /Users/agata/Desktop/RNAhub_extension/supplement/examples/telomerase_RNA_vertebrates/TR_plot_experiment/original_RNAhub



esl-reformat fasta "$V3" > vertebrates_sequences.fa

### Extract the sequence of human (top one)



cmalign --outformat Stockholm \
        "$RFAM" \
        /Users/agata/Desktop/RNAhub_extension/supplement/examples/telomerase_RNA_vertebrates/TR_plot_experiment/original_RNAhub/human_from_v3.fa \
        > human_seq_on_Rfam.sto


### Build model from human sequence and TR structure

cmbuild human_Rfam.cm human_seq_on_Rfam.sto

### Align the V3 sequences to the human_Rfam.cm model

cmalign \
    --outformat Stockholm \
    -o structured_alignment_v3.sto \
    human_Rfam.cm $V3


mkdir -p R-scape_out_-s
R-scape -s --outdir R-scape_out_-s structured_alignment_v3.sto

mkdir -p R-scape_out
R-scape --outdir R-scape_out structured_alignment_v3.sto

