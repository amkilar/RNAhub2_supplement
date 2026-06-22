


RFAM="/Users/agata/Desktop/RNAhub_extension/supplement/examples/telomerase_RNA_vertebrates/TR_plot_experiment/RF00024.cm"
V3="/Users/agata/Desktop/RNAhub_extension/supplement/examples/telomerase_RNA_vertebrates/TR_plot_experiment/original_RNAhub/v3_rm.sto"

cd /Users/agata/Desktop/RNAhub_extension/supplement/examples/telomerase_RNA_vertebrates/TR_plot_experiment/original_RNAhub



esl-reformat fasta "$V3" > vertebrates_sequences.fa

### Extract the sequence of human (top one)



cmalign --outformat Stockholm \
        "$RFAM" \
        /Users/agata/Desktop/RNAhub_extension/supplement/examples/telomerase_RNA_vertebrates/TR_plot_experiment/mini_db/human_from_v3.fa \
        > human_seq_on_Rfam.sto


esl-reformat pfam human_seq_on_Rfam.sto > human_seq_on_Rfam_one_line.sto

esl-reformat pfam $V3 > ${V3}_one_line.sto


esl-reformat pfam /Users/agata/Desktop/RNAhub_extension/supplement/examples/telomerase_RNA_vertebrates/TR_plot_experiment/RF00024.stockholm.txt > /Users/agata/Desktop/RNAhub_extension/supplement/examples/telomerase_RNA_vertebrates/TR_plot_experiment/RF00024.stk

### Adjust manually



mkdir -p R-scape_out_-s
R-scape -s --outdir R-scape_out_-s v3_rm_struct_by_hand.sto

mkdir -p R-scape_out
R-scape --outdir R-scape_out v3_rm_struct_by_hand.sto

mkdir -p R-scape_pseudoknot_out_-s
/Users/agata/Downloads/rscape_v2.6.8/bin/R-scape -s --outdir R-scape_pseudoknot_out_-s /Users/agata/Desktop/RNAhub_extension/supplement/examples/telomerase_RNA_vertebrates/TR_plot_experiment/original_RNAhub/v3_rm_struct_by_hand_pseudoknot.sto

mkdir -p R-scape_pseudoknot_out
/Users/agata/Downloads/rscape_v2.6.8/bin/R-scape --outdir R-scape_pseudoknot_out /Users/agata/Desktop/RNAhub_extension/supplement/examples/telomerase_RNA_vertebrates/TR_plot_experiment/original_RNAhub/v3_rm_struct_by_hand_pseudoknot.sto

# Check agains Rfam

