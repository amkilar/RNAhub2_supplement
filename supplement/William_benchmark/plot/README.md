

# Generate the Rfview for selected examples with 'R-scape 2.6.16 (August 2026)'

```
DIR="/Users/agata/Desktop/RNAhub_extension/supplement/William_benchmark"

# RNAhub
mkdir -p $DIR/plot/RNaseP/RNAhub
R-scape -s --outdir $DIR/plot/RNaseP/RNAhub $DIR/rnahub1_invert60_runs/RNaseP_nuc/infernal.sto

# RNAhub2
mkdir -p $DIR/plot/RNaseP/RNAhub2
R-scape -s --outdir $DIR/plot/RNaseP/RNAhub $DIR/rnahub2_invert_full_runs/RNaseP_nuc/infernal.sto

# Rfam
R-scape 





