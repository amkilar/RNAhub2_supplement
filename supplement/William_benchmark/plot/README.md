

# Generate the Rfview for selected examples with 'R-scape 2.6.16 (August 2026)'

```
DIR="/Users/agata/Desktop/RNAhub_extension/supplement/William_benchmark"

# --- RNase P ---

# RNAhub
mkdir -p $DIR/plot/RNaseP/RNAhub
R-scape --cacofold --outdir $DIR/plot/RNaseP/RNAhub $DIR/rnahub1_invert60_runs/RNaseP_nuc/infernal.sto

# RNAhub2
mkdir -p $DIR/plot/RNaseP/RNAhub2
R-scape --cacofold --outdir $DIR/plot/RNaseP/RNAhub2 $DIR/rnahub2_invert_full_runs/RNaseP_nuc/infernal.sto

# Rfam
curl -s -L "https://rfam.org/family/RF00009/alignment" -o $DIR/plot/RNaseP/rfam_seed/RF00009.seed.sto
R-scape --outdir $DIR/plot/RNaseP/rfam_seed $DIR/plot/RNaseP/rfam_seed/RF00009.seed.sto

# --- U1 ---

# RNAhub
mkdir -p $DIR/plot/U1/RNAhub
R-scape --cacofold --outdir $DIR/plot/U1/RNAhub $DIR/rnahub1_invert60_runs/U1/infernal.sto

# RNAhub2
mkdir -p $DIR/plot/U1/RNAhub2
R-scape --cacofold --outdir $DIR/plot/U1/RNAhub2 $DIR/rnahub2_invert_full_runs/U1/infernal.sto

# Rfam
mkdir -p $DIR/plot/U1/rfam_seed
curl -s -L "https://rfam.org/family/RF00003/alignment" -o $DIR/plot/U1/rfam_seed/RF00003.seed.sto
R-scape --outdir $DIR/plot/U1/rfam_seed $DIR/plot/U1/rfam_seed/RF00003.seed.sto
```

## Re-plotting an existing structure in a different layout

`R-scape` always calls RFview with the default `auto` layout and no way to override it. To get a specific layout (`auto` | `naview` | `radiate` — found via `strings` on `RFview.app/Contents/Resources/app.asar`, since `RFview --help` opens a GUI window instead of printing usage and hangs a non-interactive shell), call the bundled RFview binary directly on R-scape's own intermediate files instead of re-running R-scape:

```bash
DIR="/Users/agata/Desktop/RNAhub_extension/supplement/William_benchmark"
RFVIEW="/Users/agata/Downloads/rscape_v2.6.11/lib/RFview/RFview-1.1.3/mac/RFview.app/Contents/MacOS/RFview"

# RNase P, Rfam seed (RF00009), radiate layout
env -u ELECTRON_RUN_AS_NODE "$RFVIEW" \
  --incSsEnds \
  --structureFile "$DIR/plot/RNaseP/rfam_seed/RF00009_RNaseP_nuc.original.sto" \
  --basePairAnno "$DIR/plot/RNaseP/rfam_seed/RF00009_RNaseP_nuc.cov" \
  --layout radiate \
  --svg "$DIR/plot/RNaseP/rfam_seed/RF00009_RNaseP_nuc.radiate.RFview.sto.svg" \
  --pdf "$DIR/plot/RNaseP/rfam_seed/RF00009_RNaseP_nuc.radiate.RFview.sto.pdf"
```

`--structureFile`/`--basePairAnno` are R-scape's own outputs from the run being re-plotted (`*.original.sto` for a plain `R-scape` call, `*.cacofold.sto` for a `--cacofold` call, each paired with the matching `.cov`) — swap those two paths to re-plot any other family/run in `radiate` or `naview`, no need to re-run R-scape itself.

Note: RFview is an Electron app. If launched from a shell with `ELECTRON_RUN_AS_NODE=1` set (e.g. VS Code's integrated terminal / extension host), it silently runs as plain Node instead of exporting the SVG/PDF — the process still exits 0, but no output file is written. Unset it first: `env -u ELECTRON_RUN_AS_NODE ...`.
