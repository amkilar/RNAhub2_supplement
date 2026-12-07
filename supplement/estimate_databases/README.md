
## Taxonomic representation of selected genomes in clustering method

### Execution
Use script `taxonomic_representation_sizes.R` to repoduce the analysis.

### 01 Input Data

This analysis uses genome selection tables generated in a previous analysis by William for the original paper.
These files define which genome is selected as the representative for each cluster at different clustering thresholds.

Input files:
- RNaseMRP_one_per_cluster_0.60.csv	
- RNaseMRP_one_per_cluster_0.65.csv	
- RNaseMRP_one_per_cluster_0.70.csv
- RNaseMRP_one_per_cluster_0.80.csv
- RNaseMRP_one_per_cluster_0.825.csv


##### Context for clustering method

Steps for subclustering:
- Generate aligment for RNase MRP using the Rfam cm and cmsearch at E-value of 1e-10. 
- Keep top hit per genome to represent the genome. 
- Use eslmsacluster.c to group the sequences into clusters where clusters share sequence identity of at least x%. 
- Iterate through values of x from 0.50 to 0.80 (or up to 0.90 for vertebrates). 
- Build subclustered genome databases, with one genome chosen randomly per cluster. 
- Run RNAhub workflow for three positive control structural RNAs (U1,U2,U3) and determine the subclustered genome db that has the best tradeoff between genome DB size + compute time vs. R-scape covariations. 


### 02 Results: Taxonomic representation of selected genomes

This step quantifies the taxonomic coverage of the selected representative genomes and visualizes how well the RNAhub genome set represents available diversity.

##### Goal

For each target group (kingdom / major clade), estimate:
- how many genomes are present in the RNAhub selected set, and
- how many genomes are available in NCBI at the same taxonomic level (using a defined counting rule, e.g., one genome per species),
then compute the representation fraction.

#### Example

For mammals (evaluated at the **order** level), the current RNAhub genome representation includes **21 genomes** for Primates, out of **235 genomes** available in NCBI (**counting one genome per species**).

#### Taxonomic levels evaluated

The script generates summaries/visualizations for multiple taxonomy cutoffs:
- Class
- Order
- Family

Target groups (visualized separately)
- Vertebrates
- Mammals (separately from Vertebrates)
- Invertebrates
- Plants
- Fungi

### Output

The script produces visualization(s) showing taxonomic representation at each cutoff level and for each target group.


---

```bash
# Download input files for plots reproducing - 01_input_data
scp -r ody:/n/eddy_lab/users/akilar/RNAhub_genomes_selection/RNaseMRP_one_per_cluster_0.60_plants.csv .
scp -r ody:/n/eddy_lab/users/akilar/RNAhub_genomes_selection/Plants_taxonomy_table.tsv .
scp -r ody:/n/eddy_lab/users/akilar/RNAhub_genomes_selection/plant_genome_sizes_naf.tsv .
scp -r ody:/n/eddy_lab/users/akilar/RNAhub_genomes_selection/RNaseMRP_one_per_cluster_0.80.csv .
scp -r ody:/n/eddy_lab/users/akilar/RNAhub_genomes_selection/Vertebrates_taxonomy_table.tsv .
scp -r ody:/n/eddy_lab/users/akilar/RNAhub_genomes_selection/vertebrate_genome_sizes_naf.tsv .
scp -r ody:/n/eddy_lab/users/akilar/RNAhub_genomes_selection/RNaseMRP_one_per_cluster_0.60.csv .
scp -r ody:/n/eddy_lab/users/akilar/RNAhub_genomes_selection/Invertebrate_taxonomy_table.tsv .
scp -r ody:/n/eddy_lab/users/akilar/RNAhub_genomes_selection/invertebrate_genome_sizes_naf.tsv .
scp -r ody:/n/eddy_lab/users/akilar/RNAhub_genomes_selection/RNaseMRP_one_per_cluster_0.70.csv .
scp -r ody:/n/eddy_lab/users/akilar/RNAhub_genomes_selection/Fungi_taxonomy_table.tsv .
scp -r ody:/n/eddy_lab/users/akilar/RNAhub_genomes_selection/fungi_genome_sizes_naf.tsv .
scp -r ody:/n/eddy_lab/users/akilar/RNAhub_genomes_selection/RNaseMRP_one_per_cluster_0.825.csv .
scp -r ody:/n/eddy_lab/users/akilar/RNAhub_genomes_selection/Mammals_taxonomy_table.tsv .
scp -r ody:/n/eddy_lab/users/akilar/RNAhub_genomes_selection/mammalian_genome_sizes_naf.tsv .
```
