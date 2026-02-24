library(tidyverse)

#--------------------------------------------------------------------------------------------------------------------------------------------------------

#65
plant_subclustered <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/RNaseMRP_one_per_cluster_0.65.csv"
plant_taxonomy <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/Plants_taxonomy_table.tsv"
plant_sizes <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/plant_genome_sizes_naf.tsv"


#80  
vertebrate_subclustered <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/RNaseMRP_all_genomes_0.80.csv"
vertebrates_taxonomy <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/Vertebrates_taxonomy_table.tsv"
vertebrates_sizes <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/vertebrate_genome_sizes_naf.tsv"

#60  
invertebrates_subclustered <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/RNaseMRP_one_per_cluster_0.60.csv"
invertebrates_taxonomy <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/Invertebrate_taxonomy_table.tsv"
invertebrates_sizes <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/invertebrate_genome_sizes_naf.tsv"

#70
fungi_subclustered <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/RNaseMRP_one_per_cluster_0.70.csv"
fungi_taxonomy <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/Fungi_taxonomy_table.tsv"
fungi_sizes <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/fungi_genome_sizes_naf.tsv"


#------------------- UPDATING UP TO THE MOST RECENT NUMBERS ON RNAHUB WEBPAGE --------------------------

#60
plant_subclustered <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/RNaseMRP_one_per_cluster_0.60_plants.csv"
plant_taxonomy <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/Plants_taxonomy_table.tsv"
plant_sizes <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/plant_genome_sizes_naf.tsv"


#80  
vertebrate_subclustered <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/RNaseMRP_one_per_cluster_0.80.csv"
vertebrates_taxonomy <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/Vertebrates_taxonomy_table.tsv"
vertebrates_sizes <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/vertebrate_genome_sizes_naf.tsv"

#60  
invertebrates_subclustered <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/RNaseMRP_one_per_cluster_0.60.csv"
invertebrates_taxonomy <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/Invertebrate_taxonomy_table.tsv"
invertebrates_sizes <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/invertebrate_genome_sizes_naf.tsv"

#70
fungi_subclustered <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/RNaseMRP_one_per_cluster_0.70.csv"
fungi_taxonomy <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/Fungi_taxonomy_table.tsv"
fungi_sizes <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/fungi_genome_sizes_naf.tsv"

#70
mammals_subclustered <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/RNaseMRP_one_per_cluster_0.825.csv"
mammals_taxonomy <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/Mammals_taxonomy_table.tsv"
mammals_sizes <- "/Users/agata/mnt/eddy/RNAhub_genomes_selection/mammalian_genome_sizes_naf.tsv"

#------------------------------------------------------------------------------------------------------------




# Helper to normalize missing taxon names to "others"
normalize_taxon <- function(x) {
  ifelse(is.na(x) | x == "" | x == "NA", "others", x)
}



prepare_data <- function(taxonomy_input, subclusterd_input, genomes_sizes, db) {
  
  taxonomy <- as.tibble(read_tsv(taxonomy_input, col_names = TRUE, na = c("", "NA")))
  RNAhub_genomes <- as.tibble(read.csv(subclusterd_input, header = TRUE)) %>%
    select(Genome_accession, Organism_name) %>%
    rename(accession = Genome_accession, organism = Organism_name) %>%
    mutate(rnahub = TRUE)
  sizes <- as.tibble(read_tsv(genomes_sizes, col_names = TRUE, na = c("", "NA"))) %>%
    rename(accession = GCA_id)
  
  
  print(paste0("Out of ", nrow(taxonomy), " genomes in the taxonomy table, ", nrow(RNAhub_genomes), 
               " are represented in the selected genomes, which is ", round(nrow(RNAhub_genomes)/nrow(taxonomy)*100, 2), "% of all genomes. ",
               "The size of all genomes is ", round(sum(sizes$size_MB) / 1024, 2), " Gb, with average genome size ", round(mean(sizes$size_MB), 2), " Mb"))
  
  merge <- taxonomy %>%
    left_join(RNAhub_genomes, by = c("accession")) %>%
    left_join(sizes, by = c("accession"))
  
  # Do I have some genomes that are in RNAhub but not in the taxonomy table?
  check <- RNAhub_genomes %>%
    anti_join(taxonomy, by = c("accession"))
  
  print(paste0("There are ", nrow(check), " genomes in the selected genomes that are not in the taxonomy table."))
  
  # ---- 1) Prep once: ensure clean taxon columns ----
  merge_clean <- merge %>%
    mutate(
      order  = normalize_taxon(order),
      class  = normalize_taxon(class),
      family = normalize_taxon(family)
    )
  
  out_dir <- paste0("/Users/agata/mnt/eddy/RNAhub_genomes_selection/", db)
  write_csv(merge_clean, paste0(out_dir, "/", db, "_table_sizes_taxonomy.csv"))
  
  return(merge_clean)
}


library(forcats)
library(scales)


### Function for plots
plot_taxon_representation <- function(df, rank_col, db, color) {

  # Build a working column 'taxon' without tidy-eval
  df <- df %>%
    mutate(
      taxon = df[[rank_col]],
      taxon = ifelse(is.na(taxon) | taxon == "" | taxon == "NA", "others", taxon)
    )
  
  agg <- df %>%
    group_by(taxon) %>%
    summarise(
      total = n(),
      represented = sum(rnahub %in% TRUE, na.rm = TRUE),
      total_size_MB = round(sum(size_MB[rnahub %in% TRUE], na.rm = TRUE), digits = 0), #the size of current genomes at RNAhub webserver
      avg_size_MB = round(mean(size_MB, na.rm = TRUE, digits=0)),
      .groups = "drop"
    ) %>%
    mutate(
      pct_rep = round(100 * represented / total, digits = 1),
      taxon = fct_reorder(taxon, total, .desc = FALSE)
    ) 
  
  
  p <- ggplot(agg, aes(x = pct_rep, y = taxon)) +
    geom_col(fill = color) +
    # reference lines
    geom_vline(xintercept = 50, color = "red",   linewidth = 1, linetype = "dashed") +
    geom_vline(xintercept = 75, color = "orange", linewidth = 1, linetype = "dashed") +
    geom_text(aes(label = paste0(represented, "/", total)),
              hjust = -0.05, size = 3) +
    
    geom_text(aes(x = 110, label = paste0("~", avg_size_MB, " MB, =", total_size_MB, " MB")),
              hjust = -0.05, size = 5) +
    
    scale_x_continuous(
      #limits = c(0, 100),
      breaks = c(0, 25, 50, 75, 100),
      labels = function(x) paste0(x, "%")
    ) +
    labs(
      title = paste("Representation by", rank_col),
      x = "% genomes represented in RNAhub",
      y = rank_col
    ) +
    coord_cartesian(xlim = c(0, 130)) +
    theme_classic(base_size = 14) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  # Dynamic height so long lists stay readable
  height_in <- max(6, nrow(agg) * 0.25)
  
  out_dir <- paste0("/Users/agata/mnt/eddy/RNAhub_genomes_selection/", db)
  
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }
  
  ggsave(paste0(out_dir, "/", db, "_", rank_col, ".eps"),
         p, width = 10, height = height_in, dpi = 200, device = "eps", limitsize = FALSE)
  
  ggsave(paste0(out_dir, "/", db, "_", rank_col, ".png"),
         p, width = 10, height = height_in, dpi = 200, device = "png", limitsize = FALSE)

  ggsave(paste0(out_dir, "/", db, "_", rank_col, ".pdf"),
         p, width = 10, height = height_in, dpi = 200, device = "pdf", limitsize = FALSE)

  
  under75 <- agg %>% filter(pct_rep < 75) %>% arrange(-total)
  write_csv(under75, paste0(out_dir, "/", db, "_", rank_col, "_under75.csv"))

  
  p
  
  #return(agg)
}


#0496FF - Vertebrates
#0f7173 - plants
#ffbc42 - fungi
#d81159 - invertebrates
#54494b - mammals


# Usage:
merge_clean <- prepare_data(vertebrates_taxonomy, vertebrate_subclustered, vertebrates_sizes, "Vertebrates")
plot_taxon_representation(merge_clean, "order",  "Vertebrates", "#0496FF")
plot_taxon_representation(merge_clean, "class",  "Vertebrates", "#0496FF")
plot_taxon_representation(merge_clean, "family", "Vertebrates", "#0496FF")

merge_clean <- prepare_data(fungi_taxonomy, fungi_subclustered, fungi_sizes, "Fungi")
plot_taxon_representation(merge_clean, "order",  "Fungi", "#ffbc42")
plot_taxon_representation(merge_clean, "class",  "Fungi", "#ffbc42")
plot_taxon_representation(merge_clean, "family", "Fungi", "#ffbc42")

merge_clean <- prepare_data(plant_taxonomy, plant_subclustered, plant_sizes, "Plants")
plot_taxon_representation(merge_clean, "order",  "Plants", "#0f7173")
plot_taxon_representation(merge_clean, "class",  "Plants", "#0f7173")
plot_taxon_representation(merge_clean, "family", "Plants", "#0f7173")

merge_clean <- prepare_data(invertebrates_taxonomy, invertebrates_subclustered, invertebrates_sizes, "Invertebrates")
plot_taxon_representation(merge_clean, "order",  "Invertebrates", "#d81159")
plot_taxon_representation(merge_clean, "class",  "Invertebrates", "#d81159")
plot_taxon_representation(merge_clean, "family", "Invertebrates", "#d81159")

merge_clean <- prepare_data(mammals_taxonomy, mammals_subclustered, mammals_sizes, "Mammals")
plot_taxon_representation(merge_clean, "order",  "Mammals", "#54494b")
plot_taxon_representation(merge_clean, "class",  "Mammals", "#54494b")
plot_taxon_representation(merge_clean, "family", "Mammals", "#54494b")



merge_clean <- prepare_data(vertebrates_taxonomy, vertebrate_subclustered, vertebrates_sizes, "Vertebrates")

merge_clean %>% filter(rnahub %in% TRUE) %>% nrow()


