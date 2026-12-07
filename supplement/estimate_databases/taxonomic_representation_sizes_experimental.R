require(tidyverse)
require(forcats)
require(scales)
require(patchwork)

# Set this once and keep all paths relative to the supplement folder.
supplement_dir <- "/Users/agata/Desktop/RNAhub_extension/supplement/estimate_databases"
input_dir <- file.path(supplement_dir, "01_input_data")
results_counts_dir <- file.path(supplement_dir, "results_counts")
databases_genomes_dir <- "/Users/agata/Desktop/RNAhub_extension/supplement/databases_genomes"

# Count-plot x-axis. Use NULL for automatic kingdom-specific limits.
count_x_axis_limit <- 1100

# Collapse taxa with fewer than this many genomes in the taxonomy table into "others".
# Keep these kingdom-specific so you can tune them separately.
vertebrates_min_taxon_total <- 50
fungi_min_taxon_total <- 200
plants_min_taxon_total <- 100
invertebrates_min_taxon_total <- 50
mammals_min_taxon_total <- 50

# Font sizes for count-based plots
count_x_axis_title_size <- 11
count_label_text_size <- 10 / .pt
count_taxon_text_size <- 12

# Physical plot sizing for consistent bar thickness across outputs.
plot_base_height_in <- 1.5
plot_bar_height_in <- 0.25
count_plot_width_in <- 10
compare_plot_width_in <- 6

#--------------------------------------------------------------------------------------------------------------------------------------------------------

#60
plant_subclustered <- file.path(input_dir, "RNaseMRP_one_per_cluster_0.60_plants.csv")
plant_taxonomy <- file.path(input_dir, "Plants_taxonomy_table.tsv")
plant_sizes <- file.path(input_dir, "plant_genome_sizes_naf.tsv")


#80  
vertebrate_subclustered <- file.path(input_dir, "RNaseMRP_one_per_cluster_0.80.csv")
vertebrates_taxonomy <- file.path(input_dir, "Vertebrates_taxonomy_table.tsv")
vertebrates_sizes <- file.path(input_dir, "vertebrate_genome_sizes_naf.tsv")

#60  
invertebrates_subclustered <- file.path(input_dir, "RNaseMRP_one_per_cluster_0.60.csv")
invertebrates_taxonomy <- file.path(input_dir, "Invertebrate_taxonomy_table.tsv")
invertebrates_sizes <- file.path(input_dir, "invertebrate_genome_sizes_naf.tsv")

#70
fungi_subclustered <- file.path(input_dir, "RNaseMRP_one_per_cluster_0.70.csv")
fungi_taxonomy <- file.path(input_dir, "Fungi_taxonomy_table.tsv")
fungi_sizes <- file.path(input_dir, "fungi_genome_sizes_naf.tsv")

#70
mammals_subclustered <- file.path(input_dir, "RNaseMRP_one_per_cluster_0.825.csv")
mammals_taxonomy <- file.path(input_dir, "Mammals_taxonomy_table.tsv")
mammals_sizes <- file.path(input_dir, "mammalian_genome_sizes_naf.tsv")

# New thresholds from supplement/databases_genomes/look_for_new_thresholds.R
plant_subclustered_new <- file.path(databases_genomes_dir, "Plants/input_data/RNaseMRP_one_per_cluster_0.80.accessions.txt")
vertebrate_subclustered_new <- file.path(databases_genomes_dir, "Vertebrate/input_data/RNaseMRP_one_per_cluster_0.90.accessions.txt")
invertebrates_subclustered_new <- file.path(databases_genomes_dir, "Invertebrate/input_data/RNaseMRP_one_per_cluster_0.80.accessions.txt")
fungi_subclustered_new <- file.path(databases_genomes_dir, "Fungi/input_data/RNaseMRP_one_per_cluster_0.95.accessions.txt")
mammals_subclustered_new <- file.path(databases_genomes_dir, "Mammals/input_data/RNaseMRP_one_per_cluster_0.95.accessions.txt")

#------------------------------------------------------------------------------------------------------------


# Helper to normalize missing taxon names to "others"
normalize_taxon <- function(x) {
  ifelse(is.na(x) | x == "" | x == "NA", "others", x)
}


sanitize_for_filename <- function(x) {
  gsub("[^A-Za-z0-9]+", "_", x)
}


aggregate_taxon_counts <- function(df, rank_col) {
  df_plot <- df %>%
    mutate(
      taxon = df[[rank_col]],
      taxon = ifelse(is.na(taxon) | taxon == "" | taxon == "NA", "others", taxon)
    )
  
  df_plot %>%
    group_by(taxon) %>%
    summarise(
      total = n(),
      represented = sum(rnahub %in% TRUE, na.rm = TRUE),
      .groups = "drop"
    )
}


collapse_small_taxa <- function(agg, min_taxon_total = 0) {
  if (is.null(min_taxon_total) || min_taxon_total <= 0) {
    return(agg)
  }
  
  collapsed_label <- paste0("<", min_taxon_total, " species")
  
  agg %>%
    mutate(taxon = ifelse(total < min_taxon_total, collapsed_label, taxon)) %>%
    group_by(taxon) %>%
    summarise(
      total = sum(total, na.rm = TRUE),
      represented = sum(represented, na.rm = TRUE),
      .groups = "drop"
    )
}


compute_plot_height <- function(n_bars) {
  plot_base_height_in + n_bars * plot_bar_height_in
}


prepare_data <- function(taxonomy_input, subclusterd_input, genomes_sizes, db) {
  
  taxonomy <- as.tibble(read_tsv(taxonomy_input, col_names = TRUE, na = c("", "NA")))
  if (grepl("\\.accessions\\.txt$", subclusterd_input)) {
    RNAhub_genomes <- as.tibble(read_tsv(subclusterd_input, col_names = "accession", show_col_types = FALSE)) %>%
      mutate(
        organism = NA_character_,
        rnahub = TRUE
      )
  } else {
    RNAhub_genomes <- as.tibble(read.csv(subclusterd_input, header = TRUE)) %>%
      select(Genome_accession, Organism_name) %>%
      rename(accession = Genome_accession, organism = Organism_name) %>%
      mutate(rnahub = TRUE)
  }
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
  
  out_dir <- input_dir
  write_csv(merge_clean, file.path(out_dir, paste0(db, "_table_sizes_taxonomy.csv")))
  
  return(merge_clean)
}


### Function for plots
plot_taxon_representation <- function(df, rank_col, db, color, cluster_threshold) {
  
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
    geom_vline(xintercept = 50, color = "black", linewidth = 1, linetype = "dashed") +
    geom_vline(xintercept = 75, color = "black", linewidth = 1, linetype = "dashed") +
    geom_text(aes(label = paste0(represented, "/", total)),
              hjust = -0.05, size = 3, color = "black") +
    
    geom_text(aes(x = 110, label = paste0("~", avg_size_MB, " MB, =", total_size_MB, " MB")),
              hjust = -0.05, size = 5, color = "black") +
    
    scale_x_continuous(
      #limits = c(0, 100),
      breaks = c(0, 25, 50, 75, 100),
      labels = function(x) paste0(x, "%")
    ) +
    labs(
      title = paste("Representation by", rank_col, "(threshold", cluster_threshold, ")"),
      x = "% genomes represented in RNAhub",
      y = rank_col
    ) +
    coord_cartesian(xlim = c(0, 130)) +
    theme_classic(base_size = 14) +
    theme(
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      plot.title = element_text(color = "black"),
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  # Dynamic height so long lists stay readable
  height_in <- compute_plot_height(nrow(agg))
  
  out_dir <- file.path(input_dir, db)
  
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }
  
  # ggsave(file.path(out_dir, paste0(db, "_", rank_col, "_cluster_", cluster_threshold, ".pdf")),
  #        p, width = 10, height = height_in, dpi = 200, device = "pdf", limitsize = FALSE)
  
  p
  
}


plot_taxon_representation_counts <- function(df, rank_col, db, color, cluster_threshold, min_taxon_total = 0, x_axis_limit = NULL) {
  
  agg <- aggregate_taxon_counts(df, rank_col) %>%
    collapse_small_taxa(min_taxon_total) %>%
    mutate(
      taxon = fct_reorder(taxon, total, .desc = TRUE)
    )
  
  x_limit <- if (is.null(x_axis_limit)) max(agg$total, na.rm = TRUE) else x_axis_limit
  
  p <- ggplot(agg, aes(x = represented, y = taxon)) +
    geom_col(fill = color) +
    geom_text(aes(label = paste0(represented, "/", total)),
              hjust = -0.05, size = count_label_text_size, color = "black") +
    labs(
      title = paste("Representation by", rank_col, "(counts, threshold", cluster_threshold, ")"),
      x = "Number of genomes represented in RNAhub",
      y = rank_col
    ) +
    coord_cartesian(xlim = c(0, x_limit)) +
    theme_classic(base_size = 14) +
    theme(
      axis.text.x = element_text(color = "black"),
      axis.text.y = element_text(color = "black", size = count_taxon_text_size),
      axis.title.x = element_text(color = "black", size = count_x_axis_title_size),
      axis.title.y = element_text(color = "black"),
      plot.title = element_text(color = "black"),
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  height_in <- compute_plot_height(nrow(agg))
  out_dir <- results_counts_dir
  
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }
  
  ggsave(file.path(out_dir, paste0(db, "_", rank_col, "_cluster_", cluster_threshold, "_counts.pdf")),
         p, width = count_plot_width_in, height = height_in, dpi = 200, device = "pdf", limitsize = FALSE)
  
  p
}


plot_taxon_representation_counts_compare <- function(df_old, df_new, rank_col, db, color, old_threshold, new_threshold, min_taxon_total = 0, x_axis_limit = NULL) {
  
  agg_old <- aggregate_taxon_counts(df_old, rank_col) %>%
    collapse_small_taxa(min_taxon_total) %>%
    rename(
      total_old = total,
      represented_old = represented
    )
  
  agg_new <- aggregate_taxon_counts(df_new, rank_col) %>%
    collapse_small_taxa(min_taxon_total) %>%
    rename(
      total_new = total,
      represented_new = represented
    )
  
  agg <- full_join(agg_old, agg_new, by = "taxon") %>%
    mutate(
      total = coalesce(total_old, total_new, 0L),
      represented_old = coalesce(represented_old, 0L),
      represented_new = coalesce(represented_new, 0L),
      taxon = fct_reorder(taxon, total, .desc = TRUE)
    )
  
  x_limit <- if (is.null(x_axis_limit)) max(c(agg$represented_old, agg$represented_new), na.rm = TRUE) else x_axis_limit
  p_old <- ggplot(agg, aes(x = represented_old, y = taxon)) +
    geom_col(fill = color) +
    geom_text(aes(label = paste0(represented_old, "/", total)),
              hjust = 1.1,
              size = count_label_text_size,
              color = "black") +
    scale_x_reverse(
      limits = c(x_limit, 0),
      labels = function(x) abs(x)
    ) +
    scale_y_discrete(position = "right") +
    labs(
      title = paste("Threshold", old_threshold),
      x = "Number of genomes represented in RNAhub",
      y = NULL
    ) +
    theme_classic(base_size = 14) +
    theme(
      axis.text.x = element_text(color = "black"),
      axis.text.y = element_text(color = "black", size = count_taxon_text_size),
      axis.title.x = element_text(color = "black", size = count_x_axis_title_size),
      axis.title.y = element_text(color = "black"),
      plot.title = element_text(color = "black", hjust = 0.5),
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  p_new <- ggplot(agg, aes(x = represented_new, y = taxon)) +
    geom_col(fill = color) +
    geom_text(aes(label = paste0(represented_new, "/", total)),
              hjust = -0.1,
              size = count_label_text_size,
              color = "black") +
    scale_x_continuous(
      limits = c(0, x_limit),
      labels = function(x) abs(x)
    ) +
    labs(
      title = paste("Threshold", new_threshold),
      x = "Number of genomes represented in RNAhub",
      y = NULL
    ) +
    theme_classic(base_size = 14) +
    theme(
      axis.text.x = element_text(color = "black"),
      axis.text.y = element_blank(),
      axis.title.x = element_text(color = "black", size = count_x_axis_title_size),
      axis.title.y = element_text(color = "black"),
      plot.title = element_text(color = "black", hjust = 0.5),
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  p <- p_old + p_new +
    plot_layout(ncol = 2) +
    plot_annotation(
      title = paste("Representation by", rank_col, "(", old_threshold, "vs", new_threshold, ")")
    )
  
  height_in <- compute_plot_height(nrow(agg))
  
  if (!dir.exists(results_counts_dir)) {
    dir.create(results_counts_dir, recursive = TRUE, showWarnings = FALSE)
  }
  
  ggsave(file.path(results_counts_dir, paste0(db, "_", rank_col, "_cluster_", old_threshold, "_vs_", new_threshold, "_counts_compare.pdf")),
         p, width = compare_plot_width_in, height = height_in, dpi = 200, device = "pdf", limitsize = FALSE)
  
  p
}


plot_selected_taxon_counts_compare <- function(df_old, df_new, filter_rank, filter_taxon, plot_rank, db, color, old_threshold, new_threshold, min_taxon_total = 0, x_axis_limit = NULL) {
  
  df_old_filtered <- df_old %>%
    filter(.data[[filter_rank]] == filter_taxon)
  
  df_new_filtered <- df_new %>%
    filter(.data[[filter_rank]] == filter_taxon)
  
  if (nrow(df_old_filtered) == 0 && nrow(df_new_filtered) == 0) {
    stop("No rows found for ", filter_rank, " = ", filter_taxon)
  }
  
  agg_old <- aggregate_taxon_counts(df_old_filtered, plot_rank) %>%
    collapse_small_taxa(min_taxon_total) %>%
    rename(
      total_old = total,
      represented_old = represented
    )
  
  agg_new <- aggregate_taxon_counts(df_new_filtered, plot_rank) %>%
    collapse_small_taxa(min_taxon_total) %>%
    rename(
      total_new = total,
      represented_new = represented
    )
  
  agg <- full_join(agg_old, agg_new, by = "taxon") %>%
    mutate(
      total = coalesce(total_old, total_new, 0L),
      represented_old = coalesce(represented_old, 0L),
      represented_new = coalesce(represented_new, 0L),
      taxon = fct_reorder(taxon, total, .desc = TRUE)
    )
  
  x_limit <- if (is.null(x_axis_limit)) max(c(agg$represented_old, agg$represented_new), na.rm = TRUE) else x_axis_limit
  
  p_old <- ggplot(agg, aes(x = represented_old, y = taxon)) +
    geom_col(fill = color) +
    geom_text(aes(label = paste0(represented_old, "/", total)),
              hjust = 1.1,
              size = count_label_text_size,
              color = "black") +
    scale_x_reverse(
      limits = c(x_limit, 0),
      labels = function(x) abs(x)
    ) +
    scale_y_discrete(position = "right") +
    labs(
      title = paste("Threshold", old_threshold),
      x = "Number of genomes represented in RNAhub",
      y = NULL
    ) +
    theme_classic(base_size = 14) +
    theme(
      axis.text.x = element_text(color = "black"),
      axis.text.y = element_text(color = "black", size = count_taxon_text_size),
      axis.title.x = element_text(color = "black", size = count_x_axis_title_size),
      axis.title.y = element_text(color = "black"),
      plot.title = element_text(color = "black", hjust = 0.5),
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  p_new <- ggplot(agg, aes(x = represented_new, y = taxon)) +
    geom_col(fill = color) +
    geom_text(aes(label = paste0(represented_new, "/", total)),
              hjust = -0.1,
              size = count_label_text_size,
              color = "black") +
    scale_x_continuous(
      limits = c(0, x_limit),
      labels = function(x) abs(x)
    ) +
    labs(
      title = paste("Threshold", new_threshold),
      x = "Number of genomes represented in RNAhub",
      y = NULL
    ) +
    theme_classic(base_size = 14) +
    theme(
      axis.text.x = element_text(color = "black"),
      axis.text.y = element_blank(),
      axis.title.x = element_text(color = "black", size = count_x_axis_title_size),
      axis.title.y = element_text(color = "black"),
      plot.title = element_text(color = "black", hjust = 0.5),
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  p <- p_old + p_new +
    plot_layout(ncol = 2) +
    plot_annotation(
      title = paste(
        db, "-", plot_rank, "within", filter_rank, filter_taxon,
        "(", old_threshold, "vs", new_threshold, ")"
      )
    )
  
  height_in <- compute_plot_height(nrow(agg))
  taxon_slug <- sanitize_for_filename(filter_taxon)
  
  if (!dir.exists(results_counts_dir)) {
    dir.create(results_counts_dir, recursive = TRUE, showWarnings = FALSE)
  }
  
  ggsave(
    file.path(
      results_counts_dir,
      paste0(
        db, "_", plot_rank, "_within_", filter_rank, "_", taxon_slug,
        "_cluster_", old_threshold, "_vs_", new_threshold, "_counts_compare.pdf"
      )
    ),
    p,
    width = compare_plot_width_in,
    height = height_in,
    dpi = 200,
    device = "pdf",
    limitsize = FALSE
  )
  
  p
}



# Usage:
vertebrates_old <- prepare_data(vertebrates_taxonomy, vertebrate_subclustered, vertebrates_sizes, "Vertebrates")
plot_taxon_representation(vertebrates_old, "class",  "Vertebrates", "#0496FF", "0.80")
plot_taxon_representation_counts(vertebrates_old, "class", "Vertebrates", "#0496FF", "0.80", vertebrates_min_taxon_total, count_x_axis_limit)
vertebrates_new <- prepare_data(vertebrates_taxonomy, vertebrate_subclustered_new, vertebrates_sizes, "Vertebrates")
plot_taxon_representation(vertebrates_new, "class",  "Vertebrates", "#0496FF", "0.90")
plot_taxon_representation_counts(vertebrates_new, "class", "Vertebrates", "#0496FF", "0.90", vertebrates_min_taxon_total, count_x_axis_limit)
plot_taxon_representation_counts_compare(vertebrates_old, vertebrates_new, "class", "Vertebrates", "#0496FF", "0.80", "0.90", vertebrates_min_taxon_total, count_x_axis_limit)

fungi_old <- prepare_data(fungi_taxonomy, fungi_subclustered, fungi_sizes, "Fungi")
plot_taxon_representation(fungi_old, "class",  "Fungi", "#ffbc42", "0.70")
plot_taxon_representation_counts(fungi_old, "class", "Fungi", "#ffbc42", "0.70", fungi_min_taxon_total, count_x_axis_limit)
fungi_new <- prepare_data(fungi_taxonomy, fungi_subclustered_new, fungi_sizes, "Fungi")
plot_taxon_representation(fungi_new, "class",  "Fungi", "#ffbc42", "0.95")
plot_taxon_representation_counts(fungi_new, "class", "Fungi", "#ffbc42", "0.95", fungi_min_taxon_total, count_x_axis_limit)
plot_taxon_representation_counts_compare(fungi_old, fungi_new, "class", "Fungi", "#ffbc42", "0.70", "0.95", fungi_min_taxon_total, count_x_axis_limit)

plants_old <- prepare_data(plant_taxonomy, plant_subclustered, plant_sizes, "Plants")
plot_taxon_representation(plants_old, "class",  "Plants", "#0f7173", "0.60")
plot_taxon_representation_counts(plants_old, "class", "Plants", "#0f7173", "0.60", plants_min_taxon_total, count_x_axis_limit)
plants_new <- prepare_data(plant_taxonomy, plant_subclustered_new, plant_sizes, "Plants")
plot_taxon_representation(plants_new, "class",  "Plants", "#0f7173", "0.80")
plot_taxon_representation_counts(plants_new, "class", "Plants", "#0f7173", "0.80", plants_min_taxon_total, count_x_axis_limit)
plot_taxon_representation_counts_compare(plants_old, plants_new, "class", "Plants", "#0f7173", "0.60", "0.80", plants_min_taxon_total, count_x_axis_limit)

invertebrates_old <- prepare_data(invertebrates_taxonomy, invertebrates_subclustered, invertebrates_sizes, "Invertebrates")
plot_taxon_representation(invertebrates_old, "class",  "Invertebrates", "#d81159", "0.60")
plot_taxon_representation_counts(invertebrates_old, "class", "Invertebrates", "#d81159", "0.60", invertebrates_min_taxon_total, count_x_axis_limit)
invertebrates_new <- prepare_data(invertebrates_taxonomy, invertebrates_subclustered_new, invertebrates_sizes, "Invertebrates")
plot_taxon_representation(invertebrates_new, "class",  "Invertebrates", "#d81159", "0.80")
plot_taxon_representation_counts(invertebrates_new, "class", "Invertebrates", "#d81159", "0.80", invertebrates_min_taxon_total, count_x_axis_limit)
plot_taxon_representation_counts_compare(invertebrates_old, invertebrates_new, "class", "Invertebrates", "#d81159", "0.60", "0.80", invertebrates_min_taxon_total, count_x_axis_limit)

mammals_old <- prepare_data(mammals_taxonomy, mammals_subclustered, mammals_sizes, "Mammals")
plot_taxon_representation(mammals_old, "order",  "Mammals", "#54494b", "0.825")
plot_taxon_representation_counts(mammals_old, "order", "Mammals", "#54494b", "0.825", mammals_min_taxon_total, count_x_axis_limit)
mammals_new <- prepare_data(mammals_taxonomy, mammals_subclustered_new, mammals_sizes, "Mammals")
plot_taxon_representation(mammals_new, "order",  "Mammals", "#54494b", "0.95")
plot_taxon_representation_counts(mammals_new, "order", "Mammals", "#54494b", "0.95", mammals_min_taxon_total, count_x_axis_limit)
plot_taxon_representation_counts_compare(mammals_old, mammals_new, "order", "Mammals", "#54494b", "0.825", "0.95", mammals_min_taxon_total, count_x_axis_limit)

# Example focused plot:
# Magnoliopsida is a plant class, so this compares orders within that class.
plot_selected_taxon_counts_compare(plants_old, plants_new, "class", "Magnoliopsida", "order", "Plants", "#0f7173", "0.60", "0.80", plants_min_taxon_total, count_x_axis_limit)
