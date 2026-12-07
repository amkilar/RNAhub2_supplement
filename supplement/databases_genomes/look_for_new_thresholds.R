library(tidyverse)

# =========================================================
# Reusable helpers
# =========================================================

ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
}

save_plot_multi <- function(plot_obj, filename_base, out_dir, formats = c("pdf"),
                            width = 10, height = 8, dpi = 200) {
  ensure_dir(out_dir)
  
  for (fmt in formats) {
    ggsave(
      filename = file.path(out_dir, paste0(filename_base, ".", fmt)),
      plot = plot_obj,
      width = width,
      height = height,
      dpi = dpi,
      device = fmt,
      limitsize = FALSE
    )
  }
}

read_clustering_file <- function(current_clust_thrs, clustering_dir) {
  read_tsv(
    file.path(
      clustering_dir,
      paste0("RNaseMRP_one_per_cluster_", current_clust_thrs, ".accessions.txt")
    ),
    col_names = c("accession"),
    show_col_types = FALSE
  ) %>%
    mutate(cluster = TRUE)
}

get_compare_table <- function(size_table, current_clust_thrs, clustering_dir) {
  size_table %>%
    left_join(read_clustering_file(current_clust_thrs, clustering_dir), by = "accession")
}

gather_total_size_after_compression <- function(compare_table, current_clust_thrs) {
  compare_table %>%
    summarise(
      number_of_genomes = sum(cluster %in% TRUE, na.rm = TRUE),
      total_size_MB = round(sum(size_MB[cluster %in% TRUE], na.rm = TRUE), 0)
    ) %>%
    mutate(cluster_threshold = current_clust_thrs)
}

save_genome_list <- function(compare_table, current_clust_thrs, db, output_dir) {
  genomes <- compare_table %>%
    filter(cluster %in% TRUE) %>%
    distinct(accession) %>%
    arrange(accession) %>%
    pull(accession)
  
  write_lines(
    genomes,
    file.path(output_dir, paste0(db, "_genomes_threshold_", current_clust_thrs, ".txt"))
  )
  
  invisible(genomes)
}

plot_taxon_representation <- function(df, rank_col, db, color, threshold,
                                      out_dir, formats = c("pdf"), base_size = 14) {
  
  if (!rank_col %in% colnames(df)) {
    stop("Column '", rank_col, "' is missing from the size table.")
  }
  
  df_plot <- df %>%
    mutate(
      taxon = .data[[rank_col]],
      taxon = ifelse(is.na(taxon) | taxon == "" | taxon == "NA", "others", taxon)
    )
  
  agg <- df_plot %>%
    group_by(taxon) %>%
    summarise(
      total = n(),
      represented = sum(cluster %in% TRUE, na.rm = TRUE),
      total_size_MB = round(sum(size_MB[cluster %in% TRUE], na.rm = TRUE), 0),
      avg_size_MB = round(mean(size_MB, na.rm = TRUE), 0),
      .groups = "drop"
    ) %>%
    mutate(
      pct_rep = round(100 * represented / total, 1),
      taxon = fct_reorder(taxon, total, .desc = FALSE)
    )
  
  p <- ggplot(agg, aes(x = pct_rep, y = taxon)) +
    geom_col(fill = color) +
    geom_vline(xintercept = 50, color = "red", linewidth = 1, linetype = "dashed") +
    geom_vline(xintercept = 75, color = "orange", linewidth = 1, linetype = "dashed") +
    geom_text(
      aes(label = paste0(represented, "/", total)),
      hjust = -0.05,
      size = 3
    ) +
    geom_text(
      aes(x = 110, label = paste0("~", avg_size_MB, " MB, = ", total_size_MB, " MB")),
      hjust = -0.05,
      size = 5
    ) +
    scale_x_continuous(
      breaks = c(0, 25, 50, 75, 100),
      labels = function(x) paste0(x, "%")
    ) +
    labs(
      title = paste("Representation by", rank_col),
      x = "% genomes represented in RNAhub",
      y = rank_col
    ) +
    coord_cartesian(xlim = c(0, 130)) +
    theme_classic(base_size = base_size) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  height_in <- max(6, nrow(agg) * 0.25)
  
  save_plot_multi(
    plot_obj = p,
    filename_base = paste0(db, "_", rank_col, "_", threshold),
    out_dir = out_dir,
    formats = formats,
    width = 10,
    height = height_in,
    dpi = 200
  )
  
  return(p)
}


make_overview_plot <- function(summary_table, target_MB, selected_threshold, new_threshold, base_size = 18) {
  
  df2 <- summary_table %>%
    mutate(cluster_threshold = as.numeric(cluster_threshold)) %>%
    arrange(cluster_threshold)
  
  new_threshold_num <- as.numeric(new_threshold)
  
  new_row <- df2 %>%
    filter(cluster_threshold == new_threshold_num)
  
  if (nrow(new_row) != 1) {
    stop("new_threshold ", new_threshold, " was not found in summary_table.")
  }
  
  original_size_GB <- target_MB / 1024
  new_size_GB <- new_row$total_size_GB[[1]]
  
  scale_factor <- max(df2$number_of_genomes, na.rm = TRUE) /
    max(df2$total_size_GB, na.rm = TRUE)
  
  orig_label <- paste0("Original DB size (threshold ", selected_threshold, ")")
  new_label  <- paste0("Size at new threshold (", new_threshold, ")")
  
  plot_df <- bind_rows(
    df2 %>%
      transmute(
        cluster_threshold,
        value = number_of_genomes,
        series = "Number of genomes"
      ),
    df2 %>%
      transmute(
        cluster_threshold,
        value = total_size_GB * scale_factor,
        series = "Total size (GB)"
      )
  )
  
  ref_df <- tibble(
    yintercept = c(
      original_size_GB * scale_factor,
      new_size_GB * scale_factor
    ),
    series = c(
      orig_label,
      new_label
    )
  )
  
  color_values <- setNames(
    c("#1f77b4", "#d62728", "black", "darkgreen"),
    c("Number of genomes", "Total size (GB)", orig_label, new_label)
  )
  
  linetype_values <- setNames(
    c("solid", "solid", "dashed", "dotted"),
    c("Number of genomes", "Total size (GB)", orig_label, new_label)
  )
  
  p <- ggplot() +
    geom_line(
      data = plot_df,
      aes(x = cluster_threshold, y = value, color = series, linetype = series),
      linewidth = 1
    ) +
    geom_point(
      data = plot_df,
      aes(x = cluster_threshold, y = value, color = series),
      size = 2,
      show.legend = FALSE
    ) +
    geom_hline(
      data = ref_df,
      aes(yintercept = yintercept, color = series, linetype = series),
      linewidth = 1
    ) +
    scale_y_continuous(
      name = "Number of genomes",
      sec.axis = sec_axis(~ . / scale_factor, name = "Total size (GB)")
    ) +
    scale_x_continuous(breaks = unique(df2$cluster_threshold)) +
    scale_color_manual(name = NULL, values = color_values) +
    scale_linetype_manual(name = NULL, values = linetype_values) +
    labs(x = "Cluster threshold") +
    theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "top"
    )
  
  return(p)
}
# =========================================================
# Main reusable analysis function
# =========================================================

run_genome_selection_analysis <- function(
    db,
    size_csv,
    clustering_dir,
    out_dir = clustering_dir,
    target_MB,
    selected_threshold,
    new_threshold,
    plot_color,
    rank_cols = c("class", "family"),
    plot_formats = c("pdf"),
    overview_formats = plot_formats,
    base_size_taxon = 14,
    base_size_overview = 18
) {
  
  ensure_dir(out_dir)
  
  genome_lists_dir <- file.path(out_dir, "genome_lists")
  ensure_dir(genome_lists_dir)
  
  clustering_files <- list.files(
    clustering_dir,
    pattern = "^RNaseMRP_one_per_cluster_\\d+\\.\\d+\\.accessions\\.txt$",
    full.names = FALSE
  )
  
  if (length(clustering_files) == 0) {
    stop("No clustering files found in: ", clustering_dir)
  }
  
  thresholds <- str_extract(clustering_files, "\\d+\\.\\d+")
  clustering_files <- clustering_files[order(as.numeric(thresholds))]
  
  size_table <- read_csv(size_csv, show_col_types = FALSE)
  target_database_size <- target_MB
  
  required_cols <- c("accession", "size_MB")
  missing_required <- setdiff(required_cols, colnames(size_table))
  if (length(missing_required) > 0) {
    stop("size_csv is missing required columns: ",
         paste(missing_required, collapse = ", "))
  }
  
  summary_table <- tibble()
  
  for (cluster_file in clustering_files) {
    current_cluster <- str_extract(cluster_file, "\\d+\\.\\d+")
    
    compare_table <- get_compare_table(size_table, current_cluster, clustering_dir)
    
    save_genome_list(
      compare_table,
      current_cluster,
      db = db,
      output_dir = genome_lists_dir
    )
    
    total_size_after_compression <- gather_total_size_after_compression(
      compare_table,
      current_cluster
    )
    
    summary_table <- bind_rows(summary_table, total_size_after_compression)
  }
  
  summary_table <- summary_table %>%
    mutate(cluster_threshold = as.numeric(cluster_threshold)) %>%
    arrange(cluster_threshold)
  
  selected_threshold_num <- as.numeric(selected_threshold)
  
  reference_row <- summary_table %>%
    filter(cluster_threshold == selected_threshold_num)
  
  if (nrow(reference_row) != 1) {
    stop("selected_threshold ", selected_threshold, " was not found among clustering files.")
  }
  
  reference_size_MB <- reference_row$total_size_MB[[1]]
  reference_n_genomes <- reference_row$number_of_genomes[[1]]
  
  summary_table <- summary_table %>%
    mutate(
      difference_from_target_MB = total_size_MB - target_database_size,
      total_size_GB = total_size_MB / 1024,
      difference_from_target_GB = difference_from_target_MB / 1024,
      difference_from_selected_genomes = number_of_genomes - reference_n_genomes,
      difference_from_selected_MB = total_size_MB - reference_size_MB,
      difference_from_selected_GB = difference_from_selected_MB / 1024
    ) %>%
    select(
      cluster_threshold,
      number_of_genomes,
      total_size_MB,
      total_size_GB,
      difference_from_target_MB,
      difference_from_target_GB,
      difference_from_selected_genomes,
      difference_from_selected_MB,
      difference_from_selected_GB
    )
  
  write_csv(summary_table, file.path(out_dir, paste0(db, "_summary_table.csv")))
  
  reference_info <- tibble(
    db = db,
    selected_threshold = selected_threshold_num,
    selected_number_of_genomes = reference_n_genomes,
    selected_total_size_MB = reference_size_MB,
    selected_total_size_GB = reference_size_MB / 1024,
    target_MB = target_database_size,
    target_GB = target_database_size / 1024,
    new_threshold = as.numeric(new_threshold)
  )
  
  write_csv(
    reference_info,
    file.path(out_dir, paste0(db, "_reference_threshold_info.csv"))
  )
  
  compare_table <- get_compare_table(size_table, new_threshold, clustering_dir)
  
  for (rank_col in rank_cols) {
    plot_taxon_representation(
      df = compare_table,
      rank_col = rank_col,
      db = db,
      color = plot_color,
      threshold = new_threshold,
      out_dir = out_dir,
      formats = plot_formats,
      base_size = base_size_taxon
    )
  }
  
  overview_plot <- make_overview_plot(
    summary_table = summary_table,
    target_MB = target_MB,
    selected_threshold = selected_threshold,
    new_threshold = new_threshold,
    base_size = base_size_overview
  )
  
  save_plot_multi(
    plot_obj = overview_plot,
    filename_base = paste0(db, "_overview"),
    out_dir = out_dir,
    formats = overview_formats,
    width = 10,
    height = 8,
    dpi = 200
  )
  
  invisible(list(
    summary_table = summary_table,
    compare_table = compare_table,
    reference_info = reference_info
  ))
}

# =========================================================
# Example config: Fungi
# =========================================================

fungi_cfg <- list(
  db = "Fungi",
  size_csv = "/Users/agata/Desktop/RNAhub_extension/supplement/databases_genomes/Fungi/input_data/Fungi_table_sizes_taxonomy.csv",
  clustering_dir = "/Users/agata/Desktop/RNAhub_extension/supplement/databases_genomes/Fungi/input_data",
  out_dir = "/Users/agata/Desktop/RNAhub_extension/supplement/databases_genomes/Fungi/results",
  target_MB = 128 * 1024,
  selected_threshold = "0.70",
  new_threshold = "0.95",
  plot_color = "#ffbc42",
  rank_cols = c("class", "family"),
  plot_formats = c("pdf"),
  overview_formats = c("pdf")
)

# =========================================================
# Example config: Plants
# =========================================================

plants_cfg <- list(
  db = "Plants",
  size_csv = "/Users/agata/Desktop/RNAhub_extension/supplement/databases_genomes/Plants/input_data/Plants_table_sizes_taxonomy.csv",
  clustering_dir = "/Users/agata/Desktop/RNAhub_extension/supplement/databases_genomes/Plants/input_data",
  out_dir = "/Users/agata/Desktop/RNAhub_extension/supplement/databases_genomes/Plants/results",
  target_MB = 144 * 1024,
  selected_threshold = "0.60",
  new_threshold = "0.80",
  plot_color = "#0f7173",
  rank_cols = c("class", "family"),
  plot_formats = c("pdf"),
  overview_formats = c("pdf")
)

# =========================================================
# Example config: Mammals
# =========================================================

mammals_cfg <- list(
  db = "Mammals",
  size_csv = "/Users/agata/Desktop/RNAhub_extension/supplement/databases_genomes/Mammals/input_data/Mammals_table_sizes_taxonomy.csv",
  clustering_dir = "/Users/agata/Desktop/RNAhub_extension/supplement/databases_genomes/Mammals/input_data",
  out_dir = "/Users/agata/Desktop/RNAhub_extension/supplement/databases_genomes/Mammals/results",
  target_MB = 278 * 1024,
  selected_threshold = "0.825",
  new_threshold = "0.95",
  plot_color = "#54494b",
  rank_cols = c("class", "order", "family"),
  plot_formats = c("pdf"),
  overview_formats = c("pdf")
)


# =========================================================
# Example config: Vertebrates
# =========================================================

vertebrate_cfg <- list(
  db = "Vertebrate",
  size_csv = "/Users/agata/Desktop/RNAhub_extension/supplement/databases_genomes/Vertebrate/input_data/Vertebrates_table_sizes_taxonomy.csv",
  clustering_dir = "/Users/agata/Desktop/RNAhub_extension/supplement/databases_genomes/Vertebrate/input_data/",
  out_dir = "/Users/agata/Desktop/RNAhub_extension/supplement/databases_genomes/Vertebrate/results",
  target_MB = 331 * 1024,
  selected_threshold = "0.80",
  new_threshold = "0.90",
  plot_color = "#0496FF",
  rank_cols = c("class", "family"),
  plot_formats = c("pdf"),
  overview_formats = c("pdf")
)

# =========================================================
# Example config: Invertebrates
# =========================================================

invertebrate_cfg <- list(
  db = "Invertebrate",
  size_csv = "/Users/agata/Desktop/RNAhub_extension/supplement/databases_genomes/Invertebrate/input_data/Invertebrates_table_sizes_taxonomy.csv",
  clustering_dir = "/Users/agata/Desktop/RNAhub_extension/supplement/databases_genomes/Invertebrate/input_data/",
  out_dir = "/Users/agata/Desktop/RNAhub_extension/supplement/databases_genomes/Invertebrate/results",
  target_MB = 94 * 1024,
  selected_threshold = "0.60",
  new_threshold = "0.80",
  plot_color = "#d81159",
  rank_cols = c("class", "family"),
  plot_formats = c("pdf"),
  overview_formats = c("pdf")
)



# =========================================================
# Run one kingdom
# =========================================================

 do.call(run_genome_selection_analysis, fungi_cfg)
 do.call(run_genome_selection_analysis, plants_cfg)
 do.call(run_genome_selection_analysis, mammals_cfg)
 do.call(run_genome_selection_analysis, vertebrate_cfg)
 do.call(run_genome_selection_analysis, invertebrate_cfg)

# =========================================================
# Or run several at once
# =========================================================

# configs <- list(fungi_cfg, plants_cfg)
# purrr::walk(configs, ~ do.call(run_genome_selection_analysis, .x))