library(tidyverse)
library(patchwork)

root_dir <- "/Users/agata/Desktop/RNAhub_extension/positive_control_benchmark"
output_dir <- file.path(root_dir, "comparison_outputs")
input_table <- file.path(root_dir, "table_for_positive_benchmark.csv")


### Prepare the data format

input_results <- read_tsv(input_table, show_col_types = FALSE)

all_results <- input_results %>%
  pivot_longer(
    cols = -c(alignment_label, family),
    names_to = c(".value", "tool"),
    names_pattern = "^(.*)__(RNAhub2|RNAhub)$"
  ) %>%
  mutate(
    tool = factor(tool, levels = c("RNAhub", "RNAhub2")) %>% as.character(),
    comparison_key = alignment_label
  ) %>%
  select(
    tool,
    family,
    comparison_key,
    alignment_label,
    pid,
    sequence_count,
    total_basepairs,
    expected_covarying_bp,
    observed_covarying_bp
  ) 


####### Last alignment average identity paired plot ####### 

  ggplot(all_results, aes(x = tool, y = pid, group = alignment_label)) +
    geom_line(color = "grey70", linewidth = 0.6, alpha = 0.9, na.rm = TRUE) +
    geom_point(size = 2.8, na.rm = TRUE) +
    geom_text(
      aes(label = family),
      hjust = -0.08,
      size = 2.8,
      show.legend = FALSE
    ) +
    theme_classic(base_size = 13) +
    labs(
      title = "Average pairwise % identity from last alignment",
      x = NULL,
      y = "Last-alignment average pairwise % identity"
    )
  
  ggsave(file.path(output_dir, "pid_paired.pdf"), width = 6, height = 6)
  
  
  ####### Last alignment number of sequences paired plot ####### 
  
  ggplot(all_results, aes(x = tool, y = sequence_count, group = alignment_label)) +
    geom_line(color = "grey70", linewidth = 0.6, alpha = 0.9, na.rm = TRUE) +
    geom_point(size = 2.8, na.rm = TRUE) +
    geom_text(
      aes(label = family),
      hjust = -0.08,
      size = 2.8,
      show.legend = FALSE
    ) +
    theme_classic(base_size = 13) +
    labs(
      title = "Number of seqeunces in the last alignment",
      x = NULL,
      y = "Number of seqeunces in the last alignment"
    )
  
  ggsave(file.path(output_dir, "sequence_count_plot.pdf"), width = 6, height = 6)

  
  RNAhub_size = 165
  RNAhub2_size = 1895
  
  all_results %>%
    mutate(
      sequence_count = case_when(
        tool == "RNAhub" ~ sequence_count / RNAhub_size,
        tool == "RNAhub2" ~ sequence_count / RNAhub2_size
      )) %>%
  ggplot(aes(x = tool, y = sequence_count, group = alignment_label)) +
    geom_line(color = "grey70", linewidth = 0.6, alpha = 0.9, na.rm = TRUE) +
    geom_point(size = 2.8, na.rm = TRUE) +
    geom_text(
      aes(label = family),
      hjust = -0.08,
      size = 2.8,
      show.legend = FALSE
    ) +
    theme_classic(base_size = 13) +
    labs(
      title = "Number of seqeunces relative to the database size",
      x = NULL,
      y = "Number of seqeunces relative to the database size"
    )
  

####### Scatter plot obs vs exp cov bp for RNAhub and RNAhub2 (next to each other) #######   
  
  
  all_results %>%
    filter(!family == "LSU") %>%
  ggplot(aes(x = expected_covarying_bp, y = observed_covarying_bp)) +
    geom_point(shape = 16, size = 2.6, color = "#1f1f1f", alpha = 0.9) +
    geom_text(
      aes(label = family),
      hjust = -0.08,
      size = 4,
      show.legend = FALSE
    ) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed",
      linewidth = 0.6,
      color = "grey50"
    ) +
    ylim(0, 40) +
    xlim(0, 40) +
    facet_wrap(~ tool, axes = "all", axis.labels = "all") +
    theme_classic(base_size = 13) +
    labs(
      x = "Expected covarying base pairs",
      y = "Observed covarying base pairs"
    )  
  


  all_results %>%
    mutate(obs_total_pairs = observed_covarying_bp / total_basepairs, 
           power = expected_covarying_bp / total_basepairs) %>%
    ggplot(aes(x = power, y = obs_total_pairs)) +
      geom_point(shape = 16, size = 2.6, color = "#1f1f1f", alpha = 0.9) +
      geom_text(
        aes(label = family),
        hjust = -0.08,
        size = 4,
        show.legend = FALSE
      ) +
      geom_abline(
        slope = 1,
        intercept = 0,
        linetype = "dashed",
        linewidth = 0.6,
        color = "grey50"
      ) +
      ylim(0, 1) +
      xlim(0, 1) +
    facet_wrap(~ tool, axes = "all", axis.labels = "all") +
      theme_classic(base_size = 13) +
      labs(
        x = "Power (expected covarying base pairs / total base pairs)",
        y = "Observed covarying base pairs / total base pairs"
      )  
  
  ggsave(file.path(output_dir, "observed_vs_expected_covarying_bp.pdf"), width = 15, height = 8)  




