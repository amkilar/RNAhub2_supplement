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



RNAhub_size = 165
RNAhub2_size = 1895


####### Scatter plot obs vs exp cov bp for RNAhub and RNAhub2 (next to each other) #######   



all_results <- all_results %>%
  mutate(obs_total_pairs = observed_covarying_bp / total_basepairs, 
         power = expected_covarying_bp / total_basepairs) 


all_results %>%
  ggplot(aes(x = power, y = obs_total_pairs)) +
  geom_point(shape = 16, size = 4, color = "#1f1f1f", alpha = 0.9) +
  geom_text(
    aes(label = family),
    hjust = -0.8,
    size = 6,
    show.legend = FALSE
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    linewidth = 1.5,
    color = "grey50"
  ) +
  ylim(0, 1) +
  xlim(0, 1) +
  facet_wrap(~ tool, axes = "all", axis.labels = "all") +
  theme_classic(base_size = 18) +
  labs(
    x = "Power (expected covarying base pairs / total base pairs)",
    y = "Observed covarying base pairs / total base pairs"
  )  

ggsave(file.path(output_dir, "observed_vs_expected_covarying_bp.pdf"), width = 15, height = 8)  




