# Compression experiment: compression ratio and runtime multiplier of five
# compression formats relative to uncompressed FASTA (fna), for 12 plant genomes.
#
# Run from this directory:
#   Rscript compression_experiment.R
#
# Inputs:  file_sizes.csv, Plants_taxonomy_table.tsv
# Outputs: compression_ratio_plot.pdf, runtime_plot.pdf (+ summary tables printed)

library(tidyverse)

# ------------------------------------------------------------------
# Read data
# ------------------------------------------------------------------
file_sizes <- read_csv("file_sizes.csv", show_col_types = FALSE)
plants_taxonomy <- read_tsv("Plants_taxonomy_table.tsv", show_col_types = FALSE)

# Genome groups (three genomes each)
smallest_genomes <- c("GCA_026284465.1", "GCA_035236585.1", "GCA_040581565.1")
medium_genomes   <- c("GCA_027576515.1", "GCA_033807815.1", "GCA_041138505.1")
biggest_genomes  <- c("GCA_001517045.1", "GCA_037957365.1", "GCA_032191745.1")
grasses          <- c("GCA_033239045.1", "GCA_040144145.1", "GCA_023333625.1")

df <- file_sizes %>%
  left_join(plants_taxonomy, by = c("GCA_id" = "accession")) %>%
  select(method, GCA_id, size_bytes, size_Mb, time,
         scientific_name, kingdom, phylum, class, order, family) %>%
  mutate(
    taxonomy = case_when(
      GCA_id %in% smallest_genomes ~ "Smallest-sized",
      GCA_id %in% medium_genomes   ~ "Medium-sized",
      GCA_id %in% biggest_genomes  ~ "Biggest-sized",
      GCA_id %in% grasses          ~ "Repeats-rich"
    ),
    method = if_else(method == "gz_5", "gzip", method)
  )

stopifnot(!anyNA(df$taxonomy))

# ------------------------------------------------------------------
# Axis order and colours
# ------------------------------------------------------------------
method_levels   <- c("fna", "gzip", "lz4", "xz", "zstd", "naf")
taxonomy_levels <- c("Smallest-sized", "Medium-sized", "Biggest-sized", "Repeats-rich")

# Colour-blind-friendly (Okabe-Ito) colours
tax_colours <- c(
  "Smallest-sized" = "#009e73",
  "Medium-sized"   = "#f5c710",
  "Biggest-sized"  = "#56b4e9",
  "Repeats-rich"   = "#cc79a7"
)

genome_groups <- df %>% distinct(GCA_id, taxonomy)

set.seed(1)  # fixed jitter so the plots are identical between runs

# ------------------------------------------------------------------
# Plot 1: compression ratio (fna size / compressed size)
# ------------------------------------------------------------------
df_ratio <- df %>%
  select(method, GCA_id, size_Mb) %>%
  group_by(GCA_id) %>%
  mutate(compression_ratio = size_Mb[method == "fna"] / size_Mb) %>%
  ungroup() %>%
  left_join(genome_groups, by = "GCA_id") %>%
  mutate(method   = factor(method,   levels = method_levels),
         taxonomy = factor(taxonomy, levels = taxonomy_levels))

p_ratio <- ggplot(df_ratio, aes(x = method, y = compression_ratio, colour = taxonomy)) +
  geom_jitter(position = position_jitter(width = 0.2), alpha = 0.9, size = 4) +
  scale_colour_manual(values = tax_colours, breaks = taxonomy_levels,
                      name = "Genome group:") +
  scale_x_discrete(limits = method_levels, name = "Compression Algorithm") +
  ylim(0, 8) +
  theme_minimal(base_size = 16) +
  labs(title = "Compression Ratio Relative to fna", y = "x-fold Compression")

ggsave("compression_ratio_plot.pdf", p_ratio, width = 12.3, height = 11.2)

# ------------------------------------------------------------------
# Plot 2: runtime multiplier (time / fna time)
# ------------------------------------------------------------------
df_runtime <- df %>%
  select(method, GCA_id, time) %>%
  group_by(GCA_id) %>%
  mutate(relative_runtime = time / time[method == "fna"]) %>%
  ungroup() %>%
  left_join(genome_groups, by = "GCA_id") %>%
  mutate(method   = factor(method,   levels = method_levels),
         taxonomy = factor(taxonomy, levels = taxonomy_levels))

p_runtime <- ggplot(df_runtime, aes(x = method, y = relative_runtime, colour = taxonomy)) +
  geom_jitter(position = position_jitter(width = 0.2), alpha = 0.9, size = 4) +
  scale_colour_manual(values = tax_colours, breaks = taxonomy_levels,
                      name = "Genome group:") +
  scale_x_discrete(limits = method_levels, name = "Compression Algorithm") +
  ylim(0, 4) +
  theme_minimal(base_size = 16) +
  labs(title = "Relative Computation Time Compared to fna",
       y = "Runtime Multiplier (x-fold)")

ggsave("runtime_plot.pdf", p_runtime, width = 12.3, height = 11.2)

# ------------------------------------------------------------------
# Summary tables
# ------------------------------------------------------------------
summary_by_method <- df_ratio %>%
  left_join(df_runtime %>% select(GCA_id, method, time, relative_runtime),
            by = c("GCA_id", "method")) %>%
  group_by(method) %>%
  summarise(
    mean_size_Mb          = round(mean(size_Mb), 1),
    mean_compression      = round(mean(compression_ratio), 2),
    mean_time_s           = round(mean(time), 2),
    mean_runtime_multiple = round(mean(relative_runtime), 2),
    .groups = "drop"
  )

summary_by_group <- df %>%
  group_by(taxonomy) %>%
  summarise(
    mean_size_Mb = round(mean(size_Mb), 1),
    mean_time_s  = round(mean(time), 2),
    .groups = "drop"
  ) %>%
  arrange(mean_size_Mb)

print(summary_by_method)
print(summary_by_group)
