# Load libraries
library(tidyverse)
library(readxl)


file_sizes <- "/Users/agata/mnt/eddy/vplants_compression/file_sizes.csv"
taxonomy <- "/Users/agata/Downloads/Plants_taxonomy_table.tsv"


# Read data
file_sizes <- read_csv(file_sizes)  # adjust path/sep if needed

plants_taxonomy <- read_tsv(taxonomy)

plants_sizes <- read_csv("/Users/agata/Downloads/genome_info_with_sizes.csv") %>%
  left_join(plants_taxonomy, by = c("Organism_name" = "scientific_name")) %>%
  filter(!(is.na(rank)))

# 1) Parse out numeric Mb
plants2 <- plants_sizes %>%
  mutate(size_mb = parse_number(size)) 

variable_genomes <- c("GCA_026284465.1", "GCA_035236585.1", "GCA_040581565.1")
grasses <- c("GCA_033239045.1", "GCA_040144145.1", "GCA_023333625.1")
medium_sized_genomes <- c("GCA_027576515.1", "GCA_033807815.1", "GCA_041138505.1")
biggest_genome <- c("GCA_001517045.1", "GCA_037957365.1", "GCA_032191745.1")

df <- file_sizes %>%
  left_join(plants2, by = c("GCA_id" = "Genome_accession")) %>%
  select(method, GCA_id, size_bytes, size_Mb, time, rank, kingdom, phylum, class, order, family) %>%
  mutate(taxonomy = case_when(
    GCA_id %in% variable_genomes ~ "Smallest-sized",
    GCA_id %in% medium_sized_genomes ~ "Medium-sized",
    GCA_id %in% biggest_genome ~ "Biggest-sized",
    GCA_id %in% grasses ~ "Repeats-rich")) %>%
  mutate(method = ifelse(method == "gz_5", "gzip", method))


df %>% pull(method) %>% unique()  # check methods

# ------------------------------------------------------------------
#  Choose order on the axis
# ------------------------------------------------------------------

method_levels   <- c("fna", "gzip", "lz4", "xz",  "zstd", "naf")        # x-axis order
taxonomy_levels <- c("Smallest-sized", "Medium-sized", "Biggest-sized", "Repeats-rich")              # legend order

# ------------------------------------------------------------------
# 2) Choose a colour for each taxonomy group
#    → colour-blind-friendly Set2 palette as an example
# ------------------------------------------------------------------
tax_colours <- c(
  "Smallest-sized" = "#009e73",
  "Medium-sized"   = "#f5c710",
  "Biggest-sized"  = "#56b4e9",
  "Repeats-rich"   = "#cc79a7"
)


# -----------------------------
# Plot: Compression Ratio
# -----------------------------

# Wide format for size
df_wide_size <- df %>%
  select(method, GCA_id, size_Mb) %>%
  pivot_wider(names_from = method, values_from = size_Mb)

# Calculate compression ratios
df_long_ratio <- df_wide_size %>%
  pivot_longer(-GCA_id, names_to = "method", values_to = "size_Mb") %>%
  left_join(df_wide_size %>% select(GCA_id, fna), by = "GCA_id") %>%
  mutate(
    compression_ratio = fna / size_Mb
  ) %>%
  left_join(df %>% select(taxonomy, GCA_id) %>% distinct(), by = "GCA_id")  # bring taxonomy back

df_long_ratio <- df_long_ratio %>%                      # from your pipeline
  mutate(
    method   = factor(method,   levels = method_levels),
    taxonomy = factor(taxonomy, levels = taxonomy_levels)
  )

# Plot
ggplot(df_long_ratio,
       aes(x = method, y = compression_ratio, colour = taxonomy)) +
  geom_jitter(position = position_jitter(width = 0.2),
              alpha = 0.9, size = 4) +
  scale_colour_manual(values = tax_colours,      # <- custom palette
                      breaks = taxonomy_levels,  # <- ensures legend order
                      name   = "Genome group:") +   # <- legend title
  scale_x_discrete(limits = method_levels,       # <- x-axis order
                   name   = "Compression Algorithm") +
  ylim(0,8) +
    theme_minimal(base_size = 16) +
    labs(title = "Compression Ratio Relative to fna",
         y = "x-fold Compression")

# -----------------------------
# Plot: Runtime Multiplier
# -----------------------------
# Wide format for time
df_time_wide <- df %>%
  select(method, GCA_id, time) %>%
  pivot_wider(names_from = method, values_from = time)

# Calculate relative runtimes
df_time_long <- df_time_wide %>%
  pivot_longer(-GCA_id, names_to = "algorithm", values_to = "time") %>%
  left_join(df_time_wide %>% select(GCA_id, fna), by = "GCA_id") %>%
  mutate(
    relative_runtime = time / fna
  ) %>%
  left_join(df %>% select(taxonomy, GCA_id) %>% distinct(), by = "GCA_id")  # bring taxonomy back

# Plot
ggplot(df_time_long, aes(x = algorithm, y = relative_runtime, color = taxonomy)) +
  geom_jitter(position = position_jitter(width = 0.2),
              alpha = 0.9, size = 4) +
  scale_colour_manual(values = tax_colours,      # <- custom palette
                      breaks = taxonomy_levels,  # <- ensures legend order
                      name   = "Genome group:") +   # <- legend title
  scale_x_discrete(limits = method_levels,       # <- x-axis order
                   name   = "Compression Algorithm") +
  theme_minimal(base_size = 16) +
  ylim(0,4) +
  labs(
    title = "Relative Computation Time Compared to fna",
    x = "Compression Algorithm",
    y = "Runtime Multiplier (x-fold)"
  )




# -----------------------------------------
# Plot 3: Correlation between Size & Time
# -----------------------------------------
ggplot(df, aes(x = size_Mb, y = time_s, color = algorithm)) +
  geom_point(aes(shape = taxonomy), alpha = 0.8, size = 3) +
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed", alpha = 0.5) +
  theme_minimal() +
  labs(title = "Compressed Size vs. Computation Time",
       x = "Size (MB)", y = "Time (s)") +
  scale_color_brewer(palette = "Dark2") +
  theme_minimal(base_size = 16)


ggplot(df, aes(x = size_Mb, y = time_s, color = algorithm)) +
  geom_point(aes(shape = taxonomy), alpha = 0.8, size = 3) +
  geom_smooth(aes(group = taxonomy), method = "lm", se = FALSE,
              linetype = "dashed", color = "black", alpha = 0.5) +
  theme_minimal(base_size = 16) +
  labs(
    title = "Compressed Size vs. Computation Time",
    subtitle = "One regression line per taxonomy group",
    x = "Size (MB)", y = "Time (s)"
  ) +
  scale_color_brewer(palette = "Dark2")



# -----------------------------
# Summary Table by Algorithm
# -----------------------------
summary_table <- df %>%
  group_by(algorithm) %>%
  summarise(
    avg_size_MB = round(mean(size_Mb), 1),
    avg_time_s = round(mean(time_s), 2),
    .groups = "drop"
  ) %>%
  arrange(avg_size_MB)

print(summary_table)


summary_table <- df %>%
  group_by(taxonomy) %>%
  summarise(
    avg_size_MB = round(mean(size_Mb), 1),
    avg_time_s = round(mean(time_s), 2),
    .groups = "drop"
  ) %>%
  arrange(avg_size_MB)