library(tidyverse)

root_dir <- "/Users/agata/Desktop/RNAhub_extension/positive_control_benchmark"
output_dir <- file.path(root_dir, "comparison_outputs")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

power_breaks <- c(-Inf, 0.10, 0.20, Inf)
power_labels <- c("Insufficient power", "Intermediate power", "High power")
power_palette <- c(
  "Insufficient power" = "#d73027",
  "Intermediate power" = "#f4a261",
  "High power" = "#2a9d8f"
)

parse_named_field <- function(lines, field) {
  lines %>%
    str_subset(paste0("^", field, ":")) %>%
    first() %>%
    str_remove(paste0("^", field, ":")) %>%
    str_squish()
}

read_alignment_name <- function(job_path) {
  stats_path <- file.path(job_path, "v_last_stats.txt")

  if (!file.exists(stats_path)) {
    return(NA_character_)
  }

  parse_named_field(read_lines(stats_path), "Alignment name")
}

read_alignment_pid <- function(job_path) {
  stats_path <- file.path(job_path, "v_last_stats.txt")

  if (!file.exists(stats_path)) {
    return(NA_real_)
  }

  parse_named_field(read_lines(stats_path), "Average identity") %>%
    parse_number()
}

read_power_file <- function(path) {
  lines <- read_lines(path)

  tibble(
    total_basepairs = parse_number((lines %>% str_subset("^# BPAIRS ") %>% first())),
    expected_covarying_bp = parse_number((lines %>% str_subset("^# BPAIRS expected to covary") %>% first())),
    observed_covarying_bp = parse_number((lines %>% str_subset("^# BPAIRS observed to covary") %>% first()))
  )
}

parse_log_time <- function(x) {
  if (length(x) == 0 || is.na(x) || !nzchar(x)) {
    return(as.POSIXct(NA))
  }

  x <- str_trim(x)

  parsed <- suppressWarnings(as.POSIXct(x, format = "%Y-%m-%d %H:%M:%OS", tz = "UTC"))
  if (!is.na(parsed)) {
    return(parsed)
  }

  parsed <- suppressWarnings(as.POSIXct(x, format = "%Y-%m-%d %H:%M:%S,%OS", tz = "UTC"))
  if (!is.na(parsed)) {
    return(parsed)
  }

  as.POSIXct(NA)
}

read_log_runtime <- function(job_path) {
  log_path <- file.path(job_path, "log.txt")

  if (!file.exists(log_path)) {
    return(tibble(
      job_start_time = as.POSIXct(NA),
      job_end_time = as.POSIXct(NA),
      runtime_hours = NA_real_
    ))
  }

  top_lines <- read_lines(log_path, n_max = 10)
  bottom_lines <- suppressWarnings(system2(
    "tail",
    args = c("-n", "5", shQuote(log_path)),
    stdout = TRUE,
    stderr = FALSE
  ))

  start_candidate <- top_lines[5]
  start_time <- parse_log_time(start_candidate)

  if (is.na(start_time)) {
    start_line <- top_lines %>%
      str_subset("INFO - start$") %>%
      first()
    start_stamp <- str_match(start_line, "^(\\d{4}-\\d{2}-\\d{2} \\d{2}:\\d{2}:\\d{2}[.,]\\d+)")[, 2]
    start_time <- parse_log_time(start_stamp)
  }

  end_line <- bottom_lines %>%
    str_subset("Normal termination of rnahub") %>%
    first()
  end_stamp <- str_match(end_line, "^(\\d{4}-\\d{2}-\\d{2} \\d{2}:\\d{2}:\\d{2}[.,]\\d+)")[, 2]
  end_time <- parse_log_time(end_stamp)

  if (is.na(end_time)) {
    end_candidate <- bottom_lines %>%
      str_subset("^\\d{4}-\\d{2}-\\d{2} \\d{2}:\\d{2}:\\d{2}") %>%
      last()
    end_time <- parse_log_time(end_candidate)
  }

  tibble(
    job_start_time = start_time,
    job_end_time = end_time,
    runtime_hours = if_else(
      is.na(start_time) | is.na(end_time),
      NA_real_,
      as.numeric(difftime(end_time, start_time, units = "hours"))
    )
  )
}

read_job <- function(job_path, tool) {
  power_files <- list.files(
    file.path(job_path, "rscape_output"),
    pattern = "\\.power$",
    full.names = TRUE
  )

  power_path <- power_files[str_detect(power_files, "\\.cacofold\\.power$")] %>%
    first()

  if (is.na(power_path) || !nzchar(power_path)) {
    power_path <- power_files %>% first()
  }

  if (is.na(power_path) || !nzchar(power_path)) {
    return(tibble())
  }

  alignment_name <- read_alignment_name(job_path)
  alignment_pid <- read_alignment_pid(job_path)

  tibble(
    tool = tool,
    job_dir = basename(job_path),
    family = basename(job_path) %>% str_remove("-[^-]+$"),
    alignment_name = alignment_name,
    pid = alignment_pid,
    comparison_key = alignment_name,
    alignment_label = alignment_name
  ) %>%
    bind_cols(read_power_file(power_path)) %>%
    bind_cols(read_log_runtime(job_path)) %>%
    mutate(
      power_fraction = if_else(
        is.na(total_basepairs) | total_basepairs == 0,
        NA_real_,
        expected_covarying_bp / total_basepairs
      ),
      power_category = cut(
        power_fraction,
        breaks = power_breaks,
        labels = power_labels,
        right = FALSE
      ) %>% as.character() %>% factor(levels = power_labels),
      observed_expected_ratio = if_else(
        is.na(expected_covarying_bp) | expected_covarying_bp == 0,
        NA_real_,
        observed_covarying_bp / expected_covarying_bp
      )
    )
}

empty_results_tbl <- tibble(
  tool = character(),
  job_dir = character(),
  family = character(),
  alignment_name = character(),
  pid = numeric(),
  comparison_key = character(),
  alignment_label = character(),
  total_basepairs = numeric(),
  expected_covarying_bp = numeric(),
  observed_covarying_bp = numeric(),
  job_start_time = as.POSIXct(character()),
  job_end_time = as.POSIXct(character()),
  runtime_hours = numeric(),
  power_fraction = numeric(),
  power_category = factor(levels = power_labels),
  observed_expected_ratio = numeric()
)

collect_jobs <- function(tool) {
  job_dirs <- list.files(
    file.path(root_dir, tool),
    pattern = "v_last_stats\\.txt$",
    recursive = TRUE,
    full.names = TRUE
  ) %>%
    dirname() %>%
    unique()

  if (length(job_dirs) == 0) {
    return(empty_results_tbl)
  }

  job_dirs %>%
    map_dfr(read_job, tool = tool) %>%
    bind_rows(empty_results_tbl) %>%
    distinct()
}

all_results <- c("RNAhub", "RNAhub2") %>%
  map(collect_jobs) %>%
  bind_rows() %>%
  bind_rows(empty_results_tbl) %>%
  distinct()

if (nrow(all_results) == 0) {
  stop(
    paste(
      "No R-scape .power results were found under",
      paste(file.path(root_dir, c("RNAhub", "RNAhub2")), collapse = " and "),
      "Check that the job directories and rscape_output/*.power files exist."
    )
  )
}

paired_results <- all_results %>%
  group_by(tool, comparison_key) %>%
  slice(1) %>%
  ungroup() %>%
  add_count(comparison_key, name = "tool_count") %>%
  filter(tool_count == 2)

comparison_wide <- paired_results %>%
  select(
    tool,
    comparison_key,
    alignment_label,
    family,
    pid,
    total_basepairs,
    expected_covarying_bp,
    observed_covarying_bp,
    runtime_hours,
    power_fraction,
    power_category,
    observed_expected_ratio
  ) %>%
  pivot_wider(
    names_from = tool,
    values_from = c(
      pid,
      total_basepairs,
      expected_covarying_bp,
      observed_covarying_bp,
      runtime_hours,
      power_fraction,
      power_category,
      observed_expected_ratio
    ),
    names_sep = "__"
  ) %>%
  mutate(
    delta_pid = pid__RNAhub2 - pid__RNAhub,
    delta_total_basepairs = total_basepairs__RNAhub2 - total_basepairs__RNAhub,
    delta_expected_covarying_bp = expected_covarying_bp__RNAhub2 - expected_covarying_bp__RNAhub,
    delta_observed_covarying_bp = observed_covarying_bp__RNAhub2 - observed_covarying_bp__RNAhub,
    delta_runtime_hours = runtime_hours__RNAhub2 - runtime_hours__RNAhub,
    delta_power_fraction = power_fraction__RNAhub2 - power_fraction__RNAhub,
    delta_observed_expected_ratio = observed_expected_ratio__RNAhub2 - observed_expected_ratio__RNAhub
  ) %>%
  arrange(desc(abs(delta_expected_covarying_bp)), alignment_label)

summary_table <- comparison_wide %>%
  transmute(
    alignment_label,
    family,
    RNAhub_pid = pid__RNAhub,
    RNAhub2_pid = pid__RNAhub2,
    RNAhub_total_basepairs = total_basepairs__RNAhub,
    RNAhub2_total_basepairs = total_basepairs__RNAhub2,
    RNAhub_expected_covarying_bp = expected_covarying_bp__RNAhub,
    RNAhub2_expected_covarying_bp = expected_covarying_bp__RNAhub2,
    RNAhub_observed_covarying_bp = observed_covarying_bp__RNAhub,
    RNAhub2_observed_covarying_bp = observed_covarying_bp__RNAhub2,
    RNAhub_runtime_hours = runtime_hours__RNAhub,
    RNAhub2_runtime_hours = runtime_hours__RNAhub2,
    RNAhub_power_fraction = power_fraction__RNAhub,
    RNAhub2_power_fraction = power_fraction__RNAhub2,
    RNAhub_power_category = power_category__RNAhub,
    RNAhub2_power_category = power_category__RNAhub2,
    RNAhub_observed_expected_ratio = observed_expected_ratio__RNAhub,
    RNAhub2_observed_expected_ratio = observed_expected_ratio__RNAhub2,
    delta_pid,
    delta_total_basepairs,
    delta_expected_covarying_bp,
    delta_observed_covarying_bp,
    delta_runtime_hours,
    delta_power_fraction,
    delta_observed_expected_ratio
  )

comparison_stats <- tibble(
  metric = c("All RNAhub jobs", "All RNAhub2 jobs", "Shared alignments"),
  value = c(
    nrow(filter(all_results, tool == "RNAhub")),
    nrow(filter(all_results, tool == "RNAhub2")),
    nrow(comparison_wide)
  )
)

sequence_category_counts <- list.files(
  file.path(root_dir, "sequences"),
  pattern = "\\.fasta$",
  full.names = FALSE
) %>%
  tibble(sequence_file = .) %>%
  mutate(
    family = str_match(sequence_file, "__elegans__([^/]+)\\.fasta$")[, 2]
  ) %>%
  filter(!is.na(family), nzchar(family)) %>%
  count(family, name = "sequence_count") %>%
  arrange(desc(sequence_count), family)

sequence_category_count_plot <- ggplot(
  sequence_category_counts,
  aes(x = reorder(family, sequence_count), y = sequence_count)
) +
  geom_col(fill = "#4c78a8", width = 0.75) +
  coord_flip() +
  theme_classic(base_size = 13) +
  labs(
    title = "Benchmark sequence counts by RNA class",
    x = "RNA class",
    y = "Number of sequences"
  )

power_vs_observed_fraction_data <- all_results %>%
  mutate(
    power_percent = 100 * power_fraction,
    observed_fraction = if_else(
      is.na(total_basepairs) | total_basepairs == 0,
      NA_real_,
      observed_covarying_bp / total_basepairs
    ),
    observed_percent = 100 * observed_fraction
  ) %>%
  filter(!is.na(power_percent), !is.na(observed_percent))

make_power_vs_observed_fraction_plot <- function(data, tool_name) {
  plot_data <- filter(data, tool == tool_name)
  label_data <- filter(plot_data, observed_percent > 0)

  ggplot(plot_data, aes(x = power_percent, y = observed_percent)) +
    geom_point(shape = 16, size = 2.6, color = "#1f1f1f", alpha = 0.9) +
    geom_text(
      data = label_data,
      aes(label = family),
      hjust = -0.08,
      vjust = -0.3,
      size = 2.8,
      check_overlap = TRUE
    ) +
    scale_x_continuous(limits = c(0, 100)) +
    scale_y_continuous(limits = c(0, 100)) +
    theme_classic(base_size = 13) +
    labs(
      title = paste(tool_name, "alignment power vs observed covarying fraction"),
      x = "Alignment power (% expected covarying bp / total bp)",
      y = "Observed covarying fraction (% observed covarying bp / total bp)"
    )
}

make_paired_plot <- function(data, value_name, y_label, title_text) {
  plot_data <- data %>%
    select(
      alignment_label,
      family,
      RNAhub_power_category = power_category__RNAhub,
      RNAhub2_power_category = power_category__RNAhub2,
      RNAhub = all_of(paste0(value_name, "__RNAhub")),
      RNAhub2 = all_of(paste0(value_name, "__RNAhub2"))
    ) %>%
    pivot_longer(
      cols = c(RNAhub, RNAhub2),
      names_to = "tool",
      values_to = "value"
    ) %>%
    mutate(
      tool = factor(tool, levels = c("RNAhub", "RNAhub2")),
      power_category = case_when(
        tool == "RNAhub" ~ as.character(RNAhub_power_category),
        tool == "RNAhub2" ~ as.character(RNAhub2_power_category)
      ) %>% factor(levels = power_labels)
    ) %>%
    select(alignment_label, family, tool, value, power_category)

  label_data <- plot_data %>%
    filter(tool == "RNAhub2", !is.na(value))

  ggplot(plot_data, aes(x = tool, y = value, group = alignment_label)) +
    geom_line(color = "grey70", linewidth = 0.6, alpha = 0.9, show.legend = FALSE, na.rm = TRUE) +
    geom_point(aes(color = power_category), size = 2.8, na.rm = TRUE) +
    geom_text(
      data = label_data,
      aes(label = family),
      hjust = -0.08,
      size = 2.8,
      show.legend = FALSE
    ) +
    scale_color_manual(values = power_palette, drop = FALSE, na.value = "grey80") +
    theme_classic(base_size = 13) +
    labs(
      title = title_text,
      x = NULL,
      y = y_label,
      color = "Covariation power"
    ) +
    theme(
      plot.margin = margin(5.5, 110, 5.5, 5.5),
      legend.position = "top"
    ) +
    coord_cartesian(clip = "off")
}

total_bp_plot <- make_paired_plot(
  comparison_wide,
  "total_basepairs",
  "Total proposed base pairs",
  "R-scape proposed base pairs"
)

expected_plot <- make_paired_plot(
  comparison_wide,
  "expected_covarying_bp",
  "Expected covarying base pairs",
  "R-scape expected covarying base pairs"
)

observed_plot <- make_paired_plot(
  comparison_wide,
  "observed_covarying_bp",
  "Observed covarying base pairs",
  "R-scape observed covarying base pairs"
)

ratio_plot <- make_paired_plot(
  comparison_wide,
  "observed_expected_ratio",
  "Observed / expected covarying base-pair ratio",
  "Observed-to-expected covarying base-pair ratio"
)

pid_plot <- make_paired_plot(
  comparison_wide,
  "pid",
  "Average pairwise % identity from last alignment",
  "Last-alignment average pairwise % identity"
)

observed_bp_percent_plot <- make_paired_plot(
  comparison_wide %>%
    mutate(
      observed_bp_percent__RNAhub = if_else(
        is.na(total_basepairs__RNAhub) | total_basepairs__RNAhub == 0,
        NA_real_,
        100 * observed_covarying_bp__RNAhub / total_basepairs__RNAhub
      ),
      observed_bp_percent__RNAhub2 = if_else(
        is.na(total_basepairs__RNAhub2) | total_basepairs__RNAhub2 == 0,
        NA_real_,
        100 * observed_covarying_bp__RNAhub2 / total_basepairs__RNAhub2
      ),
      delta_observed_bp_percent = observed_bp_percent__RNAhub2 - observed_bp_percent__RNAhub
    ),
  "observed_bp_percent",
  "% observed covarying bp / total bp",
  "Observed covarying base pairs as a percent of total detected base pairs"
) + scale_y_continuous(limits = c(0, 100))

runtime_plot <- make_paired_plot(
  comparison_wide,
  "runtime_hours",
  "Runtime (hours)",
  "Runtime from log.txt start and end timestamps"
)

power_vs_observed_fraction_rnahub_plot <- make_power_vs_observed_fraction_plot(
  power_vs_observed_fraction_data,
  "RNAhub"
)

power_vs_observed_fraction_rnahub2_plot <- make_power_vs_observed_fraction_plot(
  power_vs_observed_fraction_data,
  "RNAhub2"
)

write_csv(all_results, file.path(output_dir, "all_results_long.csv"))
write_csv(comparison_wide, file.path(output_dir, "RNAhub_vs_RNAhub2_comparison_wide.csv"))
write_csv(summary_table, file.path(output_dir, "RNAhub_vs_RNAhub2_summary.csv"))
write_csv(comparison_stats, file.path(output_dir, "comparison_overview.csv"))
write_csv(sequence_category_counts, file.path(output_dir, "sequence_category_counts.csv"))

ggsave(file.path(output_dir, "total_basepairs_paired.pdf"), total_bp_plot, width = 8.5, height = 6.5)
ggsave(file.path(output_dir, "expected_covarying_bp_paired.pdf"), expected_plot, width = 8.5, height = 6.5)
ggsave(file.path(output_dir, "observed_covarying_bp_paired.pdf"), observed_plot, width = 8.5, height = 6.5)
ggsave(file.path(output_dir, "observed_expected_ratio_paired.pdf"), ratio_plot, width = 8.5, height = 6.5)
ggsave(file.path(output_dir, "pid_paired.pdf"), pid_plot, width = 8.5, height = 6.5)
ggsave(file.path(output_dir, "observed_bp_percent_paired.pdf"), observed_bp_percent_plot, width = 8.5, height = 6.5)
ggsave(file.path(output_dir, "runtime_hours_paired.pdf"), runtime_plot, width = 8.5, height = 6.5)
ggsave(file.path(output_dir, "power_vs_observed_fraction_RNAhub.pdf"), power_vs_observed_fraction_rnahub_plot, width = 8.5, height = 6.5)
ggsave(file.path(output_dir, "power_vs_observed_fraction_RNAhub2.pdf"), power_vs_observed_fraction_rnahub2_plot, width = 8.5, height = 6.5)
ggsave(file.path(output_dir, "sequence_category_counts.pdf"), sequence_category_count_plot, width = 8.5, height = 6.5)

message("Comparison complete.")
message("Outputs written to: ", normalizePath(output_dir, winslash = "/", mustWork = FALSE))
