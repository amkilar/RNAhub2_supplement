library(tidyverse)

root_dir <- "."
tool_dirs <- c("RNAhub", "RNAhub2")
output_dir <- file.path(root_dir, "comparison_outputs")

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

safe_read_lines <- function(path) {
  readLines(path, warn = FALSE, encoding = "UTF-8")
}

parse_log_datetime <- function(x) {
  if (is.na(x) || !nzchar(x)) {
    return(as.POSIXct(NA))
  }
  x %>%
    str_replace(",", ".") %>%
    ymd_hms(quiet = TRUE, tz = "UTC")
}

parse_last_stats <- function(path) {
  lines <- safe_read_lines(path)

  value_for <- function(field) {
    line <- lines[str_detect(lines, paste0("^", field, ":"))][1]
    if (is.na(line)) {
      return(NA_character_)
    }
    str_squish(str_remove(line, paste0("^", field, ":")))
  }

  tibble(
    alignment_number = parse_number(value_for("Alignment number")),
    alignment_name = value_for("Alignment name"),
    format = value_for("Format"),
    n_sequences = parse_number(value_for("Number of sequences")),
    alignment_length = parse_number(value_for("Alignment length")),
    total_residues = parse_number(value_for("Total # residues")),
    smallest = parse_number(value_for("Smallest")),
    largest = parse_number(value_for("Largest")),
    average_length = parse_number(value_for("Average length")),
    average_identity = parse_number(value_for("Average identity"))
  )
}

parse_power_file <- function(path) {
  lines <- safe_read_lines(path)

  value_after_prefix <- function(prefix) {
    line <- lines[str_detect(lines, fixed(prefix))][1]
    if (is.na(line)) {
      return(NA_character_)
    }
    str_squish(str_remove(line, fixed(prefix)))
  }

  expected_line <- value_after_prefix("# BPAIRS expected to covary")
  expected_parts <- str_split(expected_line, "\\s\\+/-\\s*", simplify = TRUE)

  tibble(
    power_file = basename(path),
    bpairs = parse_number(value_after_prefix("# BPAIRS")),
    avg_substitutions_per_bp = parse_number(value_after_prefix("# avg substitutions per BP")),
    expected_covarying_bp = parse_number(expected_parts[, 1]),
    expected_covarying_bp_sd = parse_number(expected_parts[, 2]),
    observed_covarying_bp = parse_number(value_after_prefix("# BPAIRS observed to covary"))
  )
}

parse_rscape_results <- function(path) {
  lines <- safe_read_lines(path)

  msa_line <- lines[str_detect(lines, "^# MSA ")][1]
  covarying_line <- lines[str_detect(lines, "^# Number of covarying pairs = ")][1]
  rms_line <- lines[str_detect(lines, "^# RMs = ")][1]
  time_line <- lines[str_detect(lines, " time=")] %>% tail(1)
  one_sequence_flag <- any(str_detect(lines, "one sequence, no covariation analysis"))

  tibble(
    rscape_nseq = parse_number(str_match(msa_line, "nseq\\s+([0-9]+)")[, 2]),
    rscape_alen = parse_number(str_match(msa_line, "alen\\s+([0-9]+)")[, 2]),
    rscape_avgid = parse_number(str_match(msa_line, "avgid\\s+([0-9.]+)")[, 2]),
    rscape_nbpairs = parse_number(str_match(msa_line, "nbpairs\\s+([0-9]+)")[, 2]),
    covarying_pairs = parse_number(covarying_line),
    rms = parse_number(str_match(rms_line, "# RMs =\\s*([0-9]+)")[, 2]),
    runtime_seconds = parse_number(str_match(time_line, "time=([0-9.]+)\\s+secs")[, 2]),
    one_sequence_no_covariation = one_sequence_flag
  )
}

parse_runtime_hours <- function(job_dir) {
  log_txt_path <- file.path(job_dir, "log.txt")
  log_log_path <- file.path(job_dir, "log.log")

  first_log_timestamp <- as.POSIXct(NA)
  internal_start <- as.POSIXct(NA)
  internal_end <- as.POSIXct(NA)
  last_log_timestamp <- as.POSIXct(NA)

  if (file.exists(log_txt_path)) {
    log_txt_lines <- safe_read_lines(log_txt_path)

    timestamp_candidates <- log_txt_lines[str_detect(log_txt_lines, "^\\d{4}-\\d{2}-\\d{2} ")]
    if (length(timestamp_candidates) > 0) {
      first_log_timestamp <- ymd_hms(timestamp_candidates[1], quiet = TRUE, tz = "UTC")
      last_log_timestamp <- ymd_hms(timestamp_candidates[length(timestamp_candidates)], quiet = TRUE, tz = "UTC")
    }
  }

  if (file.exists(log_log_path)) {
    log_log_lines <- safe_read_lines(log_log_path)
    start_line <- log_log_lines[str_detect(log_log_lines, "INFO - start")][1]
    end_line <- log_log_lines[str_detect(log_log_lines, "Normal termination of rnahub")][1]

    if (!is.na(start_line)) {
      internal_start <- parse_log_datetime(str_sub(start_line, 1, 23))
    }
    if (!is.na(end_line)) {
      internal_end <- parse_log_datetime(str_sub(end_line, 1, 23))
    }
  }

  available_starts <- c(first_log_timestamp, internal_start)
  available_ends <- c(last_log_timestamp, internal_end)

  available_starts <- available_starts[!is.na(available_starts)]
  available_ends <- available_ends[!is.na(available_ends)]

  overall_start <- if (length(available_starts) > 0) min(available_starts) else as.POSIXct(NA)
  overall_end <- if (length(available_ends) > 0) max(available_ends) else as.POSIXct(NA)

  tibble(
    job_started_at = overall_start,
    job_finished_at = overall_end,
    pipeline_started_at = internal_start,
    pipeline_finished_at = internal_end,
    job_runtime_hours = as.numeric(difftime(overall_end, overall_start, units = "hours")),
    pipeline_runtime_hours = as.numeric(difftime(internal_end, internal_start, units = "hours"))
  )
}

read_job <- function(job_dir, tool_name) {
  stats_path <- file.path(job_dir, "v_last_stats.txt")
  rscape_results_path <- file.path(job_dir, "rscape_results.txt")
  power_path <- Sys.glob(file.path(job_dir, "rscape_output", "*.power")) %>% first()

  if (!file.exists(stats_path)) {
    return(NULL)
  }

  stats_tbl <- parse_last_stats(stats_path)
  rscape_tbl <- if (file.exists(rscape_results_path)) parse_rscape_results(rscape_results_path) else tibble()
  power_tbl <- if (!is.na(power_path) && nzchar(power_path) && file.exists(power_path)) parse_power_file(power_path) else tibble()
  runtime_tbl <- parse_runtime_hours(job_dir)

  tibble(
    tool = tool_name,
    job_dir = basename(job_dir),
    job_path = normalizePath(job_dir, winslash = "/", mustWork = FALSE),
    family = basename(job_dir) %>% str_remove("-[^-]+$")
  ) %>%
    bind_cols(stats_tbl, rscape_tbl, power_tbl, runtime_tbl)
}

collect_tool_results <- function(tool_name) {
  tool_path <- file.path(root_dir, tool_name)
  job_dirs <- list.dirs(tool_path, full.names = TRUE, recursive = FALSE)

  map_dfr(job_dirs, ~ read_job(.x, tool_name))
}

all_results <- map_dfr(tool_dirs, collect_tool_results) %>%
  mutate(
    comparison_key = alignment_name,
    alignment_label = coalesce(alignment_name, job_dir)
  )

shared_results <- all_results %>%
  add_count(comparison_key, name = "tool_count") %>%
  filter(tool_count > 1)

comparison_wide <- shared_results %>%
  select(
    tool, comparison_key, alignment_label, family,
    n_sequences, alignment_length, total_residues, average_length, average_identity,
    covarying_pairs, bpairs, avg_substitutions_per_bp,
    expected_covarying_bp, expected_covarying_bp_sd, observed_covarying_bp,
    rms, runtime_seconds, one_sequence_no_covariation,
    job_runtime_hours, pipeline_runtime_hours
  ) %>%
  pivot_wider(
    names_from = tool,
    values_from = c(
      n_sequences, alignment_length, total_residues, average_length, average_identity,
      covarying_pairs, bpairs, avg_substitutions_per_bp,
      expected_covarying_bp, expected_covarying_bp_sd, observed_covarying_bp,
      rms, runtime_seconds, one_sequence_no_covariation,
      job_runtime_hours, pipeline_runtime_hours
    ),
    names_sep = "__"
  ) %>%
  mutate(
    delta_n_sequences = n_sequences__RNAhub2 - n_sequences__RNAhub,
    delta_alignment_length = alignment_length__RNAhub2 - alignment_length__RNAhub,
    delta_total_residues = total_residues__RNAhub2 - total_residues__RNAhub,
    delta_average_length = average_length__RNAhub2 - average_length__RNAhub,
    delta_average_identity = average_identity__RNAhub2 - average_identity__RNAhub,
    delta_covarying_pairs = covarying_pairs__RNAhub2 - covarying_pairs__RNAhub,
    delta_bpairs = bpairs__RNAhub2 - bpairs__RNAhub,
    delta_avg_substitutions_per_bp = avg_substitutions_per_bp__RNAhub2 - avg_substitutions_per_bp__RNAhub,
    delta_expected_covarying_bp = expected_covarying_bp__RNAhub2 - expected_covarying_bp__RNAhub,
    delta_observed_covarying_bp = observed_covarying_bp__RNAhub2 - observed_covarying_bp__RNAhub,
    delta_rms = rms__RNAhub2 - rms__RNAhub,
    delta_runtime_seconds = runtime_seconds__RNAhub2 - runtime_seconds__RNAhub,
    delta_job_runtime_hours = job_runtime_hours__RNAhub2 - job_runtime_hours__RNAhub,
    delta_pipeline_runtime_hours = pipeline_runtime_hours__RNAhub2 - pipeline_runtime_hours__RNAhub
  ) %>%
  arrange(desc(abs(delta_n_sequences)), alignment_label)

summary_table <- comparison_wide %>%
  transmute(
    alignment_label,
    family,
    RNAhub_n_sequences = n_sequences__RNAhub,
    RNAhub2_n_sequences = n_sequences__RNAhub2,
    RNAhub_average_identity = average_identity__RNAhub,
    RNAhub2_average_identity = average_identity__RNAhub2,
    RNAhub_covarying_pairs = covarying_pairs__RNAhub,
    RNAhub2_covarying_pairs = covarying_pairs__RNAhub2,
    RNAhub_expected_covarying_bp = expected_covarying_bp__RNAhub,
    RNAhub2_expected_covarying_bp = expected_covarying_bp__RNAhub2,
    RNAhub_observed_covarying_bp = observed_covarying_bp__RNAhub,
    RNAhub2_observed_covarying_bp = observed_covarying_bp__RNAhub2,
    RNAhub_job_runtime_hours = job_runtime_hours__RNAhub,
    RNAhub2_job_runtime_hours = job_runtime_hours__RNAhub2,
    RNAhub_pipeline_runtime_hours = pipeline_runtime_hours__RNAhub,
    RNAhub2_pipeline_runtime_hours = pipeline_runtime_hours__RNAhub2,
    delta_n_sequences,
    delta_average_identity,
    delta_covarying_pairs,
    delta_expected_covarying_bp,
    delta_observed_covarying_bp,
    delta_job_runtime_hours,
    delta_pipeline_runtime_hours
  )

comparison_stats <- tibble(
  metric = c(
    "All RNAhub jobs",
    "All RNAhub2 jobs",
    "Shared alignments",
    "RNAhub2-only alignments"
  ),
  value = c(
    nrow(filter(all_results, tool == "RNAhub")),
    nrow(filter(all_results, tool == "RNAhub2")),
    nrow(comparison_wide),
    nrow(filter(all_results, tool == "RNAhub2", !comparison_key %in% filter(all_results, tool == "RNAhub")$comparison_key))
  )
)

write_csv(all_results, file.path(output_dir, "all_results_long.csv"))
write_csv(comparison_wide, file.path(output_dir, "RNAhub_vs_RNAhub2_comparison_wide.csv"))
write_csv(summary_table, file.path(output_dir, "RNAhub_vs_RNAhub2_summary.csv"))
write_csv(comparison_stats, file.path(output_dir, "comparison_overview.csv"))

make_paired_plot <- function(data, metric_col, y_label, title_text, order_col = NULL) {
  metric_name <- names(select(data, {{ metric_col }}))
  metric_base <- str_remove(metric_name, "__RNAhub2$") %>% str_remove("__RNAhub$")

  paired_tbl <- data %>%
    select(
      alignment_label,
      family,
      RNAhub = all_of(paste0(metric_base, "__RNAhub")),
      RNAhub2 = all_of(paste0(metric_base, "__RNAhub2"))
    ) %>%
    pivot_longer(
      cols = c(RNAhub, RNAhub2),
      names_to = "tool",
      values_to = "metric_value"
    ) %>%
    mutate(tool = factor(tool, levels = c("RNAhub", "RNAhub2")))

  if (is.null(order_col)) {
    label_tbl <- data %>%
      arrange(desc(abs(.data[[paste0("delta_", metric_base)]])), alignment_label)
  } else {
    label_tbl <- data %>%
      arrange(desc(.data[[order_col]]), alignment_label)
  }

  label_positions <- paired_tbl %>%
    filter(tool == "RNAhub2") %>%
    semi_join(label_tbl, by = "alignment_label")

  paired_tbl %>%
    ggplot(aes(x = tool, y = metric_value, group = alignment_label)) +
    geom_line(aes(color = family), linewidth = 0.6, alpha = 0.8, show.legend = FALSE) +
    geom_point(aes(color = family), size = 2.6, show.legend = FALSE) +
    geom_text(
      data = label_positions,
      aes(label = alignment_label),
      hjust = -0.08,
      size = 2.8,
      show.legend = FALSE
    ) +
    theme_classic(base_size = 13) +
    labs(
      title = title_text,
      x = NULL,
      y = y_label
    ) +
    theme(
      plot.margin = margin(5.5, 110, 5.5, 5.5)
    ) +
    coord_cartesian(clip = "off")
}

p_seq <- make_paired_plot(
  comparison_wide,
  n_sequences__RNAhub,
  y_label = "Number of sequences in the last alignment",
  title_text = "Last alignment sequence count"
)

p_identity <- make_paired_plot(
  comparison_wide,
  average_identity__RNAhub,
  y_label = "Average identity (%) in the last alignment",
  title_text = "Average identity in the last alignment"
)

p_power <- make_paired_plot(
  comparison_wide,
  expected_covarying_bp__RNAhub,
  y_label = "Expected covarying base pairs from R-scape power",
  title_text = "R-scape power outcome"
)

p_runtime <- make_paired_plot(
  comparison_wide,
  job_runtime_hours__RNAhub,
  y_label = "Total runtime from job start to termination (hours)",
  title_text = "Computational runtime per sequence"
)

ggsave(file.path(output_dir, "seq_count_paired.pdf"), p_seq, width = 8.5, height = 6.5)
ggsave(file.path(output_dir, "average_identity_paired.pdf"), p_identity, width = 8.5, height = 6.5)
ggsave(file.path(output_dir, "expected_covarying_bp_paired.pdf"), p_power, width = 8.5, height = 6.5)
ggsave(file.path(output_dir, "job_runtime_paired.pdf"), p_runtime, width = 8.5, height = 6.5)

message("Comparison complete.")
message("Outputs written to: ", normalizePath(output_dir, winslash = "/", mustWork = FALSE))
print(comparison_stats)
print(summary_table)
