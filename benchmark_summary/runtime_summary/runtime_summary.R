
# Summarize runtime from Benchmarking_obj/<dataset>/logs/deconv_runs.txt (config01 only)
# note: since EPICunmix builds on bMIND results, its runtime_min is the sum of the selected EPICunmix stage time and bMIND runtime for the same dataset/config

library(dplyr)
library(tidyr)


## settings ----

dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_1k1k",
  "PBMC_Perez2022",
  "PBMC_refined_1k1k",
  "PBMC_refined_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023"
)

method_include = c(
  "InstaPrism",
  "EPICunmix",
  "ENIGMAtrace",
  "Unico",
  "TCA",
  "CIBERSORTx",
  "bMIND",
  "ENIGMAL2",
  "BLUE",
  "scTAPE"
)

config_include = "config01"


## paths and inputs ----

# Run from the repository root or benchmark_summary/runtime_summary.
repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)
summary_dir = file.path(repo_root, "benchmark_summary", "runtime_summary")

runtime_log = bind_rows(lapply(dataset_include, function(dataset_name) {
  read_repository_table(file.path(repo_root, "Benchmarking_obj", dataset_name, "logs", "deconv_runs.txt"))
}))


## latest completed runtimes ----

# The recorded start times begin with YYYY-MM-DD HH:MM:SS and sort chronologically.
# Keep run identifiers internally to resolve ties without adding them to the exported data frame.
runtime_source = runtime_log %>%
  filter(
    dataset %in% dataset_include,
    method %in% method_include,
    deconv_config == config_include,
    status == "completed"
  ) %>%
  mutate(
    config_id = deconv_config,
    runtime_min = as.numeric(sub("mins$", "", run_time))
  ) %>%
  arrange(desc(start_time), desc(run_id)) %>%
  distinct(dataset, method, config_id, .keep_all = TRUE)

# Retain every selected dataset/method combination, including those without a completed timing.
runtime_summary = expand_grid(
  dataset = dataset_include,
  method = method_include,
  config_id = config_include
) %>%
  left_join(
    runtime_source %>% select(dataset, method, config_id, runtime_min),
    by = c("dataset", "method", "config_id")
  ) %>%
  left_join(
    runtime_source %>%
      filter(method == "bMIND") %>%
      select(dataset, config_id, bmind_runtime_min = runtime_min),
    by = c("dataset", "config_id")
  ) %>%
  mutate(
    runtime_min = if_else(
      method == "EPICunmix",
      runtime_min + bmind_runtime_min,
      runtime_min
    )
  ) %>%
  select(dataset, method, config_id, runtime_min) %>%
  as.data.frame()


## export ----

saveRDS(runtime_summary, file.path(summary_dir, "runtime_summary.RDS"))
