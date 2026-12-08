# Within-sample CTSE Spearman correlations across Hallmark genes (config01, meancpm truth)

# each correlation compares truth and inferred expression across overlapping Hallmark genes within one benchmark sample and cell type
# each boxplot observation represents one dataset-cell_type mean over finite sample correlations
# methods use their own truth-overlapping Hallmark genes
# methods are ordered by decreasing performance, first averaging cell-type means within each dataset, then datasets equally
# bulk_regressed uses bulk regressed on config01 InstaPrism-inferred fractions

# observations per box, in order: Blood / Brain / Tumor
# all methods and both bulk baselines except CIBERSORTx: 8 / 14 / 22
# CIBERSORTx: 4 / 14 / 20; missing PBMC_1k1k results and finite sample correlations for LUAD DC and Plasma_B

library(dplyr)
library(tidyr)
library(ggplot2)
library(grid)


## settings ----

config_include = "config01"
truth_type_include = "meancpm"
performance_dir_name = paste0(
  config_include,
  "_bulk-wcpm__frac-InstaPrismfrac__ref-indep__truth-",
  truth_type_include
)
gene_scope_dir = "sample_cor_hallmark_genes"
gene_scope_label = switch(
  gene_scope_dir,
  sample_cor_hallmark_genes = "Hallmark gene",
  sample_cor_all_genes = "all-gene",
  stop("gene_scope_dir must select Hallmark or all-gene sample correlations")
)

dataset_include = c(
  "PBMC_1k1k",
  "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023",
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020"
)

method_include = c(
  "InstaPrism",
  "EPICunmix",
  "Unico",
  "ENIGMAtrace",
  "TCA",
  "bMIND",
  "ENIGMAL2",
  "CIBERSORTx",
  "BLUE",
  "scTAPE"
)

baseline_include = c(
  "bulk",
  "bulk_regressed"
)

baseline_ids = c(
  bulk = "bulk-wcpm",
  bulk_regressed = paste0("bulk-wcpm__regress-InstaPrismfrac_", config_include)
)

tissue_levels = c("Blood", "Brain", "Tumor")
abundance_group_levels = c(
  "high abundance",
  "medium abundance",
  "low abundance"
)
abundance_palette = c(
  "high abundance" = "#ed7471",
  "medium abundance" = "#f4a52e",
  "low abundance" = "#9bba43"
)

# "mixed" ranks baselines with CTSE methods; "right" appends ranked baselines.
baseline_order_mode = "mixed"

# With NULL, for each method: average finite test-sample correlations within each
# dataset/cell type, average those cell-type means within each dataset, then
# average dataset scores with equal weight across that method's available datasets.
# Rank by decreasing score across all selected datasets and tissues; all tissue
# panels use the same global order. baseline_order_mode controls baseline placement.
# Replace NULL with a permutation of c(method_include, baseline_include) to set
# the plotting order manually, overriding baseline_order_mode.
method_order = NULL

jitter_width = 0.2
jitter_seed = 2025

panel_width_cm = 6
panel_height_cm = 3.5
figure_width = 12
figure_height = 5

# output_dir = "/Users/humengying0907/Desktop/Visualization/FigureSN1_sample_correlation"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

export_figure = TRUE
export_source_data = TRUE


## paths and inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

dataset_info_path = file.path(
  repo_root,
  "DALE_Eval",
  "configs",
  "benchmark_dataset_info.txt"
)

dataset_info = read_repository_table(dataset_info_path)

dataset_annotation = dataset_info %>%
  filter(dataset %in% dataset_include) %>%
  distinct(dataset, cell_type_raw, cell_type, tissue, ct_abundance)


# Use the declared test samples for both method and baseline averages.
test_sample_df = bind_rows(lapply(dataset_include, function(dataset_name) {
  sample_split = read_repository_table(
    file.path(repo_root, "Benchmarking_obj", dataset_name,
              "self_reference", "sample_split.txt")
  )
  data.frame(
    dataset = dataset_name,
    sample = unique(as.character(sample_split$sampleIDs[
      tolower(sample_split$group) == "test"
    ])),
    stringsAsFactors = FALSE
  )
}))


## current method results ----

current_coverage = expand.grid(
  dataset = dataset_include,
  method = method_include,
  stringsAsFactors = FALSE
) %>%
  mutate(
    result_path = file.path(
      repo_root,
      "Benchmarking_obj",
      dataset,
      "deconv_performance",
      performance_dir_name,
      gene_scope_dir,
      paste0(method, ".txt")
    ),
    available = file.exists(result_path)
  )

# CIBERSORTx intentionally has six-dataset coverage because PBMC_1k1k is not
# available. Any additional missing result is treated as an incomplete input.
allowed_missing = data.frame(
  dataset = "PBMC_1k1k",
  method = "CIBERSORTx",
  stringsAsFactors = FALSE
)

unexpected_missing = current_coverage %>%
  filter(!available) %>%
  anti_join(allowed_missing, by = c("dataset", "method"))

if (nrow(unexpected_missing) > 0L) {
  stop(
    "Missing current ", gene_scope_label, " sample-correlation results: ",
    paste(
      paste(unexpected_missing$dataset, unexpected_missing$method, sep = "/"),
      collapse = ", "
    )
  )
}

current_summary_rows = vector(
  "list",
  sum(current_coverage$available)
)
current_row_index = 0L

for (dataset_name in dataset_include) {
  dataset_methods = current_coverage %>%
    filter(dataset == dataset_name, available)

  for (method_name in dataset_methods$method) {
    result_path = dataset_methods$result_path[
      dataset_methods$method == method_name
    ]

    sample_cor = read_repository_table(result_path, row.names = 1)

    common_samples = intersect(
      rownames(sample_cor),
      test_sample_df$sample[test_sample_df$dataset == dataset_name]
    )

    sample_cor_long = data.frame(
      sample = common_samples,
      sample_cor[common_samples, , drop = FALSE],
      check.names = FALSE
    ) %>%
      pivot_longer(
        cols = -sample,
        names_to = "cell_type_raw",
        values_to = "sample_cor"
      )

    current_row_index = current_row_index + 1L
    current_summary_rows[[current_row_index]] = sample_cor_long %>%
      filter(is.finite(sample_cor)) %>%
      group_by(cell_type_raw) %>%
      summarise(
        avg_cor = mean(sample_cor),
        n_samples_for_avg_cor = n(),
        .groups = "drop"
      ) %>%
      mutate(
        dataset = dataset_name,
        method = method_name,
        result_source = paste("current", config_include)
      )
  }
}

current_sample_summary = bind_rows(current_summary_rows)


## bulk baseline sample correlations ----

baseline_rows = vector(
  "list",
  length(dataset_include) * length(baseline_include)
)
baseline_row_index = 0L

for (dataset_name in dataset_include) {
  baseline_root = file.path(
    repo_root, "Benchmarking_obj", dataset_name,
    "deconv_performance", "bulk_baseline"
  )

  for (baseline_name in baseline_include) {
    baseline_cor = read_repository_table(
      file.path(
        baseline_root, gene_scope_dir,
        paste0("truth-", truth_type_include, "__", baseline_ids[[baseline_name]], ".txt")
      ),
      row.names = 1
    )

    baseline_cor = baseline_cor[
      intersect(
        rownames(baseline_cor),
        test_sample_df$sample[test_sample_df$dataset == dataset_name]
      ), , drop = FALSE
    ]

    baseline_row_index = baseline_row_index + 1L
    baseline_rows[[baseline_row_index]] = data.frame(
      sample = rownames(baseline_cor),
      baseline_cor,
      check.names = FALSE
    ) %>%
      pivot_longer(
        cols = -sample,
        names_to = "cell_type_raw",
        values_to = "sample_cor"
      ) %>%
      filter(is.finite(sample_cor)) %>%
      group_by(cell_type_raw) %>%
      summarise(
        avg_cor = mean(sample_cor),
        n_samples_for_avg_cor = n(),
        .groups = "drop"
      ) %>%
      mutate(
        dataset = dataset_name,
        method = baseline_name,
        result_source = "current bulk baseline"
      )
  }
}

# Match the union of dataset/cell-type pairs represented by the CTSE means.
# semi_join keeps each baseline mean once even when several methods support it.
baseline_summary = bind_rows(baseline_rows) %>%
  semi_join(
    current_sample_summary,
    by = c("dataset", "cell_type_raw")
  )


## assemble plotting data ----

sample_cor_summary = bind_rows(
  current_sample_summary,
  baseline_summary
) %>%
  inner_join(
    dataset_annotation,
    by = c("dataset", "cell_type_raw")
  ) %>%
  mutate(
    ct_abundance_group = case_when(
      ct_abundance > 0.25 ~ "high abundance",
      ct_abundance > 0.10 ~ "medium abundance",
      TRUE ~ "low abundance"
    )
  )

method_coverage = sample_cor_summary %>%
  group_by(method, result_source) %>%
  summarise(
    n_datasets = n_distinct(dataset),
    n_dataset_cell_types = n(),
    .groups = "drop"
  )

## method order ----

dataset_method_score = sample_cor_summary %>%
  group_by(dataset, method) %>%
  summarise(
    dataset_mean_cor = mean(avg_cor),
    n_cell_types = n(),
    .groups = "drop"
  )

method_ranking = dataset_method_score %>%
  group_by(method) %>%
  summarise(
    mean_avg_cor = mean(dataset_mean_cor),
    n_datasets = n(),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_avg_cor), method)

if (is.null(method_order)) {
  method_order = switch(
    baseline_order_mode,
    mixed = method_ranking$method,
    right = c(
      method_ranking$method[method_ranking$method %in% method_include],
      method_ranking$method[method_ranking$method %in% baseline_include]
    ),
    stop("baseline_order_mode must be 'mixed' or 'right'")
  )
} else {
  valid_method_order =
    !anyDuplicated(method_order) &&
    setequal(method_order, c(method_include, baseline_include))

  if (!valid_method_order) {
    stop(
      "method_order must be NULL or a permutation of method_include and ",
      "baseline_include"
    )
  }
}

plot_df = sample_cor_summary %>%
  transmute(
    dataset,
    cell_type_raw,
    cell_type,
    tissue = factor(tissue, levels = tissue_levels),
    method = factor(method, levels = method_order),
    source_type = if_else(method %in% baseline_include, "Bulk baseline", "CTSE method"),
    config = config_include,
    truth_type = truth_type_include,
    gene_scope = sub("^sample_cor_", "", gene_scope_dir),
    ct_abundance,
    ct_abundance_group = factor(
      ct_abundance_group,
      levels = abundance_group_levels
    ),
    avg_cor,
    n_samples_for_avg_cor
  )

observation_counts = plot_df %>%
  count(method, tissue, name = "n_observations") %>%
  pivot_wider(
    names_from = tissue,
    values_from = n_observations,
    values_fill = 0L
  )

# View(observation_counts)
# Number of observations per boxplot for config01, Hallmark genes.
# Each observation is one dataset/cell-type mean, not one sample.
# Source          Blood       Brain       Tumor
# InstaPrism          8          14          22
# EPICunmix           8          14          22
# Unico               8          14          22
# ENIGMAtrace         8          14          22
# TCA                 8          14          22
# bMIND               8          14          22
# ENIGMAL2            8          14          22
# CIBERSORTx          4          14          20
# BLUE                8          14          22
# scTAPE              8          14          22
# bulk                8          14          22
# bulk_regressed      8          14          22
# CIBERSORTx lacks PBMC_1k1k and finite scores for LUAD Endothelial and Plasma_B.


## plot ----

p = ggplot(
  plot_df,
  aes(x = method, y = avg_cor)
) +
  geom_boxplot(
    outlier.shape = NA,
    fill = "white",
    color = "black",
    linewidth = 0.45
  ) +
  geom_jitter(
    aes(color = ct_abundance_group),
    position = position_jitter(width = jitter_width, height = 0, seed = jitter_seed),
    size = 1
  ) +
  scale_color_manual(
    values = abundance_palette,
    breaks = abundance_group_levels,
    drop = FALSE
  ) +
  facet_wrap(
    ~ tissue,
    nrow = 1
  ) +
  labs(
    x = NULL,
    y = paste("Within-sample", gene_scope_label, "Spearman cor"),
    color = "cell type abundance"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 8, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 8),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 10),
    strip.text.x = element_text(size = 10),
    strip.text.y = element_text(size = 10),
    strip.background = element_blank(),
    legend.position = "bottom"
  )

p_out = gridExtra::grid.arrange(
  grobs = lapply(
    list(p),
    egg::set_panel_size,
    width = unit(panel_width_cm, "cm"),
    height = unit(panel_height_cm, "cm")
  )
)


rm(
  current_summary_rows, baseline_rows, sample_cor, sample_cor_long, baseline_cor
)


## export source data ----

# Source data use meancpm truth.
source_data = plot_df %>%
  select(
    dataset, cell_type, tissue, method, config,
    gene_scope, ct_abundance, ct_abundance_group, avg_cor, n_samples_for_avg_cor
  )

source_data_dir = file.path(repo_root, "visualization", "Source_data")

if (export_source_data) {
  write.table(
    source_data,
    file = file.path(source_data_dir, "figSN1a_source_data.txt"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
}


## export figure ----

if (export_figure) {
  ggsave(
    file.path(output_dir, "FigureSN1a_sample_correlation.pdf"),
    plot = p_out,
    width = figure_width,
    height = figure_height
  )
}
