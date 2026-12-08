# Overall summary of CTSE performance, gene interpretability, and runtime

# gene-correlation values average finite gene correlations within each cell type, then cell types within each dataset, then datasets equally
# gene-group columns compare all genes, top 1000, and top 100 genes under config01
# all genes uses each method's own correlation-table genes after truth-side eligibility filtering
# all other gene-correlation columns use top 1000 marker genes per cell type
# marker rankings come from the independent reference, except fraction-input comparisons, which use self-reference rankings
# top n genes are selected before method overlap and truth-side eligibility filtering; undefined correlations are excluded from each average

# abundance and tissue columns use config01; abundance groups use mean truth cell fractions: high >25%, medium >10–25%, low <=10%
# fraction columns compare config07 inferred fractions with config09 truth fractions
# data-generation columns compare config01 wcpm with meancpm truth and config02 sumcount normalized to CPM with sumcount_cpm truth
# gene-group Top 1000 and data-generation Linear mixture give identical values
# sample columns compare all eligible samples with InstaPrism-inferred fraction > 0.1 samples, using shared genes that remain truth-evaluable after filtering
# note: "sample-All samples"" column can differ from "gene-group Top 1000"" because genes and cell types must remain evaluable after filtering

# covariance specificity: raw specificity is 1 minus the median absolute Pearson correlation with other cell types for each gene and focal cell type
# the relative score divides method specificity by truth specificity; a score of 1 includes matching truth or having weaker cross-cell-type correlations
# expression specificity: truth-weighted agreement in the ordering of sample-mean expression across cell types, as described for fig5f
# both specificity columns average finite scores over top 1000 independent-reference markers within each cell type, then cell types within datasets, then datasets equally
# CIBERSORTx has no covariance-specificity result, so this value remains NA

# csDEG rank averages ranks of effect-size Spearman, upregulated-call FDR, and FNR across four cell types in PBMC_Perez2022 (config02, Two-stage), using fig6b source data
# higher effect-size Spearman and lower FDR/FNR receive better ranks; 12 terms contribute except bMIND, BLUE, and scTAPE with 11
# scITD rank uses decreasing median sample-score agreement across matched factors from PBMC_Perez2022 and ROSMAP_AD430_Mathys2023, using fig7f source data
# 10 factor observations contribute per method, except TCA with five from ROSMAP_AD430_Mathys2023 only

# correlation and specificity values are ranked higher-first across methods, with average ranks for ties
# partially available correlation and specificity ranks are rescaled to the full 10-method rank range
# three categories contribute equally to average_rank: gene correlation, specificity, and downstream tasks
# category means average 15 correlation ranks, two specificity ranks, and the two downstream-task ranks, respectively
# missing component ranks are omitted within categories; all three category means are required for the final average
# methods are ordered by increasing average_rank, with lower values indicating better performance

# uninterpretable-gene rate: constant inferred-expression profiles divided by truth-evaluable exported genes under the ordinary config01 evaluation
# rates are averaged across cell types within each dataset, then datasets equally
# runtime shows mean config01 runtime in minutes across available datasets; EPICunmix includes its refinement time plus bMIND runtime
# runtime and uninterpretable-gene rates are displayed separately and do not enter average_rank
# fig9_rank_source_data.txt records component ranks, category means, and the final average rank

library(dplyr)
library(tidyr)
library(funkyheatmap)
library(ggplot2)


## settings ----

dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_1k1k",
  "PBMC_Perez2022",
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
covariance_method_include = setdiff(method_include, "CIBERSORTx")

# NULL orders methods by average_rank; supply a permutation of method_include for a fixed order.
method_order = NULL

base_config = "config01"
sample_filter_config = "config01"
fraction_config = c(
  "config07" = "cor_fraction_inferred",
  "config09" = "cor_fraction_truth"
)
generation_config = c(
  "config01" = "cor_generation_linear",
  "config02" = "cor_generation_sumcount"
)

default_top_n_group = "top_1000"
gene_group_include = c("all_genes", "top_1000", "top_100")
top_n_for_specificity = 1000L

csdeg_dataset = "PBMC_Perez2022"
csdeg_family = "Two-stage"
csdeg_cell_types = c("B_cell", "Myeloid", "NK", "T_cell")
csdeg_metrics = c("effect_size_spearman", "FDR", "FNR")

scitd_dataset_include = c("PBMC_Perez2022", "ROSMAP_AD430_Mathys2023")

# Scale partially available correlation/specificity property ranks to the selected-method range.
rescale_partial_property_ranks = TRUE

# Order the 15 gene-expression correlation columns.
correlation_properties = c(
  "cor_gene_all",
  "cor_gene_top1000",
  "cor_gene_top100",
  "cor_abundance_high",
  "cor_abundance_medium",
  "cor_abundance_low",
  "cor_tissue_blood",
  "cor_tissue_brain",
  "cor_tissue_tumor",
  "cor_sample_all",
  "cor_sample_filtered",
  "cor_fraction_inferred",
  "cor_fraction_truth",
  "cor_generation_linear",
  "cor_generation_sumcount"
)

specificity_properties = c("covariance_specificity_score", "expr_specificity_score")

rank_digits = 1L
uninterpretable_percent_digits = 1L
runtime_digits = 1L

method_column_width = 4.5
task_dot_width = 1.05
usability_box_width = 1.20

correlation_limits = c(0, 1)
covariance_limits = c(0, 1)
expression_limits = c(0, 1)

figure_width = 27
figure_height = 8
export_figure = TRUE

## paths and inputs ----

# Run from the repository root or this figure directory.
repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)
source_data_dir = file.path(repo_root, "visualization", "Source_data")

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig9_overall_method_performance_funky_heatmap"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

source_repository_module("config_helpers.R", repo_root = repo_root)
source_repository_module("performance_summary_helpers.R", repo_root = repo_root)

spearman_summary_list = readRDS(file.path(
  repo_root, "benchmark_summary", "ctse_spearman_cor_summary",
  "spearman_by_top_genes_summary_list.RDS"
))
sample_filter_summary_list = readRDS(file.path(
  repo_root, "benchmark_summary", "sample_filter_effect_summary",
  "all_vs_highFrac_samples_summary_list.RDS"
))

covariance_summary_list = readRDS(file.path(
  repo_root, "benchmark_summary", "covariance_specificity_summary",
  paste0(base_config, "_median_abs_celltype_pairwise_cor.RDS")
))
ordering_score_summary_list = readRDS(file.path(
  repo_root, "benchmark_summary", "sample_mean_comparision_summary",
  "truth_weighted_ordering_score_summary_list.RDS"
))
csdeg_input = read_repository_table(file.path(source_data_dir, "fig6b_source_data.txt"))
scitd_input = read_repository_table(file.path(source_data_dir, "fig7f_source_data.txt"))
constant_gene_summary = readRDS(file.path(
  repo_root, "benchmark_summary", "method_coverage_summary",
  "constant_gene_summary.RDS"
))
runtime_summary = readRDS(file.path(
  repo_root, "benchmark_summary", "runtime_summary", "runtime_summary.RDS"
))

dataset_info = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "benchmark_dataset_info.txt"))
eval_configs = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "eval_configs.txt"))


## shared preparation ----

finite_mean = function(x) {
  x = x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  mean(x)
}

rank_property = function(values) {
  finite = is.finite(values)
  output = rep(NA_real_, length(values))
  output[finite] = rank(-values[finite], ties.method = "average")

  n_available = sum(finite)
  if (rescale_partial_property_ranks && n_available > 1L && n_available < length(method_include)) {
    output[finite] = 1 + (output[finite] - 1) * (length(method_include) - 1) / (n_available - 1)
  }
  output
}

dataset_annotation = dataset_info %>%
  filter(dataset %in% dataset_include) %>%
  group_by(dataset, cell_type) %>%
  summarize(
    ct_abundance = first(ct_abundance),
    tissue = first(tissue),
    .groups = "drop"
  ) %>%
  mutate(
    abundance_group = case_when(
      ct_abundance > 0.25 ~ "high_abundance",
      ct_abundance > 0.10 ~ "medium_abundance",
      TRUE ~ "low_abundance"
    )
  )

spearman_source = bind_rows(
  spearman_summary_list[intersect(dataset_include, names(spearman_summary_list))],
  .id = "dataset"
) %>%
  inner_join(
    eval_configs %>% select(config_id, expected_truth_type),
    by = "config_id"
  ) %>%
  filter(
    method %in% method_include,
    truth_type == expected_truth_type
  ) %>%
  mutate(
    source_summary = "spearman_by_top_genes"
  )

base_correlation_source = spearman_source %>%
  filter(config_id == base_config)

base_top_n_source = base_correlation_source %>%
  filter(group == default_top_n_group) %>%
  inner_join(dataset_annotation, by = c("dataset", "cell_type"))


## cell-type mean correlations for each property ----

# Gene groups: ordinary config01 means, without matching genes across methods.
gene_group_source = base_correlation_source %>%
  filter(group %in% gene_group_include) %>%
  mutate(
    property = recode(
      group,
      "all_genes" = "cor_gene_all",
      "top_1000" = "cor_gene_top1000",
      "top_100" = "cor_gene_top100"
    )
  )

# Abundance and tissue affect which cell types/datasets enter a mean, not its gene group.
abundance_source = base_top_n_source %>%
  mutate(
    property = recode(
      abundance_group,
      "high_abundance" = "cor_abundance_high",
      "medium_abundance" = "cor_abundance_medium",
      "low_abundance" = "cor_abundance_low"
    )
  )

tissue_source = base_top_n_source %>%
  mutate(
    property = recode(
      tissue,
      "Blood" = "cor_tissue_blood",
      "Brain" = "cor_tissue_brain",
      "Tumor" = "cor_tissue_tumor"
    )
  )

# Keep the gene-used and sample counts specific to each sample condition.
# Both conditions use filtered-truth-evaluable genes present in both correlation tables.
sample_filter_source = bind_rows(
  sample_filter_summary_list[intersect(dataset_include, names(sample_filter_summary_list))],
  .id = "dataset"
) %>%
  filter(
    config == sample_filter_config,
    group == default_top_n_group,
    method %in% method_include
  )

sample_source = bind_rows(
  sample_filter_source %>%
    transmute(
      dataset, method, cell_type, config_id = config, group,
      property = "cor_sample_all",
      avg_cor = avg_cor_all_samples,
      n_genes_evaluable,
      n_genes_used_for_avg_cor = n_genes_used_for_avg_cor_all_samples,
      n_eval_samples = n_eval_samples_all
    ),
  sample_filter_source %>%
    transmute(
      dataset, method, cell_type, config_id = config, group,
      property = "cor_sample_filtered",
      avg_cor = avg_cor_filtered_samples,
      n_genes_evaluable,
      n_genes_used_for_avg_cor = n_genes_used_for_avg_cor_filtered_samples,
      n_eval_samples = n_eval_samples_filtered
    )
) %>%
  mutate(
    source_summary = "all_vs_highFrac_samples"
  )

# Preserve separate availability in config07 and config09; do not pair their observations.
fraction_source = spearman_source %>%
  filter(
    config_id %in% names(fraction_config),
    group == default_top_n_group
  ) %>%
  mutate(property = unname(fraction_config[config_id]))

# config01 repeats cor_gene_top1000; config02 uses sumcount_cpm truth.
generation_source = spearman_source %>%
  filter(
    config_id %in% names(generation_config),
    group == default_top_n_group
  ) %>%
  mutate(property = unname(generation_config[config_id]))

plot_source = bind_rows(
  gene_group_source,
  abundance_source,
  tissue_source,
  sample_source,
  fraction_source,
  generation_source
) %>%
  select(
    property, dataset, method, cell_type, config_id, group,
    source_summary,
    avg_cor, n_genes_evaluable, n_genes_used_for_avg_cor, n_eval_samples
  ) %>%
  left_join(dataset_annotation, by = c("dataset", "cell_type")) %>%
  mutate(
    method = factor(method, levels = method_include),
    property = factor(property, levels = correlation_properties),
    dataset = factor(dataset, levels = dataset_include)
  ) %>%
  arrange(method, property, dataset, cell_type)

rm(gene_group_source, abundance_source, tissue_source,
   sample_source, fraction_source, generation_source)


## dataset means and final heatmap values ----

# Each finite cell-type mean has equal weight within its dataset.
correlation_dataset_scores = plot_source %>%
  group_by(method, dataset, property) %>%
  summarize(
    dataset_score = finite_mean(avg_cor),
    n_cell_types = sum(is.finite(avg_cor)),
    .groups = "drop"
  ) %>%
  arrange(method, property, dataset)

# Each finite dataset mean has equal weight in its heatmap value.
# Availability is evaluated separately for each method/property.
correlation_summary_long = correlation_dataset_scores %>%
  group_by(method, property) %>%
  summarize(
    value = finite_mean(dataset_score),
    n_datasets = sum(is.finite(dataset_score)),
    n_cell_types = sum(n_cell_types[is.finite(dataset_score)]),
    .groups = "drop"
  ) %>%
  complete(
    method = method_include,
    property = correlation_properties,
    fill = list(n_datasets = 0L, n_cell_types = 0L)
  ) %>%
  mutate(
    method = factor(method, levels = method_include),
    property = factor(property, levels = correlation_properties)
  ) %>%
  arrange(method, property)

## specificity marker genes ----

base_config_row = read_deconv_config(base_config, repo_root = repo_root)

# Keep raw cell-type names for the marker lists shared by both specificity scores.
top_marker_rows = lapply(dataset_include, function(dataset_name) {
  cell_types_raw = dataset_info %>%
    filter(dataset == dataset_name) %>%
    pull(cell_type_raw) %>%
    unique()

  top_gene_groups = build_top_gene_groups_by_cell_type(
    dataset = dataset_name,
    config_row = base_config_row,
    cell_types_raw = cell_types_raw,
    top_n_values = top_n_for_specificity,
    repo_root = repo_root
  )

  bind_rows(lapply(names(top_gene_groups), function(cell_type_name) {
    marker_genes = top_gene_groups[[cell_type_name]][[
      paste0("top_", top_n_for_specificity)
    ]]
    if (length(marker_genes) == 0L) return(NULL)

    data.frame(
      dataset = rep(dataset_name, length(marker_genes)),
      focal_cell_type = rep(cell_type_name, length(marker_genes)),
      gene = marker_genes,
      stringsAsFactors = FALSE
    )
  }))
})

top_marker_table = bind_rows(top_marker_rows)
rm(top_marker_rows)


## covariance gene scores ----

# Select markers before reshaping each method's median and its corresponding partner count.
covariance_scores = bind_rows(
  covariance_summary_list[intersect(dataset_include, names(covariance_summary_list))],
  .id = "dataset"
) %>%
  inner_join(
    top_marker_table,
    by = c("dataset", "focal_cell_type", "gene")
  ) %>%
  rename_with(
    ~ paste0(.x, "_median_abs_cor"),
    all_of(covariance_method_include)
  ) %>%
  pivot_longer(
    cols = all_of(c(
      paste0(covariance_method_include, "_median_abs_cor"),
      paste0(covariance_method_include, "_n_partner_cell_types")
    )),
    names_to = c("method", ".value"),
    names_pattern = "^(.*)_(median_abs_cor|n_partner_cell_types)$"
  ) %>%
  rename(method_median_abs_cor = median_abs_cor) %>%
  mutate(
    truth_raw_specificity = 1 - truth_median_abs_cor,
    method_raw_specificity = 1 - method_median_abs_cor,
    relative_covariance_specificity = case_when(
      !is.finite(truth_median_abs_cor) | !is.finite(method_median_abs_cor) ~ NA_real_,
      truth_raw_specificity == 0 ~ 1,
      TRUE ~ pmin(1, pmax(0, method_raw_specificity / truth_raw_specificity))
    )
  ) %>%
  select(
    dataset, method, gene, focal_cell_type,
    truth_median_abs_cor, method_median_abs_cor, n_partner_cell_types,
    in_indep_ref, truth_raw_specificity, method_raw_specificity,
    relative_covariance_specificity
  )


## covariance cell-type means and dataset means ----

# n_genes_used records finite top-marker scores; it can be smaller than 1000.
# covariance_scores retains gene-level medians, partner counts, and relative scores for inspection.
covariance_cell_type_scores = covariance_scores %>%
  group_by(dataset, method, focal_cell_type) %>%
  summarize(
    mean_covariance_specificity = finite_mean(relative_covariance_specificity),
    n_genes_used = sum(is.finite(relative_covariance_specificity)),
    .groups = "drop"
  ) %>%
  left_join(
    dataset_info %>% distinct(dataset, cell_type_raw, cell_type),
    by = c("dataset", "focal_cell_type" = "cell_type_raw")
  ) %>%
  select(dataset, method, cell_type, mean_covariance_specificity, n_genes_used) %>%
  mutate(
    method = factor(method, levels = method_include),
    dataset = factor(dataset, levels = dataset_include)
  ) %>%
  arrange(method, dataset, cell_type)

covariance_dataset_scores = covariance_cell_type_scores %>%
  group_by(method, dataset) %>%
  summarize(
    dataset_score = finite_mean(mean_covariance_specificity),
    n_cell_types = sum(is.finite(mean_covariance_specificity)),
    .groups = "drop"
  ) %>%
  arrange(method, dataset)

covariance_method_summary = covariance_dataset_scores %>%
  group_by(method) %>%
  summarize(
    covariance_specificity_score = finite_mean(dataset_score),
    n_datasets = sum(is.finite(dataset_score)),
    n_cell_types = sum(n_cell_types[is.finite(dataset_score)]),
    .groups = "drop"
  )


## expression-specificity gene scores ----

# Gene row names identify the stored ordering scores; reference membership remains annotation only.
# Joining on dataset and gene retains a score in every cell-type marker list containing that gene.
expression_scores = bind_rows(
  lapply(
    ordering_score_summary_list[intersect(dataset_include, names(ordering_score_summary_list))],
    function(score_table) {
      score_table$gene = rownames(score_table)
      score_table
    }
  ),
  .id = "dataset"
) %>%
  inner_join(top_marker_table, by = c("dataset", "gene")) %>%
  pivot_longer(
    cols = all_of(method_include),
    names_to = "method",
    values_to = "ordering_score"
  ) %>%
  select(dataset, method, gene, focal_cell_type, ordering_score, in_indep_ref)


## expression-specificity cell-type means and dataset means ----

# The cell type identifies the marker set; the underlying score is one value per gene and method.
# All finite scores count toward n_genes_used, including zero and negative values.
expression_cell_type_scores = expression_scores %>%
  group_by(dataset, method, focal_cell_type) %>%
  summarize(
    mean_expression_specificity = finite_mean(ordering_score),
    n_genes_used = sum(is.finite(ordering_score)),
    .groups = "drop"
  ) %>%
  left_join(
    dataset_info %>% distinct(dataset, cell_type_raw, cell_type),
    by = c("dataset", "focal_cell_type" = "cell_type_raw")
  ) %>%
  select(dataset, method, cell_type, mean_expression_specificity, n_genes_used) %>%
  mutate(
    method = factor(method, levels = method_include),
    dataset = factor(dataset, levels = dataset_include)
  ) %>%
  arrange(method, dataset, cell_type)

expression_dataset_scores = expression_cell_type_scores %>%
  group_by(method, dataset) %>%
  summarize(
    dataset_score = finite_mean(mean_expression_specificity),
    n_cell_types = sum(is.finite(mean_expression_specificity)),
    .groups = "drop"
  ) %>%
  arrange(method, dataset)

expression_method_summary = expression_dataset_scores %>%
  group_by(method) %>%
  summarize(
    expr_specificity_score = finite_mean(dataset_score),
    n_datasets = sum(is.finite(dataset_score)),
    n_cell_types = sum(n_cell_types[is.finite(dataset_score)]),
    .groups = "drop"
  )


## combined specificity source data ----

specificity_source = bind_rows(
  covariance_cell_type_scores %>%
    transmute(
      dataset,
      method,
      cell_type,
      specificity_category = "covariance",
      mean_specificity_score = mean_covariance_specificity,
      n_genes_used
    ),
  expression_cell_type_scores %>%
    transmute(
      dataset,
      method,
      cell_type,
      specificity_category = "expression",
      mean_specificity_score = mean_expression_specificity,
      n_genes_used
    )
) %>%
  mutate(specificity_category = factor(specificity_category, levels = c("covariance", "expression"))) %>%
  arrange(specificity_category, method, dataset, cell_type)


## csDEG-call metric ranks ----

csdeg_metric_columns = unlist(lapply(csdeg_metrics, function(metric) {
  paste(metric, csdeg_cell_types, sep = "__")
}), use.names = FALSE)

# Only per-cell-type performance values enter the ranks; keep missing terms in the source data.
csdeg_source = csdeg_input %>%
  filter(
    compared_family == csdeg_family,
    compared_method %in% method_include
  ) %>%
  select(method = compared_method, all_of(csdeg_metric_columns)) %>%
  pivot_longer(
    cols = all_of(csdeg_metric_columns),
    names_to = c("metric", "cell_type"),
    names_sep = "__",
    values_to = "value"
  ) %>%
  mutate(dataset = csdeg_dataset) %>%
  group_by(dataset, cell_type, metric) %>%
  mutate(
    rank = rank(
      if_else(metric == "effect_size_spearman", -value, value),
      ties.method = "average",
      na.last = "keep"
    )
  ) %>%
  ungroup() %>%
  select(dataset, method, cell_type, metric, value, rank) %>%
  mutate(
    method = factor(method, levels = method_include),
    cell_type = factor(cell_type, levels = csdeg_cell_types),
    metric = factor(metric, levels = csdeg_metrics)
  ) %>%
  arrange(method, cell_type, metric)

# Each available metric/cell-type rank contributes equally to the method's arithmetic mean.
csdeg_method_summary = csdeg_source %>%
  group_by(method) %>%
  summarize(
    csDEG_calls_rank = if (any(is.finite(rank))) {
      mean(rank, na.rm = TRUE)
    } else {
      NA_real_
    },
    n_rank_metrics = sum(is.finite(rank)),
    .groups = "drop"
  ) %>%
  arrange(method)


## scITD sample-score ranks ----

# Rank each method's pooled median; loading-matrix agreement does not enter this category.
scitd_source = scitd_input %>%
  filter(
    dataset %in% scitd_dataset_include,
    method %in% method_include,
    score_type == "Sample-score agreement"
  ) %>%
  group_by(method) %>%
  summarize(
    value = if (any(is.finite(score))) {
      median(score[is.finite(score)])
    } else {
      NA_real_
    },
    n_observations = sum(is.finite(score)),
    n_datasets = n_distinct(dataset[is.finite(score)]),
    .groups = "drop"
  ) %>%
  complete(
    method = method_include,
    fill = list(n_observations = 0L, n_datasets = 0L)
  ) %>%
  mutate(
    category = "scITD",
    method = factor(method, levels = method_include),
    dataset = NA_character_,
    cell_type = NA_character_,
    metric = "median_sample_score_pearson",
    rank = rank(-value, ties.method = "average", na.last = "keep")
  ) %>%
  select(category, method, dataset, cell_type, metric, value, rank, n_observations, n_datasets) %>%
  arrange(method)


## downstream-task rank source data ----

downstream_rank_source = bind_rows(
  csdeg_source %>%
    transmute(
      method,
      metric = paste(metric, cell_type, sep = "_"),
      value,
      rank,
      category = "csDEGcalls_sub"
    ),
  csdeg_method_summary %>%
    transmute(
      method,
      metric = "avg_rank_of_csDEGcalls_sub",
      value = csDEG_calls_rank,
      rank = csDEG_calls_rank,
      category = "csDEGcalls"
    ),
  scitd_source %>% select(method, metric, value, rank, category)
) %>%
  mutate(category = factor(category, levels = c("csDEGcalls_sub", "csDEGcalls", "scITD"))) %>%
  arrange(method, category)


## uninterpretable-gene rates ----

# This summary is generated for config01 and already uses standard cell-type display names.
uninterpretable_source = constant_gene_summary %>%
  filter(
    dataset %in% dataset_include,
    method %in% method_include,
    evaluation_scope == "all_samples"
  ) %>%
  transmute(
    dataset,
    method,
    cell_type,
    n_genes_evaluable,
    n_genes_constant,
    uninterpretable_gene_rate = if_else(
      n_genes_evaluable > 0,
      n_genes_constant / n_genes_evaluable,
      NA_real_
    )
  ) %>%
  mutate(
    method = factor(method, levels = method_include),
    dataset = factor(dataset, levels = dataset_include)
  ) %>%
  arrange(method, dataset, cell_type)

uninterpretable_dataset_summary = uninterpretable_source %>%
  group_by(method, dataset) %>%
  summarize(
    dataset_rate = finite_mean(uninterpretable_gene_rate),
    n_cell_types = sum(is.finite(uninterpretable_gene_rate)),
    .groups = "drop"
  ) %>%
  arrange(method, dataset)

uninterpretable_method_summary = uninterpretable_dataset_summary %>%
  group_by(method) %>%
  summarize(
    uninterpretable_gene_rate = finite_mean(dataset_rate),
    n_datasets = sum(is.finite(dataset_rate)),
    n_cell_types = sum(n_cell_types[is.finite(dataset_rate)]),
    .groups = "drop"
  )


## mean runtime across datasets ----

runtime_source = runtime_summary %>%
  filter(
    dataset %in% dataset_include,
    method %in% method_include,
    config_id == base_config
  ) %>%
  mutate(
    method = factor(method, levels = method_include),
    dataset = factor(dataset, levels = dataset_include)
  ) %>%
  arrange(method, dataset)

runtime_method_summary = runtime_source %>%
  group_by(method) %>%
  summarize(
    avg_runtime_min = finite_mean(runtime_min),
    n_datasets = sum(is.finite(runtime_min)),
    .groups = "drop"
  )


## combined heatmap values ----

heatmap_df = correlation_summary_long %>%
  select(method, property, value) %>%
  pivot_wider(names_from = property, values_from = value) %>%
  select(method, all_of(correlation_properties)) %>%
  left_join(
    covariance_method_summary %>% select(method, covariance_specificity_score),
    by = "method"
  ) %>%
  left_join(
    expression_method_summary %>% select(method, expr_specificity_score),
    by = "method"
  ) %>%
  left_join(
    csdeg_method_summary %>% select(method, csDEG_calls_rank),
    by = "method"
  ) %>%
  left_join(
    scitd_source %>% select(method, scITD_rank = rank),
    by = "method"
  ) %>%
  left_join(
    uninterpretable_method_summary %>% select(method, uninterpretable_gene_rate),
    by = "method"
  ) %>%
  left_join(
    runtime_method_summary %>% select(method, avg_runtime_min),
    by = "method"
  )


## performance-property ranks ----

property_rank_source = heatmap_df %>%
  select(method, all_of(c(correlation_properties, specificity_properties))) %>%
  pivot_longer(
    cols = -method,
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    category = if_else(metric %in% correlation_properties, "gene_expression_sub", "specificity_sub")
  ) %>%
  group_by(metric) %>%
  mutate(rank = rank_property(value)) %>%
  ungroup() %>%
  select(method, metric, value, rank, category)


## category means and final average rank ----

# Each category contributes one mean rank per method, regardless of its number of component metrics.
category_rank_source = bind_rows(
  property_rank_source %>%
    mutate(category = sub("_sub$", "", category)),
  downstream_rank_source %>%
    filter(category %in% c("csDEGcalls", "scITD")) %>%
    mutate(category = "downstream_tasks")
) %>%
  group_by(method, category) %>%
  summarize(value = finite_mean(rank), .groups = "drop") %>%
  mutate(
    metric = case_when(
      category == "gene_expression" ~ "avg_rank_of_gene_expression_sub",
      category == "specificity" ~ "avg_rank_of_specificity_sub",
      category == "downstream_tasks" ~ "avg_rank_of_csDEGcalls_and_scITD"
    ),
    rank = value
  ) %>%
  select(method, metric, value, rank, category)

# All three category means must be defined for the final average.
overall_rank_source = category_rank_source %>%
  group_by(method) %>%
  summarize(value = mean(rank), .groups = "drop") %>%
  transmute(method, metric = "average_rank", value, rank = value, category = "overall")

heatmap_df = heatmap_df %>%
  left_join(
    overall_rank_source %>% select(method, average_rank = rank),
    by = "method"
  )


## combined rank source data ----

rank_source = bind_rows(
  property_rank_source,
  downstream_rank_source,
  category_rank_source,
  overall_rank_source
) %>%
  mutate(
    category = factor(category, levels = c(
      "gene_expression_sub", "gene_expression",
      "specificity_sub", "specificity",
      "csDEGcalls_sub", "csDEGcalls", "scITD",
      "downstream_tasks", "overall"
    ))
  ) %>%
  arrange(method, category)


## plotting data ----

if (is.null(method_order)) {
  method_order = heatmap_df %>%
    arrange(!is.finite(average_rank), average_rank, match(method, method_include)) %>%
    pull(method) %>%
    as.character()
} else if (anyDuplicated(method_order) || !setequal(method_order, method_include)) {
  stop("method_order must be NULL or a permutation of method_include")
}

plot_df = heatmap_df %>%
  mutate(method = factor(method, levels = method_order)) %>%
  arrange(method)

metric_spec = data.frame(
  id = c(correlation_properties, specificity_properties),
  group = c(
    rep("gene_group", 3),
    rep("abundance", 3),
    rep("tissue", 3),
    rep("sample", 2),
    rep("fraction", 2),
    rep("generation", 2),
    rep("specificity", 2)
  ),
  name = c(
    "All genes", "Top 1,000*", "Top 100",
    "High (>25%)", "Medium (>10-25%)", "Low (<=10%)",
    "Blood", "Brain", "Tumor",
    "All samples", "Filtered samples",
    "Inferred", "Truth",
    "Linear mixture", "Sum of counts",
    "Covariance", "Expression"
  ),
  palette = c(
    rep("gene_group", 3),
    rep("abundance", 3),
    rep("tissue", 3),
    rep("sample", 2),
    rep("fraction", 2),
    rep("generation", 2),
    "covariance", "expression"
  ),
  stringsAsFactors = FALSE
)

funky_data = data.frame(
  id = as.character(plot_df$method),
  method = as.character(plot_df$method),
  plot_df[, setdiff(names(plot_df), "method"), drop = FALSE],
  check.names = FALSE,
  stringsAsFactors = FALSE
)

for (metric_id in metric_spec$id) {
  visual_id = paste0(metric_id, "__visual")
  metric_limits = if (metric_id == "expr_specificity_score") {
    expression_limits
  } else if (metric_id == "covariance_specificity_score") {
    covariance_limits
  } else {
    correlation_limits
  }
  funky_data[[visual_id]] = (
    pmin(metric_limits[[2]], pmax(metric_limits[[1]], funky_data[[metric_id]])) - metric_limits[[1]]
  ) / diff(metric_limits)
}
rm(metric_id, visual_id, metric_limits)

rank_to_performance = function(x) {
  pmin(1, pmax(0, 1 - (x - 1) / (length(method_include) - 1)))
}

rescale_finite_to_unit = function(x) {
  output = rep(NA_real_, length(x))
  finite = is.finite(x)
  if (any(finite)) {
    value_range = range(x[finite])
    output[finite] = if (diff(value_range) == 0) {
      0.5
    } else {
      (x[finite] - value_range[[1]]) / diff(value_range)
    }
  }
  output
}

funky_data$csdeg_rank_performance = rank_to_performance(funky_data$csDEG_calls_rank)
funky_data$scitd_rank_performance = rank_to_performance(funky_data$scITD_rank)
funky_data$uninterpretable_gene_badness = rescale_finite_to_unit(
  log1p(100 * funky_data$uninterpretable_gene_rate)
)
funky_data$uninterpretable_gene_label = ifelse(
  is.finite(funky_data$uninterpretable_gene_rate),
  paste0(formatC(100 * funky_data$uninterpretable_gene_rate, format = "f", digits = uninterpretable_percent_digits), "%"),
  ""
)
funky_data$runtime_badness = rescale_finite_to_unit(log10(funky_data$avg_runtime_min))
funky_data$runtime_label = ifelse(
  is.finite(funky_data$avg_runtime_min),
  formatC(funky_data$avg_runtime_min, format = "f", digits = runtime_digits),
  ""
)
funky_data$average_rank_label = ifelse(
  is.finite(funky_data$average_rank),
  formatC(funky_data$average_rank, format = "f", digits = rank_digits),
  ""
)


## column annotations and palettes ----

metric_column_info = metric_spec %>%
  transmute(
    id,
    id_color = paste0(id, "__visual"),
    id_size = paste0(id, "__visual"),
    group,
    name,
    geom = "funkyrect",
    palette
  )
metric_column_info$options = rep(list(list(width = 1.05, legend = FALSE)), nrow(metric_column_info))

task_column_info = data.frame(
  id = c("csDEG_calls_rank", "scITD_rank"),
  id_color = c("csdeg_rank_performance", "scitd_rank_performance"),
  id_size = c("csdeg_rank_performance", "scitd_rank_performance"),
  group = "downstream",
  name = c("csDEG calls", "Patient stratification"),
  geom = "funkyrect",
  palette = "task_rank",
  stringsAsFactors = FALSE
)
task_column_info$options = rep(list(list(width = task_dot_width, legend = FALSE)), nrow(task_column_info))

make_rect_label_rows = function(value_id, label_id, name) {
  rows = data.frame(
    id = c(value_id, label_id),
    id_color = NA_character_,
    id_size = NA_character_,
    group = "usability",
    name = c(name, ""),
    geom = c("rect", "text"),
    palette = c("worse", NA_character_),
    stringsAsFactors = FALSE
  )
  rows$options = list(
    list(width = usability_box_width, legend = FALSE),
    list(width = usability_box_width, overlay = TRUE, hjust = 0.5, size = 2.4, legend = FALSE)
  )
  rows
}

method_column_info = data.frame(
  id = "method",
  id_color = NA_character_,
  id_size = NA_character_,
  group = "",
  name = "",
  geom = "text",
  palette = NA_character_,
  stringsAsFactors = FALSE
)
method_column_info$options = list(list(hjust = 0, width = method_column_width, legend = FALSE))

average_rank_column_info = data.frame(
  id = "average_rank_label",
  id_color = NA_character_,
  id_size = NA_character_,
  group = "rank",
  name = "Average rank",
  geom = "text",
  palette = NA_character_,
  stringsAsFactors = FALSE
)
average_rank_column_info$options = list(list(hjust = 0.5, width = 1.7, legend = FALSE))

column_info = bind_rows(
  method_column_info,
  metric_column_info,
  task_column_info,
  make_rect_label_rows("uninterpretable_gene_badness", "uninterpretable_gene_label", "Uninterpretable genes (%)"),
  make_rect_label_rows("runtime_badness", "runtime_label", "Avg runtime (min)"),
  average_rank_column_info
)

column_groups = data.frame(
  group = c("gene_group", "abundance", "tissue", "sample", "fraction", "generation", "specificity", "downstream", "usability", "rank"),
  level1 = c(rep("Gene expression correlation", 6), "Specificity", "Downstream tasks", "Usability", "Rank"),
  level2 = c(
    "By gene group", "By cell-type abundance", "By tissue type", "By sample group",
    "By fraction input", "By data-generation assumption", "", "", "", ""
  ),
  palette = NA_character_,
  stringsAsFactors = FALSE
)

palettes = list(
  gene_group = colorRampPalette(c("#F5F0F6", "#AE8BBC"))(11),
  abundance = colorRampPalette(c("#F5F8FC", "#8EADD8"))(11),
  task_rank = colorRampPalette(c("#F5F8FC", "#8EADD8"))(11),
  tissue = colorRampPalette(c("#FDF3F1", "#E8897D"))(11),
  sample = colorRampPalette(c("#F4F8F2", "#8FB881"))(11),
  fraction = colorRampPalette(c("#FFF9E8", "#E8B44D"))(11),
  generation = colorRampPalette(c("#EFF8F7", "#55AFA8"))(11),
  covariance = colorRampPalette(c("#FFFFFF", "#eb9f5f"))(11),
  expression = colorRampPalette(c("#FFFFFF", "#eb9f5f"))(11),
  worse = colorRampPalette(c("#FFFFFF", "#FFEBEB", "#FF4E4E"))(11)
)

legends = list(
  list(
    palette = "gene_group", geom = "funkyrect", title = "Mean Spearman correlation",
    labels = c("0", "", "", "", "", "0.5", "", "", "", "", "1"),
    size = seq(0, 1, length.out = 11), color = palettes$gene_group
  ),
  list(
    palette = "covariance", geom = "funkyrect", title = "Relative covariance specificity",
    labels = c("0", "", "", "", "", "0.5", "", "", "", "", "1"),
    size = seq(0, 1, length.out = 11), color = palettes$covariance
  ),
  list(
    palette = "expression", geom = "funkyrect", title = "Expression specificity",
    labels = c("0", "", "", "", "", "0.5", "", "", "", "", "1"),
    size = seq(0, 1, length.out = 11), color = palettes$expression
  ),
  list(
    palette = "task_rank", geom = "funkyrect", title = "Downstream-task rank score",
    labels = c("Lower", "", "", "", "", "Higher"),
    size = seq(0, 1, length.out = 6),
    color = palettes$task_rank[round(seq(1, 11, length.out = 6))]
  ),
  list(
    palette = "worse", geom = "rect", title = "Usability (higher is worse)",
    labels = c("Lower", "", "", "", "", "Higher"),
    size = rep(1, 6), color = palettes$worse[round(seq(1, 11, length.out = 6))]
  )
)


## funky heatmap ----

p = funky_heatmap(
  data = funky_data,
  column_info = column_info,
  column_groups = column_groups,
  palettes = palettes,
  legends = legends,
  position_args = position_arguments(
    row_height = 0.72,
    row_space = 0.08,
    col_width = 1,
    col_space = 0.07,
    col_bigspace = 0.45,
    col_annot_offset = 2.5,
    col_annot_angle = 32,
    expand_xmax = 5
  ),
  scale_column = FALSE,
  add_abc = FALSE
)

# Keep high-score glyphs square without changing the column layout, and match the main-panel text sizing.
main_panel = p[[1]]
for (i in seq_along(main_panel$layers)) {
  if (inherits(main_panel$layers[[i]]$geom, "GeomRoundedRect")) {
    main_panel$layers[[i]]$data = main_panel$layers[[i]]$data %>%
      mutate(
        glyph_center_x = (xmin + xmax) / 2,
        glyph_center_y = (ymin + ymax) / 2,
        glyph_side = pmin(xmax - xmin, ymax - ymin),
        xmin = if_else(size_value >= 0.8, glyph_center_x - glyph_side / 2, xmin),
        xmax = if_else(size_value >= 0.8, glyph_center_x + glyph_side / 2, xmax),
        ymin = if_else(size_value >= 0.8, glyph_center_y - glyph_side / 2, ymin),
        ymax = if_else(size_value >= 0.8, glyph_center_y + glyph_side / 2, ymax)
      ) %>%
      select(-glyph_center_x, -glyph_center_y, -glyph_side)
  }
  if (inherits(main_panel$layers[[i]]$geom, "GeomText")) {
    main_panel$layers[[i]]$data$size = main_panel$layers[[i]]$data$size * 1.1
  }
}
p[[1]] = main_panel
rm(main_panel, i)

p = p + patchwork::plot_annotation(
  title = "Overall CTSE benchmark performance",
  caption = paste(
    "Correlation/specificity scores average cell types within datasets, then datasets equally; top 1,000 markers are used unless labeled otherwise (*). Specificity glyphs use 0-1, with negative scores displayed as zero.",
    "Downstream glyphs grow and darken for better ranks. Average rank weights gene expression, specificity, and downstream tasks equally; lower is better.",
    "Uninterpretable genes are constant predictions among all-sample truth-evaluable exported genes. Usability colors are log-scaled across methods; labels show percentages or mean minutes.",
    "EPICunmix runtime includes bMIND. Methods use the available selected non-refined datasets; unavailable results are blank.",
    sep = "\n"
  )
)


## export source data ----

# One row per selected property/dataset/method/cell type, including gene-used counts.
# The source may repeat a cell-type mean across properties because several columns use the same config/group.
write.table(
  plot_source,
  file.path(source_data_dir, "fig9_gene_cor_source_data.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)

# One row per dataset/method/cell type/specificity category, including the mean score and finite gene count.
write.table(
  specificity_source,
  file.path(source_data_dir, "fig9_specificity_source_data.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)

# Metric values, component ranks, category means, and the final average rank; missing components are retained.
write.table(
  rank_source,
  file.path(source_data_dir, "fig9_rank_source_data.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)

# One row per dataset/method/cell type, including the all-sample constant-gene numerator and evaluable-gene denominator.
write.table(
  uninterpretable_source,
  file.path(source_data_dir, "fig9_uninterpretable_gene_source_data.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)

# One row per selected dataset/method, retaining missing runtimes and the saved config identifier.
write.table(
  runtime_source,
  file.path(source_data_dir, "fig9_runtime_source_data.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)

# Performance and usability values, with the final average of the three performance-category means.
write.table(
  heatmap_df,
  file.path(source_data_dir, "fig9_heatmap_values.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)


## export figure ----

if (export_figure) {
  ggsave(
    filename = file.path(output_dir, "fig9.pdf"),
    plot = p,
    width = figure_width,
    height = figure_height,
    units = "in",
    limitsize = FALSE
  )
}

