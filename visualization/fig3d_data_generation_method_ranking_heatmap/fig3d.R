# CTSE method ranks under two data-generation settings by cell type abundance group

# config01: wcpm evaluated against meancpm truth
# config02: sumcount normalized to CPM evaluated against sumcount_cpm truth
# performance uses average finite gene-level Spearman correlations over the top 1,000 indep ref derived marker genes per cell type, after overlap and truth-side eligibility filtering
# abundance groups use mean truth cell fractions: high >25%, medium >10–25%, low <=10%
# for each method or baseline, only dataset-cell_type pairs with finite averages in both configurations are retained
# available methods and bulk baselines are ranked together by decreasing correlation within each dataset, cell type, and configuration
# cell-type ranks are averaged within each dataset and abundance group, then datasets are averaged equally within each tissue
# heatmap numbers and colors show the ranks of these tissue averages, with lower average ranks receiving better final ranks
# rank 1 indicates the best performance; ties receive the minimum shared rank

library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(grid)


## settings ----

dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023"
)

top_n_group_include = "top_1000"

# Levels follow the benchmark-wide abundance convention
abundance_group_levels = c(
  "high_abundance",
  "medium_abundance",
  "low_abundance"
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

config_include = c("config01", "config02")
metric_col = "avg_cor"


# Baselines use metric_col and are ranked together with the CTSE methods
# Map display labels to baseline method names; use character(0) to omit them
baseline_include = c(
  "bulk" = "bulk",
  "bulk_regressed" = "bulk_InstaPrismFrac_regressed"
)

condition_labels = c(
  "config01" = "wcpm",
  "config02" = "sumcount"
)

condition_colors = c(
  "wcpm" = "#E1D4E6",
  "sumcount" = "#F8B9C2"
)

tissue_levels = c("Blood", "Brain", "Tumor")

abundance_labels = c(
  "high_abundance" = "High abundance (>25%)",
  "medium_abundance" = "Medium abundance (>10-25%)",
  "low_abundance" = "Low abundance (<=10%)"
)

# Order columns by the median dataset correlation for ordering_config
# In mixed mode, baselines take their performance-ranked positions among the CTSE methods
ordering_config = "config02"
baseline_order_mode = "mixed"

# Colors encode the final tissue-level ranks
rank_palette = c("#fdf3f1", "#f4a52e", "#CB5E99")

figure_width = 24
figure_height = 5.5
column_gap_mm = 6

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig3d_data_generation_method_ranking_heatmap"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

export_figure = TRUE


## paths and inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

summary_list = readRDS(file.path(
  repo_root,
  "benchmark_summary",
  "ctse_spearman_cor_summary",
  "spearman_by_top_genes_summary_list.RDS"
))

summary_df = bind_rows(summary_list[dataset_include], .id = "dataset")

eval_configs = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "eval_configs.txt"))

dataset_info = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "benchmark_dataset_info.txt"))


## select matched config01/config02 top-1000 results ----

config_keep = eval_configs %>%
  filter(config_id %in% config_include) %>%
  select(config_id, expected_truth_type)

# Abundance groups use the mean testing-sample cell fraction
# Low <=10%, medium >10% to 25%, high >25%
dataset_annotation = dataset_info %>%
  filter(dataset %in% dataset_include, tissue %in% tissue_levels) %>%
  select(dataset, cell_type, tissue, ct_abundance) %>%
  distinct() %>%
  mutate(
    abundance_group = case_when(
      ct_abundance > 0.25 ~ "high_abundance",
      ct_abundance > 0.10 ~ "medium_abundance",
      TRUE ~ "low_abundance"
    )
  )

selected_summary = summary_df %>%
  inner_join(config_keep, by = "config_id") %>%
  filter(
    truth_type == expected_truth_type,
    group == top_n_group_include
  ) %>%
  inner_join(dataset_annotation, by = c("dataset", "cell_type"))

plot_source = selected_summary %>%
  filter(method %in% method_include)

# Default avg_cor uses finite gene-level Spearman correlations in the selected top-N group
# These configurations use independent-reference limma rankings
# Gene overlap, truth evaluability, and undefined method correlations can change the genes averaged
method_df = plot_source %>%
  transmute(
    dataset,
    cell_type,
    tissue,
    abundance_group,
    group,
    method,
    config_id,
    spearman_cor = .data[[metric_col]],
    source_type = "CTSE method"
  )

# Baselines use the same limma rankings but their own correlation-table gene sets.
# Match the selected CTSE dataset/cell-type/group/configuration combinations.
baseline_df = method_df[0, ]
if (length(baseline_include) > 0) {
  baseline_df = selected_summary %>%
    filter(method %in% unname(baseline_include)) %>%
    semi_join(
      plot_source,
      by = c("dataset", "cell_type", "group", "config_id")
    ) %>%
    transmute(
      dataset,
      cell_type,
      tissue,
      abundance_group,
      group,
      method = names(baseline_include)[
        match(method, unname(baseline_include))
      ],
      config_id,
      spearman_cor = .data[[metric_col]],
      source_type = "Bulk baseline"
    )
}

rm(selected_summary)

plot_long = bind_rows(method_df, baseline_df) %>%
  filter(is.finite(spearman_cor))

# Retain each method's dataset-cell_type pairs with finite group means in both configurations
paired_keys = plot_long %>%
  distinct(
    dataset,
    cell_type,
    group,
    method,
    source_type,
    config_id
  ) %>%
  count(dataset, cell_type, group, method, source_type) %>%
  filter(n == length(config_include)) %>%
  select(-n)

plot_df = plot_long %>%
  inner_join(
    paired_keys,
    by = c("dataset", "cell_type", "group", "method", "source_type")
  ) %>%
  mutate(
    tissue = factor(tissue, levels = tissue_levels),
    abundance_group = factor(
      abundance_group,
      levels = abundance_group_levels
    ),
    config_id = factor(config_id, levels = config_include)
  )


## rank within each dataset and cell type ----

rank_source = plot_df %>%
  group_by(
    group,
    abundance_group,
    dataset,
    cell_type,
    tissue,
    config_id,
    method
  ) %>%
  summarise(
    spearman_cor = mean(spearman_cor),
    .groups = "drop"
  ) %>%
  mutate(
    bulk_input = condition_labels[as.character(config_id)],
    bulk_input = factor(
      bulk_input,
      levels = unname(condition_labels[config_include])
    )
  )

# Rank the available methods and baselines by decreasing correlation within each dataset, cell type, and configuration
# Rank 1 is best; ties receive the minimum shared rank and leave gaps in the rank sequence
rank_long = rank_source %>%
  group_by(
    group,
    abundance_group,
    dataset,
    cell_type,
    tissue,
    config_id,
    bulk_input
  ) %>%
  mutate(
    cell_type_rank = as.integer(rank(
      -spearman_cor,
      ties.method = "min"
    ))
  ) %>%
  ungroup()


## average cell-type ranks within dataset, then average datasets by tissue ----

# Average cell-type ranks within each dataset and abundance group
dataset_rank = rank_long %>%
  group_by(
    group,
    abundance_group,
    dataset,
    tissue,
    config_id,
    bulk_input,
    method
  ) %>%
  summarise(
    dataset_mean_cell_type_rank = mean(cell_type_rank),
    n_cell_types = n_distinct(cell_type),
    .groups = "drop"
  )

# Average dataset means equally within each tissue and abundance group
# Rank these averages again within each tissue, abundance group, and configuration
# Lower mean ranks receive better final ranks; ties use the minimum shared rank
tissue_rank = dataset_rank %>%
  group_by(
    group,
    abundance_group,
    tissue,
    config_id,
    bulk_input,
    method
  ) %>%
  summarise(
    tissue_mean_dataset_rank = mean(dataset_mean_cell_type_rank),
    n_datasets = n_distinct(dataset),
    n_cell_types = sum(n_cell_types),
    .groups = "drop"
  ) %>%
  group_by(group, abundance_group, tissue, config_id, bulk_input) %>%
  mutate(
    rank = as.integer(rank(
      tissue_mean_dataset_rank,
      ties.method = "min"
    ))
  ) %>%
  ungroup()


## method order ----

# Average cell-type correlations within each dataset
# Order methods by the median dataset correlation for ordering_config, using the mean to break ties
dataset_order_score = plot_df %>%
  group_by(dataset, group, method, source_type, config_id) %>%
  summarise(
    dataset_mean_cor = mean(spearman_cor),
    .groups = "drop"
  )

method_score = dataset_order_score %>%
  group_by(method, source_type, config_id) %>%
  summarise(
    mean_cor = mean(dataset_mean_cor),
    median_cor = median(dataset_mean_cor),
    n_datasets = n_distinct(dataset),
    .groups = "drop"
  )

ordering_score = method_score %>%
  filter(as.character(config_id) == ordering_config) %>%
  arrange(desc(median_cor), desc(mean_cor), method)

ctse_order = ordering_score %>%
  filter(source_type == "CTSE method") %>%
  pull(method)

baseline_order = ordering_score %>%
  filter(source_type == "Bulk baseline") %>%
  pull(method)

method_order = if (baseline_order_mode == "left") {
  c(baseline_order, ctse_order)
} else if (baseline_order_mode == "right") {
  c(ctse_order, baseline_order)
} else if (baseline_order_mode == "mixed") {
  ordering_score$method
} else {
  stop("baseline_order_mode must be 'left', 'right', or 'mixed'")
}


## shared rows and abundance-grouped columns ----

row_meta = expand.grid(
  tissue = tissue_levels,
  config_id = config_include,
  stringsAsFactors = FALSE
) %>%
  arrange(
    match(config_id, config_include),
    match(tissue, tissue_levels)
  ) %>%
  mutate(
    bulk_input = factor(
      condition_labels[config_id],
      levels = unname(condition_labels[config_include])
    ),
    tissue = factor(tissue, levels = tissue_levels),
    row_id = paste(tissue, config_id, sep = "\r"),
    row_label = as.character(tissue)
  )

rownames(row_meta) = row_meta$row_id

column_meta = expand.grid(
  abundance_group = abundance_group_levels,
  method = method_order,
  stringsAsFactors = FALSE
) %>%
  arrange(
    match(abundance_group, abundance_group_levels),
    match(method, method_order)
  ) %>%
  mutate(
    abundance_group = factor(
      abundance_group,
      levels = abundance_group_levels
    ),
    abundance_label = factor(
      abundance_labels[as.character(abundance_group)],
      levels = unname(abundance_labels[abundance_group_levels])
    ),
    method = factor(method, levels = method_order),
    column_id = paste(abundance_group, method, sep = "\r"),
    column_label = as.character(method)
  )

rownames(column_meta) = column_meta$column_id

tissue_rank = tissue_rank %>%
  mutate(
    row_id = paste(tissue, config_id, sep = "\r"),
    column_id = paste(abundance_group, method, sep = "\r")
  )


## heatmap matrices ----

rank_mat = matrix(
  NA_integer_,
  nrow = nrow(row_meta),
  ncol = nrow(column_meta),
  dimnames = list(row_meta$row_id, column_meta$column_id)
)

rank_mat[cbind(
  match(tissue_rank$row_id, rownames(rank_mat)),
  match(tissue_rank$column_id, colnames(rank_mat))
)] = tissue_rank$rank

tissue_mean_rank_mat = matrix(
  NA_real_,
  nrow = nrow(row_meta),
  ncol = nrow(column_meta),
  dimnames = list(row_meta$row_id, column_meta$column_id)
)

tissue_mean_rank_mat[cbind(
  match(tissue_rank$row_id, rownames(tissue_mean_rank_mat)),
  match(tissue_rank$column_id, colnames(tissue_mean_rank_mat))
)] = tissue_rank$tissue_mean_dataset_rank

max_rank = max(rank_mat, na.rm = TRUE)
rank_col_fun = colorRamp2(
  c(1, ceiling(max_rank / 2), max_rank),
  rank_palette
)

left_anno = rowAnnotation(
  bulk_input = row_meta$bulk_input,
  col = list(bulk_input = condition_colors),
  show_annotation_name = FALSE,
  simple_anno_size = unit(3, "mm")
)


## construct heatmap ----

h = Heatmap(
  rank_mat,
  name = "Rank",
  col = rank_col_fun,
  na_col = "#f2f2f2",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  column_split = column_meta$abundance_label,
  column_title = "%s",
  column_title_gp = gpar(fontsize = 12),
  column_gap = unit(column_gap_mm, "mm"),
  row_labels = row_meta$row_label,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 11),
  column_labels = column_meta$column_label,
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = 10),
  left_annotation = left_anno,
  height = unit(4.5, "cm" ),
  width = unit(25, "cm" ),
  heatmap_legend_param = list(
    at = seq_len(max_rank),
    title = "Rank",
    direction = "horizontal",
    title_position = "leftcenter"
  ),
  layer_fun = function(j, i, x, y, width, height, fill) {
    values = rank_mat[cbind(i, j)]
    keep = !is.na(values)
    grid.text(
      values[keep],
      x[keep],
      y[keep],
      gp = gpar(fontsize = 9)
    )
  }
)

rm(
  summary_list, summary_df, eval_configs,
  dataset_info, config_keep, dataset_annotation, plot_source, method_df,
  baseline_df, plot_long, paired_keys, dataset_order_score,
  ctse_order, baseline_order, max_rank, rank_col_fun, left_anno
)


## export figure ----

if (export_figure) {
  pdf(
    file.path(output_dir, "fig3d.pdf"),
    width = figure_width,
    height = figure_height
  )
  draw(
    h,
    heatmap_legend_side = "bottom",
    annotation_legend_side = "bottom",
    merge_legends = TRUE
  )
  dev.off()
}


## export source data ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")

write.table(
  rank_source,
  file = file.path(source_data_dir, "fig3d_source_data.txt"),
  sep = "\t",
  quote = F,
  row.names = FALSE
)
