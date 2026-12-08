# Overview of average gene-level Spearman correlations across tissue-cell_type pairs (config01, meancpm, all_genes)

# Upper bar: mean ± SD of all bulk-baseline gene correlations pooled across datasets within each tissue-cell_type pair
# each gene-dataset pair contributes separately, so datasets with more finite gene correlations contribute more observations
# number of correlations used for each bar:
# Blood: T_cell (38,214), Myeloid (37,933), NK (37,958), B_cell (38,038)
# Brain: Exc (43,983), Oli (43,414), Inh (43,690), Ast (43,039)
# Brain: Opc (42,764), Mic (41,580), Vas (37,579)
# Tumor: Malignant (57,718), T_cell (56,785), Myeloid (56,876)
# Tumor: B_cell (55,557), Fibroblasts (55,444), Endothelial (54,239)

# heatmap numbers: first average all gene correlations within each dataset and cell type, then average the available dataset means within each tissue-cell_type pair
# note: different ctse methods use its own avaialble genes set; since different ctse methods may have different gene coverage, n_genes used to calculate this avg_cor may be different
# gene counts used to calculate this avg_cor can be found in benchmark_summary/ctse_spearman_cor_summary/spearman_by_top_genes_summary_list.RDS
# heatmap colors: first average dataset-level means separately for the method and bulk baseline, then subtract the averaged bulk baseline from the averaged method value

library(dplyr)
library(tidyr)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)
library(grid)


## settings ----

config_include = "config01"
truth_type_include = "meancpm"
gene_group_include = "all_genes"
metric_col = "avg_cor"

# Figure legend for the upper panel
bar_legend = paste(
  "Bars: mean across all evaluable gene-level bulk Spearman correlations",
  "within each tissue-cell-type combination; error bars: mean ± SD."
)

# Include or omit the two-row bulk baseline block below the method heatmap
add_baselines = F

method_include = c(
  "InstaPrism",
  "BLUE",
  "scTAPE",
  "CIBERSORTx",
  "ENIGMAL2",
  "ENIGMAtrace",
  "bMIND",
  "TCA",
  "Unico",
  "EPICunmix"
)

tissue_levels = c("Blood", "Brain", "Tumor")

cell_types_by_tissue = list(
  Blood = c("B_cell", "Myeloid", "NK", "T_cell"),
  Brain = c("Ast", "Exc", "Inh", "Mic", "Oli", "Opc", "Vas"),
  Tumor = c(
    "B_cell", "Endothelial", "Fibroblasts", "Malignant", "Myeloid", "T_cell"
  )
)

# positive-improvement color limit
improvement_limits = c(0, 0.10)

# Put Tumor Malignant first in abundance-based column ordering
malignant_abundance_inflation = 0.1

# Use one physical cell height for method and baseline rows
heatmap_cell_height_cm = 0.52


## paths and inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

summary_rds_path = file.path(
  repo_root,
  "benchmark_summary",
  "ctse_spearman_cor_summary",
  "spearman_by_top_genes_summary_list.RDS"
)

dataset_info_path = file.path(
  repo_root,
  "DALE_Eval",
  "configs",
  "benchmark_dataset_info.txt"
)

eval_config_path = file.path(
  repo_root,
  "DALE_Eval",
  "configs",
  "eval_configs.txt"
)

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig2a_UpSetR_like"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

source_repository_module("performance_summary_helpers.R", repo_root = repo_root)

summary_list = readRDS(summary_rds_path)
summary_df = bind_rows(summary_list, .id = "dataset")

dataset_info = read_repository_table(dataset_info_path)

eval_configs = read_repository_table(eval_config_path)

bar_baseline_id = eval_configs$baseline_bulk_id[
  match(config_include, eval_configs$config_id)
]

if (is.na(bar_baseline_id)) {
  stop("No bulk baseline is configured for ", config_include)
}

bar_baseline_file = paste0(
  "truth-",
  truth_type_include,
  "__",
  bar_baseline_id,
  ".txt"
)

cell_type_keep = bind_rows(lapply(names(cell_types_by_tissue), function(tissue_name) {
  data.frame(
    tissue = tissue_name,
    cell_type = cell_types_by_tissue[[tissue_name]],
    stringsAsFactors = FALSE
  )
}))


## select config01 all-gene results ----

dataset_annotation = unique(dataset_info[, c(
  "dataset", "cell_type", "tissue", "ct_abundance"
)])

selected_summary = summary_df %>%
  filter(
    config_id == config_include,
    truth_type == truth_type_include,
    group == gene_group_include
  ) %>%
  inner_join(
    dataset_annotation,
    by = c("dataset", "cell_type")
  ) %>%
  inner_join(
    cell_type_keep,
    by = c("tissue", "cell_type")
  )

plot_source = selected_summary %>%
  filter(method %in% method_include)

# Select baseline method rows before discarding them from the CTSE plotting data.
# Match the dataset/cell-type combinations represented by the selected methods.
baseline_source = selected_summary %>%
  filter(method %in% c("bulk", "bulk_InstaPrismFrac_regressed")) %>%
  semi_join(
    plot_source,
    by = c("dataset", "tissue", "cell_type")
  )

rm(selected_summary)


## raw bulk correlations for upper bars ----

bar_datasets = unique(plot_source$dataset)

baseline_cor_list = lapply(bar_datasets, function(dataset_name) {
  baseline_path = file.path(
    repo_root,
    "Benchmarking_obj",
    dataset_name,
    "deconv_performance",
    "bulk_baseline",
    "spearman_cor",
    bar_baseline_file
  )
  
  baseline_mat_one = read_summary_numeric_matrix(
    baseline_path,
    required = TRUE
  )
  
  baseline_df_one = as.data.frame(
    baseline_mat_one,
    check.names = FALSE
  )
  baseline_df_one$gene = rownames(baseline_df_one)
  
  baseline_df_one %>%
    pivot_longer(
      cols = -gene,
      names_to = "cell_type_raw",
      values_to = "cor"
    ) %>%
    mutate(dataset = dataset_name)
})

baseline_cor_long = bind_rows(baseline_cor_list) %>%
  inner_join(
    dataset_info %>%
      select(dataset, cell_type_raw, cell_type, tissue) %>%
      distinct(),
    by = c("dataset", "cell_type_raw")
  ) %>%
  inner_join(
    cell_type_keep,
    by = c("tissue", "cell_type")
  ) %>%
  filter(is.finite(cor))


bar_summary = baseline_cor_long %>%
  group_by(tissue, cell_type) %>%
  summarise(
    ct_bar_cor = mean(cor),
    bar_sd = sd(cor),
    n_cor_values = n(),
    n_datasets = n_distinct(dataset),
    .groups = "drop"
  ) %>%
  mutate(
    interval_low = ct_bar_cor - bar_sd,
    interval_high = ct_bar_cor + bar_sd
  )

rm(baseline_cor_list)

baseline_cor_long_export = baseline_cor_long
baseline_cor_long_export$tissue_ct_pair = paste0(baseline_cor_long_export$tissue,'_',baseline_cor_long_export$cell_type)
baseline_cor_long_export = baseline_cor_long_export[,c('gene','cor','dataset','tissue_ct_pair')]

## average datasets for each tissue/cell type/method ----

method_avg = plot_source %>%
  group_by(tissue, cell_type, method) %>%
  summarise(
    avg_cor = mean(.data[[metric_col]], na.rm = TRUE),
    n_datasets = n_distinct(dataset),
    .groups = "drop"
  )

# Baselines and CTSE methods use the same selected metric and give each dataset
# equal weight within a tissue/cell-type combination.
baseline_avg = baseline_source %>%
  mutate(
    method = recode(
      method,
      bulk_InstaPrismFrac_regressed = "bulk_regressed"
    )
  ) %>%
  group_by(tissue, cell_type, method) %>%
  summarise(
    avg_cor = mean(.data[[metric_col]], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_wider(names_from = method, values_from = avg_cor)


## column order ----

# Keep the current abundance-based ordering within each tissue. The upper bars
# and both heatmaps use this same column order. Abundance is averaged only over
# datasets that contributed the selected cell type.
column_meta = plot_source %>%
  distinct(dataset, tissue, cell_type, ct_abundance) %>%
  group_by(tissue, cell_type) %>%
  summarise(
    avg_ct_abundance = mean(ct_abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(
    bar_summary,
    by = c("tissue", "cell_type")
  ) %>%
  mutate(
    avg_ct_abundance = ifelse(
      tissue == "Tumor" & cell_type == "Malignant",
      avg_ct_abundance + malignant_abundance_inflation,
      avg_ct_abundance
    ),
    tissue = factor(tissue, levels = tissue_levels)
  ) %>%
  arrange(tissue, desc(avg_ct_abundance)) %>%
  mutate(column_id = paste(tissue, cell_type, sep = "__"))

column_order = column_meta$column_id


## method and baseline matrices ----

method_wide = method_avg %>%
  mutate(column_id = paste(tissue, cell_type, sep = "__")) %>%
  select(method, column_id, avg_cor) %>%
  complete(method = method_include, column_id = column_order) %>%
  pivot_wider(names_from = column_id, values_from = avg_cor)

method_mat = as.matrix(method_wide[, -1, drop = FALSE])
rownames(method_mat) = method_wide$method
method_mat = method_mat[, column_order, drop = FALSE]

# Rank heatmap rows by their mean average correlation.
method_row_mean = rowMeans(method_mat, na.rm = TRUE)
method_order = names(sort(method_row_mean, decreasing = TRUE))
method_mat = method_mat[method_order, , drop = FALSE]

baseline_avg$column_id = paste(
  baseline_avg$tissue,
  baseline_avg$cell_type,
  sep = "__"
)

baseline_mat = rbind(
  "bulk baseline" = baseline_avg$bulk[
    match(column_order, baseline_avg$column_id)
  ],
  "bulk-regressed baseline" = baseline_avg$bulk_regressed[
    match(column_order, baseline_avg$column_id)
  ]
)
colnames(baseline_mat) = column_order

baseline_for_improvement = baseline_mat["bulk baseline", ]

improvement_mat = sweep(
  method_mat,
  MARGIN = 2,
  STATS = baseline_for_improvement,
  FUN = "-"
)

# Preserve NA, clamp negative improvements to zero, and retain the signed matrix above for inspection
improvement_color_mat = improvement_mat
improvement_color_mat[
  is.finite(improvement_color_mat) & improvement_color_mat < 0
] = 0

# when add_baselines = T, no extra heatmap color for baselines
baseline_improvement_mat = sweep(
  baseline_mat,
  MARGIN = 2,
  STATS = baseline_for_improvement,
  FUN = "-"
)

baseline_improvement_color_mat = baseline_improvement_mat
baseline_improvement_color_mat[
  is.finite(baseline_improvement_color_mat) &
    baseline_improvement_color_mat < 0
] = 0


## upper bar plot ----

bar_df = column_meta %>%
  mutate(
    column_id = factor(column_id, levels = column_order)
  )

# A single shared order is required for the bar plot and both heatmap blocks
stopifnot(
  identical(as.character(bar_df$column_id), colnames(method_mat)),
  identical(as.character(bar_df$column_id), colnames(baseline_mat))
)

column_labels = setNames(column_meta$cell_type, column_meta$column_id)

p_up = ggplot(
  bar_df,
  aes(x = column_id, y = ct_bar_cor)
) +
  geom_col(fill = "#d2d2d1") +
  geom_errorbar(
    aes(ymin = interval_low, ymax = interval_high),
    width = 0.2
  ) +
  facet_grid(
    ~ tissue,
    scales = "free_x",
    space = "free_x"
  ) +
  scale_x_discrete(labels = column_labels) +
  labs(
    x = "",
    y = "Mean bulk Spearman correlation",
    caption = bar_legend
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    strip.background = element_rect(fill = "white"),
    strip.text.x = element_text(size = 12),
    panel.spacing.x = unit(2, "mm"),
    plot.caption = element_text(
      hjust = 0,
      size = 9,
      margin = margin(t = 6)
    ),
    plot.caption.position = "plot"
  )

fix_panel_size = function(
    p,
    total_width = unit(11, "cm"),
    total_height = unit(4, "cm")
) {
  g = ggplotGrob(p)
  
  panels = grepl("^panel", g$layout$name)
  panel_cols = unique(g$layout$l[panels])
  
  if (length(panel_cols) > 0) {
    relative_width = as.numeric(g$widths[panel_cols])
    if (any(!is.finite(relative_width)) || sum(relative_width) == 0) {
      relative_width = rep(1, length(panel_cols))
    }
    relative_width = relative_width / sum(relative_width)
    g$widths[panel_cols] = total_width * relative_width
  }
  
  panel_rows = unique(g$layout$t[panels])
  
  if (length(panel_rows) > 0) {
    relative_height = as.numeric(g$heights[panel_rows])
    if (any(!is.finite(relative_height)) || sum(relative_height) == 0) {
      relative_height = rep(1, length(panel_rows))
    }
    relative_height = relative_height / sum(relative_height)
    g$heights[panel_rows] = total_height * relative_height
  }
  
  g
}

bar_grobs = lapply(
  list(p_up),
  fix_panel_size,
  total_width = unit(10.5, "cm"),
  total_height = unit(3, "cm")
)

p_up_out = gridExtra::grid.arrange(grobs = bar_grobs)

ggsave(
  file.path(output_dir, "fig2a_up.pdf"),
  plot = p_up_out,
  width = 10,
  height = 4
)


## method heatmap: label = average correlation; fill = improvement ----

improvement_col_fun = colorRamp2(
  improvement_limits,
  c("white", "#f491b7")
)

column_split = factor(column_meta$tissue, levels = tissue_levels)

improvement_legend_title = "Improvement\nover bulk"

h_method = Heatmap(
  improvement_color_mat,
  name = improvement_legend_title,
  col = improvement_col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  column_split = column_split,
  column_title = tissue_levels,
  show_column_names = !add_baselines,
  column_labels = column_meta$cell_type,
  column_names_rot = 45,
  row_names_side = "left",
  na_col = "#e7e7e7",
  rect_gp = gpar(col = "gray", lwd = 1.5),
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (is.finite(method_mat[i, j])) {
      grid.text(
        sprintf("%.2f", method_mat[i, j]),
        x,
        y,
        gp = gpar(fontsize = 6)
      )
    }
  },
  row_names_gp = gpar(fontsize = 10),
  column_names_gp = gpar(fontsize = 10),
  column_title_gp = gpar(fontsize = 12, fontface = "plain"),
  heatmap_legend_param = list(
    direction = "horizontal",
    title_position = "leftcenter",
    border = "black",
    title_gp = gpar(fontsize = 9, fontface = "plain"),
    labels_gp = gpar(fontsize = 8, fontface = "plain"),
    legend_width = unit(4, "cm")
  ),
  width = unit(10.75, "cm"),
  height = unit(nrow(method_mat) * heatmap_cell_height_cm, "cm")
)


## bottom two-row baseline heatmap ----

h_baseline = Heatmap(
  baseline_improvement_color_mat,
  name = "Baseline improvement over bulk",
  col = improvement_col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  column_split = column_split,
  column_title = rep("", length(tissue_levels)),
  column_labels = column_meta$cell_type,
  column_names_rot = 45,
  show_row_names = TRUE,
  row_names_side = "left",
  show_heatmap_legend = FALSE,
  na_col = "#e7e7e7",
  rect_gp = gpar(col = "gray", lwd = 1.5),
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (is.finite(baseline_mat[i, j])) {
      grid.text(
        sprintf("%.2f", baseline_mat[i, j]),
        x,
        y,
        gp = gpar(fontsize = 6)
      )
    }
  },
  row_names_gp = gpar(fontsize = 10),
  column_names_gp = gpar(fontsize = 10),
  width = unit(10.75, "cm"),
  height = unit(nrow(baseline_mat) * heatmap_cell_height_cm, "cm")
)

if (add_baselines) {
  h_bottom = h_method %v% h_baseline
} else {
  h_bottom = h_method
}

pdf(
  file.path(output_dir, "fig2a_bottom.pdf"),
  width = 10,
  height = 9
)
draw(
  h_bottom,
  heatmap_legend_side = "bottom",
  merge_legends = FALSE,
  ht_gap = unit(3, "mm")
)
dev.off()


## export source data ----
source_data_dir = file.path(repo_root, "visualization", "Source_data")

write.table(
  bar_summary,
  file = file.path(source_data_dir, "fig2a_upper_bar.txt"),
  sep = "\t",
  quote = F,
  row.names = FALSE
)

write.table(
  baseline_cor_long_export,
  file = file.path(source_data_dir, "fig2a_upper_bar_source_data.txt"),
  sep = "\t",
  quote = F,
  row.names = FALSE
)

write.table(
  improvement_mat,
  file = file.path(source_data_dir, "fig2a_heatmap_color_baseline_improvement.txt"),
  sep = "\t",
  quote = F,
  row.names = T
)

write.table(
  method_mat,
  file = file.path(source_data_dir, "fig2a_heatmap_value_method_avg_cor.txt"),
  sep = "\t",
  quote = F,
  row.names = T
)
