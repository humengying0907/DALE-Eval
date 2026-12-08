# Comparison of post-hoc and independent-reference gene prioritization (config01, meancpm truth)

# each boxplot observation represents one dataset-cell_type mean gene-level Spearman correlation
# post-hoc log-mean margin: inferred sample_logmean in the focal cell type minus the highest value among other cell types
# independent reference: genes ranked by cell-type-specific limma coefficients from the independent reference
# each ranking independently selects its top n genes, then overlaps with method outputs and applies truth-side eligibility filtering
# missing genes and undefined correlations are excluded from each average, so contributing gene counts can differ between rankings
# both ranking boxes retain the same dataset-cell_type observations within each method and top n group

# each box contains 44 observations from seven datasets except:
# CIBERSORTx all groups (39): missing four PBMC_1k1k cell types; LUAD_Kim2020_DC has no finite ranking means
# EPICunmix top_10 (42): omitted PBMC_1k1k_Myeloid and PBMC_1k1k_NK
# TCA top_10 (42), top_30/top_100 (43): LUAD_Kim2020_Epithelial is omitted in all three groups; LUAD_Kim2020_Plasma_B is also omitted in top_10
# scTAPE top_10 (43): omitted ROSMAP_AD92_Xiong2023_Inh
# counts are identical between the two ranking boxes within each comparison
# source data retain the plotted observations and contributing gene counts in visualization/Source_data/fig8e_source_data.txt

library(dplyr)
library(ggplot2)
library(grid)


## settings ----

config_include = "config01"

top_gene_source_include = c(
  "logmean_margin",
  "indep_ref_limma"
)

# The current summary supplies the mean of finite gene-level correlations.
metric_col = "avg_cor"

# Options:
#   "cell_type"       uses every paired dataset-cell-type result.
#   "dataset_average" first averages cell types within each dataset.
boxplot_unit = "cell_type"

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

group_include = c(
  "top_10",
  "top_30",
  "top_100",
  "top_300",
  "top_1000",
  "top_3000"
)

group_labels = c(
  "top_10" = "Top 10",
  "top_30" = "Top 30",
  "top_100" = "Top 100",
  "top_300" = "Top 300",
  "top_1000" = "Top 1000",
  "top_3000" = "Top 3000"
)

ranking_labels = c(
  "logmean_margin" = "Post-hoc log-mean margin",
  "indep_ref_limma" = "Independent reference"
)

ranking_palette = c(
  "Post-hoc log-mean margin" = "#ff62bc",
  "Independent reference" = "#83bbe7"
)

axis_text_size = 8
axis_title_size = 12
legend_text_size = 9
legend_title_size = 9
strip_text_size = 9

panel_width_cm = 3.1
panel_height_cm = 2.75
figure_width = 18
figure_height = 4.5

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig8e_posthoc_gene_prioritization"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"
export_figure = TRUE


## repository input ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

summary_rds_path = file.path(
  repo_root,
  "benchmark_summary",
  "gene_prioritization_summary",
  "posthoc_vs_indep_ref_summary_list.RDS"
)

summary_list = readRDS(summary_rds_path)
summary_df = bind_rows(summary_list, .id = "dataset")

# The current RDS is generated for config01 / meancpm and has no config column.
if (length(config_include) != 1L || config_include != "config01") {
  stop("The current gene-prioritization summary contains config01 / meancpm only")
}

if (metric_col != "avg_cor") {
  stop("The current gene-prioritization summary provides avg_cor only")
}

if (!boxplot_unit %in% c("cell_type", "dataset_average")) {
  stop("boxplot_unit must be cell_type or dataset_average")
}

mean_finite = function(x) {
  x = x[is.finite(x)]
  if (length(x) == 0L) {
    return(NA_real_)
  }
  mean(x)
}


## select and pair the two ranking results ----

plot_source = summary_df %>%
  filter(
    top_gene_source %in% top_gene_source_include,
    group %in% group_include,
    method %in% method_include
  )

if (!all(top_gene_source_include %in% unique(plot_source$top_gene_source))) {
  stop("The selected comparison is missing a requested ranking score")
}

# Retain the same finite dataset/method/cell-type/group units for both ranking
# scores before choosing the cell-type or dataset-average boxplot unit.
paired_cell_types = plot_source %>%
  group_by(
    dataset,
    method,
    cell_type,
    group
  ) %>%
  summarize(
    n_finite_rankings = n_distinct(
      top_gene_source[is.finite(.data[[metric_col]])]
    ),
    .groups = "drop"
  ) %>%
  filter(n_finite_rankings == length(top_gene_source_include)) %>%
  select(-n_finite_rankings)

plot_source = plot_source %>%
  inner_join(
    paired_cell_types,
    by = c(
      "dataset",
      "method",
      "cell_type",
      "group"
    )
  )


## plotting values ----

# Dataset averages remain available even when individual cell types are the
# selected boxplot unit.
dataset_score = plot_source %>%
  group_by(
    dataset,
    method,
    group,
    top_gene_source
  ) %>%
  summarize(
    plot_value = mean_finite(.data[[metric_col]]),
    n_cell_types = sum(is.finite(.data[[metric_col]])),
    .groups = "drop"
  )

plot_df = if (boxplot_unit == "cell_type") {
  plot_source %>%
    transmute(
      dataset,
      cell_type,
      tissue,
      method,
      group,
      top_gene_source,
      plot_value = .data[[metric_col]],
      n_genes_evaluable,
      n_genes_used_for_avg_cor,
      n_eval_samples,
      n_cell_types = 1L
    )
} else {
  dataset_score
}

plot_df = plot_df %>%
  filter(is.finite(plot_value)) %>%
  mutate(
    config_id = config_include,
    truth_type = "meancpm",
    evaluation_scope = "all_samples",
    boxplot_unit = .env$boxplot_unit,
    metric = metric_col,
    method = factor(method, levels = method_include),
    group = factor(group, levels = group_include),
    ranking = unname(ranking_labels[top_gene_source]),
    ranking = factor(
      ranking,
      levels = unname(ranking_labels[top_gene_source_include])
    )
  )

plot_unit_availability = plot_df %>%
  group_by(config_id, truth_type, evaluation_scope, boxplot_unit, metric,
           method, group, top_gene_source, ranking) %>%
  summarize(
    n_observations = n(),
    n_datasets = n_distinct(dataset),
    n_cell_types = sum(n_cell_types),
    .groups = "drop"
  ) %>%
  arrange(method, group, ranking)

y_axis_label = if (boxplot_unit == "cell_type") {
  "Spearman cor"
} else {
  "Dataset-average Spearman cor"
}


## boxplot ----

p = ggplot(
  plot_df,
  aes(
    x = group,
    y = plot_value,
    fill = ranking
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.65,
    position = position_dodge(width = 0.75)
  ) +
  scale_x_discrete(labels = group_labels) +
  scale_fill_manual(
    values = ranking_palette,
    breaks = unname(ranking_labels[top_gene_source_include]),
    name = NULL
  ) +
  coord_cartesian(ylim = c(-0.2, 1)) +
  facet_wrap(vars(method), nrow = 1) +
  labs(
    x = "Top specifically expressed genes",
    y = y_axis_label
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = axis_text_size
    ),
    axis.text.y = element_text(size = axis_text_size),
    axis.title.x = element_text(size = axis_title_size),
    axis.title.y = element_text(size = axis_title_size),
    legend.text = element_text(size = legend_text_size),
    legend.title = element_text(size = legend_title_size),
    legend.position = "bottom",
    strip.background = element_rect(fill = "white"),
    strip.text.x = element_text(size = strip_text_size),
    strip.text.y = element_text(size = strip_text_size),
    plot.title = element_text(hjust = 0.5)
  )

p_sized = egg::set_panel_size(
  p,
  width = unit(panel_width_cm, "cm"),
  height = unit(panel_height_cm, "cm")
)

p_out = gridExtra::arrangeGrob(p_sized)



## export figure ----

if (export_figure) {
  ggsave(
    file.path(output_dir, "fig8e.pdf"),
    plot = p_out,
    width = figure_width,
    height = figure_height
  )
}


## export source data ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")

# Exact observations entering the boxes; avg_cor stores the plotted mean Spearman correlation.
# Source data use meancpm truth and the boxplot unit selected in settings.
source_data = plot_df %>%
  select(-truth_type, -n_cell_types, -boxplot_unit, -metric) %>%
  rename(avg_cor = plot_value)

write.table(
  source_data,
  file.path(source_data_dir, "fig8e_source_data.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)

