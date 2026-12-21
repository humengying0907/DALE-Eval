# Inferred-fraction versus truth-fraction CTSE performance across top n gene groups

# each point represents one dataset-cell_type-method combination within a gene group
# x: config07 using inferred InstaPrism fractions; y: config09 using truth cell fractions
# both configurations use wcpm, self references, and meancpm truth
# avg_cor uses top n genes ranked by self-reference limma coefficients, after overlap and truth-side eligibility filtering; missing genes and undefined correlations are excluded
# bulk_regressed compares bulk regressed on inferred fractions (x) versus truth fractions (y)
# only points with finite average correlations for both fraction inputs are retained

# each gene group has 38 points from five datasets, giving 266 points per method panel except:
# CIBERSORTx (264): top_10 and top_30 each have 37 points; LUAD_Kim2020_DC has all-NA config07 correlations in these groups
# TCA (265): top_10 has 37 points; LUAD_Kim2020_Endothelial has all-NA config07 correlations in this group

library(dplyr)
library(ggplot2)
library(grid)


## settings ----

inferred_config = "config07"
truth_config = "config09"
metric_col = "avg_cor"
# FALSE shows dataset-cell_type pairs; TRUE averages paired cell types within each dataset
average_cell_types_by_dataset = FALSE

# config07 vs config09 comparison is available for these dataset
dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_Perez2022",
  "ROSMAP_AD92_Xiong2023"
)

top_n_group_include = c(
  "top_10",
  "top_30",
  "top_100",
  "top_300",
  "top_1000",
  "top_3000",
  "top_10000"
)

method_include = c(
  "EPICunmix",
  "ENIGMAtrace",
  "Unico",
  "TCA",
  "CIBERSORTx",
  "bMIND",
  "ENIGMAL2"
)

# "right" appends ranked baselines; "mixed" ranks everything together
baseline_order_mode = "right"

tissue_levels = c("Blood", "Brain", "Tumor")

top_n_palette = setNames(
  colorRampPalette(c(
    "#fbd46d",
    "#ed7471",
    "#CB5E99",
    "#3c6f87"
  ))(length(top_n_group_include)),
  top_n_group_include
)
top_n_labels = c(
  "top_10" = "Top 10",
  "top_30" = "Top 30",
  "top_100" = "Top 100",
  "top_300" = "Top 300",
  "top_1000" = "Top 1000",
  "top_3000" = "Top 3000",
  "top_10000" = "Top 10,000",
  "all_genes" = "All genes"
)

axis_limits = c(-0.25, 1)
axis_breaks = c(-0.2, 0, seq(0.2, 1, by = 0.2))

figure_width = 16
figure_height = 3.5

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig4b_frac_input_comparison_scatter"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"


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
summary_df = bind_rows(summary_list, .id = "dataset")

eval_configs = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "eval_configs.txt"))
config_keep = eval_configs %>%
  filter(config_id %in% c(inferred_config, truth_config)) %>%
  select(config_id, expected_truth_type)

dataset_info = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "benchmark_dataset_info.txt"))
dataset_annotation = unique(dataset_info[, c("dataset", "tissue")])

## prepare plotting data ----

# Both default configurations use self-reference limma rankings and meancpm truth
selected_summary = summary_df %>%
  inner_join(config_keep, by = "config_id") %>%
  inner_join(dataset_annotation, by = "dataset") %>%
  filter(
    dataset %in% dataset_include,
    truth_type == expected_truth_type,
    group %in% top_n_group_include,
    tissue %in% tissue_levels
  )

summary_source = selected_summary %>%
  filter(method %in% method_include)

method_long = summary_source %>%
  transmute(
    dataset,
    tissue,
    cell_type,
    group,
    method,
    source_type = "CTSE method",
    config_id,
    cor = .data[[metric_col]],
    n_genes_evaluable,
    n_genes_used_for_avg_cor
  )

# The baseline compares bulk regressed on inferred fractions with bulk regressed on truth fractions
# Read the corresponding method row for each configuration and match CTSE coverage.
baseline_long = selected_summary %>%
  filter(
    (config_id == inferred_config & method == "bulk_InstaPrismFrac_regressed") |
      (config_id == truth_config & method == "bulk_truthFrac_regressed")
  ) %>%
  semi_join(
    summary_source,
    by = c("dataset", "cell_type", "group", "config_id")
  ) %>%
  transmute(
    dataset,
    tissue,
    cell_type,
    group,
    method = "bulk_regressed",
    source_type = "Bulk baseline",
    config_id,
    cor = .data[[metric_col]],
    n_genes_evaluable,
    n_genes_used_for_avg_cor
  )

rm(selected_summary)

plot_long = bind_rows(method_long, baseline_long) %>%
  filter(is.finite(cor))

inferred_df = plot_long %>%
  filter(config_id == inferred_config) %>%
  transmute(
    dataset,
    tissue,
    cell_type,
    group,
    method,
    source_type,
    inferred_cor = cor,
    n_genes_evaluable_inferred_frac = n_genes_evaluable,
    n_genes_used_for_avg_cor_inferred_frac = n_genes_used_for_avg_cor
  )

truth_df = plot_long %>%
  filter(config_id == truth_config) %>%
  transmute(
    dataset,
    tissue,
    cell_type,
    group,
    method,
    source_type,
    truth_cor = cor,
    n_genes_evaluable_truth_frac = n_genes_evaluable,
    n_genes_used_for_avg_cor_truth_frac = n_genes_used_for_avg_cor
  )

# Pair the same dataset, cell type, gene group, and method across fraction inputs
# Retain only pairs with finite mean correlations for both inputs
plot_source = inner_join(
  inferred_df,
  truth_df,
  by = c(
    "dataset",
    "tissue",
    "cell_type",
    "group",
    "method",
    "source_type"
  )
) %>%
  filter(is.finite(inferred_cor), is.finite(truth_cor))

# With default avg_cor, LUAD_Kim2020 normally contributes 11 paired cell types per method and gene group
# CIBERSORTx has 10 cell types for Top 10 and Top 30: all 10 and 30 config07 DC gene correlations are undefined
# TCA has 10 cell types for Top 10: all 10 config07 Endothelial gene correlations are undefined
# These points are excluded because both fraction-input means must be finite
# CIBERSORTx and TCA retain all 11 cell types in the remaining selected gene groups

# Count paired cell-type observations before optional within-dataset averaging
pair_coverage = plot_source %>%
  group_by(group, method, source_type) %>%
  summarise(
    n_observations = n(),
    n_datasets = n_distinct(dataset),
    .groups = "drop"
  )


## method order ----

# First average truth-input correlations across paired cell types within each dataset and gene group
# Then average gene groups within each dataset and give equal weight to datasets when ordering methods
dataset_group_score = plot_source %>%
  group_by(dataset, group, method, source_type) %>%
  summarise(
    group_mean_truth_cor = mean(truth_cor),
    n_cell_types = n(),
    .groups = "drop"
  )

dataset_score = dataset_group_score %>%
  group_by(dataset, method, source_type) %>%
  summarise(
    mean_truth_cor = mean(group_mean_truth_cor),
    n_groups = n(),
    .groups = "drop"
  )

method_score = dataset_score %>%
  group_by(method, source_type) %>%
  summarise(
    mean_truth_cor = mean(mean_truth_cor),
    n_datasets = n_distinct(dataset),
    .groups = "drop"
  )

ordering_score = method_score %>%
  arrange(desc(mean_truth_cor), method)

ctse_order = ordering_score %>%
  filter(source_type == "CTSE method") %>%
  pull(method)
baseline_order = ordering_score %>%
  filter(source_type == "Bulk baseline") %>%
  pull(method)

method_levels = if (baseline_order_mode == "right") {
  c(ctse_order, baseline_order)
} else {
  ordering_score$method
}

method_labels = setNames(method_levels, method_levels)
method_labels["bulk_regressed"] = "bulk_regressed"


## plot data ----

# When enabled, each point averages the same paired cell types on both axes
if (average_cell_types_by_dataset) {
  plot_df = plot_source %>%
    group_by(dataset, tissue, method, source_type, group) %>%
    summarise(
      inferred_cor = mean(inferred_cor),
      truth_cor = mean(truth_cor),
      .groups = "drop"
    )
} else {
  # Each fraction input has its own evaluable gene set and contributing count.
  plot_df = plot_source %>%
    transmute(
      dataset,
      tissue,
      method,
      source_type,
      group,
      cell_type,
      inferred_cor,
      truth_cor,
      n_genes_evaluable_inferred_frac,
      n_genes_used_for_avg_cor_inferred_frac,
      n_genes_evaluable_truth_frac,
      n_genes_used_for_avg_cor_truth_frac
    )
}

plot_df = plot_df %>%
  mutate(
    method = factor(method, levels = method_levels),
    group = factor(group, levels = top_n_group_include),
    tissue = factor(tissue, levels = tissue_levels)
  )

method_score$method = factor(method_score$method, levels = method_levels)
ordering_score$method = factor(ordering_score$method, levels = method_levels)
method_score = arrange(method_score, method)
ordering_score = arrange(ordering_score, method)


## plot ----

p = ggplot(plot_df, aes(x = inferred_cor, y = truth_cor)) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "longdash",
    color = "gray55"
  ) +
  geom_point(
    aes(color = group, shape = tissue),
    size = 1,
    alpha = 0.88,
    stroke = 0.3
  ) +
  facet_wrap(
    ~ method,
    nrow = 1,
    labeller = labeller(method = method_labels),
    drop = FALSE
  ) +
  scale_color_manual(
    values = top_n_palette,
    breaks = top_n_group_include,
    labels = top_n_labels[top_n_group_include],
    drop = FALSE
  ) +
  scale_x_continuous(breaks = axis_breaks) +
  scale_y_continuous(breaks = axis_breaks) +
  coord_equal(xlim = axis_limits, ylim = axis_limits) +
  labs(
    x = "Spearman cor (inferred fraction input)",
    y = "Spearman cor (truth fraction input)",
    color = "Top specifically-expressed gene group",
    shape = "Tissue"
  ) +
  guides(
    color = guide_legend(nrow = 1, byrow = TRUE),
    shape = guide_legend(nrow = 1, byrow = TRUE)
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 8, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 8),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 9),
    legend.position = "bottom",
    strip.background = element_rect(fill = "white"),
    strip.text.x = element_text(size = 8),
    panel.grid.minor = element_blank()
  )

rm(
  summary_list, summary_df, eval_configs, config_keep,
  dataset_info, dataset_annotation, summary_source, method_long,
  baseline_long, plot_long, inferred_df, truth_df, ctse_order,
  baseline_order, method_levels, method_labels
)


## export figure ----

p_out=gridExtra::grid.arrange(grobs = lapply(
  list(p),
  egg::set_panel_size,
  width = unit(2.5, "cm"),
  height = unit(2.2, "cm")),nrow = 1
)

ggsave(
  file.path(output_dir, "fig4b.pdf"),
  plot = p_out,
  width = figure_width,
  height = figure_height
)


## export source data ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")

write.table(
  plot_df,
  file = file.path(source_data_dir, "fig4b_source_data.txt"),
  sep = "\t",
  quote = F,
  row.names = FALSE
)

