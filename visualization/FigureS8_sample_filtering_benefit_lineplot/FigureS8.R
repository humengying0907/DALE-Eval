# Effect of high-fraction sample filtering on CTSE gene correlations across top n gene groups

# each point averages cell-type mean gene correlations within one dataset-config-method-gene group, giving cell types equal weight
# before and after filtering use the same contributing cell types, retaining only those with finite means in both conditions
# top n genes are ranked by indep ref derived limma coefficients, then overlapped with both correlation tables and filtered for truth-side eligibility after sample filtering
# all_genes follows the same overlap and eligibility rules without restriction to independent-reference genes
# undefined correlations are excluded separately before and after filtering, so contributing gene counts may differ
# bulk_regressed uses bulk regressed on the matching config's InstaPrism-inferred fractions
# PBMC_1k1k has config01 only; unavailable results remain gaps

library(dplyr)
library(tidyr)
library(ggplot2)
library(grid)


## settings ----

config_include = c("config01", "config02")
config_labels = c(
  "config01" = "WCPM",
  "config02" = "Sum-count"
)
config_linetypes = c(
  "config01" = "solid",
  "config02" = "dashed"
)
config_shapes = c(
  "config01" = 16,
  "config02" = 17
)

filter_levels = c("all_samples", "filtered_samples")
filter_labels = c(
  "all_samples" = "Before filtering",
  "filtered_samples" = "After filtering"
)
filter_colors = c(
  "all_samples" = "#B1B1B1",
  "filtered_samples" = "#F18EA3"
)

gene_group_include = c(
  "top_10",
  "top_30",
  "top_100",
  "top_300",
  "top_1000",
  "top_3000",
  "top_10000",
  "all_genes"
)
gene_group_labels = c(
  "top_10" = "Top 10",
  "top_30" = "Top 30",
  "top_100" = "Top 100",
  "top_300" = "Top 300",
  "top_1000" = "Top 1000",
  "top_3000" = "Top 3000",
  "top_10000" = "Top 10,000",
  "all_genes" = "All genes"
)

method_include = c(
  "InstaPrism",
  "EPICunmix",
  "ENIGMAtrace",
  "Unico",
  "TCA",
  "bMIND",
  "CIBERSORTx",
  "ENIGMAL2",
  "BLUE",
  "scTAPE"
)

baseline_include = c(
  "bulk",
  "bulk_InstaPrismFrac_regressed"
)

method_order = c(method_include, baseline_include)
# Source data retain the original method names; only the displayed label is shortened.
method_labels = setNames(method_order, method_order)
method_labels[baseline_include] = c("bulk", "bulk_regressed")

dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_1k1k",
  "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023"
)

dataset_labels = c(
  "BRCA_Bassez2021" = "BRCA_Bassez2021",
  "CRC_Pelka2021" = "CRC_Pelka2021",
  "LUAD_Kim2020" = "LUAD_Kim2020",
  "PBMC_1k1k" = "PBMC_1k1k",
  "PBMC_Perez2022" = "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023" = "Brain_Mathys2023",
  "ROSMAP_AD92_Xiong2023" = "Brain_Xiong2023"
)

min_filtered_samples = 10L

y_limits = c(-0.25, 1)
line_width = 0.45
point_size = 1.1
dodge_width = 0.12

panel_width_cm = 3
panel_height_cm = 2.8


# output_dir = "/Users/humengying0907/Desktop/Visualization/FigureS8_sample_filtering_benefit_lineplot"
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

summary_path = file.path(
  repo_root,
  "benchmark_summary",
  "sample_filter_effect_summary",
  "all_vs_highFrac_samples_summary_list.RDS"
)

performance_summary_list = readRDS(summary_path)

performance_df = bind_rows(lapply(dataset_include, function(dataset_name) {
  x = performance_summary_list[[dataset_name]]
  if (!"dataset" %in% colnames(x)) {
    x$dataset = dataset_name
  }
  x
}))

## all-dataset filtering comparisons ----

available_config_count = performance_df %>%
  filter(config %in% config_include) %>%
  distinct(dataset, config) %>%
  count(dataset, name = "n_configs_required")

# Use the common retained cell-type set across all available configurations.
# PBMC_1k1k has config01 only, so its requirement is one passing config.
retained_cell_types = performance_df %>%
  filter(
    config %in% config_include,
    n_eval_samples_filtered >= min_filtered_samples
  ) %>%
  distinct(dataset, cell_type, config) %>%
  count(dataset, cell_type, name = "n_configs_passing") %>%
  inner_join(available_config_count, by = "dataset") %>%
  filter(n_configs_passing == n_configs_required) %>%
  select(dataset, cell_type)

plot_source = performance_df %>%
  filter(
    config %in% config_include,
    group %in% gene_group_include,
    method %in% c(method_include, baseline_include)
  ) %>%
  inner_join(retained_cell_types, by = c("dataset", "cell_type"))

# Each CTSE method and baseline supplies its own paired cell-type mean and counts.
plot_df = plot_source %>%
  transmute(
    dataset,
    cell_type,
    config,
    group,
    method,
    source_type = if_else(
      method %in% baseline_include,
      "Bulk baseline",
      "CTSE method"
    ),
    all_samples = avg_cor_all_samples,
    filtered_samples = avg_cor_filtered_samples,
    n_eval_samples_all,
    n_eval_samples_filtered,
    n_genes_evaluable,
    n_genes_used_for_avg_cor_all_samples,
    n_genes_used_for_avg_cor_filtered_samples
  ) %>%
  filter(is.finite(all_samples), is.finite(filtered_samples)) %>%
  mutate(
    group = factor(group, levels = gene_group_include),
    config = factor(config, levels = config_include),
    method = factor(method, levels = method_order),
    dataset = factor(dataset, levels = dataset_include)
  ) %>%
  arrange(method, dataset, config, group, cell_type)

# Average the same contributing cell types for the before/after curves.
line_df = plot_df %>%
  pivot_longer(
    cols = c(all_samples, filtered_samples),
    names_to = "sample_group",
    values_to = "avg_cor"
  ) %>%
  mutate(
    sample_group = factor(sample_group, levels = filter_levels)
  ) %>%
  group_by(dataset, group, config, method, source_type, sample_group) %>%
  summarise(
    avg_cor = mean(avg_cor),
    n_cell_types = n_distinct(cell_type),
    .groups = "drop"
  )


## coverage audit ----

observed_coverage = line_df %>%
  group_by(method, dataset, config, sample_group) %>%
  summarise(
    n_finite_groups = sum(is.finite(avg_cor)),
    .groups = "drop"
  )

panel_coverage = expand_grid(
  method = method_order,
  dataset = dataset_include,
  config = config_include,
  sample_group = filter_levels
) %>%
  left_join(
    observed_coverage,
    by = c("method", "dataset", "config", "sample_group")
  ) %>%
  mutate(
    n_finite_groups = replace_na(n_finite_groups, 0L),
    method = factor(method, levels = method_order),
    dataset = factor(dataset, levels = dataset_include),
    config = factor(config, levels = config_include),
    sample_group = factor(sample_group, levels = filter_levels)
  ) %>%
  arrange(method, dataset, config, sample_group)


## dual-encoding lineplot ----

pd = position_dodge(width = dodge_width)

p = ggplot(
  line_df,
  aes(
    x = group,
    y = avg_cor,
    group = interaction(sample_group, config)
  )
) +
  geom_line(
    aes(
      color = sample_group,
      linetype = config
    ),
    position = pd,
    linewidth = line_width,
    na.rm = TRUE
  ) +
  geom_point(
    aes(
      color = sample_group,
      shape = config
    ),
    position = pd,
    size = point_size,
    na.rm = TRUE
  ) +
  facet_grid(
    rows = vars(method),
    cols = vars(dataset),
    labeller = labeller(dataset = dataset_labels, method = method_labels),
    drop = FALSE
  ) +
  scale_color_manual(
    name = "Sample set",
    values = filter_colors,
    breaks = filter_levels,
    labels = filter_labels,
    drop = FALSE
  ) +
  scale_linetype_manual(
    name = "Data generation",
    values = config_linetypes,
    breaks = config_include,
    labels = config_labels,
    drop = FALSE
  ) +
  scale_shape_manual(
    name = "Data generation",
    values = config_shapes,
    breaks = config_include,
    labels = config_labels,
    drop = FALSE
  ) +
  scale_x_discrete(
    labels = gene_group_labels,
    drop = FALSE
  ) +
  scale_y_continuous(
    breaks = seq(-0.25, 1, by = 0.25)
  ) +
  coord_cartesian(ylim = y_limits) +
  labs(
    x = "Top specifically expressed genes",
    y = "Mean gene-level Spearman correlation"
  ) +
  guides(
    color = guide_legend(order = 1),
    linetype = guide_legend(order = 2),
    shape = guide_legend(order = 2)
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.y = element_text(size = 8),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 9),
    strip.background = element_rect(fill = "white"),
    strip.text.x = element_text(size = 8),
    strip.text.y = element_text(size = 9),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

p_sized = egg::set_panel_size(
  p,
  width = unit(panel_width_cm, "cm"),
  height = unit(panel_height_cm, "cm")
)

p_out = gridExtra::grid.arrange(
  grobs = list(p_sized),
  nrow = 1
)

rm(
  summary_path,
  performance_summary_list, performance_df, observed_coverage, pd
)


## export source data ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")

# n_genes_used_for_avg_cor_all_samples and n_genes_used_for_avg_cor_filtered_samples may differ when a gene has a finite Spearman correlation using all samples, but an undefined correlation after sample filtering

if (export_source_data) {
  write.table(
    plot_df,
    file = file.path(source_data_dir, "figS8_source_data.txt"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
}


## export figure ----

if (export_figure) {
  ggsave(
    file.path(
      output_dir,
      "FigureS8_sample_filtering_benefit_all_datasets.pdf"
    ),
    plot = p_out,
    width = 12,
    height = 18
  )
}
