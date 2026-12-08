# Dataset-level comparison of inferred-fraction versus truth-fraction CTSE performance across top n gene groups

# config07 uses inferred InstaPrism fractions; config09 uses truth cell fractions
# both configurations use wcpm, self references, and meancpm truth
# each boxplot observation averages retained cell-type mean gene-level Spearman correlations within one dataset
# every displayed box contains five dataset observations
# top n genes follow self-reference limma rankings, after overlap and truth-side eligibility filtering; missing genes and undefined correlations are excluded
# for each method and gene group, only cell types with finite averages in both configurations are retained
# for InstaPrism, only config07 is shown, using its available finite cell-type averages
# bulk_regressed uses inferred-fraction regression for config07 and truth-fraction regression for config09
# methods are ordered by decreasing performance, averaging gene groups and available fraction inputs within each dataset, then datasets equally
# the bulk baseline is placed on the right

library(dplyr)
library(ggplot2)
library(grid)


## settings ----

config_include = c("config07", "config09")

frac_input_labels = c(
  "config07" = "InstaPrism fraction",
  "config09" = "Truth fraction"
)

frac_input_palette = c(
  "config07" = "#afd2ee",
  "config09" = "#3e92d6"
)

metric_col = "avg_cor"

dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_Perez2022",
  "ROSMAP_AD92_Xiong2023"
)

top_n_group_include = c(
  #"top_10",
  "top_30",
  "top_100",
  "top_300",
  "top_1000",
  "top_3000",
  "top_10000"
)

method_include = c(
  "InstaPrism",
  "EPICunmix",
  "ENIGMAtrace",
  "Unico",
  "TCA",
  "CIBERSORTx",
  "bMIND",
  "ENIGMAL2"
)

tissue_levels = c("Blood", "Brain", "Tumor")

# "right" appends bulk regressed; "mixed" ranks everything together
baseline_order_mode = "right"

show_outliers = FALSE

figure_width = 20
figure_height = 5

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig4c_frac_input_comparison_boxplot"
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
  filter(config_id %in% config_include) %>%
  select(config_id, expected_truth_type)

dataset_info = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "benchmark_dataset_info.txt"))
dataset_annotation = unique(dataset_info[, c("dataset", "tissue")])

## prepare plot data ----

selected_summary = summary_df %>%
  inner_join(config_keep, by = "config_id") %>%
  inner_join(dataset_annotation, by = "dataset") %>%
  filter(
    truth_type == expected_truth_type,
    group %in% top_n_group_include,
    tissue %in% tissue_levels
  )

plot_source = selected_summary %>%
  filter(method %in% method_include)

paired_datasets = plot_source %>%
  distinct(dataset, config_id) %>%
  count(dataset) %>%
  filter(n == length(config_include)) %>%
  pull(dataset)

paired_datasets = intersect(paired_datasets, dataset_include)
plot_source = filter(plot_source, dataset %in% paired_datasets)

method_df = plot_source %>%
  transmute(
    dataset,
    cell_type,
    group,
    method,
    config_id,
    cor = .data[[metric_col]],
    source_type = "CTSE method"
  )

# config07 uses the inferred-fraction bulk regression and config09 uses the truth-fraction bulk regression
# Each baseline uses metric_col over its own available gene set.
# Match the selected CTSE dataset/cell-type/group/configuration combinations.
baseline_df = selected_summary %>%
  filter(
    (config_id == "config07" & method == "bulk_InstaPrismFrac_regressed") |
      (config_id == "config09" & method == "bulk_truthFrac_regressed")
  ) %>%
  semi_join(
    plot_source,
    by = c("dataset", "cell_type", "group", "config_id")
  ) %>%
  transmute(
    dataset,
    cell_type,
    group,
    method = "bulk_regressed",
    config_id,
    cor = .data[[metric_col]],
    source_type = "Bulk baseline"
  )

rm(selected_summary)

plot_long = bind_rows(method_df, baseline_df) %>%
  filter(is.finite(cor))

# Pair finite cell-type means before averaging within each dataset
paired_keys = plot_long %>%
  filter(method != "InstaPrism") %>%
  distinct(dataset, cell_type, group, method, source_type, config_id) %>%
  count(dataset, cell_type, group, method, source_type) %>%
  filter(n == length(config_include)) %>%
  select(-n)

plot_long = bind_rows(
  plot_long %>%
    filter(method != "InstaPrism") %>%
    inner_join(
      paired_keys,
      by = c("dataset", "cell_type", "group", "method", "source_type")
    ),
  plot_long %>%
    filter(method == "InstaPrism", config_id == "config07")
)

pair_coverage = plot_long %>%
  distinct(dataset, cell_type, group, method, source_type) %>%
  group_by(group, method, source_type) %>%
  summarise(
    n_observations = n(),
    n_datasets = n_distinct(dataset),
    .groups = "drop"
  )

plot_df = plot_long %>%
  group_by(dataset, group, method, source_type, config_id) %>%
  summarise(
    mean_cor = mean(cor),
    .groups = "drop"
  )


## method order ----

method_score = plot_df %>%
  group_by(dataset, method, source_type) %>%
  summarise(mean_cor = mean(mean_cor), .groups = "drop") %>%
  group_by(method, source_type) %>%
  summarise(
    mean_cor = mean(mean_cor),
    n_datasets = n_distinct(dataset),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_cor), method)

ctse_order = method_score %>%
  filter(source_type == "CTSE method") %>%
  pull(method)

method_levels = if (baseline_order_mode == "right") {
  c(ctse_order, "bulk_regressed")
} else {
  method_score$method
}

method_labels = setNames(method_levels, method_levels)
method_labels["bulk_regressed"] = "bulk_regressed"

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

plot_df = plot_df %>%
  mutate(
    method = factor(method, levels = method_levels),
    group = factor(group, levels = top_n_group_include),
    config_id = factor(config_id, levels = config_include)
  )
method_score$method = factor(method_score$method, levels = method_levels)
method_score = arrange(method_score, method)


## plot ----

p = ggplot(plot_df, aes(x = method, y = mean_cor, fill = config_id)) +
  geom_boxplot(
    width = 0.72,
    position = position_dodge2(
      width = 0.82,
      preserve = "single",
      padding = 0.08
    ),
    outlier.shape = if (show_outliers) 19 else NA,
    outlier.size = 0.8,
    linewidth = 0.3,
    color = "gray25"
  ) +
  facet_wrap(
    ~ group,
    nrow = 1,
    labeller = labeller(group = top_n_labels)
  ) +
  scale_x_discrete(labels = method_labels) +
  scale_fill_manual(
    values = frac_input_palette[config_include],
    breaks = config_include,
    labels = frac_input_labels[config_include],
    drop = FALSE
  ) +
  labs(
    x = "Method",
    y = "Spearman cor",
    fill = "Fraction input"
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.y = element_text(size = 9),
    axis.title.x = element_text(size = 11),
    axis.title.y = element_text(size = 11),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 10),
    legend.position = "bottom",
    strip.background = element_rect(fill = "white"),
    strip.text = element_text(size = 10),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  )

rm(
  summary_list, summary_df, eval_configs, config_keep,
  dataset_info, dataset_annotation, plot_source, paired_datasets,
  method_df, baseline_df, plot_long, paired_keys, ctse_order,
  method_levels, method_labels, top_n_labels
)


## export figure ----

p_out=gridExtra::grid.arrange(grobs = lapply(
  list(p),
  egg::set_panel_size,
  width = unit(3.4, "cm"),
  height = unit(2.9, "cm")),nrow = 1
)


ggsave(
  file.path(output_dir, "fig4c.pdf"),
  plot = p_out,
  width = figure_width,
  height = figure_height
)


## export source data ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")

write.table(
  plot_df,
  file = file.path(source_data_dir, "fig4c_source_data.txt"),
  sep = "\t",
  quote = F,
  row.names = FALSE
)

