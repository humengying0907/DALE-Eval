# Comparison of CTSE gene correlations under two data-generation settings across top n marker-gene groups

# config01: wcpm evaluated against meancpm truth
# config02: sumcount normalized to CPM evaluated against sumcount_cpm truth
# Each boxplot observation averages cell-type mean gene-level Spearman correlations within one dataset
# For each dataset, method, and gene group, only cell types with finite mean correlations in both configurations are retained
# Every displayed box contains six dataset observations, including both bulk baselines
# Methods are ordered by decreasing config02 performance, averaging gene groups within each dataset, then giving each dataset equal weight
# Bulk baselines are ordered separately and placed on the right

library(dplyr)
library(tidyr)
library(ggplot2)
library(grid)


## settings ----

config_include = c("config01", "config02")

config_labels = c(
  "config01" = "config01",
  "config02" = "config02"
)

config_palette = c(
  "config01" = "#afd2ee",
  "config02" = "#3e92d6"
)

metric_col = "avg_cor"

dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023"
)

top_n_group_include = c(
  #"top_10",
  #"top_30",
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
  "ENIGMAL2",
  "BLUE",
  "scTAPE"
)

# Display labels mapped to baseline method names in the summary RDS
baseline_include = c(
  "bulk" = "bulk",
  "bulk_regressed" = "bulk_InstaPrismFrac_regressed"
)

ordering_config = "config02"

# "right" appends ranked baselines; "mixed" ranks everything together
baseline_order_mode = "right"

show_outliers = FALSE

figure_width = 20
figure_height = 5

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig3e_data_generation_comparison_boxplot"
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
summary_df = bind_rows(summary_list[dataset_include], .id = "dataset")

eval_configs = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "eval_configs.txt"))

## prepare plotting data ----

config_keep = eval_configs %>%
  filter(config_id %in% config_include) %>%
  select(config_id, expected_truth_type)

selected_summary = summary_df %>%
  inner_join(config_keep, by = "config_id") %>%
  filter(
    truth_type == expected_truth_type,
    group %in% top_n_group_include
  )

plot_source = selected_summary %>%
  filter(method %in% method_include)

# With avg_cor, each mean uses n_genes_used_for_avg_cor non-NA correlations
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

# Baselines are separate method rows, summarized independently of CTSE gene sets.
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
      group,
      method = names(baseline_include)[
        match(method, unname(baseline_include))
      ],
      config_id,
      cor = .data[[metric_col]],
      source_type = "Bulk baseline"
    )
}

rm(selected_summary)

plot_long = bind_rows(method_df, baseline_df) %>%
  filter(is.finite(cor))

# Pair finite cell-type summaries between configurations for each method and gene group
paired_keys = plot_long %>%
  distinct(dataset, cell_type, group, method, source_type, config_id) %>%
  count(dataset, cell_type, group, method, source_type) %>%
  filter(n == length(config_include)) %>%
  select(-n)

plot_df = plot_long %>%
  inner_join(
    paired_keys,
    by = c("dataset", "cell_type", "group", "method", "source_type")
  ) %>%
  mutate(
    config_id = factor(config_id, levels = config_include),
    group = factor(group, levels = top_n_group_include)
  )

pair_coverage = plot_df %>%
  distinct(dataset, cell_type, group, method, source_type) %>%
  count(group, method, source_type, name = "n_paired_observations")

# Average the retained cell-type means within each dataset
# Each resulting row is one observation used in a boxplot
dataset_score = plot_df %>%
  group_by(dataset, group, method, source_type, config_id) %>%
  summarise(
    mean_cor = mean(cor),
    n_cell_types = n(),
    .groups = "drop"
  )

## method order ----

# Average gene groups within each dataset, then give equal weight to datasets
# Order methods by the mean score for ordering_config
method_score = dataset_score %>%
  group_by(dataset, method, source_type, config_id) %>%
  summarise(mean_cor = mean(mean_cor), .groups = "drop") %>%
  group_by(method, source_type, config_id) %>%
  summarise(
    median_cor = median(mean_cor),
    mean_cor = mean(mean_cor),
    n_observations = n(),
    n_datasets = n_distinct(dataset),
    .groups = "drop"
  )

ordering_score = method_score %>%
  filter(as.character(config_id) == ordering_config) %>%
  arrange(desc(mean_cor), method)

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

plot_df$method = factor(plot_df$method, levels = method_levels)
dataset_score$method = factor(dataset_score$method, levels = method_levels)
method_score$method = factor(method_score$method, levels = method_levels)
ordering_score$method = factor(ordering_score$method, levels = method_levels)
method_score = arrange(method_score, method, config_id)
ordering_score = arrange(ordering_score, method)

## plot ----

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

metric_axis_labels = c(
  "avg_cor" = "Mean cell-type Spearman correlation per dataset",
  "avg_cor_with_NA_penalty" = paste(
    "Mean cell-type Spearman correlation per dataset",
    "(NA-penalized)"
  )
)

metric_caption = if (metric_col == "avg_cor_with_NA_penalty") {
  paste(
    "For both CTSE methods and bulk baselines, remaining NA correlations",
    "are replaced with zero after excluding truth-side non-evaluable genes."
  )
} else {
  NULL
}

p = ggplot(dataset_score, aes(x = method, y = mean_cor, fill = config_id)) +
  geom_boxplot(
    width = 0.72,
    position = position_dodge2(
      width = 0.82,
      preserve = "single",
      padding = 0.08
    ),
    outlier.shape = if (show_outliers) 19 else NA,
    outlier.size = 0.8,
    linewidth = 0.25,
    color = "gray25"
  ) +
  facet_wrap(
    ~ group,
    nrow = 1,
    labeller = labeller(group = top_n_labels)
  ) +
  scale_fill_manual(
    values = config_palette[config_include],
    breaks = config_include,
    labels = config_labels[config_include],
    drop = FALSE
  ) +
  labs(
    x = "Method",
    y = metric_axis_labels[[metric_col]],
    fill = "Configuration",
    caption = metric_caption
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    axis.text.y = element_text(size = 9),
    axis.title.x = element_text(size = 11),
    axis.title.y = element_text(size = 11),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 10),
    legend.position = "bottom",
    strip.background = element_rect(fill = "white"),
    strip.text = element_text(size = 10),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    plot.caption = element_text(hjust = 0, size = 8)
  )

rm(
  summary_list, summary_df, eval_configs, config_keep,
  plot_source, method_df, baseline_df, plot_long, paired_keys,
  ctse_order, baseline_order, method_levels, top_n_labels,
  metric_axis_labels, metric_caption
)



## export figure ----

p_out=gridExtra::grid.arrange(grobs = lapply(
  list(p),
  egg::set_panel_size,
  width = unit(4.2, "cm"),
  height = unit(3.2, "cm")),nrow = 1
)

ggsave(
  file.path(output_dir, "fig3e.pdf"),
  plot = p_out,
  width = figure_width,
  height = figure_height
)


## export source data ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")

write.table(
  dataset_score,
  file = file.path(source_data_dir, "fig3e_source_data.txt"),
  sep = "\t",
  quote = F,
  row.names = FALSE
)

