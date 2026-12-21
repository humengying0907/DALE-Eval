# Scatter plot comparing CTSE gene correlations under two data-generation settings

# each point represents one dataset-cell_type pair for one method or bulk baseline, colored by cell-type abundance group
# coordinates show average finite gene-level Spearman correlations over the top 1,000 independent-reference marker genes per cell type, after overlap and truth-side eligibility filtering
# x: config01 wcpm evaluated against meancpm truth
# y: config02 sumcount normalized to CPM evaluated against sumcount_cpm truth
# only dataset-cell_type pairs with finite average correlations in both settings are retained

library(ggplot2)
library(grid)


## settings ----

config_x = "config01"
config_y = "config02"

x_axis_label = "Spearman cor (linear mixing)"
y_axis_label = "Spearman cor (sumcount)"

top_group = "top_1000"
metric_col = "avg_cor"

dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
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

# Display labels mapped to baseline method names in the summary RDS
baseline_include = c(
  "bulk" = "bulk",
  "bulk_regressed" = "bulk_InstaPrismFrac_regressed"
)

# "right" appends ranked baselines; "mixed" ranks everything together
baseline_order_mode = "right"

abundance_palette = c(
  "high_abundance" = "#ed7471",
  "medium_abundance" = "#f4a52e",
  "low_abundance" = "#9bba43"
)

tissue_levels = c("Blood", "Blood_refined", "Brain", "Tumor")

axis_limits = c(-0.25, 1)
axis_breaks = c(-0.2, 0, seq(0.2, 1, by = 0.2))

plot_title = "Impact of data generation assumptions on gene correlation"

figure_width = 16
figure_height = 3

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig3b_data_generation_comparison_scatter"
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

summary_df = do.call(rbind, lapply(dataset_include, function(dataset) {
  x = summary_list[[dataset]]
  x$dataset = dataset
  x
}))
rownames(summary_df) = NULL

eval_configs = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "eval_configs.txt"))

dataset_info = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "benchmark_dataset_info.txt"))

## prepare plotting data ----

config_keep = eval_configs[
  eval_configs$config_id %in% c(config_x, config_y),
  c("config_id", "expected_truth_type")
]

selected_summary = merge(summary_df, config_keep, by = "config_id")
selected_summary = selected_summary[
  selected_summary$truth_type == selected_summary$expected_truth_type &
    selected_summary$group == top_group,
]

plot_source = selected_summary[
  selected_summary$method %in% method_include,
]

summary_columns = c(
  "dataset",
  "cell_type",
  "method",
  "config_id",
  metric_col,
  "n_genes_evaluable",
  "n_genes_used_for_avg_cor"
)
method_df = plot_source[, summary_columns]
colnames(method_df)[colnames(method_df) == metric_col] = "cor"
method_df$source_type = "CTSE method"

# Read baseline method rows for each configuration and match the dataset/cell-type
# combinations represented by the selected CTSE methods in that configuration.
baseline_df = method_df[0, ]
if (length(baseline_include) > 0) {
  baseline_df = selected_summary[
    selected_summary$method %in% unname(baseline_include),
    summary_columns
  ]
  baseline_df = merge(
    baseline_df,
    unique(plot_source[, c("dataset", "cell_type", "config_id")]),
    by = c("dataset", "cell_type", "config_id")
  )
  colnames(baseline_df)[colnames(baseline_df) == metric_col] = "cor"
  baseline_df$method = names(baseline_include)[
    match(baseline_df$method, unname(baseline_include))
  ]
  baseline_df$source_type = rep("Bulk baseline", nrow(baseline_df))
  baseline_df = baseline_df[, colnames(method_df)]
}

rm(selected_summary)

plot_long = rbind(method_df, baseline_df)
plot_long = plot_long[is.finite(plot_long$cor), ]

pair_columns = setdiff(names(plot_long), "config_id")
x_df = plot_long[plot_long$config_id == config_x, pair_columns]
y_df = plot_long[plot_long$config_id == config_y, pair_columns]
colnames(x_df)[colnames(x_df) == "cor"] = "cor_x"
colnames(y_df)[colnames(y_df) == "cor"] = "cor_y"

# The two truth profiles can yield different evaluable and contributing gene counts.
plot_df = merge(
  x_df,
  y_df,
  by = c("dataset", "cell_type", "method", "source_type"),
  suffixes = paste0("_", c(config_x, config_y))
)

annotation = aggregate(
  ct_abundance ~ dataset + cell_type + tissue,
  data = dataset_info,
  FUN = mean
)
plot_df = merge(plot_df, annotation, by = c("dataset", "cell_type"))

# Abundance groups use the mean testing-sample cell fraction
# Low <=10%, medium >10% to 25%, high >25%
plot_df$ct_abundance_group = ifelse(
  plot_df$ct_abundance > 0.25,
  "high_abundance",
  ifelse(
    plot_df$ct_abundance > 0.10,
    "medium_abundance",
    "low_abundance"
  )
)
plot_df$ct_abundance_group = factor(
  plot_df$ct_abundance_group,
  levels = names(abundance_palette)
)
plot_df$tissue = factor(plot_df$tissue, levels = tissue_levels)

## method order ----

# First average cell-type means within each dataset, then take the median across datasets
# Order methods by the median score for the y-axis configuration
dataset_score = aggregate(
  cbind(cor_x, cor_y) ~ dataset + method + source_type,
  data = plot_df,
  FUN = mean
)

method_score = aggregate(
  cbind(cor_x, cor_y) ~ method + source_type,
  data = dataset_score,
  FUN = median
)
colnames(method_score)[colnames(method_score) == "cor_x"] = "median_config_x"
colnames(method_score)[colnames(method_score) == "cor_y"] = "median_config_y"
method_score = method_score[
  order(-method_score$median_config_y, method_score$method),
]

ctse_order = method_score$method[method_score$source_type == "CTSE method"]
baseline_order = method_score$method[
  method_score$source_type == "Bulk baseline"
]

method_levels = if (baseline_order_mode == "right") {
  c(ctse_order, baseline_order)
} else {
  method_score$method
}

plot_df$method = factor(plot_df$method, levels = method_levels)
method_score$method = factor(method_score$method, levels = method_levels)
method_score = method_score[order(method_score$method), ]

## plot ----

abundance_labels = c(
  "low_abundance" = "Low (<=10%)",
  "medium_abundance" = "Medium (10-25%)",
  "high_abundance" = "High (>25%)"
)

p = ggplot(plot_df, aes(x = cor_x, y = cor_y)) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "longdash",
    color = "gray55"
  ) +
  geom_point(
    aes(color = ct_abundance_group, shape = tissue),
    size = 1,
    alpha = 0.88,
    stroke = 0.55
  ) +
  facet_wrap(~ method, nrow = 1) +
  scale_color_manual(
    values = abundance_palette,
    breaks = names(abundance_palette),
    labels = abundance_labels,
    drop = FALSE
  ) +
  scale_x_continuous(breaks = axis_breaks) +
  scale_y_continuous(breaks = axis_breaks) +
  coord_equal(xlim = axis_limits, ylim = axis_limits) +
  labs(
    x = x_axis_label,
    y = y_axis_label,
    color = "Cell-type abundance",
    shape = "Tissue",
    title = plot_title
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1,size = 8),
    axis.text.y = element_text(size = 8),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 9),
    strip.background = element_rect(fill = "white"),
    strip.text = element_text(size = 8),
    legend.position = "bottom",
    plot.title = element_text(hjust = 0.5)
  )

rm(
  summary_list, summary_df, eval_configs, dataset_info,
  config_keep, plot_source, summary_columns, method_df, baseline_df, plot_long, pair_columns,
  x_df, y_df, annotation, ctse_order, baseline_order, method_levels,
  abundance_labels
)



## export figure ----

p_out=gridExtra::grid.arrange(grobs = lapply(
  list(p),
  egg::set_panel_size,
  width = unit(2, "cm"),
  height = unit(1.8, "cm")),nrow = 1
)

ggsave(
  file.path(output_dir, "fig3b.pdf"),
  plot = p_out,
  width = figure_width,
  height = figure_height
)


## export source data ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")

colnames(plot_df)[colnames(plot_df) == "cor_x"] = paste0("cor_", config_x)
colnames(plot_df)[colnames(plot_df) == "cor_y"] = paste0("cor_", config_y)
count_columns = grep("^n_genes_", names(plot_df), value = TRUE)
plot_df = plot_df[, c(setdiff(names(plot_df), count_columns), count_columns)]

write.table(
  plot_df,
  file = file.path(source_data_dir, "fig3b_source_data.txt"),
  sep = "\t",
  quote = F,
  row.names = FALSE
)
