# Scatter plot showing correlation between cell type abundance and gene correlation

# each point represents one dataset-cell_type-method combination
# x: mean truth cell fraction for the given cell type
# y: avg spearman cor over the top 1000 marker genes per cell type for each method
# top n genes are seleted using indep ref derived ranking, then overlapped with truth-side eligibility filtering 
# missing genes and undefined correlations are excluded from each method's average
# gene counts used to calculate this avg_cor can be found in benchmark_summary/ctse_spearman_cor_summary/spearman_by_top_genes_summary_list.RDS
# LOESS curves are fitted separately for each method or baseline within each tissue

library(dplyr)
library(tidyr)
library(ggplot2)
library(grid)


## settings ----

config_include = "config01"
truth_type_include = "meancpm"
gene_group_include = "top_1000"
metric_col = "avg_cor"

# Include or omit bulk and InstaPrism-fraction-regressed bulk in the plot
# Both baselines are always included in the source data export
add_baselines = F

# Select the methods to plot and arrange the legend in this order
# Named colors are taken from my_palette, so subsetting does not change them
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

tissue_levels = c("Blood", "Brain", "Tumor")
loess_span = 1.5

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig2b_cor_by_ct_abundance"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"


## color-code options ----

color_code = c(
  "InstaPrism" = "#F8766D",
  "EPICunmix" = "#f4a52e",
  "Unico" = "#9bba43",
  "ENIGMAtrace" = "#d2a5c2",
  "TCA" = "#00be67",
  "bMIND" = "#ff62bc",
  "ENIGMAL2" = "#3c6f87",
  "CIBERSORTx" = "#efbae6",
  "BLUE" = "#1E88E5",
  "scTAPE" = "#6A3D9A"
)

my_palette = c(
  color_code,
  "bulk" = "#141414",
  "bulk_regressed" = "#777777"
)

my_shapes = c(
  setNames(rep(16, length(method_include)), method_include),
  "bulk" = 17,
  "bulk_regressed" = 17
)

my_linetypes = c(
  setNames(rep("solid", length(method_include)), method_include),
  "bulk" = "dashed",
  "bulk_regressed" = "dashed"
)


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

summary_list = readRDS(summary_rds_path)
summary_df = bind_rows(summary_list, .id = "dataset")

dataset_info = read_repository_table(dataset_info_path)

dataset_annotation = unique(dataset_info[, c(
  "dataset", "cell_type", "tissue", "ct_abundance"
)])


## prepare plotting data ----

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
  filter(
    tissue %in% tissue_levels,
    is.finite(ct_abundance)
  )

plot_source = selected_summary %>%
  filter(method %in% method_include)

by_ct_summary1 = plot_source %>%
  filter(is.finite(.data[[metric_col]]))

# Baselines are separate method rows in the current summary RDS.
# Match the dataset/cell-type combinations represented by the selected CTSE methods.
baseline_summary = selected_summary %>%
  filter(
    method %in% c("bulk", "bulk_InstaPrismFrac_regressed"),
    is.finite(.data[[metric_col]])
  ) %>%
  semi_join(
    plot_source,
    by = c("dataset", "cell_type", "tissue")
  ) %>%
  mutate(
    method = recode(
      method,
      "bulk_InstaPrismFrac_regressed" = "bulk_regressed"
    )
  )

rm(selected_summary)

source_data = bind_rows(by_ct_summary1, baseline_summary) %>%
  select(
    dataset, cell_type, tissue, ct_abundance,
    config_id, group, method, all_of(metric_col)
  )

source_data$method = factor(
  source_data$method,
  levels = c(method_include, "bulk", "bulk_regressed")
)

source_data$tissue = factor(
  source_data$tissue,
  levels = tissue_levels
)

plot_methods = method_include
if (add_baselines) {
  plot_methods = c(plot_methods, "bulk", "bulk_regressed")
}

plot_df = source_data %>%
  filter(method %in% plot_methods)


## plot ----

p = ggplot(
  plot_df,
  aes(x = ct_abundance, y = .data[[metric_col]], color = method)
) +
  geom_point(aes(shape = method)) +
  geom_smooth(
    aes(linetype = method),
    method = "loess",
    span = loess_span,
    se = FALSE,
    linewidth = 0.5
  ) +
  scale_color_manual(
    values = my_palette,
    limits = plot_methods,
    breaks = plot_methods,
    drop = FALSE
  ) +
  scale_shape_manual(
    values = my_shapes,
    limits = plot_methods,
    breaks = plot_methods,
    drop = FALSE
  ) +
  scale_linetype_manual(
    values = my_linetypes,
    limits = plot_methods,
    breaks = plot_methods,
    drop = FALSE
  ) +
  facet_wrap(
    ~ tissue,
    scales = "free_x",
    nrow = 1
  ) +
  labs(
    x = "cell type abundance",
    y = "Spearman cor",
    color = "method",
    shape = "method",
    linetype = "method"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = element_text(size = 10),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 12),
    strip.text.x = element_text(size = 12),
    strip.text.y = element_text(size = 12),
    strip.background = element_blank(),
    legend.position = "right"
  )

p_out = gridExtra::grid.arrange(
  grobs = lapply(
    list(p),
    egg::set_panel_size,
    width = unit(3.67, "cm"),
    height = unit(3.67, "cm")
  )
)


## export figure ----

ggsave(
  file.path(output_dir, "fig2b.pdf"),
  plot = p_out,
  width = 8,
  height = 4
)


## export source data ----

# Source data use meancpm truth.
source_data_dir = file.path(repo_root, "visualization", "Source_data")

write.table(
  source_data,
  file = file.path(source_data_dir, "fig2b_source_data.txt"),
  sep = "\t",
  quote = F,
  row.names = FALSE
)
