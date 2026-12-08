# Trade-off between sample retention rate and gene cor with different frac cutoff choices

# example shown for NK from PBMC_1k1k in InstaPrism
# samples are filtered by inferred NK fractions using cutoffs on the x axis (> cutoff); cutoff 0 applies no additional filtering
# left axis: percentage of samples retained after filtering
# right axis: average gene cor across top 1,000 indep ref derived marker genes, calculated using retained samples

library(dplyr)
library(ggplot2)


## settings ----

dataset_include = "PBMC_1k1k"
config_include = "config01"
method_include = "InstaPrism"
gene_group_include = "top_1000"
cell_type_include = "NK"
frac_cutoff_include = c(0, 0.001, 0.01, 0.03, 0.05, 0.1, 0.15)

# Correlation range on the right axis; sample retention uses 0-100% on the left.
cor_axis_limits = c(0.45, 0.9)
retention_color = "#4BA3FF"
correlation_color = "#0050A0"

figure_width = 9
figure_height = 7
export_figure = TRUE


## paths and inputs ----

# Run from the repository root or visualization/fig8b_frac_cutoff_tradeoff
repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)
summary_path = file.path(
  repo_root,
  "benchmark_summary",
  "fraction_cutoff_summary",
  "InstaPrism_fraction_cutoff_summary.RDS"
)

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig8b_frac_cutoff_tradeoff"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

fraction_cutoff_summary = readRDS(summary_path)


## data preparation ----

plot_df = fraction_cutoff_summary %>%
  filter(
    dataset %in% dataset_include,
    config_id %in% config_include,
    method %in% method_include,
    group == gene_group_include,
    cell_type %in% cell_type_include,
    frac_cutoff %in% frac_cutoff_include
  ) %>%
  mutate(
    cell_type = factor(cell_type, levels = cell_type_include),
    frac_cutoff = factor(frac_cutoff, levels = frac_cutoff_include)
  ) %>%
  arrange(cell_type, frac_cutoff)

# Map the selected Spearman range onto the percentage axis; the right axis reverses this mapping
cor_scale = 100 / diff(cor_axis_limits)


## plotting ----

p = ggplot(plot_df, aes(x = frac_cutoff, group = 1)) +
  geom_line(aes(y = pct_kept, color = "Samples kept"), linewidth = 0.8) +
  geom_point(aes(y = pct_kept, color = "Samples kept"), size = 2) +
  geom_line(
    aes(
      y = (avg_cor - cor_axis_limits[1]) * cor_scale,
      color = "Average gene correlation"
    ),
    linewidth = 0.8,
    na.rm = TRUE
  ) +
  geom_point(
    aes(
      y = (avg_cor - cor_axis_limits[1]) * cor_scale,
      color = "Average gene correlation"
    ),
    size = 2,
    na.rm = TRUE
  ) +
  facet_wrap(~ cell_type, ncol = 2) +
  scale_y_continuous(
    name = "Samples kept (%)",
    limits = c(0, 100),
    breaks = seq(0, 100, by = 25),
    sec.axis = sec_axis(
      transform = ~ . / cor_scale + cor_axis_limits[1],
      name = "Average Spearman correlation"
    )
  ) +
  scale_color_manual(
    values = c(
      "Samples kept" = retention_color,
      "Average gene correlation" = correlation_color
    ),
    breaks = c("Samples kept", "Average gene correlation"),
    name = NULL
  ) +
  labs(x = "InstaPrism fraction cutoff") +
  theme_classic() +
  theme(
    axis.title.y = element_text(color = retention_color, margin = margin(r = 10)),
    axis.title.y.right = element_text(color = correlation_color, margin = margin(l = 10)),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major = element_line(color = "grey85", linewidth = 0.4),
    strip.background = element_rect(fill = "white"),
    legend.position = "bottom"
  )

p


## export figure ----

if (export_figure) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  ggsave(
    file.path(output_dir, "fig8b.pdf"),
    plot = p,
    width = figure_width,
    height = figure_height
  )
}


## export source data ----

# Source data use meancpm truth.
source_data = plot_df %>%
  select(
    dataset, config_id, method, cell_type, group, frac_cutoff,
    n_samples_baseline, n_samples, pct_kept, n_genes_used, avg_cor
  )

source_data_dir = file.path(repo_root, "visualization", "Source_data")

write.table(
  source_data,
  file.path(source_data_dir, "fig8b_source_data.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)
