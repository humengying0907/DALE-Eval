# Independent-reference versus self-reference CTSE performance by cell type

# Each point represents one dataset-cell_type pair for a method or bulk baseline and data-generation setting
# x: average gene-level Spearman correlation using a self reference; y: average gene-level Spearman correlation using an independent reference
# Points are colored by cell-type abundance group
# Top 1,000 genes are selected by decreasing self-reference limma coefficients, then restricted to genes present in both reference settings and evaluable in truth
# Undefined correlations are excluded separately for each reference setting, so contributing gene counts can differ
# wcpm comparison (config01 vs config07): 44 points per method, except CIBERSORTx (39; missing four PBMC_1k1k cell types and LUAD_Kim2020_DC)
# sumcount comparison (config02 vs config08): 33 points per method, except TCA (31; missing LUAD_Kim2020_DC and LUAD_Kim2020_Fibroblasts)

library(dplyr)
library(ggplot2)
library(grid)


## settings ----

top_group = "top_1000"
metric_col = "avg_cor"

# wcpm includes these seven datasets for config01/config07 comparisons
wcpm_dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_1k1k",
  "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023"
)

# sumcount includes these five datasets for config02/config08 comparisons
# PBMC_1k1k has no sumcount comparison
sumcount_dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_Perez2022",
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
  "bulk_InstaPrismFrac_regressed"
)

# "right" appends bulk regressed; "mixed" ranks everything together
baseline_order_mode = "right"

data_generation_levels = c("wcpm", "sumcount")
data_generation_labels = c(
  "wcpm" = "wcpm",
  "sumcount" = "sumcount"
)

tissue_levels = c("Blood", "Brain", "Tumor")

abundance_palette = c(
  "low_abundance" = "#9bba43",
  "medium_abundance" = "#f4a52e",
  "high_abundance" = "#ed7471"
)
abundance_labels = c(
  "low_abundance" = "Low (<=10%)",
  "medium_abundance" = "Medium (10-25%)",
  "high_abundance" = "High (>25%)"
)

axis_limits = c(-0.25, 1)
axis_breaks = c(-0.2, 0, seq(0.2, 1, by = 0.2))

figure_width = 16
figure_height = 6

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig4a_ref_type_comparison_scatter"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

## paths and inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

wcpm_summary_list = readRDS(file.path(
  repo_root,
  "benchmark_summary",
  "ref_type_comparison_summary",
  "config01_vs_config07_self_top_genes_summary_list.RDS"
))
sumcount_summary_list = readRDS(file.path(
  repo_root,
  "benchmark_summary",
  "ref_type_comparison_summary",
  "config02_vs_config08_self_top_genes_summary_list.RDS"
))

dataset_info = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "benchmark_dataset_info.txt"))


ref_assignment = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "benchmark_ref_assignment.txt"))

indep_mapping = read_repository_table(file.path(repo_root, "Indep_scReference", "cell_type_mapping.txt"))


## prepare plotting data ----

# Map the assigned independent reference's target cell types to the standardized plot names
indep_cell_types = indep_mapping %>%
  inner_join(ref_assignment, by = c("dataset", "indep_ref")) %>%
  transmute(dataset, cell_type_raw = target_cell_type) %>%
  inner_join(
    dataset_info %>% select(dataset, cell_type_raw, cell_type),
    by = c("dataset", "cell_type_raw")
  ) %>%
  distinct(dataset, cell_type)

# Cell-type abundance is the mean cell fraction across testing samples
dataset_annotation = dataset_info %>%
  group_by(dataset, cell_type, tissue) %>%
  summarise(
    ct_abundance = mean(ct_abundance),
    .groups = "drop"
  )

# For each method, selected top-N genes must be present in both reference-type results and truth-evaluable
# wcpm pairs config01 with config07 using meancpm truth
# Retain a point only when both the config01 and config07 means are finite
wcpm_df = bind_rows(wcpm_summary_list, .id = "dataset") %>%
  filter(
    dataset %in% wcpm_dataset_include,
    group == top_group,
    method %in% method_include
  ) %>%
  transmute(
    dataset,
    cell_type,
    method,
    group,
    indep_cor = .data[[paste0(metric_col, "_config01")]],
    self_cor = .data[[paste0(metric_col, "_config07")]],
    data_generation = "wcpm",
    n_genes_evaluable,
    n_genes_used_for_avg_cor_indep = n_genes_used_for_avg_cor_config01,
    n_genes_used_for_avg_cor_self = n_genes_used_for_avg_cor_config07
  ) %>%
  filter(
    is.finite(indep_cor),
    is.finite(self_cor)
  )

# sumcount pairs config02 with config08 using sumcount_cpm truth
# Retain a point only when both the config02 and config08 means are finite
sumcount_df = bind_rows(sumcount_summary_list, .id = "dataset") %>%
  filter(
    dataset %in% sumcount_dataset_include,
    group == top_group,
    method %in% method_include
  ) %>%
  transmute(
    dataset,
    cell_type,
    method,
    group,
    indep_cor = .data[[paste0(metric_col, "_config02")]],
    self_cor = .data[[paste0(metric_col, "_config08")]],
    data_generation = "sumcount",
    n_genes_evaluable,
    n_genes_used_for_avg_cor_indep = n_genes_used_for_avg_cor_config02,
    n_genes_used_for_avg_cor_self = n_genes_used_for_avg_cor_config08
  ) %>%
  filter(
    is.finite(indep_cor),
    is.finite(self_cor)
  )

# Both inputs contain only finite reference-type pairs for each method or baseline
# Apply the same independent-reference target cell-type scope to every method and the baseline
# Each data-generation setting is paired separately
# Abundance groups: low <=10%, medium >10% to 25%, high >25%
plot_df = bind_rows(wcpm_df, sumcount_df) %>%
  semi_join(indep_cell_types, by = c("dataset", "cell_type")) %>%
  inner_join(dataset_annotation, by = c("dataset", "cell_type")) %>%
  filter(tissue %in% tissue_levels) %>%
  mutate(
    ct_abundance_group = case_when(
      ct_abundance > 0.25 ~ "high_abundance",
      ct_abundance > 0.10 ~ "medium_abundance",
      TRUE ~ "low_abundance"
    ),
    ct_abundance_group = factor(
      ct_abundance_group,
      levels = names(abundance_palette)
    ),
    tissue = factor(tissue, levels = tissue_levels),
    data_generation = factor(
      data_generation,
      levels = data_generation_levels
    )
  )

## method order ----

# Average independent-reference correlations across available cell-type/data-generation rows within each dataset
# Then average dataset scores equally to order methods
dataset_score = plot_df %>%
  group_by(dataset, method) %>%
  summarise(
    mean_indep_cor = mean(indep_cor),
    .groups = "drop"
  )

method_score = dataset_score %>%
  group_by(method) %>%
  summarise(
    mean_indep_cor = mean(mean_indep_cor),
    n_datasets = n_distinct(dataset),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_indep_cor), method)

ctse_order = method_score %>%
  filter(method != "bulk_InstaPrismFrac_regressed") %>%
  pull(method)

method_levels = if (baseline_order_mode == "right") {
  c(ctse_order, "bulk_InstaPrismFrac_regressed")
} else {
  method_score$method
}

method_labels = setNames(method_levels, method_levels)
method_labels["bulk_InstaPrismFrac_regressed"] = "bulk_regressed"

plot_df$method = factor(plot_df$method, levels = method_levels)
method_score$method = factor(method_score$method, levels = method_levels)
method_score = arrange(method_score, method)


## point coverage ----

# These notes describe the default top_1000 and avg_cor settings
# CIBERSORTx LUAD_Kim2020 DC is absent from wcpm because all 1000 evaluated config01 gene correlations are undefined
# TCA LUAD_Kim2020 DC and Fibroblasts are absent from sumcount because config08 has no exported CTSE files for them
# PBMC_1k1k has no paired CIBERSORTx wcpm points
# PBMC_1k1k EPICunmix contributes four paired wcpm points: B_cell, Myeloid, NK, and T_cell
# ROSMAP_AD430_Mathys2023 contributes wcpm points only for all methods and the baseline
# Available points are retained for each method; missing pairs do not remove valid points from other methods
point_counts = table(plot_df$dataset, plot_df$method)
point_counts_by_data_generation = with(
  plot_df,
  table(dataset, method, data_generation)
)


## plot ----

p = ggplot(plot_df, aes(x = self_cor, y = indep_cor)) +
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
    stroke = 0.35
  ) +
  facet_grid(
    rows = vars(data_generation),
    cols = vars(method),
    labeller = labeller(
      data_generation = data_generation_labels,
      method = method_labels
    ),
    drop = FALSE
  ) +
  scale_color_manual(
    values = abundance_palette,
    breaks = names(abundance_palette),
    labels = abundance_labels,
    drop = FALSE
  ) +
  
  # Show only -0.2, 0.2, 0.6, 1.0 on both axes
  scale_x_continuous(
    breaks = c(-0.2, 0.2, 0.6, 1.0),
    labels = c("-0.2", "0.2", "0.6", "1.0")
  ) +
  scale_y_continuous(
    breaks = c(-0.2, 0.2, 0.6, 1.0),
    labels = c("-0.2", "0.2", "0.6", "1.0")
  ) +
  
  coord_equal(
    xlim = axis_limits,
    ylim = axis_limits
  ) +
  labs(
    x = "Spearman cor (self reference)",
    y = "Spearman cor (indep reference)",
    color = "Cell-type abundance",
    shape = "Tissue"
  ) +
  guides(
    color = guide_legend(nrow = 1, byrow = TRUE),
    shape = guide_legend(nrow = 1, byrow = TRUE)
  ) +
  theme_bw() +
  theme(
    # Rotate x-axis labels 45 degrees
    axis.text.x = element_text(
      size = 8,
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    axis.text.y = element_text(size = 8),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 9),
    legend.position = "bottom",
    strip.background = element_rect(fill = "white"),
    strip.text.x = element_text(size = 8),
    strip.text.y = element_text(size = 9, angle = 0),
    panel.grid.minor = element_blank()
  )

rm(
  wcpm_summary_list, sumcount_summary_list,
  dataset_info, dataset_annotation, ref_assignment, indep_mapping,
  wcpm_df, sumcount_df,
  ctse_order, method_levels, method_labels
)

## export figure ----

p_out=gridExtra::grid.arrange(grobs = lapply(
  list(p),
  egg::set_panel_size,
  width = unit(2, "cm"),
  height = unit(1.8, "cm")),nrow = 1
)

ggsave(
  file.path(output_dir, "fig4a.pdf"),
  plot = p_out,
  width = figure_width,
  height = figure_height
)


## export source data ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")

# Both references share the evaluable set but can have different finite correlations.
write.table(
  relocate(plot_df, starts_with("n_genes_"), .after = last_col()),
  file = file.path(source_data_dir, "fig4a_source_data.txt"),
  sep = "\t",
  quote = F,
  row.names = FALSE
)


