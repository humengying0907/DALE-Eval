# Gene-level CTSE performance across top n marker-gene groups

# each point represents one dataset-cell_type-method mean gene-level Spearman correlation within a gene group
# results are restricted to cell types matched between indep ref and truth
# top n genes are ranked by indep ref derived limma coefficients, then overlapped with each method's output and filtered for truth-side eligibility
# all_genes uses each method or baseline's own correlation-table genes after truth-side eligibility filtering
# missing genes and undefined correlations are excluded from each average, so contributing gene counts can differ between methods
# bulk_regressed denotes bulk regressed on config01 InstaPrism-inferred fractions

library(dplyr)
library(ggplot2)
library(grid)


## settings ----

config_include = "config01"
truth_type_include = "meancpm"
metric_col = "avg_cor"

dataset_include = c(
  "PBMC_1k1k",
  "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023",
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020"
)

dataset_labels = c(
  "PBMC_1k1k" = "PBMC_1k1k",
  "PBMC_Perez2022" = "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023" = "Brain_Mathys2023",
  "ROSMAP_AD92_Xiong2023" = "Brain_Xiong2023",
  "BRCA_Bassez2021" = "BRCA_Bassez2021",
  "CRC_Pelka2021" = "CRC_Pelka2021",
  "LUAD_Kim2020" = "LUAD_Kim2020"
)

top_n_group_include = c(
  "top_10",
  "top_30",
  "top_100",
  "top_300",
  "top_1000",
  "top_3000",
  "top_10000",
  "all_genes"
)

top_n_group_labels = c(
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

method_levels = c(method_include, "bulk", "bulk_regressed")

panel_width_cm = 2.5
panel_height_cm = 2.2
figure_width = 12
figure_height = 19

# output_dir = "/Users/humengying0907/Desktop/Visualization/FigureS3_top_n_gene_summary"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

export_source_data = TRUE
export_figure = TRUE


## paths and inputs ----

# Run from the repository root or visualization/FigureS3_top_n_gene_summary.
repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)
source_data_dir = file.path(repo_root, "visualization", "Source_data")
source_data_path = file.path(source_data_dir, "figS3_source_data.txt")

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


## load or prepare source data ----

source_data_exists = file.exists(source_data_path)

if (source_data_exists) {
  plot_source = read_repository_table(source_data_path)
} else {
  summary_list = readRDS(summary_rds_path)
  summary_df = bind_rows(summary_list[dataset_include], .id = "dataset")

  dataset_info = read_repository_table(dataset_info_path)

  dataset_annotation = dataset_info %>%
    filter(dataset %in% dataset_include) %>%
    select(dataset, cell_type, tissue, ct_abundance) %>%
    distinct()

  plot_source = summary_df %>%
    filter(
      config_id == config_include,
      truth_type == truth_type_include,
      group %in% top_n_group_include,
      method %in% c(method_include, baseline_include)
    ) %>%
    inner_join(
      dataset_annotation,
      by = c("dataset", "cell_type")
    ) %>%
    mutate(
      method = recode(
        method,
        "bulk_InstaPrismFrac_regressed" = "bulk_regressed"
      )
    )

  rm(summary_list, summary_df, dataset_info, dataset_annotation)
}


## plotting data ----

plot_source = plot_source %>%
  filter(
    dataset %in% dataset_include,
    method %in% method_levels,
    group %in% top_n_group_include
  )

matched_cell_types = plot_source %>%
  filter(method %in% method_include) %>%
  distinct(dataset, cell_type)

plot_source = plot_source %>%
  semi_join(matched_cell_types, by = c("dataset", "cell_type")) %>%
  arrange(
    match(dataset, dataset_include),
    match(method, method_levels),
    cell_type,
    match(group, top_n_group_include)
  )

rm(matched_cell_types)

plot_df = plot_source %>%
  mutate(spearman_cor = .data[[metric_col]]) %>%
  filter(
    is.finite(spearman_cor),
    is.finite(ct_abundance)
  ) %>%
  mutate(
    method = factor(method, levels = method_levels),
    group = factor(group, levels = top_n_group_include),
    dataset_label = factor(
      dataset_labels[dataset],
      levels = unname(dataset_labels[dataset_include])
    )
  )


## plot ----

pd = position_dodge(width = 0.1)

p = ggplot(
  plot_df,
  aes(
    x = group,
    y = spearman_cor,
    group = cell_type,
    color = ct_abundance
  )
) +
  geom_line(position = pd) +
  geom_point(position = pd, size = 1) +
  facet_grid(
    method ~ dataset_label,
    drop = FALSE
  ) +
  scale_x_discrete(
    limits = top_n_group_include,
    labels = top_n_group_labels,
    drop = FALSE
  ) +
  scale_color_gradient(
    low = "#56B1F7",
    high = "#132B43"
  ) +
  labs(
    x = "Top specifically-expressed gene group",
    y = "Spearman cor",
    color = "Cell-type abundance"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    axis.text.y = element_text(size = 7),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 9),
    strip.background = element_rect(fill = "white"),
    strip.text.x = element_text(size = 8),
    strip.text.y = element_text(size = 8),
    plot.title = element_text(hjust = 0.5, size = 12),
    legend.position = "right"
  )

p_out = gridExtra::grid.arrange(
  grobs = lapply(
    list(p),
    egg::set_panel_size,
    width = unit(panel_width_cm, "cm"),
    height = unit(panel_height_cm, "cm")
  )
)

## export source data ----
plot_source = plot_source %>%
  select(
    dataset,
    method,
    cell_type,
    group,
    avg_cor,
    n_genes_evaluable,
    n_genes_used_for_avg_cor,
    n_eval_samples,
    config_id,
    tissue,
    ct_abundance
  )

if (export_source_data && !source_data_exists) {
  write.table(
    plot_source,
    source_data_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
}


## export figure ----

if (export_figure) {
  ggsave(
    file.path(output_dir, "FigureS3_top_n_gene_summary.pdf"),
    plot = p_out,
    width = figure_width,
    height = figure_height
  )
}
