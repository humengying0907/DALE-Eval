# InstaPrism CTSE performance for coarse and refined PBMC cell types across top n gene groups (config01)

library(dplyr)
library(ggplot2)
library(grid)


## settings ----

config_include = "config01"
truth_type_include = "meancpm"
method_include = "InstaPrism"

dataset_include = c("PBMC_1k1k", "PBMC_Perez2022")
dataset_labels = c(
  "PBMC_1k1k" = "PBMC_1k1k",
  "PBMC_Perez2022" = "PBMC_Perez2022"
)

dataset_map = data.frame(
  source_dataset = c(
    "PBMC_1k1k", "PBMC_refined_1k1k",
    "PBMC_Perez2022", "PBMC_refined_Perez2022"
  ),
  dataset = rep(dataset_include, each = 2),
  granularity = rep(c("Coarse", "Refined"), times = 2),
  stringsAsFactors = FALSE
)

cell_type_map = list(
  T_cell = c("CD4_T", "CD8_T", "gd_T"),
  Myeloid = c("CD14_Mono", "CD16_Mono", "DC"),
  B_cell = c("B_cell", "Plasma_B")
)

gene_group_include = c(
  "top_10", "top_30", "top_100", "top_300",
  "top_1000", "top_3000", "top_10000", "all_genes"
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

coarse_color = "#b1b1b1"
refined_colors = c("#ed7471", "#f4ae9a", "#fbd46d")
y_limits = c(0, 1)
panel_width_cm = 3
panel_height_cm = 2.8
figure_width = 10
figure_height = 6

# output_dir = "/Users/humengying0907/Desktop/Visualization/FigureSN3a_coarse_refined_PBMC_lineplot"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"
export_source_data = TRUE
export_figure = TRUE


## paths ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)
summary_rds_path = file.path(
  repo_root, "benchmark_summary", "ctse_spearman_cor_summary",
  "spearman_by_top_genes_summary_list.RDS"
)
source_data_dir = file.path(repo_root, "visualization", "Source_data")
source_data_path = file.path(source_data_dir, "figSN3a_source_data.txt")


## cell-type lineages ----

cell_type_lookup = bind_rows(lapply(names(cell_type_map), function(lineage_name) {
  refined_cell_types = cell_type_map[[lineage_name]]
  data.frame(
    granularity = c("Coarse", rep("Refined", length(refined_cell_types))),
    cell_type = c(lineage_name, refined_cell_types),
    lineage = lineage_name,
    stringsAsFactors = FALSE
  )
}))


## load or prepare source data ----

source_data_exists = file.exists(source_data_path)

if (source_data_exists) {
  source_data = read_repository_table(source_data_path)
} else {
  summary_list = readRDS(summary_rds_path)
  summary_df = bind_rows(summary_list[dataset_map$source_dataset], .id = "source_dataset")

  source_data = summary_df %>%
    filter(
      config_id == config_include,
      truth_type == truth_type_include,
      method == method_include,
      group %in% gene_group_include
    ) %>%
    inner_join(dataset_map, by = "source_dataset") %>%
    semi_join(cell_type_lookup, by = c("granularity", "cell_type")) %>%
    select(dataset, method, granularity, cell_type, group, avg_cor) %>%
    arrange(
      match(dataset, dataset_include),
      match(granularity, c("Coarse", "Refined")),
      cell_type,
      match(group, gene_group_include)
    )

  rm(summary_list, summary_df)
}


## plotting data ----

plot_df = source_data %>%
  filter(
    dataset %in% dataset_include,
    method == method_include,
    group %in% gene_group_include
  ) %>%
  inner_join(cell_type_lookup, by = c("granularity", "cell_type")) %>%
  mutate(
    dataset = factor(dataset, levels = dataset_include),
    granularity = factor(granularity, levels = c("Coarse", "Refined")),
    lineage = factor(lineage, levels = names(cell_type_map)),
    group = factor(group, levels = gene_group_include),
    curve = paste(granularity, cell_type, sep = "__")
  ) %>%
  arrange(lineage, dataset, granularity, cell_type, group)


## coarse and refined line plots ----

pd = position_dodge(width = 0.1)
p_list = list()

for (lineage_name in names(cell_type_map)) {
  refined_cell_types = cell_type_map[[lineage_name]]
  curve_order = c(
    paste0("Coarse__", lineage_name),
    paste0("Refined__", refined_cell_types)
  )
  curve_labels = setNames(c(lineage_name, refined_cell_types), curve_order)
  if (lineage_name == "B_cell") {
    curve_labels[c("Coarse__B_cell", "Refined__B_cell")] = c(
      "B_cell (coarse)", "B_cell (refined)"
    )
  }
  curve_colors = setNames(
    c(coarse_color, refined_colors[seq_along(refined_cell_types)]), curve_order
  )
  curve_linetypes = setNames(c("dashed", rep("solid", length(refined_cell_types))), curve_order)
  curve_shapes = setNames(c(16, rep(17, length(refined_cell_types))), curve_order)

  plot_one = plot_df %>%
    filter(lineage == lineage_name) %>%
    mutate(curve = factor(curve, levels = curve_order))

  p = ggplot(plot_one, aes(x = group, y = avg_cor, color = curve, group = curve)) +
    geom_line(aes(linetype = curve), position = pd, linewidth = 0.45, na.rm = TRUE) +
    geom_point(aes(shape = curve), position = pd, size = 1.2, na.rm = TRUE) +
    facet_wrap(
      ~ dataset, nrow = 2, strip.position = "right",
      labeller = labeller(dataset = dataset_labels)
    ) +
    scale_x_discrete(limits = gene_group_include, labels = gene_group_labels, drop = FALSE) +
    scale_color_manual(
      name = NULL, values = curve_colors, breaks = curve_order,
      labels = curve_labels, drop = FALSE
    ) +
    scale_linetype_manual(
      name = NULL, values = curve_linetypes, breaks = curve_order,
      labels = curve_labels, drop = FALSE
    ) +
    scale_shape_manual(
      name = NULL, values = curve_shapes, breaks = curve_order,
      labels = curve_labels, drop = FALSE
    ) +
    scale_y_continuous(breaks = seq(0, 1, by = 0.2)) +
    coord_cartesian(ylim = y_limits) +
    labs(
      title = lineage_name,
      x = "Top specifically expressed genes",
      y = "Mean gene-level Spearman correlation"
    ) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = element_text(size = 8),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12),
      legend.text = element_text(size = 9),
      strip.background = element_rect(fill = "white"),
      strip.text.x = element_text(size = 9),
      strip.text.y = element_text(size = 9),
      plot.title = element_text(hjust = 0.5),
      panel.grid.minor = element_blank(),
      legend.position = "right"
    )

  p_list[[lineage_name]] = p
}

p_out = gridExtra::grid.arrange(
  grobs = lapply(
    p_list,
    egg::set_panel_size,
    width = unit(panel_width_cm, "cm"),
    height = unit(panel_height_cm, "cm")
  ),
  nrow = 1
)

rm(plot_one, pd)


## export figure ----

if (export_figure) {
  ggsave(
    file.path(output_dir, "FigureSN3a_coarse_refined_PBMC_lineplot.pdf"),
    plot = p_out,
    width = figure_width,
    height = figure_height
  )
}


## export source data ----

if (export_source_data && !source_data_exists) {
  write.table(
    source_data,
    source_data_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
}
