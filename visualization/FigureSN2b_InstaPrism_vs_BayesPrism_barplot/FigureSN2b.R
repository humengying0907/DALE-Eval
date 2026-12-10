# Raw versus normalized InstaPrism performance across seven datasets 

# each bar represents one dataset-cell_type mean cor for top 1000 indep ref derived marker genes
# error bars extend one sample SD of the contributing gene correlations above and below each mean

library(dplyr)
library(ggplot2)
library(grid)


## settings ----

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

method_include = c("InstaPrism", "InstaPrism_raw")
method_labels = c("InstaPrism" = "InstaPrism", "InstaPrism_raw" = "BayesPrism")
method_colors = c("InstaPrism" = "#F8766D", "InstaPrism_raw" = "#56B4E9")

# Choose one of top_10, top_30, top_100, top_300, top_1000, top_3000, top_10000, or all_genes.
gene_group_include = "top_1000"
if (length(gene_group_include) != 1L) {
  stop("Choose exactly one gene group for the paired barplot")
}

# Standardized LUAD cell-type names to exclude from the barplot.
luad_cell_type_exclude = c("Epithelial", "Plasma_B", "DC", "NK")

bar_width = 0.7
errorbar_width = 0.2
# Base total width before applying dataset-specific width multipliers.
panel_total_width_cm = 22
dataset_width_multipliers = c("PBMC_Perez2022" = 1.10)
panel_height_cm = 3
figure_width = 15
figure_height = 4

# output_dir = "/Users/humengying0907/Desktop/Visualization/FigureSN2b_InstaPrism_vs_BayesPrism_barplot"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"
export_figure = TRUE


## paths ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)
source_data_dir = file.path(repo_root, "visualization", "Source_data")
source_data_path = file.path(source_data_dir, "figSN2_source_data.txt")


## load shared source data ----

source_data = if (file.exists(source_data_path)) {
  read_repository_table(source_data_path)
} else {
  NULL
}

if (!"sd_cor" %in% names(source_data)) {
  stop(
    "Shared source data with an sd_cor column required: ", source_data_path, "\n",
    "Run visualization/FigureSN2a_InstaPrism_vs_BayesPrism_lineplot/FigureSN2a.R ",
    "with export_source_data = TRUE first.",
    call. = FALSE
  )
}


## panel-b plotting data ----

plot_df = source_data %>%
  filter(
    dataset %in% dataset_include,
    method %in% method_include,
    group == gene_group_include,
    !(dataset == "LUAD_Kim2020" & cell_type %in% luad_cell_type_exclude)
  ) %>%
  mutate(
    dataset = factor(dataset, levels = dataset_include),
    method = factor(method, levels = method_include)
  )

# Separate dataset/cell-type positions allow the same cell type to have different
# bar-height ranks in different datasets while retaining its original tick label.
cell_type_order = plot_df %>%
  filter(method == "InstaPrism") %>%
  arrange(dataset, desc(avg_cor), cell_type) %>%
  transmute(
    dataset,
    cell_type,
    InstaPrism_avg_cor = avg_cor,
    cell_type_id = paste(dataset, cell_type, sep = "__")
  )

plot_df = plot_df %>%
  left_join(
    cell_type_order %>% select(dataset, cell_type, cell_type_id),
    by = c("dataset", "cell_type")
  ) %>%
  mutate(
    cell_type_id = factor(cell_type_id, levels = cell_type_order$cell_type_id)
  ) %>%
  arrange(dataset, cell_type_id, method)

cell_type_labels = setNames(cell_type_order$cell_type, cell_type_order$cell_type_id)


## paired barplot ----

pd = position_dodge(width = bar_width)

p = ggplot(plot_df, aes(x = cell_type_id, y = avg_cor, fill = method)) +
  geom_col(width = bar_width, position = pd, na.rm = TRUE) +
  geom_errorbar(
    aes(ymin = avg_cor - sd_cor, ymax = avg_cor + sd_cor),
    width = errorbar_width,
    position = pd,
    na.rm = TRUE
  ) +
  scale_fill_manual(
    name = "Method",
    values = method_colors,
    breaks = method_include,
    labels = method_labels,
    drop = FALSE
  ) +
  scale_x_discrete(labels = cell_type_labels) +
  facet_grid(
    ~ dataset,
    scales = "free_x",
    space = "free_x",
    labeller = labeller(dataset = dataset_labels)
  ) +
  labs(x = "", y = "Spearman cor") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = element_text(size = 9),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 9),
    strip.background = element_rect(fill = "white"),
    strip.text.x = element_text(size = 8),
    strip.text.y = element_text(size = 9),
    legend.position = "bottom"
  )


## panel sizing ----

# Set base panel dimensions, then apply each dataset's width adjustment.
fix_panel_size = function(p, total_width, total_height, width_multipliers) {
  g = ggplotGrob(p)
  panels = grepl("^panel", g$layout$name)
  panel_cols = sort(unique(g$layout$l[panels]))
  panel_rows = unique(g$layout$t[panels])

  relative_width = as.numeric(g$widths[panel_cols])
  relative_width = relative_width / sum(relative_width)
  width_multiplier = unname(width_multipliers[levels(droplevels(p$data$dataset))])
  width_multiplier[is.na(width_multiplier)] = 1
  g$widths[panel_cols] = total_width * relative_width * width_multiplier

  relative_height = as.numeric(g$heights[panel_rows])
  relative_height = relative_height / sum(relative_height)
  g$heights[panel_rows] = total_height * relative_height

  g
}

p_sized = fix_panel_size(
  p,
  total_width = unit(panel_total_width_cm, "cm"),
  total_height = unit(panel_height_cm, "cm"),
  width_multipliers = dataset_width_multipliers
)

p_out = gridExtra::grid.arrange(grobs = list(p_sized))

rm(pd)


## export figure ----

if (export_figure) {
  ggsave(
    file.path(output_dir, "FigureSN2b_InstaPrism_vs_BayesPrism.pdf"),
    plot = p_out,
    width = figure_width,
    height = figure_height
  )
}

