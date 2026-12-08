# Marker-gene mean expression across testing samples for one dataset

# Each tile shows the mean of log1p-transformed expression for linear-scale inputs (Truth, InstaPrism, Unico, ENIGMAtrace, ENIGMAL2)
# and the mean of exported CTSE estimates for methods already on a transformed scale (bMIND, EPICunmix, TCA, BLUE, scTAPE)
# full source sample mean file available at Benchmarking_obj/<dataset>/deconv_performance/ <config_slug>__truth-<truth_type>/sample_mean

library(dplyr)
library(ggplot2)
library(grid)


## settings ----

# dataset_include = "ROSMAP_AD92_Xiong2023"
dataset_include = "PBMC_1k1k"
config_include = "config01"

# Keep this selection synchronized with Fig. 5d when changing its dataset or
# marker genes. Exactly one marker gene is shown for each target cell type
# ROSMAP_AD92_Xiong2023 markers
# marker_genes = c(
#   "Exc" = "NPTX1",
#   "Inh" = "GAD2",
#   "Ast" = "AQP4",
#   "Mic" = "CSF1R",
#   "Oli" = "MOBP",
#   "Opc" = "CSPG4",
#   "Vas" = "CLDN5"
# )

# PBMC_1k1k markers
marker_genes = c(
  "T_cell" = "CD3G",
  "NK" = "NCR1",
  "B_cell" = "MS4A1",
  "Myeloid" = "FCAR"
)

# Match the Fig. 5d source order. A selected source without a sample-mean file
# remains in the figure as a grey NA panel
source_include = c(
  "Truth",
  "InstaPrism",
  "EPICunmix",
  "bMIND",
  "Unico",
  "ENIGMAtrace",
  "TCA",
  "ENIGMAL2",
  "BLUE",
  "scTAPE"
)

# Fixed limits are intentionally user-controlled because sample-mean scales
# differ across methods. Values outside these limits are color-squished but
# retain their original printed value
expression_limits = c(1, 8)
expression_palette = c(
  "low" = "#FFFFFF",
  "high" = "#70ADDE"
)

tile_text_size = 2
panel_width_cm = 2.75
panel_height_cm = 2.5
figure_width = 25
figure_height = 4.5

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig5g_sample_mean_heatmap"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

export_figure = TRUE


## paths and inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

if (
  length(marker_genes) < 2L ||
  is.null(names(marker_genes)) ||
  anyNA(marker_genes) ||
  any(!nzchar(marker_genes)) ||
  any(!nzchar(names(marker_genes))) ||
  anyDuplicated(names(marker_genes)) ||
  anyDuplicated(marker_genes)
) {
  stop("marker_genes must name one non-empty gene for at least two cell types")
}

if (anyDuplicated(source_include) || !"Truth" %in% source_include) {
  stop("source_include must contain unique sources including Truth")
}

if (
  length(expression_limits) != 2L ||
  any(!is.finite(expression_limits)) ||
  expression_limits[[1]] >= expression_limits[[2]]
) {
  stop("expression_limits must contain two increasing finite values")
}

source_repository_module("config_helpers.R", repo_root = repo_root)

config_row = read_deconv_config(config_include, repo_root = repo_root)

eval_configs = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "eval_configs.txt"))
eval_config = eval_configs[
  eval_configs$config_id == config_include,
  ,
  drop = FALSE
]
if (nrow(eval_config) != 1L) {
  stop("Expected exactly one evaluation config for ", config_include)
}
expected_truth_type = eval_config$expected_truth_type[[1]]

performance_slug = paste0(
  config_slug(config_row),
  "__truth-",
  expected_truth_type
)

method_sample_mean_dir = file.path(
  repo_root,
  "Benchmarking_obj",
  dataset_include,
  "deconv_performance",
  performance_slug,
  "sample_mean"
)

truth_sample_mean_path = file.path(
  repo_root,
  "Benchmarking_obj",
  dataset_include,
  "deconv_performance",
  paste0("truth_", expected_truth_type),
  "sample_mean",
  "Z_truth.txt"
)

dataset_info = read_repository_table(
  file.path(
    repo_root,
    "DALE_Eval",
    "configs",
    "benchmark_dataset_info.txt"
  )
)


## load sample-mean matrices ----

truth_sample_mean = suppressWarnings(read_numeric_matrix(truth_sample_mean_path))

method_include = setdiff(source_include, "Truth")
method_paths = file.path(
  method_sample_mean_dir,
  paste0(method_include, ".txt")
)
names(method_paths) = method_include

method_sample_mean_list = lapply(method_paths, function(path) {
  if (file.exists(path)) {
    suppressWarnings(read_numeric_matrix(path))
  } else {
    NULL
  }
})

sample_mean_list = c(
  list("Truth" = truth_sample_mean),
  method_sample_mean_list
)
sample_mean_list = sample_mean_list[source_include]


## order selected cell types by truth abundance ----

cell_type_meta = dataset_info %>%
  filter(
    dataset == dataset_include,
    cell_type_raw %in% names(marker_genes)
  ) %>%
  group_by(cell_type = cell_type_raw) %>%
  summarise(
    truth_abundance = sum(ct_abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(truth_abundance), cell_type)

missing_cell_types = setdiff(names(marker_genes), cell_type_meta$cell_type)
if (length(missing_cell_types) > 0L) {
  stop(
    "Selected cell types lack truth-abundance annotations: ",
    paste(missing_cell_types, collapse = ", ")
  )
}

cell_type_levels = cell_type_meta$cell_type
marker_genes = marker_genes[cell_type_levels]


## construct one marker-gene sample-mean matrix per source ----

build_marker_sample_mean_matrix = function(source_name) {
  source_matrix = sample_mean_list[[source_name]]
  marker_matrix = matrix(
    NA_real_,
    nrow = length(cell_type_levels),
    ncol = length(cell_type_levels),
    dimnames = list(unname(marker_genes), cell_type_levels)
  )
  
  source_available = !is.null(source_matrix)
  coverage_rows = vector("list", length(cell_type_levels))
  
  for (i in seq_along(cell_type_levels)) {
    target_cell_type = cell_type_levels[[i]]
    marker_gene = marker_genes[[target_cell_type]]
    gene_available = source_available &&
      marker_gene %in% rownames(source_matrix)
    
    available_cell_types = character(0)
    if (gene_available) {
      available_cell_types = intersect(
        cell_type_levels,
        colnames(source_matrix)
      )
      marker_matrix[i, available_cell_types] = source_matrix[
        marker_gene,
        available_cell_types
      ]
    }
    
    coverage_rows[[i]] = data.frame(
      source = source_name,
      target_cell_type = target_cell_type,
      marker_gene = marker_gene,
      source_available = source_available,
      gene_available = gene_available,
      n_cell_types_expected = length(cell_type_levels),
      n_cell_types_available = length(available_cell_types),
      n_finite_sample_means = sum(is.finite(marker_matrix[i, ])),
      stringsAsFactors = FALSE
    )
  }
  
  list(
    matrix = marker_matrix,
    coverage = bind_rows(coverage_rows)
  )
}

sample_mean_result_list = lapply(
  source_include,
  build_marker_sample_mean_matrix
)
names(sample_mean_result_list) = source_include

sample_mean_matrix_list = lapply(
  sample_mean_result_list,
  `[[`,
  "matrix"
)

gene_coverage = bind_rows(lapply(
  sample_mean_result_list,
  `[[`,
  "coverage"
))


## reshape heatmap data ----

heatmap_df = bind_rows(lapply(source_include, function(source_name) {
  marker_matrix = sample_mean_matrix_list[[source_name]]
  
  data.frame(
    source = source_name,
    marker_gene = rep(
      rownames(marker_matrix),
      times = ncol(marker_matrix)
    ),
    comparison_cell_type = rep(
      colnames(marker_matrix),
      each = nrow(marker_matrix)
    ),
    sample_mean = as.vector(marker_matrix),
    stringsAsFactors = FALSE
  )
})) %>%
  mutate(
    source = factor(source, levels = source_include),
    target_cell_type = names(marker_genes)[
      match(marker_gene, unname(marker_genes))
    ],
    marker_gene = factor(
      marker_gene,
      levels = rev(unname(marker_genes))
    ),
    comparison_cell_type = factor(
      comparison_cell_type,
      levels = cell_type_levels
    )
  )


## heatmaps ----

heatmap_plot_list = lapply(source_include, function(source_name) {
  source_df = heatmap_df %>% filter(source == source_name)
  
  p = ggplot(
    source_df,
    aes(
      x = comparison_cell_type,
      y = marker_gene,
      fill = sample_mean
    )
  ) +
    geom_tile(color = "white") +
    geom_text(
      aes(label = ifelse(is.finite(sample_mean), round(sample_mean, 1), "")),
      size = tile_text_size
    ) +
    scale_fill_gradient(
      limits = expression_limits,
      low = expression_palette[["low"]],
      high = expression_palette[["high"]],
      oob = scales::squish,
      na.value = "grey90",
      name = "Sample mean"
    ) +
    ggtitle(source_name) +
    labs(x = NULL, y = NULL) +
    guides(
      fill = guide_colorbar(
        barwidth = unit(3, "mm"),
        barheight = unit(23, "mm"),
        ticks.linewidth = 0.3
      )
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 12),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
      axis.text.y = element_text(size = 9),
      panel.grid = element_blank(),
      legend.text = element_text(size = 7),
      legend.title = element_text(size = 8)
    )
  
  if (source_name != tail(source_include, 1)) {
    p = p + guides(fill = "none")
  }
  
  p
})
names(heatmap_plot_list) = source_include

p_out = gridExtra::grid.arrange(
  grobs = lapply(
    heatmap_plot_list,
    egg::set_panel_size,
    width = unit(panel_width_cm, "cm"),
    height = unit(panel_height_cm, "cm")
  ),
  nrow = 1,
  top = dataset_include
)

rm(
  config_row, eval_configs, eval_config,
  performance_slug, method_sample_mean_dir, truth_sample_mean_path,
  dataset_info, method_include, method_paths, truth_sample_mean,
  method_sample_mean_list, sample_mean_list, missing_cell_types,
  cell_type_levels, sample_mean_result_list
)


## export figure ----

if (export_figure) {
  ggsave(
    file.path(output_dir, "fig5g.pdf"),
    plot = p_out,
    width = figure_width,
    height = figure_height
  )
}


## export source data ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")

source_data = heatmap_df %>%
  select(marker_gene, target_cell_type, comparison_cell_type, source, sample_mean) %>%
  tidyr::pivot_wider(
    names_from = source,
    values_from = sample_mean
  )

write.table(
  source_data,
  file = file.path(source_data_dir, "fig5g_source_data.txt"),
  sep = "\t",
  quote = F,
  row.names = FALSE,
  na = "NA"
)
