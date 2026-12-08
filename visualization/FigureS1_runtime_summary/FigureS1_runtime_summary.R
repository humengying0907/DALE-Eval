# Runtime summary and overview of complexity per deconv task (n genes, n samples)

library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(hdf5r)


## settings ----

config_include = "config01"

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

methods_requiring_reference = c(
  "InstaPrism",
  "EPICunmix",
  "ENIGMAtrace",
  "bMIND",
  "CIBERSORTx",
  "ENIGMAL2",
  "BLUE",
  "scTAPE"
)

tissue_levels = c("Blood", "Brain", "Tumor")
tissue_palette = c(
  "Blood" = "#EF9E9E",
  "Brain" = "#9BB943",
  "Tumor" = "#AAC0D6"
)

runtime_palette = c("#FFFFFF", "#F4B7B7", "#FF2727")
gene_count_palette = c("#FDEAF1", "#F27FAB")
missing_value_label = "x"

heatmap_width_cm = 12
heatmap_height_cm = 6
figure_width = 10
figure_height = 8

# output_dir = "/Users/humengying0907/Desktop/Visualization/FigureS1_runtime_summary"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

export_source_data = TRUE
export_figure = TRUE


## paths and inputs ----

# Run from the repository root or visualization/FigureS1_runtime_summary.
repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)
source_data_dir = file.path(repo_root, "visualization", "Source_data")

source_repository_module("config_helpers.R", repo_root = repo_root)

dataset_info = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "benchmark_dataset_info.txt"))

runtime_summary = readRDS(file.path(
  repo_root, "benchmark_summary", "runtime_summary", "runtime_summary.RDS"
))
gene_export_coverage = readRDS(file.path(
  repo_root, "benchmark_summary", "method_coverage_summary", "gene_export_coverage.RDS"
))


## dataset-level bulk/h5ad gene overlap ----

# Read only the bulk gene-name column, following the coverage summary's input convention.
gene_overlap_source = bind_rows(lapply(dataset_include, function(dataset_name) {
  paths = resolve_deconv_paths(dataset_name, config_include, repo_root = repo_root)
  bulk_genes = unique(read_matrix_gene_names(paths$bulk_path))
  reference_name = basename(paths$ref_dir)
  # Refined PBMC references reuse the broad PBMC processed h5ad.
  source_name = if (reference_name == "PBMC_refined_AIDA2024") {
    "PBMC_AIDA2024"
  } else {
    reference_name
  }
  reference_genes = unique(read_h5ad_gene_names(file.path(
    repo_root, "scRNA_datasets", source_name,
    paste0(source_name, "_processed.h5ad")
  )))
  data.frame(
    dataset = dataset_name,
    n_genes_indep_ref = length(reference_genes),
    n_genes_bulk_indep_ref_overlap = length(intersect(bulk_genes, reference_genes)),
    stringsAsFactors = FALSE
  )
}))


## dataset annotations and ordering ----

dataset_meta = dataset_info %>%
  filter(dataset %in% dataset_include) %>%
  distinct(dataset, tissue, sample_size) %>%
  left_join(
    gene_export_coverage %>%
      filter(dataset %in% dataset_include, method %in% method_include) %>%
      distinct(dataset, n_genes_bulk_input),
    by = "dataset"
  ) %>%
  left_join(gene_overlap_source, by = "dataset") %>%
  mutate(
    dataset_label = unname(dataset_labels[dataset]),
    tissue = factor(tissue, levels = tissue_levels)
  ) %>%
  arrange(sample_size, match(dataset, dataset_include))

dataset_order = dataset_meta$dataset

plot_df = expand_grid(
  dataset = dataset_include,
  method = method_include,
  config_id = config_include
) %>%
  left_join(
    runtime_summary %>%
      filter(config_id == config_include) %>%
      select(dataset, method, config_id, runtime_min),
    by = c("dataset", "method", "config_id")
  ) %>%
  left_join(dataset_meta, by = "dataset")

method_score = plot_df %>%
  group_by(method) %>%
  summarize(
    mean_runtime_min = mean(runtime_min, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(mean_runtime_min, match(method, method_include))

method_order = method_score$method

row_meta = method_score %>%
  mutate(
    requires_reference = method %in% methods_requiring_reference
  )

plot_df = plot_df %>%
  mutate(
    dataset = factor(dataset, levels = dataset_order),
    dataset_label = factor(
      dataset_label,
      levels = dataset_meta$dataset_label
    ),
    method = factor(method, levels = method_order)
  ) %>%
  arrange(method, dataset)

runtime_source = plot_df %>%
  transmute(
    dataset = as.character(dataset),
    method = as.character(method),
    config_id,
    runtime_min
  )

gene_overlap_source = dataset_meta %>%
  transmute(
    dataset,
    dataset_label,
    tissue = as.character(tissue),
    sample_size,
    config_id = config_include,
    n_genes_bulk_input,
    n_genes_indep_ref,
    n_genes_bulk_indep_ref_overlap
  )

rm(dataset_info, runtime_summary, gene_export_coverage)


## heatmap matrices ----

runtime_mat = matrix(
  NA_real_,
  nrow = length(method_order),
  ncol = length(dataset_order),
  dimnames = list(method_order, dataset_order)
)

matrix_index = cbind(
  match(as.character(plot_df$method), method_order),
  match(as.character(plot_df$dataset), dataset_order)
)
runtime_mat[matrix_index] = plot_df$runtime_min
rm(matrix_index)

format_runtime = function(x) {
  ifelse(
    is.na(x),
    missing_value_label,
    ifelse(
      x < 1,
      "<1m",
      ifelse(
        x <= 60,
        paste0(round(x), "m"),
        paste0(round(x / 60, 1), "hr")
      )
    )
  )
}

format_gene_count = function(x) {
  ifelse(
    is.na(x),
    missing_value_label,
    ifelse(
      x >= 1000,
      paste0(round(x / 1000, 1), "k"),
      as.character(x)
    )
  )
}

runtime_label_mat = matrix(
  format_runtime(as.vector(runtime_mat)),
  nrow = nrow(runtime_mat),
  ncol = ncol(runtime_mat),
  dimnames = dimnames(runtime_mat)
)

runtime_color_mat = log10(runtime_mat)
runtime_color_values = runtime_color_mat[is.finite(runtime_color_mat)]
runtime_color_breaks = c(
  min(runtime_color_values),
  median(runtime_color_values),
  max(runtime_color_values)
)
runtime_col_fun = colorRamp2(runtime_color_breaks, runtime_palette)

gene_count_range = range(
  c(
    dataset_meta$n_genes_bulk_input,
    dataset_meta$n_genes_bulk_indep_ref_overlap
  ),
  na.rm = TRUE
)
gene_count_col_fun = colorRamp2(
  gene_count_range,
  gene_count_palette
)

## annotations and heatmap ----

top_anno = HeatmapAnnotation(
  `Sample size` = anno_barplot(
    dataset_meta$sample_size,
    border = FALSE,
    gp = gpar(fill = "#EAEAEA"),
    bar_width = 1,
    add_numbers = TRUE,
    height = unit(1.5, "cm")
  ),
  Tissue = dataset_meta$tissue,
  `Bulk genes` = dataset_meta$n_genes_bulk_input,
  `Bulk genes (n)` = anno_text(
    format_gene_count(dataset_meta$n_genes_bulk_input),
    gp = gpar(fontsize = 8),
    just = "center"
  ),
  `Bulk/ref overlap` = dataset_meta$n_genes_bulk_indep_ref_overlap,
  `Bulk/ref overlap (n)` = anno_text(
    format_gene_count(dataset_meta$n_genes_bulk_indep_ref_overlap),
    gp = gpar(fontsize = 8),
    just = "center"
  ),
  col = list(
    Tissue = tissue_palette,
    `Bulk genes` = gene_count_col_fun,
    `Bulk/ref overlap` = gene_count_col_fun
  ),
  simple_anno_size = unit(4, "mm"),
  gap = unit(1.5, "mm"),
  annotation_name_gp = gpar(fontsize = 9),
  annotation_legend_param = list(
    Tissue = list(
      labels_gp = gpar(fontsize = 8),
      title_gp = gpar(fontsize = 8, fontface = "bold"),
      nrow = 1
    ),
    `Bulk genes` = list(
      labels_gp = gpar(fontsize = 8),
      title_gp = gpar(fontsize = 8, fontface = "bold")
    ),
    `Bulk/ref overlap` = list(
      labels_gp = gpar(fontsize = 8),
      title_gp = gpar(fontsize = 8, fontface = "bold")
    )
  )
)

right_anno = rowAnnotation(
  `Requires reference` = anno_text(
    ifelse(row_meta$requires_reference, "+", ""),
    gp = gpar(fontsize = 11),
    just = "center"
  ),
  annotation_name_rot = 45,
  annotation_name_gp = gpar(fontsize = 9)
)

h = Heatmap(
  runtime_color_mat,
  name = "Runtime",
  col = runtime_col_fun,
  na_col = "#F2F2F2",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_labels = row_meta$method,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 10),
  column_labels = dataset_meta$dataset_label,
  column_title = "Runtime",
  column_title_gp = gpar(fontsize = 11, fontface = "bold"),
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = 10),
  top_annotation = top_anno,
  right_annotation = right_anno,
  show_heatmap_legend = FALSE,
  rect_gp = gpar(col = "#A6A6A6", lwd = 1),
  width = unit(heatmap_width_cm, "cm"),
  height = unit(heatmap_height_cm, "cm"),
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(
      runtime_label_mat[i, j],
      x,
      y,
      gp = gpar(fontsize = 9)
    )
  }
)

rm(runtime_color_values, runtime_color_breaks, gene_count_range)

h


## export source data ----

if (export_source_data) {
  write.table(
    runtime_source,
    file.path(source_data_dir, "figS1_runtime_source_data.txt"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
  write.table(
    gene_overlap_source,
    file.path(source_data_dir, "figS1_gene_overlap_source_data.txt"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
}


## export figure ----

if (export_figure) {
  pdf(
    file.path(output_dir, "FigureS1_runtime_summary.pdf"),
    width = figure_width,
    height = figure_height
  )
  draw(
    h,
    heatmap_legend_side = "bottom",
    annotation_legend_side = "bottom",
    merge_legends = TRUE
  )
  dev.off()
}
