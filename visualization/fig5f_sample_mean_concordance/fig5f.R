# Dataset-level expression-specificity score heatmap (config01)

# each gene's score measures whether inferred mean expression preserves the truth ordering across matched cell types, using sample_mean summaries
# e.g., whether the truth ordering B_cell > T_cell > Myeloid is preserved by the method
# agreement between cell-type pairs is weighted by their absolute truth expression difference
# scores range from -1 to 1: 1 means all non-tied truth relationships are preserved, -1 means all are reversed; inferred ties contribute zero
# scores require finite truth and inferred means across all matched cell types, with nonconstant truth means

# heatmap values average finite gene-level scores among truth genes with in_indep_ref == TRUE, indicating membership in the assigned refPhi.RDS phi.cs gene set
# missing genes and undefined scores are excluded from the average; finite zero and negative scores are included
# coverage per dataset is the number of genes with finite scores divided by all genes in this truth/refPhi overlap
# the right bar averages coverage equally across seven datasets; missing CIBERSORTx results for PBMC_1k1k contribute zero coverage
# methods are ordered by decreasing mean heatmap score, giving each available dataset equal weight
# gene counts and coverage fractions are recorded in fig5f_coverage_source_data.txt
# fig5f_figS6_source_data.txt retains all truth genes and method scores, including NA, with in_indep_ref identifying the overlap used here

library(ComplexHeatmap)
library(circlize)
library(grid)


## settings ----

dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_1k1k",
  "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023"
)

# This controls both the column-split order and the dataset-column order
tissue_include = c(
  "Blood",
  "Brain",
  "Tumor"
)

dataset_display_labels = c(
  "BRCA_Bassez2021" = "BRCA_Bassez2021",
  "CRC_Pelka2021" = "CRC_Pelka2021",
  "LUAD_Kim2020" = "LUAD_Kim2020",
  "PBMC_1k1k" = "PBMC_1k1k",
  "PBMC_Perez2022" = "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023" = "Brain_Mathys2023",
  "ROSMAP_AD92_Xiong2023" = "Brain_Xiong2023"
)

dataset_colors = c(
  "PBMC_1k1k" = "#ed7471",
  "PBMC_Perez2022" = "#f4a52e",
  "ROSMAP_AD430_Mathys2023" = "#9bba43",
  "ROSMAP_AD92_Xiong2023" = "#758fb0",
  "BRCA_Bassez2021" = "#82ced2",
  "CRC_Pelka2021" = "#fbd46d",
  "LUAD_Kim2020" = "#F8B9C2"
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

ordering_score_summary_filename =
  "truth_weighted_ordering_score_summary_list.RDS"


ordering_score_breaks = c(0, 0.3, 1)
ordering_score_palette = c(
  "#FFFFFF",
  "#ffebeb",
  "#ff4e4e"
)
na_color = "#E5E5E5"
tile_text_size = 8


# The bar averages dataset-specific truth/refPhi-overlap coverage fractions, with equal weight per dataset
# An unavailable method has zero finite scores and contributes zero coverage for that dataset
show_coverage_annotation = TRUE
show_dataset_coverage_jitter = FALSE
coverage_jitter_width = 0.006
coverage_bar_fill = "#EAEAEA"
coverage_bar_border = "#737373"
coverage_point_color = "#303030"
coverage_point_size_mm = 0.8
coverage_bar_width_cm = 1.2
coverage_jitter_width_cm = 1.6

minimum_figure_width = 10
figure_width_per_dataset = 0.9
figure_height = 6.5

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig5f_sample_mean_concordance"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

export_figure = T


## repository inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

summary_path = file.path(
  repo_root,
  "benchmark_summary",
  "sample_mean_comparision_summary",
  ordering_score_summary_filename
)

ordering_score_summary_list = readRDS(summary_path)

dataset_info = read_repository_table(
  file.path(
    repo_root,
    "DALE_Eval",
    "configs",
    "benchmark_dataset_info.txt"
  )
)

missing_datasets = setdiff(
  dataset_include,
  names(ordering_score_summary_list)
)
if (length(missing_datasets) > 0L) {
  stop(
    "Ordering-score summary is missing datasets: ",
    paste(missing_datasets, collapse = ", ")
  )
}

missing_dataset_labels = setdiff(
  dataset_include,
  names(dataset_display_labels)
)
if (length(missing_dataset_labels) > 0L) {
  stop(
    "Missing display labels for: ",
    paste(missing_dataset_labels, collapse = ", ")
  )
}


## dataset annotations and order ----

dataset_meta = unique(dataset_info[
  dataset_info$dataset %in% dataset_include,
  c("dataset", "tissue"),
  drop = FALSE
])

dataset_tissue_counts = table(dataset_meta$dataset)
invalid_dataset_tissue = names(dataset_tissue_counts)[
  dataset_tissue_counts != 1L
]
if (
  nrow(dataset_meta) != length(dataset_include) ||
  length(invalid_dataset_tissue) > 0L
) {
  stop("Expected one tissue annotation for every selected dataset")
}

unexpected_tissues = setdiff(dataset_meta$tissue, tissue_include)
if (length(unexpected_tissues) > 0L) {
  stop(
    "Selected datasets contain tissues absent from tissue_include: ",
    paste(unexpected_tissues, collapse = ", ")
  )
}

dataset_meta$dataset_input_order = match(
  dataset_meta$dataset,
  dataset_include
)
dataset_meta$tissue = factor(
  dataset_meta$tissue,
  levels = tissue_include
)
dataset_meta = dataset_meta[
  order(dataset_meta$tissue, dataset_meta$dataset_input_order),
  ,
  drop = FALSE
]
dataset_meta$dataset_label =
  unname(dataset_display_labels[dataset_meta$dataset])
rownames(dataset_meta) = dataset_meta$dataset

dataset_order = dataset_meta$dataset


## dataset-method summaries within the truth/refPhi gene overlap ----

summary_rows = vector(
  "list",
  length(dataset_include) * length(method_include)
)
row_index = 0L

for (dataset_name in dataset_include) {
  # Keep the full summary table for documentation; restrict only plotted summaries.
  score_table = ordering_score_summary_list[[dataset_name]]
  n_truth_genes = nrow(score_table)
  in_indep_ref = score_table$in_indep_ref
  n_overlap_genes = sum(in_indep_ref)
  
  for (method_name in method_include) {
    row_index = row_index + 1L
    
    scores = if (method_name %in% colnames(score_table)) {
      as.numeric(score_table[[method_name]])
    } else {
      rep(NA_real_, n_truth_genes)
    }
    finite_scores = is.finite(scores)
    finite_overlap_scores = finite_scores & in_indep_ref
    
    summary_rows[[row_index]] = data.frame(
      dataset = dataset_name,
      method = method_name,
      mean_ordering_score = if (any(finite_overlap_scores)) {
        mean(scores[finite_overlap_scores])
      } else {
        NA_real_
      },
      n_genes_total_overlap = n_overlap_genes,
      n_genes_with_score_overlap = sum(finite_overlap_scores),
      gene_coverage_fraction_overlap = if (n_overlap_genes > 0L) {
        sum(finite_overlap_scores) / n_overlap_genes
      } else {
        NA_real_
      },
      n_genes_total_all_truth = n_truth_genes,
      n_genes_with_score_all_truth = sum(finite_scores),
      gene_coverage_fraction_all_truth = if (n_truth_genes > 0L) {
        sum(finite_scores) / n_truth_genes
      } else {
        NA_real_
      },
      stringsAsFactors = FALSE
    )
  }
}

plot_df = do.call(rbind, summary_rows)
plot_df$tissue = dataset_meta[
  plot_df$dataset,
  "tissue"
]
plot_df$dataset_label = unname(
  dataset_display_labels[plot_df$dataset]
)
rownames(plot_df) = NULL

# Export only the counts used for displayed truth/refPhi-overlap coverage.
# Missing or undefined scores reduce the numerator; finite zero and negative scores count.
# The coverage bar is the arithmetic mean of these fractions across datasets,
# with equal dataset weighting and NA fractions omitted.
coverage_df = data.frame(
  dataset = plot_df$dataset,
  tissue = plot_df$tissue,
  method = plot_df$method,
  n_genes_truth_refPhi_overlap = plot_df$n_genes_total_overlap,
  n_genes_with_finite_score_in_refPhi_overlap = plot_df$n_genes_with_score_overlap,
  gene_coverage_fraction = plot_df$gene_coverage_fraction_overlap,
  stringsAsFactors = FALSE
)

dataset_method_summary = plot_df


## overall method order ----

method_ranking_rows = lapply(method_include, function(method_name) {
  x = dataset_method_summary[
    dataset_method_summary$method == method_name,
    ,
    drop = FALSE
  ]
  finite_dataset_scores = is.finite(x$mean_ordering_score)
  
  data.frame(
    method = method_name,
    overall_ordering_score = if (any(finite_dataset_scores)) {
      mean(
        x$mean_ordering_score,
        na.rm = TRUE
      )
    } else {
      NA_real_
    },
    mean_gene_coverage = mean(
      x$gene_coverage_fraction_overlap,
      na.rm = TRUE
    ),
    n_datasets_total = nrow(x),
    n_datasets_with_score = sum(finite_dataset_scores),
    stringsAsFactors = FALSE
  )
})

method_ranking = do.call(rbind, method_ranking_rows)
method_ranking = method_ranking[order(
  !is.finite(method_ranking$overall_ordering_score),
  -method_ranking$overall_ordering_score,
  method_ranking$method
), ]
rownames(method_ranking) = NULL
method_order = method_ranking$method


## heatmap and coverage matrices ----

ordering_score_matrix = matrix(
  NA_real_,
  nrow = length(method_include),
  ncol = length(dataset_include),
  dimnames = list(method_include, dataset_include)
)

gene_coverage_matrix = ordering_score_matrix
complete_gene_count_matrix = ordering_score_matrix

matrix_index = cbind(
  match(plot_df$method, rownames(ordering_score_matrix)),
  match(plot_df$dataset, colnames(ordering_score_matrix))
)
ordering_score_matrix[matrix_index] =
  plot_df$mean_ordering_score
gene_coverage_matrix[matrix_index] =
  plot_df$gene_coverage_fraction_overlap
complete_gene_count_matrix[matrix_index] =
  plot_df$n_genes_with_score_overlap

ordering_score_matrix = ordering_score_matrix[
  method_order,
  dataset_order,
  drop = FALSE
]
gene_coverage_matrix = gene_coverage_matrix[
  method_order,
  dataset_order,
  drop = FALSE
]
complete_gene_count_matrix = complete_gene_count_matrix[
  method_order,
  dataset_order,
  drop = FALSE
]

column_meta = dataset_meta[
  colnames(ordering_score_matrix),
  ,
  drop = FALSE
]
column_split = factor(
  column_meta$tissue,
  levels = tissue_include
)

method_coverage_summary = data.frame(
  method = rownames(gene_coverage_matrix),
  mean_gene_coverage = rowMeans(
    gene_coverage_matrix,
    na.rm = TRUE
  ),
  n_datasets = rowSums(is.finite(gene_coverage_matrix)),
  stringsAsFactors = FALSE
)
rownames(method_coverage_summary) =
  method_coverage_summary$method

ordering_score_col_fun = colorRamp2(
  ordering_score_breaks,
  ordering_score_palette
)


## dataset top annotation ----

dataset_top_annotation = HeatmapAnnotation(
  dataset = factor(
    colnames(ordering_score_matrix),
    levels = colnames(ordering_score_matrix)
  ),
  col = list(dataset = dataset_colors),
  simple_anno_size = unit(3, "mm"),
  show_annotation_name = FALSE,
  show_legend = TRUE,
  annotation_legend_param = list(
    dataset = list(
      at = colnames(ordering_score_matrix),
      labels = unname(
        dataset_display_labels[colnames(ordering_score_matrix)]
      )
    )
  )
)

## optional coverage row annotation ----

coverage_bar_annotation = NULL
coverage_jitter_annotation = NULL
coverage_row_annotation = NULL
coverage_annotation_args = NULL
coverage_jitter_matrix = gene_coverage_matrix

if (show_coverage_annotation) {
  coverage_bar_annotation = anno_barplot(
    method_coverage_summary$mean_gene_coverage,
    which = "row",
    border = TRUE,
    baseline = 0,
    ylim = c(0, 1),
    gp = gpar(
      fill = coverage_bar_fill,
      col = coverage_bar_border
    ),
    bar_width = 0.8,
    add_numbers = FALSE,
    width = unit(coverage_bar_width_cm, "cm"),
    axis_param = list(
      at = c(0, 0.5, 1),
      labels = c("0", "0.5", "1"),
      labels_rot = 90
    )
  )
  
  coverage_annotation_args = list(
    "Avg coverage" = coverage_bar_annotation
  )
  
  if (show_dataset_coverage_jitter) {
    jitter_offsets = seq(
      -coverage_jitter_width,
      coverage_jitter_width,
      length.out = ncol(coverage_jitter_matrix)
    )
    coverage_jitter_matrix = sweep(
      coverage_jitter_matrix,
      2L,
      jitter_offsets,
      FUN = "+"
    )
    coverage_jitter_matrix[
      coverage_jitter_matrix < 0
    ] = 0
    coverage_jitter_matrix[
      coverage_jitter_matrix > 1
    ] = 1
    
    coverage_jitter_annotation = anno_points(
      coverage_jitter_matrix,
      which = "row",
      ylim = c(0, 1),
      pch = 16,
      size = unit(coverage_point_size_mm, "mm"),
      gp = gpar(col = coverage_point_color),
      width = unit(coverage_jitter_width_cm, "cm"),
      axis_param = list(
        at = c(0, 0.5, 1),
        labels = c("0", "0.5", "1"),
        labels_rot = 90
      )
    )
    coverage_annotation_args[["Dataset coverage"]] =
      coverage_jitter_annotation
  }
  
  coverage_annotation_args$annotation_name_rot = 90
  coverage_annotation_args$annotation_name_gp =
    gpar(fontsize = 8)
  
  coverage_row_annotation = do.call(
    rowAnnotation,
    coverage_annotation_args
  )
}


## heatmap ----

h = Heatmap(
  ordering_score_matrix,
  name = "ordering_score",
  col = ordering_score_col_fun,
  na_col = na_color,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  height = unit(5.4, "cm"),
  width = unit(9.5, "cm"),
  column_split = column_split,
  column_gap = unit(2, "mm"),
  column_title = "%s",
  column_title_gp = gpar(fontsize = 10, fontface = "bold"),
  column_labels = column_meta$dataset_label,
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = 8),
  show_column_names = F,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 9),
  rect_gp = gpar(col = "white", lwd = 0.5),
  top_annotation = dataset_top_annotation,
  right_annotation = coverage_row_annotation,
  heatmap_legend_param = list(
    at = ordering_score_breaks,
    labels = format(ordering_score_breaks, trim = TRUE),
    title = "Expression specificity score",
    direction = "horizontal",
    title_position = "leftcenter"
  ),
  layer_fun = function(j, i, x, y, width, height, fill) {
    values = ordering_score_matrix[cbind(i, j)]
    keep = is.finite(values)
    
    grid.text(
      sprintf("%.2f", values[keep]),
      x[keep],
      y[keep],
      gp = gpar(fontsize = tile_text_size, col = "black")
    )
  }
)

annotation_width = if (show_coverage_annotation) {
  coverage_bar_width_cm +
    if (show_dataset_coverage_jitter) {
      coverage_jitter_width_cm
    } else {
      0
    }
} else {
  0
}

figure_width = max(
  minimum_figure_width,
  figure_width_per_dataset * ncol(ordering_score_matrix) +
    annotation_width
)

rm(
  missing_datasets, missing_dataset_labels,
  dataset_tissue_counts, invalid_dataset_tissue, unexpected_tissues,
  summary_rows, method_ranking_rows, matrix_index,
  ordering_score_col_fun, coverage_annotation_args
)


## export figure ----

if (export_figure) {
  pdf(
    file.path(output_dir, "fig5f.pdf"),
    width = figure_width,
    height = figure_height
  )
  draw(
    h,
    heatmap_legend_side = "bottom"
  )
  dev.off()
}


## export source data ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")

heatmap_source = data.frame(
  method = rownames(ordering_score_matrix),
  ordering_score_matrix,
  row.names = NULL,
  check.names = FALSE
)

# Export every truth gene for Fig. 5f and Fig. S6; the flag defines Fig. 5f's eligible overlap.
source_data = do.call(rbind, lapply(dataset_order, function(dataset_name) {
  score_table = ordering_score_summary_list[[dataset_name]]
  
  data.frame(
    dataset = dataset_name,
    gene = rownames(score_table),
    score_table[, method_order, drop = FALSE],
    in_indep_ref = score_table$in_indep_ref,
    row.names = NULL,
    check.names = FALSE
  )
}))


write.table(
  heatmap_source,
  file = file.path(source_data_dir, "fig5f_heatmap_values.txt"),
  sep = "\t",
  quote = F,
  row.names = FALSE
)


write.table(
  source_data,
  file = file.path(source_data_dir, "fig5f_figS6_source_data.txt"),
  sep = "\t",
  quote = F,
  row.names = FALSE
)


write.table(
  coverage_df,
  file = file.path(source_data_dir, "fig5f_coverage_source_data.txt"),
  sep = "\t",
  quote = F,
  row.names = FALSE
)

