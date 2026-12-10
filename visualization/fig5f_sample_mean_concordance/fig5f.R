
# Dataset-level expression-specificity score heatmap (config01)

# each gene's score measures whether inferred mean expression preserves the truth ordering across matched cell types, using sample_mean summaries
# e.g., whether the truth ordering B_cell > T_cell > Myeloid is preserved by the method
# agreement between cell-type pairs is weighted by their absolute truth expression difference
# scores range from -1 to 1: 1 means all non-tied truth relationships are preserved, -1 means all are reversed; inferred ties contribute zero
# scores require finite truth and inferred means across all matched cell types, with nonconstant truth means

# heatmap values average gene expression specificity score over a common gene set: genes present in truth and independent reference
# missing genes and undefined scores are excluded from the average
# coverage per dataset is the number of genes with finite scores divided by all genes in the common gene set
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

# Match the configuration and truth type used to generate the ordering-score summary
config_include = "config01"
truth_type_include = "meancpm"


ordering_score_breaks = c(0, 0.3, 1)
ordering_score_palette = c(
  "#FFFFFF",
  "#ffebeb",
  "#ff4e4e"
)
na_color = "#E5E5E5"
tile_text_size = 8


# Mean coverage across datasets, with individual dataset values overlaid
# An unavailable method has NA coverage and is omitted from bars, points, and error bars
show_coverage_annotation = TRUE
show_coverage_bar = TRUE
show_coverage_points = TRUE
show_coverage_errorbars = F

# "IQR": 25th and 75th percentiles; "minmax": observed minimum and maximum
coverage_error_type = "IQR"

coverage_bar_fill = "#EAEAEA"
coverage_bar_border = "#4f4f4f"
coverage_bar_width_cm = 1.5
coverage_bar_height = 0.8
coverage_error_bar_color = "#4f4f4f"

coverage_point_color = "#4f4f4f"
coverage_point_size_mm = 0.8

# Vertical offsets in units of one method row; coverage values are unchanged
coverage_point_spread = 0.35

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

source_repository_module("config_helpers.R", repo_root = repo_root)

deconv_config = read_deconv_config(config_include, repo_root = repo_root)
performance_slug = paste0(config_slug(deconv_config), "__truth-", truth_type_include)

if (!coverage_error_type %in% c("IQR", "minmax")) {
  stop("coverage_error_type must be IQR or minmax")
}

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

cell_type_mapping = read_repository_table(
  file.path(repo_root, "Indep_scReference", "cell_type_mapping.txt")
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


## dataset-method summaries within the common gene universe ----

summary_rows = vector(
  "list",
  length(dataset_include) * length(method_include)
)
row_index = 0L
gene_universe_list = setNames(
  vector("list", length(dataset_include)),
  dataset_include
)

for (dataset_name in dataset_include) {
  # Keep every gene-level score; restrict only the plotted means and coverage.
  score_table = ordering_score_summary_list[[dataset_name]]
  n_truth_genes = nrow(score_table)
  in_indep_ref = score_table$in_indep_ref

  indep_ref_dir = resolve_indep_ref_dir(dataset_name, repo_root = repo_root)
  bmind_ref_genes = read_matrix_gene_names(
    file.path(indep_ref_dir, "bMIND_profile.csv"),
    sep = ","
  )
  in_bmind_ref = rownames(score_table) %in% bmind_ref_genes

  truth_sample_mean = read_numeric_matrix(file.path(
    repo_root, "Benchmarking_obj", dataset_name, "deconv_performance",
    paste0("truth_", truth_type_include), "sample_mean", "Z_truth.txt"
  ))

  # Match the cell-type selection used by the ordering-score generator.
  indep_ref_cell_types = colnames(read.csv(
    file.path(indep_ref_dir, "rowMeans_sig.csv"),
    row.names = 1,
    nrows = 1L,
    check.names = FALSE
  ))
  dataset_mapping = cell_type_mapping[
    cell_type_mapping$dataset == dataset_name &
      cell_type_mapping$indep_ref == basename(indep_ref_dir),
    ,
    drop = FALSE
  ]
  mapped_cell_types = unique(dataset_mapping$target_cell_type[
    dataset_mapping$indep_ref_cell_type %in% indep_ref_cell_types
  ])
  matched_cell_types = intersect(
    colnames(truth_sample_mean),
    mapped_cell_types[!is.na(mapped_cell_types) & nzchar(mapped_cell_types)]
  )
  if (length(matched_cell_types) < 2L) {
    stop(dataset_name, " has fewer than two matched cell types")
  }

  truth_sample_mean = truth_sample_mean[
    rownames(score_table), matched_cell_types, drop = FALSE
  ]
  truth_evaluable = apply(truth_sample_mean, 1L, function(values) {
    all(is.finite(values)) && length(unique(values)) > 1L
  })
  in_fig5f_universe = in_indep_ref & in_bmind_ref & truth_evaluable
  n_common_genes = sum(in_fig5f_universe)

  gene_universe_list[[dataset_name]] = data.frame(
    gene = rownames(score_table),
    in_indep_ref = in_indep_ref,
    in_bmind_ref = in_bmind_ref,
    truth_evaluable = truth_evaluable,
    in_fig5f_universe = in_fig5f_universe,
    stringsAsFactors = FALSE
  )

  for (method_name in method_include) {
    row_index = row_index + 1L
    method_result_available = method_name %in% colnames(score_table) && file.exists(file.path(
      repo_root, "Benchmarking_obj", dataset_name, "deconv_performance",
      performance_slug, "sample_mean", paste0(method_name, ".txt")
    ))
    
    scores = if (method_name %in% colnames(score_table)) {
      as.numeric(score_table[[method_name]])
    } else {
      rep(NA_real_, n_truth_genes)
    }
    finite_scores = is.finite(scores)
    finite_common_scores = finite_scores & in_fig5f_universe
    
    summary_rows[[row_index]] = data.frame(
      dataset = dataset_name,
      method = method_name,
      method_result_available = method_result_available,
      mean_ordering_score = if (any(finite_common_scores)) {
        mean(scores[finite_common_scores])
      } else {
        NA_real_
      },
      n_genes_truth_refPhi_overlap = sum(in_indep_ref),
      n_genes_common_universe = n_common_genes,
      n_genes_with_score_in_common_universe = sum(finite_common_scores),
      gene_coverage_fraction_common_universe = if (method_result_available && n_common_genes > 0L) {
        sum(finite_common_scores) / n_common_genes
      } else {
        NA_real_
      },
      n_genes_total_all_truth = n_truth_genes,
      n_genes_with_score_all_truth = sum(finite_scores),
      gene_coverage_fraction_all_truth = if (method_result_available && n_truth_genes > 0L) {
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

# Export the original truth/refPhi count alongside the new common-universe counts.
# Missing or undefined scores reduce the numerator; finite zero and negative scores count.
# Entirely missing runs have NA coverage; available runs with no finite scores have zero coverage.
# The coverage bar is the arithmetic mean of these fractions across datasets,
# with equal dataset weighting and NA fractions omitted.
coverage_df = data.frame(
  dataset = plot_df$dataset,
  tissue = plot_df$tissue,
  method = plot_df$method,
  method_result_available = plot_df$method_result_available,
  n_genes_truth_refPhi_overlap = plot_df$n_genes_truth_refPhi_overlap,
  n_genes_common_universe = plot_df$n_genes_common_universe,
  n_genes_with_finite_score_in_common_universe = plot_df$n_genes_with_score_in_common_universe,
  gene_coverage_fraction = plot_df$gene_coverage_fraction_common_universe,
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
      x$gene_coverage_fraction_common_universe,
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
  plot_df$gene_coverage_fraction_common_universe
complete_gene_count_matrix[matrix_index] =
  plot_df$n_genes_with_score_in_common_universe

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

coverage_bounds = t(apply(gene_coverage_matrix, 1L, function(values) {
  values = values[is.finite(values)]
  if (length(values) == 0L) {
    return(c(NA_real_, NA_real_))
  }
  if (coverage_error_type == "IQR") {
    quantile(values, probs = c(0.25, 0.75), na.rm = TRUE, names = FALSE)
  } else {
    range(values, na.rm = TRUE)
  }
}))

method_coverage_summary = data.frame(
  method = rownames(gene_coverage_matrix),
  mean_gene_coverage = rowMeans(
    gene_coverage_matrix,
    na.rm = TRUE
  ),
  coverage_lower = coverage_bounds[, 1L],
  coverage_upper = coverage_bounds[, 2L],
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

## coverage row annotation: mean bars, error bars, and dataset points ----

coverage_row_annotation = NULL

if (show_coverage_annotation) {
  coverage_annotation_function = AnnotationFunction(
    which = "row",
    n = nrow(gene_coverage_matrix),
    width = unit(coverage_bar_width_cm, "cm"),
    fun = function(index, k, n) {
      center = method_coverage_summary$mean_gene_coverage[index]
      lower = method_coverage_summary$coverage_lower[index]
      upper = method_coverage_summary$coverage_upper[index]

      pushViewport(viewport(
        xscale = c(-0.03, 1.05),
        yscale = c(length(index), 0),
        clip = "off"
      ))

      if (show_coverage_bar) {
        keep = is.finite(center)
        if (any(keep)) {
          y_position = which(keep) - 0.5
          grid.rect(
            x = unit(center[keep] / 2, "native"),
            y = unit(y_position, "native"),
            width = unit(center[keep], "native"),
            height = unit(coverage_bar_height, "native"),
            gp = gpar(
              fill = coverage_bar_fill,
              col = coverage_bar_border
            )
          )
        }
      }

      if (show_coverage_errorbars) {
        keep = is.finite(lower) & is.finite(upper)
        if (any(keep)) {
          y_position = which(keep) - 0.5
          grid.segments(
            x0 = unit(lower[keep], "native"),
            y0 = unit(y_position, "native"),
            x1 = unit(upper[keep], "native"),
            y1 = unit(y_position, "native"),
            gp = gpar(col = coverage_error_bar_color)
          )
          grid.segments(
            x0 = unit(lower[keep], "native"),
            y0 = unit(y_position - 0.18, "native"),
            x1 = unit(lower[keep], "native"),
            y1 = unit(y_position + 0.18, "native"),
            gp = gpar(col = coverage_error_bar_color)
          )
          grid.segments(
            x0 = unit(upper[keep], "native"),
            y0 = unit(y_position - 0.18, "native"),
            x1 = unit(upper[keep], "native"),
            y1 = unit(y_position + 0.18, "native"),
            gp = gpar(col = coverage_error_bar_color)
          )
        }
      }

      # Spread points vertically; their horizontal coverage values remain exact.
      if (show_coverage_points) {
        point_offsets = if (ncol(gene_coverage_matrix) == 1L) {
          0
        } else {
          seq(
            -coverage_point_spread,
            coverage_point_spread,
            length.out = ncol(gene_coverage_matrix)
          )
        }

        for (row_index in seq_along(index)) {
          point_values = gene_coverage_matrix[index[row_index], ]
          finite_points = is.finite(point_values)
          if (any(finite_points)) {
            grid.points(
              x = unit(point_values[finite_points], "native"),
              y = unit(
                row_index - 0.5 + point_offsets[finite_points],
                "native"
              ),
              pch = 1,
              size = unit(coverage_point_size_mm, "mm"),
              gp = gpar(col = coverage_point_color)
            )
          }
        }
      }

      if (k == 1L) {
        grid.xaxis(
          at = c(0, 0.5, 1),
          label = c("0%", "50%", "100%"),
          gp = gpar(fontsize = 8)
        )
      }

      popViewport()
    }
  )

  coverage_row_annotation = rowAnnotation(
    "Avg coverage" = coverage_annotation_function,
    #annotation_name_rot = 90,
    annotation_name_gp = gpar(fontsize = 8)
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
  coverage_bar_width_cm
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
  ordering_score_col_fun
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

# Retain every truth gene and score for Fig. S6; one flag identifies Fig. 5f's universe.
source_data = do.call(rbind, lapply(dataset_order, function(dataset_name) {
  score_table = ordering_score_summary_list[[dataset_name]]
  universe = gene_universe_list[[dataset_name]]
  
  data.frame(
    dataset = dataset_name,
    gene = rownames(score_table),
    score_table[, method_order, drop = FALSE],
    included_in_fig5f = universe$in_fig5f_universe,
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

