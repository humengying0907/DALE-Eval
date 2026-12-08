# scITD gene-loading scores calculated from selected ctse estimated for matched truth factor 1 
# check benchmark_summary/scITD_factor_matching_summary/summarize_scITD_factor_matching.R for how factor matching is performed

library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(gridExtra)


## settings ----

dataset_include = "PBMC_Perez2022"
config_include = "config02"
truth_factor_include = "Factor1"
method_include = c("InstaPrism", "bMIND", "ENIGMAtrace")

# TRUE selects _libnorm scITD results for methods with log1p preprocessing
use_libnorm = TRUE
loading_fdr_threshold = 0.02
normalization_scale_factor = 10000

cell_type_labels = c(
  B_cell = "B cell",
  Myeloid = "Myeloid",
  NK = "NK",
  T_cell = "T cell"
)

# A positive number sets the symmetric color limit; NA uses absolute q99
# Color limits affect the colors only; numerical loading values are not clipped
loading_color_limits = c(InstaPrism = 85, bMIND = 85, ENIGMAtrace = 85)
loading_color_quantile = 0.99

selected_gene_sets = c(
  "GOBP_RESPONSE_TO_TYPE_I_INTERFERON",
  "GOBP_MYELOID_LEUKOCYTE_ACTIVATION",
  "GOBP_T_CELL_MEDIATED_CYTOTOXICITY"
)
gene_set_labels = c(
  GOBP_RESPONSE_TO_TYPE_I_INTERFERON = "Type I interferon response",
  GOBP_MYELOID_LEUKOCYTE_ACTIVATION = "Myeloid leukocyte activation",
  GOBP_T_CELL_MEDIATED_CYTOTOXICITY = "T cell-mediated cytotoxicity"
)

loading_heatmap_height_cm = 6
panel_capture_width = 5.2
figure_width = panel_capture_width * length(method_include)
figure_height = 10.5
export_figure = TRUE

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig7d_scITD_gene_loading_inferred"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"


## helper functions ----

# Reconstruct the gene-factor association adjusted P values as in fig7b
# Reference: get_lm_pvals in https://github.com/kharchenkolab/scITD/blob/main/R/run_jackstraw.R
compute_global_factor_fdr = function(expression_list, score_matrix) {
  gene_order = colnames(expression_list[[1]])
  cell_types = names(expression_list)
  factor_names = colnames(score_matrix)
  pvalue_array = array(
    NA_real_,
    dim = c(length(gene_order), length(cell_types), length(factor_names)),
    dimnames = list(gene_order, cell_types, factor_names)
  )

  for (cell_type in cell_types) {
    expression = expression_list[[cell_type]]
    sample_order = rownames(expression)[
      rownames(expression) %in% rownames(score_matrix)
    ]
    expression = expression[sample_order, gene_order, drop = FALSE]
    scores = score_matrix[sample_order, factor_names, drop = FALSE]

    correlation = suppressWarnings(stats::cor(expression, scores))
    degrees_freedom = length(sample_order) - 2
    denominator = pmax(1 - correlation^2, .Machine$double.eps)
    t_statistic = abs(correlation) * sqrt(degrees_freedom / denominator)
    pvalues = 2 * stats::pt(-t_statistic, df = degrees_freedom)
    pvalues[!is.finite(pvalues)] = NA_real_
    pvalue_array[, cell_type, ] = pvalues
  }

  adjusted = stats::p.adjust(as.vector(pvalue_array), method = "fdr")
  adjusted[is.na(adjusted)] = 1
  array(
    adjusted,
    dim = dim(pvalue_array),
    dimnames = dimnames(pvalue_array)
  )
}


## paths and inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

source_data_dir = file.path(repo_root, "visualization", "Source_data")
factor_summary_path = file.path(
  repo_root, "benchmark_summary", "scITD_factor_matching_summary",
  "scITD_factor_matching_summary.RDS"
)
method_preprocessing_path = file.path(
  repo_root, "DALE_Eval", "configs", "scITD_method_preprocessing.txt"
)
deconv_configs_path = file.path(
  repo_root, "DALE_Eval", "configs", "deconv_configs.txt"
)

scITD_factor_matching_summary = readRDS(factor_summary_path)
method_preprocessing = read_repository_table(method_preprocessing_path)
deconv_configs = read_repository_table(deconv_configs_path)

# These fig7b exports must correspond to the selected dataset and truth factor
# Read the full raw truth loadings for r, and the displayed table for row order
truth_loading = read_numeric_matrix(file.path(
  source_data_dir, "fig7b_loading_scores_source_data.txt"
), quote = "")
truth_heatmap_source = read_repository_table(file.path(source_data_dir, "fig7b_heatmap_values.txt")) %>%
  arrange(row_order)
truth_gene_order = truth_heatmap_source$gene
cell_type_order = setdiff(colnames(truth_heatmap_source), c("gene", "row_order"))

gene_callout_summary = read_repository_table(file.path(source_data_dir, "fig7b_gsea_gene_callouts.txt"))
gene_callout_summary$row_order = match(gene_callout_summary$gene, truth_gene_order)
gene_set_callout_colors = setNames(
  gene_callout_summary$color[match(selected_gene_sets, gene_callout_summary$pathway)],
  selected_gene_sets
)


## data preparation: matched factors and method results ----

config_info = deconv_configs %>% filter(config_id == config_include)
config_result_name = paste0(
  config_include, "_bulk-", config_info$bulk_input,
  "__frac-", config_info$frac_input, "__ref-", config_info$refType
)
benchmark_dataset_dir = file.path(repo_root, "Benchmarking_obj", dataset_include)
config_scITD_result_dir = file.path(
  benchmark_dataset_dir, "scITD_res", config_result_name
)
config_ctse_result_dir = file.path(
  benchmark_dataset_dir, "deconv_res", config_result_name
)

libnorm_methods = method_preprocessing$method[
  method_preprocessing$preprocess_mode == "log1p"
]
dataset_config_key = paste(dataset_include, config_include, sep = "__")

# Retain the global one-to-one factor match rather than rematching Factor1 alone
loading_summary = data.frame(
  method = method_include,
  result_name = ifelse(
    use_libnorm & method_include %in% libnorm_methods,
    paste0(method_include, "_libnorm"), method_include
  ),
  stringsAsFactors = FALSE
) %>%
  left_join(
    scITD_factor_matching_summary$factor_matching[[dataset_config_key]] %>%
      filter(truth_factor == truth_factor_include) %>%
      rename(result_name = method),
    by = "result_name"
  ) %>%
  mutate(
    preprocess_mode = method_preprocessing$preprocess_mode[
      match(method, method_preprocessing$method)
    ]
  )

if (any(is.na(loading_summary$matched_method_factor))) {
  stop("At least one selected method has no matched factor for the selected truth factor")
}

# Raw loadings are retained before significance masking, with the matched factor's sign aligned
# InstaPrism uses -Factor2, bMIND uses Factor2 and ENIGMAtrace uses Factor1 with the default settings
loading_matrix_raw_list = setNames(lapply(seq_len(nrow(loading_summary)), function(i) {
  read_numeric_matrix(file.path(
    config_scITD_result_dir, loading_summary$result_name[i],
    paste0("gene_celltype_loading_", loading_summary$matched_method_factor[i], ".txt")
  ), quote = "")[, cell_type_order, drop = FALSE] * loading_summary$sign_flip[i]
}), method_include)

score_matrix_list = setNames(lapply(loading_summary$result_name, function(result_name) {
  read_numeric_matrix(file.path(
    config_scITD_result_dir, result_name, "sample_scores.txt"
  ), quote = "")
}), method_include)


## data preparation: expression used for association P values ----

# Restrict each method to its saved score samples and common raw CTSE genes
# Shift negative values within each gene-cell-type combination before preprocessing
# For log1p methods with use_libnorm = TRUE, divide by sample library size,
# multiply by 10,000 and apply log1p; already-transformed methods retain their scale after shifting
# Finally select the method's saved loading genes for gene-factor association testing
expression_matrix_list = setNames(lapply(seq_len(nrow(loading_summary)), function(i) {
  method_name = loading_summary$method[i]
  loading_genes = rownames(loading_matrix_raw_list[[method_name]])
  score_samples = rownames(score_matrix_list[[method_name]])
  raw_list = setNames(lapply(cell_type_order, function(cell_type) {
    read_numeric_matrix(file.path(
      config_ctse_result_dir, method_name, paste0(cell_type, ".txt.gz")
    ), quote = "")
  }), cell_type_order)
  common_genes = Reduce(
    function(x, y) x[x %in% y], lapply(raw_list, rownames)
  )

  lapply(raw_list, function(values) {
    values = values[common_genes, score_samples, drop = FALSE]
    shift_added = pmax(0, -apply(values, 1, min))
    values = sweep(values, 1, shift_added, FUN = "+")

    if (loading_summary$preprocess_mode[i] == "log1p") {
      if (use_libnorm) {
        values = sweep(values, 2, colSums(values), FUN = "/") *
          normalization_scale_factor
      }
      values = log1p(values)
    }

    t(values[loading_genes, , drop = FALSE])
  })
}), method_include)

# Adjust across all genes, cell types and factors within each method result,
# then retain the adjusted P values for its matched factor; undefined values become 1
loading_adjusted_p_list = setNames(lapply(method_include, function(method_name) {
  adjusted_p = compute_global_factor_fdr(
    expression_matrix_list[[method_name]], score_matrix_list[[method_name]]
  )
  matched_factor = loading_summary$matched_method_factor[
    match(method_name, loading_summary$method)
  ]
  adjusted_p[
    rownames(loading_matrix_raw_list[[method_name]]), cell_type_order, matched_factor
  ]
}), method_include)


## data preparation: full loading and adjusted-P source tables ----

# Both tables retain every saved loading gene in the same order within each method
loading_source = bind_rows(lapply(method_include, function(method_name) {
  values = loading_matrix_raw_list[[method_name]]
  data.frame(
    method = method_name, gene = rownames(values), values,
    row.names = NULL, check.names = FALSE
  )
}))
loading_adjusted_p_source = bind_rows(lapply(method_include, function(method_name) {
  values = loading_adjusted_p_list[[method_name]]
  data.frame(
    method = method_name, gene = rownames(values), values,
    row.names = NULL, check.names = FALSE
  )
}))


## data preparation: loading correlations used in panel titles ----

# Loading matrix cor can be calculated directly from the full raw matrices
# Match gene and cell-type order, then vectorize both matrices in R column-major order
# This uses all shared genes before significance masking, so it reproduces the saved abs_loading_pearson after sign alignment
loading_summary$loading_r = vapply(method_include, function(method_name) {
  method_loading = loading_matrix_raw_list[[method_name]]
  common_genes = intersect(rownames(truth_loading), rownames(method_loading))
  common_cell_types = intersect(colnames(truth_loading), colnames(method_loading))

  cor(
    as.vector(truth_loading[common_genes, common_cell_types, drop = FALSE]),
    as.vector(method_loading[common_genes, common_cell_types, drop = FALSE]),
    method = "pearson"
  )
}, FUN.VALUE = numeric(1))

loading_summary$panel_title = paste0(
  loading_summary$method, "\n",
  ifelse(loading_summary$sign_flip < 0, "-", ""),
  loading_summary$matched_method_factor,
  "; loading r = ", sprintf("%.2f", loading_summary$loading_r)
)


## data preparation: displayed heatmap values ----

# Reuse the truth gene order without reclustering or filtering genes by method
# Zero nonsignificant available entries and retain unavailable genes as NA
displayed_loading_list = setNames(lapply(method_include, function(method_name) {
  raw_loading = loading_matrix_raw_list[[method_name]]
  adjusted_p = loading_adjusted_p_list[[method_name]]
  available_genes = truth_gene_order[truth_gene_order %in% rownames(raw_loading)]
  displayed = matrix(
    NA_real_, nrow = length(truth_gene_order), ncol = length(cell_type_order),
    dimnames = list(truth_gene_order, cell_type_order)
  )
  displayed[available_genes, ] = raw_loading[available_genes, , drop = FALSE]
  nonsignificant = adjusted_p[available_genes, , drop = FALSE] >= loading_fdr_threshold
  available_values = displayed[available_genes, , drop = FALSE]
  available_values[nonsignificant] = 0
  displayed[available_genes, ] = available_values
  displayed
}), method_include)

plot_df = bind_rows(lapply(method_include, function(method_name) {
  data.frame(
    method = method_name,
    gene = truth_gene_order,
    row_order = seq_along(truth_gene_order),
    displayed_loading_list[[method_name]],
    row.names = NULL, check.names = FALSE
  )
}))


## plotting: matched method loading heatmaps ----

gene_program_legend = Legend(
  labels = unname(gene_set_labels[selected_gene_sets]),
  title = "gene callouts",
  legend_gp = gpar(fill = unname(gene_set_callout_colors[selected_gene_sets]))
)

heatmap_list = setNames(lapply(method_include, function(method_name) {
  displayed_loading = displayed_loading_list[[method_name]]
  color_limit = unname(loading_color_limits[method_name])
  if (is.na(color_limit)) {
    color_limit = as.numeric(stats::quantile(
      abs(displayed_loading), probs = loading_color_quantile, na.rm = TRUE
    ))
  }
  loading_color_function = circlize::colorRamp2(
    c(-color_limit, 0, color_limit), c("blue", "white", "red")
  )

  gene_annotation = rowAnnotation(
    callouts = anno_mark(
      at = gene_callout_summary$row_order,
      labels = gene_callout_summary$gene,
      labels_gp = gpar(
        col = gene_callout_summary$color, fontsize = 7.5, fontface = "italic"
      ),
      link_gp = gpar(col = gene_callout_summary$color, lwd = 0.8),
      padding = unit(0.75, "mm")
    ),
    show_annotation_name = FALSE,
    width = unit(2.8, "cm")
  )

  Heatmap(
    displayed_loading,
    name = paste0("loading_", match(method_name, method_include)),
    col = loading_color_function,
    na_col = "#BDBDBD",
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_dend = FALSE,
    show_column_dend = FALSE,
    show_row_names = FALSE,
    show_column_names = TRUE,
    column_labels = unname(cell_type_labels[cell_type_order]),
    column_names_gp = gpar(fontsize = 8),
    column_title = loading_summary$panel_title[match(method_name, loading_summary$method)],
    column_title_gp = gpar(fontsize = 10, fontface = "bold"),
    row_title = "Genes",
    row_title_gp = gpar(fontsize = 9),
    right_annotation = gene_annotation,
    border = TRUE,
    use_raster = FALSE,
    width = unit(2.8, "cm"),
    height = unit(loading_heatmap_height_cm, "cm"),
    heatmap_legend_param = list(
      title = "loading",
      at = c(-color_limit, 0, color_limit),
      labels = formatC(c(-color_limit, 0, color_limit), digits = 2, format = "fg"),
      grid_height = unit(1, "mm"),
      grid_width = unit(3, "mm")
    )
  )
}), method_include)

panel_grob_list = lapply(seq_along(heatmap_list), function(i) {
  extra_legends = if (i == 1L) list(gene_program_legend) else list()
  grid.grabExpr(
    draw(
      heatmap_list[[i]],
      heatmap_legend_list = extra_legends,
      heatmap_legend_side = "bottom",
      annotation_legend_side = "bottom",
      merge_legends = FALSE
    ),
    width = panel_capture_width,
    height = figure_height
  )
})
p = gridExtra::arrangeGrob(grobs = panel_grob_list, nrow = 1)
p


## figure export ----

if (export_figure) {
  pdf(
    file.path(output_dir, "fig7d_scITD_gene_loading_inferred.pdf"),
    width = figure_width, height = figure_height, useDingbats = FALSE
  )
  grid.draw(p)
  dev.off()
}


## source data export ----

dir.create(source_data_dir, recursive = TRUE, showWarnings = FALSE)

# Full raw matched-factor loading matrices for all three methods before masking,
# with sign alignment already applied; retain all saved loading genes so r can be reproduced
write.table(
  loading_source,
  file.path(source_data_dir, "fig7d_loading_scores_source_data.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)

# Matched-factor BH-adjusted association P values for the same method-gene rows
# Entries with adjusted P >= loading_fdr_threshold are shown as white in the heatmap
write.table(
  loading_adjusted_p_source,
  file.path(source_data_dir, "fig7d_gene_factor_association_significance.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)

# Actual heatmap values after selecting the fig7b gene order and applying white
# row_order matches fig7b_heatmap_values.txt; unavailable genes are NA and shown as gray
write.table(
  plot_df,
  file.path(source_data_dir, "fig7d_heatmap_values.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)

#### do not run ####
# Loading matrix cor can also be derived from the exported source data as follows
# Read full raw loadings, align genes and cell types, then use cor on the two vectors
# Method values are already sign-aligned; do not apply another sign flip or use zero-masked heatmap values
truth_loading_from_source = read_numeric_matrix(file.path(
  source_data_dir, "fig7b_loading_scores_source_data.txt"
), quote = "")
method_loading_from_source = read_repository_table(file.path(source_data_dir, "fig7d_loading_scores_source_data.txt"))

loading_cor_from_source = bind_rows(lapply(method_include, function(method_name) {
  method_rows = method_loading_from_source[
    method_loading_from_source$method == method_name, , drop = FALSE
  ]
  common_genes = intersect(rownames(truth_loading_from_source), method_rows$gene)
  common_cell_types = intersect(
    colnames(truth_loading_from_source), setdiff(colnames(method_rows), c("method", "gene"))
  )
  truth_matrix = truth_loading_from_source[common_genes, common_cell_types, drop = FALSE]
  method_matrix = as.matrix(method_rows[
    match(common_genes, method_rows$gene), common_cell_types, drop = FALSE
  ])

  data.frame(
    method = method_name,
    loading_r = cor(as.vector(truth_matrix), as.vector(method_matrix), method = "pearson")
  )
}))
loading_cor_from_source
