# Truth scITD Factor1 gene-loading scores and GSEA results

# Loading display follows the scITD tutorial: https://pklab.med.harvard.edu/jonathan/
# for visualization purpose, gene-factor association testing is first performed with BH adjustment across genes, cell types, and factors
# and only genes with adjusted P < 0.02 in at least one cell type are kept; nonsignificant gene-cell-type entries are set to zero in the heatmap
# Gene scores used for GSEA are calculated as in scITD using all eligible genes before significance filtering
# where each gene's score is the sum across samples of standardized expression multiplied by the Factor1 sample score
# BH adjustment is performed across all tested GO-BP sets within each cell type to identify significantly enriched pathways

# pathway significance and stars use BH-adjusted P (padj): * < 0.05, ** < 0.01, *** < 0.001
# all six significant pathway-cell-type combinations are enriched up
# response to type I interferon (GO:0034340):
#   B cell: adjusted P = 2.810918e-11; Myeloid: adjusted P = 2.283468e-09
#   NK: adjusted P = 3.159523e-12; T cell: adjusted P = 6.449191e-10
# myeloid leukocyte activation (GO:0002274):
#   Myeloid: adjusted P = 7.105959e-04
# T cell-mediated cytotoxicity (GO:0001913):
#   NK: adjusted P = 4.243919e-02
# the remaining six displayed pathway-cell-type combinations are nonsignificant (padj >= 0.05)

library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(gridExtra)


## settings ----

dataset_include = "PBMC_Perez2022"
truth_result_name = "truth_sumcount"
truth_factor_include = "Factor1"

cell_type_order = c("B_cell", "Myeloid", "NK", "T_cell")
cell_type_labels = c(
  B_cell = "B cell",
  Myeloid = "Myeloid",
  NK = "NK",
  T_cell = "T cell"
)

# The scITD tutorial uses sig_thresh = 0.02 with use_sig_only = TRUE and nonsig_to_zero = TRUE
# https://pklab.med.harvard.edu/jonathan/
# The paper analysis also uses these settings in get_all_lds_factor_plots
# https://github.com/j-mitchel/scITD-Analysis/blob/main/figure_generation/aSLE_decomp_associations.R
# Filtering and zero masking are implemented in plot_loadings_annot
# https://github.com/kharchenkolab/scITD/blob/main/R/plot_tucker.R
loading_fdr_threshold = 0.02
normalization_scale_factor = 10000

# A positive number sets the symmetric color limit; NA uses absolute q99
# Values outside the color limits retain their numerical loading values
loading_color_limit = 85
loading_color_quantile = 0.99

selected_gene_set_ids = c(
  GOBP_RESPONSE_TO_TYPE_I_INTERFERON = "GO:0034340",
  GOBP_MYELOID_LEUKOCYTE_ACTIVATION = "GO:0002274",
  GOBP_T_CELL_MEDIATED_CYTOTOXICITY = "GO:0001913"
)
selected_gene_sets = names(selected_gene_set_ids)

gene_set_labels = c(
  GOBP_RESPONSE_TO_TYPE_I_INTERFERON = "Type I interferon\nresponse",
  GOBP_MYELOID_LEUKOCYTE_ACTIVATION = "Myeloid leukocyte\nactivation",
  GOBP_T_CELL_MEDIATED_CYTOTOXICITY = "T cell-mediated\ncytotoxicity"
)

gene_set_callout_colors = c(
  GOBP_RESPONSE_TO_TYPE_I_INTERFERON = "#E69F00",
  GOBP_MYELOID_LEUKOCYTE_ACTIVATION = "#009E73",
  GOBP_T_CELL_MEDIATED_CYTOTOXICITY = "#CC79A7"
)

priority_genes_by_set = list(
  GOBP_RESPONSE_TO_TYPE_I_INTERFERON = c(
    "IFI27", "IFI44L", "IFI6", "ISG15", "MX1", "XAF1", "USP18",
    "IFIT1", "IFIT3", "RSAD2", "IFI44", "EPSTI1", "OAS1", "IRF7"
  ),
  GOBP_MYELOID_LEUKOCYTE_ACTIVATION = c(
    "APOBEC3B", "SIGLEC1", "CXCL10", "APOBEC3A", "CCL2", "C1QB",
    "C1QC", "C1QA", "MS4A4A", "FCGR1B", "FCGR1A", "CD163", "MSR1"
  ),
  GOBP_T_CELL_MEDIATED_CYTOTOXICITY = c(
    "GZMH", "GZMB", "PRF1", "CCL4", "IFNG", "NKG7", "FGFBP2",
    "KLRD1", "CCL5", "XCL2"
  )
)
callout_n_gene_per_set = 5

gsea_min_size = 15
gsea_max_size = 500
gsea_seed = 10

# Reuse rank scores and full GSEA results independently when their files exist
reuse_gsea_cache = TRUE

gsea_direction_colors = c(
  "enriched up" = "#FF3333",
  "enriched down" = "#3333FF",
  "NS" = "#E0E0E0"
)

loading_heatmap_height_cm = 6
figure_width = 5.2
figure_height = 10.5
export_figure = TRUE

output_dir = "/Users/humengying0907/Desktop/Visualization/fig7b_scITD_gene_loading_truth"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
# output_dir = "./"


## helper functions ----

# The gene-factor association is reconstructed from normalized expression
# reference: https://github.com/kharchenkolab/scITD/blob/main/R/run_jackstraw.R 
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

significance_symbol = function(padj) {
  ifelse(
    !is.na(padj) & padj < 0.001, "***",
    ifelse(
      !is.na(padj) & padj < 0.01, "**",
      ifelse(!is.na(padj) & padj < 0.05, "*", "")
    )
  )
}

# Remove actual tabs and line breaks so each exported result occupies one row
clean_export_text = function(x) {
  gsub("[\t\r\n]+", " ", x)
}


## paths and saved truth inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

benchmark_dataset_dir = file.path(repo_root, "Benchmarking_obj", dataset_include)
truth_result_dir = file.path(
  benchmark_dataset_dir, "scITD_res", truth_result_name
)
truth_ctse_dir = file.path(benchmark_dataset_dir, "ctse_truth", "sumcount")
source_data_dir = file.path(repo_root, "visualization", "Source_data")

gsea_rank_path = file.path(source_data_dir, "fig7b_gsea_rank_scores.txt")
gsea_full_path = file.path(source_data_dir, "fig7b_gsea_full_results.txt")

truth_loading = read_numeric_matrix(file.path(
  truth_result_dir,
  paste0("gene_celltype_loading_", truth_factor_include, ".txt")
), quote = "")
truth_loading = truth_loading[, cell_type_order, drop = FALSE]
full_gene_order = rownames(truth_loading)

truth_sample_scores = read_numeric_matrix(file.path(
  truth_result_dir, "sample_scores.txt"
), quote = "")
score_sample_order = rownames(truth_sample_scores)
truth_factor_score = truth_sample_scores[, truth_factor_include]


## data preparation: truth expression and loading adjusted P values ----

truth_count_list = setNames(lapply(cell_type_order, function(cell_type) {
  read_numeric_matrix(file.path(truth_ctse_dir, paste0(cell_type, ".txt.gz")), quote = "")
}), cell_type_order)

common_truth_genes = Reduce(
  function(x, y) x[x %in% y], lapply(truth_count_list, rownames)
)

# Prepare normalized truth expression across samples, which is needed for:
# - Gene-factor association P values: correlating each gene’s expression with the saved sample-factor scores
# - GSEA gene scores: standardizing each gene’s expression and multiplying it by Factor1 sample scores

truth_expression = lapply(truth_count_list, function(values) {
  values = values[common_truth_genes, score_sample_order, drop = FALSE]
  library_sizes = colSums(values)
  norm_factors = edgeR::calcNormFactors(values)
  values = log1p(
    sweep(values, 2, library_sizes * norm_factors, FUN = "/") *
      normalization_scale_factor
  )
  t(values[full_gene_order, , drop = FALSE])
})

preprocessing_summary = data.frame(
  cell_type = cell_type_order,
  n_samples = length(score_sample_order),
  n_normalization_genes = length(common_truth_genes),
  n_loading_genes = length(full_gene_order)
)
rm(truth_count_list, common_truth_genes)

loading_adjusted_p_all_factors = compute_global_factor_fdr(
  truth_expression, truth_sample_scores
)
loading_adjusted_p = loading_adjusted_p_all_factors[
  full_gene_order, cell_type_order, truth_factor_include
]


loading_source = data.frame(
  gene = full_gene_order, truth_loading,
  row.names = NULL, check.names = FALSE
)
loading_adjusted_p_source = data.frame(
  gene = full_gene_order, loading_adjusted_p,
  row.names = NULL, check.names = FALSE
)


## data preparation: displayed loading values and gene order ----

genes_keep = full_gene_order[
  rowSums(loading_adjusted_p < loading_fdr_threshold) > 0
]
displayed_loading = truth_loading[genes_keep, , drop = FALSE]
displayed_loading[
  loading_adjusted_p[genes_keep, , drop = FALSE] >= loading_fdr_threshold
] = 0

# Use Euclidean distances and median linkage, then reorder branches using negative row means so higher-loading branches tend toward the top
truth_row_dendrogram = stats::reorder(
  as.dendrogram(stats::hclust(stats::dist(displayed_loading), method = "median")),
  -rowMeans(displayed_loading, na.rm = TRUE),
  agglo.FUN = mean
)
truth_gene_order = rownames(displayed_loading)[
  order.dendrogram(truth_row_dendrogram)
]
displayed_loading = displayed_loading[truth_gene_order, , drop = FALSE]

plot_df = data.frame(
  gene = truth_gene_order,
  row_order = seq_along(truth_gene_order),
  displayed_loading,
  row.names = NULL,
  check.names = FALSE
)

gene_filter_summary = data.frame(
  selected_factor = truth_factor_include,
  loading_fdr_threshold = loading_fdr_threshold,
  n_tested_genes = length(full_gene_order),
  n_displayed_genes = length(truth_gene_order),
  n_significant_gene_celltypes = sum(
    loading_adjusted_p[genes_keep, , drop = FALSE] < loading_fdr_threshold
  ),
  n_zeroed_gene_celltypes = sum(
    loading_adjusted_p[genes_keep, , drop = FALSE] >= loading_fdr_threshold
  )
)


## data preparation: GSEA gene-rank scores ----

# scITD run_fgsea ranks genes separately within each cell type by summing standardized expression times the selected factor's sample score
# https://github.com/kharchenkolab/scITD/blob/main/R/run_gsea.R
# These are ranking statistics, not loading scores or ordinal rank positions
# All saved loading genes are considered before the heatmap significance filter
if (reuse_gsea_cache && file.exists(gsea_rank_path)) {
  gsea_rank_scores = read_numeric_matrix(gsea_rank_path, quote = "")
  if (!setequal(rownames(gsea_rank_scores), full_gene_order) ||
      !setequal(colnames(gsea_rank_scores), cell_type_order)) {
    stop("Cached GSEA ranks have a different gene or cell-type scope; set reuse_gsea_cache = FALSE")
  }
  gsea_rank_scores = gsea_rank_scores[full_gene_order, cell_type_order, drop = FALSE]
} else {
  gsea_rank_scores = vapply(cell_type_order, function(cell_type) {
    expression = truth_expression[[cell_type]][
      score_sample_order, full_gene_order, drop = FALSE
    ]
    scaled_expression = scale(expression, center = TRUE, scale = TRUE)
    ranking_statistic = colSums(sweep(
      scaled_expression, 1, truth_factor_score[score_sample_order], FUN = "*"
    ))
    ranking_statistic[!is.finite(ranking_statistic)] = NA_real_
    ranking_statistic
  }, FUN.VALUE = numeric(length(full_gene_order)))
  dimnames(gsea_rank_scores) = list(full_gene_order, cell_type_order)
}

gsea_rank_source = data.frame(
  gene = full_gene_order, gsea_rank_scores,
  row.names = NULL, check.names = FALSE
)


## data preparation: full GO-BP GSEA, then selected pathways ----

# Gene Set Enrichment Analysis using the ranked gene list
# scITD run_fgsea uses the same signed ranking formula but obtains GO-BP sets through msigdbr and calls fgsea directly
# https://github.com/kharchenkolab/scITD/blob/main/R/run_gsea.R
# The paper analysis calls run_gsea_one_factor for GO before selecting pathways
# https://github.com/j-mitchel/scITD-Analysis/blob/main/figure_generation/aSLE_decomp_associations.R
# Test all eligible GO-BP sets within each cell type, then apply BH within that cell type
# Reusing full results is independent of whether rank scores needed rebuilding
if (reuse_gsea_cache && file.exists(gsea_full_path)) {
  gsea_full_results = read_repository_table(gsea_full_path, quote = "")
  if (!all(cell_type_order %in% gsea_full_results$cell_type)) {
    stop("Cached full GSEA results do not cover all selected cell types; set reuse_gsea_cache = FALSE")
  }
  gsea_full_results = gsea_full_results %>%
    filter(cell_type %in% cell_type_order)
} else {
  set.seed(gsea_seed)
  gsea_full_results = bind_rows(lapply(cell_type_order, function(cell_type) {
    ranking_statistic = gsea_rank_scores[, cell_type]
    ranking_statistic = ranking_statistic[is.finite(ranking_statistic)]
    duplicated_gene = duplicated(names(ranking_statistic)) |
      duplicated(names(ranking_statistic), fromLast = TRUE)
    ranking_statistic = ranking_statistic[!duplicated_gene]

    gsea_object = clusterProfiler::gseGO(
      geneList = sort(ranking_statistic, decreasing = TRUE),
      ont = "BP",
      OrgDb = org.Hs.eg.db::org.Hs.eg.db,
      keyType = "SYMBOL",
      exponent = 1,
      minGSSize = gsea_min_size,
      maxGSSize = gsea_max_size,
      eps = 0,
      pvalueCutoff = 1,
      pAdjustMethod = "BH",
      verbose = FALSE,
      seed = TRUE,
      by = "fgsea"
    )
    gsea_table = as.data.frame(gsea_object)

    data.frame(
      cell_type = cell_type,
      go_id = as.character(gsea_table$ID),
      description = as.character(gsea_table$Description),
      pval = gsea_table$pvalue,
      padj = gsea_table$p.adjust,
      qvalue = gsea_table$qvalue,
      ES = gsea_table$enrichmentScore,
      NES = gsea_table$NES,
      size = gsea_table$setSize,
      rank = gsea_table$rank,
      leading_edge_summary = as.character(gsea_table$leading_edge),
      leading_edge = gsub("/", ";", as.character(gsea_table$core_enrichment), fixed = TRUE),
      stringsAsFactors = FALSE
    )
  }))
}

gsea_full_results = gsea_full_results %>%
  mutate(across(where(is.character), clean_export_text)) %>%
  arrange(match(cell_type, cell_type_order), padj, pval, go_id)

# Extract the fixed three-pathway by four-cell-type grid from the full results
# A pathway without a result remains NA and is displayed as NS without a star
gsea_selected_summary = tidyr::expand_grid(
  cell_type = cell_type_order,
  pathway = selected_gene_sets
) %>%
  mutate(go_id = unname(selected_gene_set_ids[pathway])) %>%
  left_join(gsea_full_results, by = c("cell_type", "go_id")) %>%
  mutate(
    description = coalesce(description, gsub("_", " ", pathway)),
    pathway_label = unname(gene_set_labels[pathway]),
    direction = case_when(
      !is.na(padj) & padj < 0.05 & NES > 0 ~ "enriched up",
      !is.na(padj) & padj < 0.05 & NES < 0 ~ "enriched down",
      TRUE ~ "NS"
    ),
    significance = significance_symbol(padj)
  )


## data preparation: genes labelled for each selected pathway ----

# Pool leading-edge genes from cell types with pathway padj < 0.05 and keep only genes present in the loading heatmap
# Prefer listed priority genes, then other leading-edge genes ordered by their frequency across significant cell types;
# fill remaining labels with priority genes present in the heatmap and avoid repeating genes across pathways
callout_rows = list()
used_genes = character()

for (pathway in selected_gene_sets) {
  pathway_gsea = gsea_selected_summary %>%
    filter(.data$pathway == .env$pathway, !is.na(padj), padj < 0.05)
  leading_edge_genes = unlist(strsplit(
    pathway_gsea$leading_edge[!is.na(pathway_gsea$leading_edge)],
    ";", fixed = TRUE
  ), use.names = FALSE)
  leading_edge_genes = leading_edge_genes[
    leading_edge_genes %in% truth_gene_order
  ]
  leading_edge_order = names(sort(table(leading_edge_genes), decreasing = TRUE))

  priority_genes = priority_genes_by_set[[pathway]]
  priority_leading_edge = priority_genes[
    priority_genes %in% leading_edge_order
  ]
  candidate_order = unique(c(priority_leading_edge, leading_edge_order))
  candidate_order = candidate_order[!candidate_order %in% used_genes]
  selected_genes = head(candidate_order, callout_n_gene_per_set)

  if (length(selected_genes) < callout_n_gene_per_set) {
    focal_fill = priority_genes[
      priority_genes %in% truth_gene_order &
        !priority_genes %in% used_genes & !priority_genes %in% selected_genes
    ]
    selected_genes = c(
      selected_genes,
      head(focal_fill, callout_n_gene_per_set - length(selected_genes))
    )
  }

  if (length(selected_genes) > 0L) {
    callout_rows[[length(callout_rows) + 1L]] = data.frame(
      pathway = pathway,
      go_id = unname(selected_gene_set_ids[pathway]),
      gene = selected_genes,
      row_order = match(selected_genes, truth_gene_order),
      source = ifelse(
        selected_genes %in% leading_edge_order,
        "significant leading edge", "focal loading gene"
      ),
      color = unname(gene_set_callout_colors[pathway]),
      stringsAsFactors = FALSE
    )
    used_genes = c(used_genes, selected_genes)
  }
}

gene_callout_summary = bind_rows(callout_rows)
rm(callout_rows, used_genes)


## source data export ----

# Selected-factor association adjusted P values for all saved loading genes
# BH correction uses all genes, four cell types, and all saved sample factors
# Undefined associations are assigned adjusted P = 1
write.table(
  loading_adjusted_p_source,
  file.path(source_data_dir, "fig7b_gene_factor_association_significance.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)


write.table(
  loading_source,
  file.path(source_data_dir, "fig7b_loading_scores_source_data.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)


write.table(
  plot_df,
  file.path(source_data_dir, "fig7b_heatmap_values.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)

# Gene-by-cell-type ranking statistics used for GSEA
write.table(
  gsea_rank_source,
  gsea_rank_path,
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)

# Full tested GO-BP results grouped by cell type
write.table(
  gsea_full_results,
  gsea_full_path,
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)

# GSEA results for the three selected pathways in fig7b
gsea_selected_source = gsea_selected_summary %>%
  mutate(across(where(is.character), clean_export_text))
write.table(
  gsea_selected_source,
  file.path(source_data_dir, "fig7b_gsea_selected_results.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)

# genes selected for pathway labels
write.table(
  gene_callout_summary,
  file.path(source_data_dir, "fig7b_gsea_gene_callouts.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)


## plotting: truth loading heatmap ----

color_limit = loading_color_limit
if (is.na(color_limit)) {
  color_limit = as.numeric(stats::quantile(
    abs(displayed_loading), probs = loading_color_quantile, na.rm = TRUE
  ))
}

loading_color_function = circlize::colorRamp2(
  c(-color_limit, 0, color_limit), c("blue", "white", "red")
)

gene_annotation = NULL
if (nrow(gene_callout_summary) > 0L) {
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
}

loading_heatmap = Heatmap(
  displayed_loading,
  name = "loading_1",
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
  column_title = paste0("Truth\n", truth_factor_include),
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


## plotting: selected GSEA heatmap and combined figure ----

direction_matrix = matrix(
  "NS", nrow = length(selected_gene_sets), ncol = length(cell_type_order),
  dimnames = list(unname(gene_set_labels[selected_gene_sets]), cell_type_order)
)
padj_matrix = matrix(
  NA_real_, nrow = length(selected_gene_sets), ncol = length(cell_type_order),
  dimnames = list(selected_gene_sets, cell_type_order)
)

for (i in seq_len(nrow(gsea_selected_summary))) {
  pathway = gsea_selected_summary$pathway[i]
  cell_type = gsea_selected_summary$cell_type[i]
  direction_matrix[gene_set_labels[pathway], cell_type] =
    gsea_selected_summary$direction[i]
  padj_matrix[pathway, cell_type] = gsea_selected_summary$padj[i]
}

gsea_heatmap = Heatmap(
  direction_matrix,
  name = "gsea_1",
  col = gsea_direction_colors,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_dend = FALSE,
  show_column_dend = FALSE,
  show_column_names = FALSE,
  show_row_names = TRUE,
  row_names_side = "right",
  row_names_gp = gpar(fontsize = 7.5),
  row_title = "Selected GO-BP GSEA",
  row_title_gp = gpar(fontsize = 8),
  border = TRUE,
  show_heatmap_legend = FALSE,
  width = unit(3.5, "cm"),
  height = unit(0.55 * length(selected_gene_sets), "cm"),
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(
      significance_symbol(padj_matrix[selected_gene_sets[i], j]),
      x, y, gp = gpar(fontsize = 8, fontface = "bold")
    )
  }
)

gsea_direction_legend = Legend(
  labels = names(gsea_direction_colors),
  title = "enrichment direction",
  legend_gp = gpar(fill = unname(gsea_direction_colors))
)
gsea_significance_legend = Legend(
  labels = c("padj < 0.05", "padj < 0.01", "padj < 0.001"),
  title = "significance",
  type = "points",
  pch = c("*", "**", "***")
)
gene_program_legend = Legend(
  labels = gsub("\n", " ", unname(gene_set_labels[selected_gene_sets])),
  title = "gene callouts",
  legend_gp = gpar(fill = unname(gene_set_callout_colors[selected_gene_sets]))
)

heatmap = loading_heatmap %v% gsea_heatmap
truth_grob = grid.grabExpr(
  draw(
    heatmap,
    heatmap_legend_list = list(
      gsea_direction_legend, gsea_significance_legend, gene_program_legend
    ),
    heatmap_legend_side = "bottom",
    annotation_legend_side = "bottom",
    merge_legends = FALSE
  ),
  width = figure_width,
  height = figure_height
)
p = gridExtra::arrangeGrob(grobs = list(truth_grob), nrow = 1)
p


## figure export ----

if (export_figure) {
  pdf(
    file.path(output_dir, "fig7b_scITD_gene_loading_truth.pdf"),
    width = figure_width, height = figure_height, useDingbats = FALSE
  )
  grid.draw(p)
  dev.off()
}
