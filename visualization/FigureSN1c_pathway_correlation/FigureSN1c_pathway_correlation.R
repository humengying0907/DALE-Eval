# Recovery of 22 cell-type expression programs across six BRCA cell types (config01)

# program definitions come from other_source_data/BRCA_Bassez2021_celltype_program_genes.tsv
# each heatmap row represents one cell-type-specific program
# left heatmap: Pearson correlation between truth and inferred ssGSEA scores across eligible benchmark samples
# ssGSEA uses each input's available program genes and gene background, requiring at least two program genes
# pathway correlations require at least 10 finite paired scores from samples with truth cell fraction > 0.001
# right heatmap: average finite gene-level Spearman correlation among available genes in each program
# missing genes and undefined correlations are excluded, so contributing gene counts can differ between methods

# left top boxplots summarize the 22 program-level ssGSEA Pearson correlations as shown in heatmap
# right top boxplots summarize the 22 program-level mean gene Spearman correlations as shown in heatmap
# each box contains 22 cell-type-program observations for every method and bulk baseline
# both heatmaps are additionally annotated by hallmark sample cor; it averages within-sample Hallmark correlations within each cell type, then the six cell-type means equally
# both heatmaps use the same method order, ranked by decreasing Hallmark sample-correlation mean

# figSN1c_ssgsea_scores.txt stores sample-level program scores
# figSN1c_source_data.txt stores heatmap values; figSN1c_sample_cor_source_data.txt stores Hallmark sample correlations

library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(grid)


## settings ----

dataset_name = "BRCA_Bassez2021"
config_include = "config01"
truth_type_include = "meancpm"
deconv_dir_name = paste0(
  config_include, "_bulk-wcpm__frac-InstaPrismfrac__ref-indep"
)
performance_dir_name = paste0(deconv_dir_name, "__truth-", truth_type_include)
sample_cor_gene_scope_dir = "sample_cor_hallmark_genes"

method_include = c(
  "InstaPrism", "EPICunmix", "Unico", "ENIGMAtrace", "TCA",
  "bMIND", "ENIGMAL2", "CIBERSORTx", "BLUE", "scTAPE"
)
baseline_include = c("bulk", "bulk_regressed")

# NULL ranks all methods and baselines by decreasing BRCA Hallmark sample correlation.
# Replace NULL with an explicit order to use the same chosen columns in both heatmaps.
method_order = NULL
cell_type_order = c(
  "Malignant", "T_cell", "Myeloid", "Fibroblasts", "Endothelial", "B_cell"
)
cell_type_palette = c(
  Malignant = "#ed7471",
  T_cell = "#f4a52e",
  Myeloid = "#9bba43",
  Fibroblasts = "#758fb0",
  Endothelial = "#82ced2",
  B_cell = "#fbd46d"
)

ssgsea_min_genes = 2L
ssgsea_normalize = TRUE
cor_color_limits = c(0.4, 0.9)
pathway_colors = c("#ffebeb", "#ff4e4e")
gene_colors = c("#fdeaf1", "#ee5b94")
sample_cor_color_limits = c(0.7, 1)
sample_cor_colors = c("white", "#91a8d9")
na_color = "#c5c5c5"

heatmap_width_cm = 10
heatmap_height_cm = 12
top_boxplot_height_cm = 2
figure_width = 14
figure_height = 8

# output_dir = "/Users/humengying0907/Desktop/Visualization/FigureSN1c_pathway_correlation"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

export_source_data = TRUE
export_figure = TRUE


## paths and program definitions ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)
obj_dir = file.path(repo_root, "Benchmarking_obj", dataset_name)
source_data_dir = file.path(repo_root, "visualization", "Source_data")
source_data_path = file.path(source_data_dir, "figSN1c_source_data.txt")
ssgsea_score_path = file.path(source_data_dir, "figSN1c_ssgsea_scores.txt")
sample_cor_source_path = file.path(source_data_dir, "figSN1c_sample_cor_source_data.txt")
program_gene_path = file.path(
  repo_root, "other_source_data", "BRCA_Bassez2021_celltype_program_genes.tsv"
)

dataset_info = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "benchmark_dataset_info.txt"))
dataset_annotation = dataset_info %>%
  filter(dataset == dataset_name, cell_type %in% cell_type_order) %>%
  distinct(cell_type_raw, cell_type, tissue, ct_abundance)

program_genes = read_repository_table(program_gene_path)
row_annotation = program_genes %>%
  distinct(cell_type_raw, pathway) %>%
  inner_join(dataset_annotation, by = "cell_type_raw") %>%
  mutate(cell_type = factor(cell_type, levels = cell_type_order)) %>%
  arrange(cell_type)


## evaluation settings and test samples ----

eval_configs = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "eval_configs.txt"))
eval_contract = eval_configs[eval_configs$config_id == config_include, , drop = FALSE]
filter_frac_name = eval_contract$filter_frac[[1L]]
min_truth_fraction = eval_contract$min_frac[[1L]]
min_n_sample = eval_contract$min_n_sample[[1L]]
baseline_ids = c(
  bulk = eval_contract$baseline_bulk_id[[1L]],
  bulk_regressed = eval_contract$baseline_InstaPrismFrac_regressed_id[[1L]]
)

sample_split = read_repository_table(file.path(obj_dir, "self_reference", "sample_split.txt"))
test_samples = unique(as.character(sample_split$sampleIDs[
  tolower(sample_split$group) == "test"
]))


## load or calculate ssGSEA scores ----

ssgsea_scores_exist = file.exists(ssgsea_score_path)

if (ssgsea_scores_exist) {
  ssgsea_scores = read_repository_table(ssgsea_score_path)
} else {
  source_repository_module("config_helpers.R", repo_root = repo_root)
  source_repository_module("runner_helpers.R", repo_root = repo_root)
  source_repository_module("evalu.R", repo_root = repo_root)
  paths = resolve_deconv_paths(dataset_name, config_include, repo_root = repo_root)
  filter_frac = as.matrix(read_repository_table(file.path(obj_dir, "frac_input", paste0(filter_frac_name, ".txt")), row.names = 1))

  bulk = prepare_bulk_for_deconv(read_numeric_matrix(paths$bulk_path), paths, "Bulk baseline")$bulk_expr
  bulk_regressed = read_numeric_matrix(file.path(
    obj_dir, "regressed_bulk", paste0(baseline_ids[["bulk_regressed"]], ".txt")
  ))

  score_rows = list()
  for (cell_type_raw in unique(row_annotation$cell_type_raw)) {
    message("Cell type: ", cell_type_raw)
    truth = read_numeric_matrix(file.path(
      obj_dir, "ctse_truth", truth_type_include, paste0(cell_type_raw, ".txt.gz")
    ))
    cell_programs = program_genes[program_genes$cell_type_raw == cell_type_raw, ]
    pathway_names = unique(cell_programs$pathway)
    gene_sets = setNames(lapply(pathway_names, function(pathway_name) {
      unique(cell_programs$gene[cell_programs$pathway == pathway_name])
    }), pathway_names)

    fraction_values = filter_frac[, cell_type_raw]
    eligible_samples = intersect(test_samples, rownames(filter_frac)[
      is.finite(fraction_values) & fraction_values > min_truth_fraction
    ])
    eligible_samples = intersect(eligible_samples, colnames(truth))

    # Score truth once, then score each method using its own available genes.
    for (method_name in c("truth", method_include, baseline_include)) {
      message("  Input: ", method_name)
      score_input = if (method_name == "truth") {
        truth
      } else if (method_name == "bulk") {
        bulk
      } else if (method_name == "bulk_regressed") {
        bulk_regressed
      } else {
        read_numeric_matrix(file.path(
          obj_dir, "deconv_res", deconv_dir_name, method_name,
          paste0(cell_type_raw, ".txt.gz")
        ))
      }

      samples = intersect(eligible_samples, colnames(score_input))
      input_gene_sets = lapply(gene_sets, intersect, y = rownames(score_input))
      score_gene_sets = input_gene_sets[lengths(input_gene_sets) >= ssgsea_min_genes]
      scores = matrix(
        NA_real_, nrow = length(pathway_names), ncol = length(samples),
        dimnames = list(pathway_names, samples)
      )

      if (length(samples) >= min_n_sample && length(score_gene_sets) > 0L) {
        score_param = GSVA::ssgseaParam(
          score_input[, samples, drop = FALSE],
          score_gene_sets,
          minSize = ssgsea_min_genes,
          normalize = ssgsea_normalize
        )
        scored_input = as.matrix(GSVA::gsva(score_param, verbose = FALSE))
        scores[rownames(scored_input), samples] = scored_input[, samples, drop = FALSE]
      }

      # Matrix columns are samples; programs vary first when flattening the score matrix.
      score_rows[[length(score_rows) + 1L]] = expand_grid(
        sample = samples, pathway = pathway_names
      ) %>%
        mutate(
          cell_type = dataset_annotation$cell_type[
            match(cell_type_raw, dataset_annotation$cell_type_raw)
          ],
          config = config_include,
          method = method_name,
          score = as.vector(scores)
        )
    }
  }

  ssgsea_scores = bind_rows(score_rows) %>%
    pivot_wider(
      id_cols = c(sample, cell_type, pathway, config),
      names_from = method, values_from = score
    )

  rm(
    score_rows, bulk, bulk_regressed, truth, score_input, cell_programs,
    gene_sets, input_gene_sets, score_gene_sets, scores
  )
}



## pathway correlations from ssGSEA scores ----

# The score cache uses the BRCA dataset selected in settings.
pathway_cor_summary = ssgsea_scores %>%
  filter(
    config == config_include,
    cell_type %in% cell_type_order,
    sample %in% test_samples
  ) %>%
  pivot_longer(
    cols = all_of(c(method_include, baseline_include)),
    names_to = "method", values_to = "estimate_score"
  ) %>%
  group_by(config, cell_type, pathway, method) %>%
  summarise(
    n_samples_for_pathway_cor = sum(is.finite(truth) & is.finite(estimate_score)),
    pathway_cor = {
      paired = is.finite(truth) & is.finite(estimate_score)
      if (sum(paired) >= min_n_sample &&
          sd(truth[paired]) > 0 && sd(estimate_score[paired]) > 0) {
        cor(truth[paired], estimate_score[paired], method = "pearson")
      } else NA_real_
    },
    .groups = "drop"
  )


## gene correlations and Hallmark sample correlations ----

gene_cor_paths = c(
  setNames(file.path(
    obj_dir, "deconv_performance", performance_dir_name,
    "spearman_cor", paste0(method_include, ".txt")
  ), method_include),
  setNames(file.path(
    obj_dir, "deconv_performance", "bulk_baseline", "spearman_cor",
    paste0("truth-", truth_type_include, "__", baseline_ids[baseline_include], ".txt")
  ), baseline_include)
)
sample_cor_paths = c(
  setNames(file.path(
    obj_dir, "deconv_performance", performance_dir_name,
    sample_cor_gene_scope_dir, paste0(method_include, ".txt")
  ), method_include),
  setNames(file.path(
    obj_dir, "deconv_performance", "bulk_baseline", sample_cor_gene_scope_dir,
    paste0("truth-", truth_type_include, "__", baseline_ids[baseline_include], ".txt")
  ), baseline_include)
)

metric_rows = list()
sample_cor_rows = list()
for (method_name in c(method_include, baseline_include)) {
  # Preserve undefined correlations as NA when loading metric tables.
  gene_cor_table = as.matrix(read_repository_table(gene_cor_paths[[method_name]], row.names = 1))
  sample_cor_table = as.matrix(read_repository_table(sample_cor_paths[[method_name]], row.names = 1))

  for (cell_type_raw in unique(row_annotation$cell_type_raw)) {
    # Retain every available test-sample correlation before averaging finite values.
    samples = intersect(test_samples, rownames(sample_cor_table))
    sample_cor_rows[[length(sample_cor_rows) + 1L]] = data.frame(
      dataset = dataset_name,
      config = config_include,
      sample = samples,
      cell_type = dataset_annotation$cell_type[
        match(cell_type_raw, dataset_annotation$cell_type_raw)
      ],
      method = method_name,
      sample_cor = as.numeric(sample_cor_table[samples, cell_type_raw]),
      stringsAsFactors = FALSE
    )
    cell_programs = program_genes[program_genes$cell_type_raw == cell_type_raw, ]

    for (pathway_name in unique(cell_programs$pathway)) {
      pathway_genes = intersect(
        cell_programs$gene[cell_programs$pathway == pathway_name],
        rownames(gene_cor_table)
      )
      gene_values = gene_cor_table[pathway_genes, cell_type_raw]
      gene_values = gene_values[is.finite(gene_values)]
      metric_rows[[length(metric_rows) + 1L]] = data.frame(
        cell_type_raw = cell_type_raw,
        pathway = pathway_name,
        method = method_name,
        avg_gene_cor_for_genes_in_pathway = if (length(gene_values) > 0L) mean(gene_values) else NA_real_,
        n_genes_for_avg_gene_cor = length(gene_values),
        stringsAsFactors = FALSE
      )
    }
  }
}

sample_cor_source_data = bind_rows(sample_cor_rows)
sample_cor_summary = sample_cor_source_data %>%
  group_by(dataset, config, cell_type, method) %>%
  summarise(
    n_samples_for_avg_cor = sum(is.finite(sample_cor)),
    avg_sample_cor = if (any(is.finite(sample_cor))) {
      mean(sample_cor[is.finite(sample_cor)])
    } else NA_real_,
    .groups = "drop"
  )

# The sample-correlation summary supplies dataset labels for the correlation export.
plot_df = pathway_cor_summary %>%
  inner_join(dataset_annotation, by = "cell_type") %>%
  left_join(bind_rows(metric_rows), by = c("cell_type_raw", "pathway", "method")) %>%
  left_join(sample_cor_summary, by = c("config", "cell_type", "method"))

rm(metric_rows, sample_cor_rows, gene_cor_table, sample_cor_table, cell_programs)


## method order and displayed means ----

# Average the cell-type means equally; the number of samples and program rows does not set their weight.
method_ranking = sample_cor_summary %>%
  group_by(method) %>%
  summarise(
    n_cell_types_for_avg_sample_cor = sum(is.finite(avg_sample_cor)),
    avg_sample_cor = if (any(is.finite(avg_sample_cor))) {
      mean(avg_sample_cor[is.finite(avg_sample_cor)])
    } else NA_real_,
    .groups = "drop"
  ) %>%
  arrange(desc(avg_sample_cor), method)

if (is.null(method_order)) {
  method_order = method_ranking$method
}

plot_df = plot_df %>%
  mutate(
    cell_type = factor(cell_type, levels = cell_type_order),
    method = factor(method, levels = method_order)
  ) %>%
  arrange(cell_type, match(pathway, row_annotation$pathway), method)

sample_cor_source_data = sample_cor_source_data %>%
  arrange(
    match(cell_type, cell_type_order), match(method, method_order), match(sample, test_samples)
  )

# Record program means alongside the sample-correlation annotation; boxplots use the individual rows.
top_annotation_df = plot_df %>%
  group_by(method) %>%
  summarise(
    n_programs_for_avg_pathway_cor = sum(is.finite(pathway_cor)),
    avg_pathway_cor = if (any(is.finite(pathway_cor))) {
      mean(pathway_cor[is.finite(pathway_cor)])
    } else NA_real_,
    n_programs_for_avg_gene_cor = sum(is.finite(avg_gene_cor_for_genes_in_pathway)),
    avg_gene_cor = if (any(is.finite(avg_gene_cor_for_genes_in_pathway))) {
      mean(avg_gene_cor_for_genes_in_pathway[is.finite(avg_gene_cor_for_genes_in_pathway)])
    } else NA_real_,
    .groups = "drop"
  ) %>%
  left_join(method_ranking, by = "method") %>%
  arrange(match(method, method_order))


## heatmap matrices ----

pathway_wide = plot_df %>%
  select(pathway, method, pathway_cor) %>%
  pivot_wider(names_from = method, values_from = pathway_cor)
pathway_cor_mat = as.matrix(pathway_wide[
  match(row_annotation$pathway, pathway_wide$pathway), method_order, drop = FALSE
])
rownames(pathway_cor_mat) = row_annotation$pathway

gene_wide = plot_df %>%
  select(pathway, method, avg_gene_cor_for_genes_in_pathway) %>%
  pivot_wider(names_from = method, values_from = avg_gene_cor_for_genes_in_pathway)
gene_cor_mat = as.matrix(gene_wide[
  match(row_annotation$pathway, gene_wide$pathway), method_order, drop = FALSE
])
rownames(gene_cor_mat) = row_annotation$pathway

rm(pathway_wide, gene_wide)


## heatmaps ----

sample_cor_color_fun = colorRamp2(sample_cor_color_limits, sample_cor_colors)

pathway_top_annotation = HeatmapAnnotation(
  `Pathway cor` = anno_boxplot(
    pathway_cor_mat,
    gp = gpar(fill = '#d9d9d9', col = "black"),
    height = unit(top_boxplot_height_cm, "cm"),
    axis_param = list(gp = gpar(fontsize = 8))
  ),
  `Hallmark sample cor` = top_annotation_df$avg_sample_cor,
  col = list(`Hallmark sample cor` = sample_cor_color_fun),
  na_col = na_color,
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = 9)
)
gene_top_annotation = HeatmapAnnotation(
  `Mean gene cor` = anno_boxplot(
    gene_cor_mat,
    gp = gpar(fill = '#d9d9d9', col = "black"),
    height = unit(top_boxplot_height_cm, "cm"),
    axis_param = list(gp = gpar(fontsize = 8))
  ),
  `Hallmark sample cor` = top_annotation_df$avg_sample_cor,
  col = list(`Hallmark sample cor` = sample_cor_color_fun),
  na_col = na_color,
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = 9)
)

h_pathway = Heatmap(
  pathway_cor_mat,
  name = "Pathway cor",
  col = colorRamp2(cor_color_limits, pathway_colors),
  na_col = na_color,
  cluster_rows = FALSE,
  cluster_row_slices = FALSE,
  cluster_columns = FALSE,
  row_split = row_annotation$cell_type,
  row_title = NULL,
  row_names_side = "left",
  row_names_max_width = unit(7.2, "cm"),
  row_names_gp = gpar(fontsize = 9),
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = 10),
  column_title = "Pathway score correlation",
  column_title_gp = gpar(fontsize = 10),
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (is.finite(pathway_cor_mat[i, j])) {
      grid.text(sprintf("%.2f", pathway_cor_mat[i, j]), x, y, gp = gpar(fontsize = 8))
    }
  },
  left_annotation = rowAnnotation(
    `Cell type` = row_annotation$cell_type,
    col = list(`Cell type` = cell_type_palette),
    annotation_name_rot = 45,
    annotation_name_gp = gpar(fontsize = 9)
  ),
  top_annotation = pathway_top_annotation,
  width = unit(heatmap_width_cm, "cm"),
  height = unit(heatmap_height_cm, "cm")
)

h_gene = Heatmap(
  gene_cor_mat,
  name = "Mean gene cor",
  col = colorRamp2(cor_color_limits, gene_colors),
  na_col = na_color,
  cluster_rows = FALSE,
  cluster_row_slices = FALSE,
  cluster_columns = FALSE,
  row_split = row_annotation$cell_type,
  row_title = NULL,
  show_row_names = FALSE,
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = 10),
  column_title = "Mean gene correlation",
  column_title_gp = gpar(fontsize = 10),
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (is.finite(gene_cor_mat[i, j])) {
      grid.text(sprintf("%.2f", gene_cor_mat[i, j]), x, y, gp = gpar(fontsize = 8))
    }
  },
  top_annotation = gene_top_annotation,
  width = unit(heatmap_width_cm, "cm"),
  height = unit(heatmap_height_cm, "cm")
)

h = h_pathway + h_gene


## export source data ----

source_data = plot_df %>%
  select(
    dataset, config, cell_type, pathway, method, pathway_cor,
    avg_gene_cor_for_genes_in_pathway, avg_sample_cor
  )

if (export_source_data && !ssgsea_scores_exist) {
  write.table(
    ssgsea_scores, ssgsea_score_path,
    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
  )
}


if (export_source_data) {
  write.table(
    source_data, source_data_path,
    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
  )
  write.table(
    sample_cor_source_data, sample_cor_source_path,
    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
  )
}


## export figure ----

if (export_figure) {
  pdf(
    file.path(output_dir, "FigureSN1c_pathway_correlation.pdf"),
    width = figure_width,
    height = figure_height
  )
  draw(
    h,
    ht_gap = unit(0.8, "cm"),
    heatmap_legend_side = "bottom",
    annotation_legend_side = "bottom",
    merge_legends = TRUE
  )
  dev.off()
}
