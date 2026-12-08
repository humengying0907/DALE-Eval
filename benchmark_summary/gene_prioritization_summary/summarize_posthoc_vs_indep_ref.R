
# Summarize CTSE Spearman correlations for genes selected from different ranking sources

# Each source independently selects its top N genes for each cell type
# indep_ref_limma: genes ranked by cell-type-specific limma statistics from the independent reference
# logmean_margin: sample_logmean in the focal cell type minus the highest value among other cell types
# logmean_contrast: sample_logmean in the focal cell type minus the average across other cell types
# meanlog_margin: the same margin calculation, using sample_mean instead of sample_logmean
# meanlog_mean_contrast: sample_mean in the focal cell type minus the average across other cell types
# genesigtest_adapted_fdr: genes ranked by BH-adjusted P values from an adaptation of ENIGMA's GeneSigTest; smaller values rank first
# Original GeneSigTest source: https://rdrr.io/github/WWXkenmo/ENIGMA_test/src/R/GeneSigTest.R

# n_genes_evaluable records the number of selected genes present in the correlation table after truth-side evaluability filtering
# n_genes_used_for_avg_cor records the number contributing to the average after excluding undefined correlations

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

config_include = "config01"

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

top_gene_source_include = c(
  "indep_ref_limma",
  "meanlog_margin",
  "meanlog_mean_contrast",
  "logmean_margin",
  "logmean_contrast",
  "genesigtest_adapted_fdr"
)

top_n_values = c(10L, 30L, 100L, 300L, 1000L, 3000L)


## paths and configuration ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

source_repository_module("config_helpers.R", repo_root = repo_root)
source_repository_module("sample_mean_nv_helpers.R", repo_root = repo_root)
source_repository_module("gene_prioritization_helpers.R", repo_root = repo_root)
source_repository_module("performance_summary_helpers.R", repo_root = repo_root)

config_row = read_deconv_config(config_include, repo_root = repo_root)
eval_configs = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "eval_configs.txt"))
eval_config = eval_configs[eval_configs$config_id == config_include, , drop = FALSE]
if (nrow(eval_config) != 1L) {
  stop("Expected exactly one evaluation config for ", config_include)
}
truth_type = eval_config$expected_truth_type[[1]]
performance_slug = paste0(config_slug(config_row), "__truth-", truth_type)
eval_sample_col = paste0("n_eval_samples_", truth_type)
dataset_info = read_benchmark_dataset_info(repo_root)
posthoc_sources = setdiff(
  top_gene_source_include,
  c("indep_ref_limma", "genesigtest_adapted_fdr")
)


## helpers ----

empty_summary_table = function() {
  data.frame(
    method = character(),
    cell_type = character(),
    group = character(),
    top_gene_source = character(),
    avg_cor = numeric(),
    n_genes_evaluable = integer(),
    n_genes_used_for_avg_cor = integer(),
    n_eval_samples = integer(),
    tissue = character(),
    ct_abundance = numeric(),
    stringsAsFactors = FALSE
  )
}

build_score_top_gene_groups = function(score_values, bulk_genes, decreasing) {
  score_values = score_values[
    is.finite(score_values) & names(score_values) %in% bulk_genes
  ]
  gene_names = names(score_values)
  score_order = if (decreasing) {
    order(-score_values, gene_names)
  } else {
    order(score_values, gene_names)
  }
  ranked_genes = gene_names[score_order]
  setNames(
    lapply(top_n_values, function(top_n) head(ranked_genes, top_n)),
    paste0("top_", top_n_values)
  )
}


## summarize selected datasets and methods ----

summary_list = setNames(vector("list", length(dataset_include)), dataset_include)

for (dataset_name in dataset_include) {
  message("Dataset: ", dataset_name)
  paths = resolve_deconv_paths(dataset_name, config_include, repo_root = repo_root)
  cor_dir = file.path(paths$obj_dir, "deconv_performance", performance_slug, "spearman_cor")
  cor_paths = setNames(file.path(cor_dir, paste0(method_include, ".txt")), method_include)
  missing_methods = names(cor_paths)[!file.exists(cor_paths)]
  if (length(missing_methods) > 0L) {
    message("  missing Spearman methods skipped: ", paste(missing_methods, collapse = ", "))
  }
  cor_paths = cor_paths[file.exists(cor_paths)]
  if (length(cor_paths) == 0L) {
    summary_list[[dataset_name]] = empty_summary_table()
    next
  }

  cor_matrices = lapply(cor_paths, read_summary_numeric_matrix, required = TRUE)
  all_cell_types = sort(unique(unlist(lapply(cor_matrices, colnames))))
  indep_top_groups = if ("indep_ref_limma" %in% top_gene_source_include) {
    build_top_gene_groups_by_cell_type(
      dataset = dataset_name,
      config_row = config_row,
      cell_types_raw = all_cell_types,
      top_n_values = top_n_values,
      repo_root = repo_root
    )
  } else {
    NULL
  }
  bulk_genes = read_bulk_gene_names(dataset_name, config_row$bulk_input[[1]], repo_root = repo_root)
  mask = read_cor_na_acceptable_mask(dataset_name, truth_type, repo_root = repo_root)
  dataset_annotation = dataset_info[dataset_info$dataset == dataset_name, , drop = FALSE]

  genesigtest_path = gene_prioritization_genesigtest_output_path(paths)
  genesigtest_matrix = NULL
  if ("genesigtest_adapted_fdr" %in% top_gene_source_include) {
    if (file.exists(genesigtest_path)) {
      genesigtest_matrix = read_summary_numeric_matrix(genesigtest_path, required = TRUE)
    } else {
      message("  GeneSigTest ranking unavailable; skipped")
    }
  }

  dataset_rows = list()
  for (method_name in names(cor_matrices)) {
    cor_matrix = cor_matrices[[method_name]]
    score_paths = gene_prioritization_method_output_paths(paths, method_name, lib_norm = FALSE)
    score_paths = unlist(score_paths[posthoc_sources], use.names = TRUE)
    missing_sources = names(score_paths)[!file.exists(score_paths)]
    if (length(missing_sources) > 0L) {
      message("  ", method_name, " missing rankings skipped: ", paste(missing_sources, collapse = ", "))
    }
    score_paths = score_paths[file.exists(score_paths)]
    score_matrices = lapply(score_paths, read_summary_numeric_matrix, required = TRUE)
    if (!is.null(genesigtest_matrix)) {
      score_matrices[["genesigtest_adapted_fdr"]] = genesigtest_matrix
    }

    cell_types_raw = colnames(cor_matrix)
    cell_types = standardize_summary_cell_types(dataset_name, cell_types_raw, dataset_info)
    for (cell_type_index in seq_along(cell_types_raw)) {
      cell_type_raw = cell_types_raw[[cell_type_index]]
      cell_type = cell_types[[cell_type_index]]
      metadata_index = match(cell_type_raw, dataset_annotation$cell_type_raw)
      if (is.na(metadata_index)) {
        metadata_index = match(cell_type, dataset_annotation$cell_type)
      }
      metadata = dataset_annotation[metadata_index, , drop = FALSE]

      cor_values = cor_matrix[, cell_type_raw]
      names(cor_values) = rownames(cor_matrix)
      acceptable_mask_values = setNames(rep(FALSE, length(cor_values)), names(cor_values))
      if (cell_type_raw %in% colnames(mask)) {
        common_mask_genes = intersect(names(cor_values), rownames(mask))
        acceptable_mask_values[common_mask_genes] = mask[common_mask_genes, cell_type_raw] == 1
      }

      for (top_gene_source in top_gene_source_include) {
        if (top_gene_source == "indep_ref_limma") {
          gene_groups = indep_top_groups[[cell_type_raw]]
        } else {
          score_matrix = score_matrices[[top_gene_source]]
          if (is.null(score_matrix) || !cell_type_raw %in% colnames(score_matrix)) {
            next
          }
          score_values = score_matrix[, cell_type_raw]
          names(score_values) = rownames(score_matrix)
          gene_groups = build_score_top_gene_groups(
            score_values,
            bulk_genes,
            decreasing = top_gene_source != "genesigtest_adapted_fdr"
          )
        }

        group_summary = summarize_cor_vector_by_groups(
          cor_values = cor_values,
          acceptable_mask_values = acceptable_mask_values,
          gene_groups = gene_groups
        )
        dataset_rows[[length(dataset_rows) + 1L]] = data.frame(
          method = method_name,
          cell_type = cell_type,
          group = group_summary$group,
          top_gene_source = top_gene_source,
          avg_cor = group_summary$avg_cor,
          n_genes_evaluable = group_summary$n_genes_evaluable,
          n_genes_used_for_avg_cor = group_summary$n_genes_used_for_avg_cor,
          n_eval_samples = metadata[[eval_sample_col]][[1]],
          tissue = metadata$tissue[[1]],
          ct_abundance = metadata$ct_abundance[[1]],
          row.names = NULL,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  summary_list[[dataset_name]] = if (length(dataset_rows) > 0L) {
    dataset_summary = do.call(rbind, dataset_rows)
    rownames(dataset_summary) = NULL
    dataset_summary
  } else {
    empty_summary_table()
  }
  message("  summary rows: ", nrow(summary_list[[dataset_name]]))
}


## export ----

output_path = file.path(
  repo_root,
  "benchmark_summary",
  "gene_prioritization_summary",
  "posthoc_vs_indep_ref_summary_list.RDS"
)
saveRDS(summary_list, file = output_path)
message("Saved summary list: ", output_path)
