
# Summarize gene-level cross-cell-type Pearson correlations for truth and CTSE methods

# For each gene and focal cell type, summarize its correlations with the same gene in other matched cell types 
# across test samples using median(abs(correlation), na.rm = TRUE) separately for truth and each method
# Undefined pairwise correlations, such as those caused by constant expression, are omitted, so the number of contributing pairs can differ between truth and methods
# <method>_n_partner_cell_types records the number of finite partner correlations used to calculate that method's median

library(dplyr)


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
  "bMIND",
  "ENIGMAL2",
  "BLUE",
  "scTAPE"
)


## paths and configuration ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

source_repository_module("config_helpers.R", repo_root = repo_root)
source_repository_module("mapping_helpers.R", repo_root = repo_root)
source_repository_module("celltype_pairwise_cor_helpers.R", repo_root = repo_root)

config_row = read_deconv_config(config_include, repo_root = repo_root)
eval_config = read_pairwise_eval_config(config_include, repo_root = repo_root)
expected_truth_type = eval_config$expected_truth_type[[1]]
performance_slug = paste0(
  config_slug(config_row),
  "__truth-",
  expected_truth_type
)

benchmark_root = file.path(repo_root, "Benchmarking_obj")
output_dir = file.path(
  repo_root,
  "benchmark_summary",
  "covariance_specificity_summary"
)


## summarize one dataset ----

summarize_dataset_specificity = function(dataset_name) {
  performance_dir = file.path(
    benchmark_root,
    dataset_name,
    "deconv_performance"
  )
  method_dir = file.path(
    performance_dir,
    performance_slug,
    "celltype_pairwise_pearson_cor"
  )
  truth_path = file.path(
    performance_dir,
    paste0("truth_", expected_truth_type),
    "celltype_pairwise_pearson_cor",
    "Z_truth.txt"
  )

  truth_cor = read_pairwise_ctse_matrix(
    truth_path,
    label = paste(dataset_name, "truth", expected_truth_type, "pairwise correlation")
  )

  indep_ref_dir = resolve_indep_ref_dir(dataset_name, repo_root = repo_root)
  indep_ref_phi = readRDS(file.path(indep_ref_dir, "refPhi.RDS"))
  indep_ref_genes = rownames(attr(indep_ref_phi, "phi.cs", exact = TRUE))
  if (is.null(indep_ref_genes)) {
    stop("Missing phi.cs gene names in ", basename(indep_ref_dir), "/refPhi.RDS")
  }

  indep_mapping = read_indep_ref_cell_type_mapping(
    list(dataset = dataset_name, ref_dir = indep_ref_dir),
    repo_root = repo_root
  )
  truth_pair_table = parse_celltype_pair_names(colnames(truth_cor))
  truth_cell_types = unique(c(
    truth_pair_table$cell_type_a,
    truth_pair_table$cell_type_b
  ))
  matched_cell_types = intersect(
    unique(indep_mapping$target_cell_type),
    truth_cell_types
  )
  validate_pairwise_cell_types(
    matched_cell_types,
    label = paste(dataset_name, "matched cell types")
  )
  truth_pairs = truth_pair_table$pair[
    truth_pair_table$cell_type_a %in% matched_cell_types &
      truth_pair_table$cell_type_b %in% matched_cell_types
  ]
  truth_cor = truth_cor[, truth_pairs, drop = FALSE]
  truth_genes = rownames(truth_cor)

  # The truth median is fixed for each gene and focal cell type across all methods.
  dataset_scores = bind_rows(lapply(matched_cell_types, function(focal_cell_type) {
    partner_pairs = celltype_pair_columns(truth_pairs, focal_cell_type)
    data.frame(
      gene = truth_genes,
      focal_cell_type = rep(focal_cell_type, length(truth_genes)),
      truth_median_abs_cor = unname(apply(
        abs(truth_cor[, partner_pairs, drop = FALSE]),
        1,
        median,
        na.rm = TRUE
      )),
      in_indep_ref = truth_genes %in% indep_ref_genes,
      stringsAsFactors = FALSE
    )
  }))

  for (method_name in method_include) {
    dataset_scores[[method_name]] = NA_real_
  }
  for (count_name in paste0(method_include, "_n_partner_cell_types")) {
    dataset_scores[[count_name]] = 0L
  }

  method_paths = list.files(method_dir, pattern = "\\.txt$", full.names = TRUE)
  names(method_paths) = sub("\\.txt$", "", basename(method_paths))
  missing_methods = setdiff(method_include, names(method_paths))
  if (length(missing_methods) > 0L) {
    message(
      "  missing pairwise methods retained as NA with count 0: ",
      paste(missing_methods, collapse = ", ")
    )
  }
  method_paths = method_paths[intersect(method_include, names(method_paths))]
  if (length(method_paths) == 0L) {
    stop(dataset_name, ": no pairwise-correlation files for the selected methods")
  }

  for (method_name in names(method_paths)) {
    method_cor = read_pairwise_ctse_matrix(
      method_paths[[method_name]],
      label = paste(dataset_name, method_name, "pairwise correlation")
    )
    gene_index = match(truth_genes, rownames(method_cor))
    pair_keep = intersect(truth_pairs, colnames(method_cor))
    count_name = paste0(method_name, "_n_partner_cell_types")

    for (focal_cell_type in matched_cell_types) {
      partner_pairs = celltype_pair_columns(pair_keep, focal_cell_type)
      if (length(partner_pairs) == 0L) next

      # Missing gene indices yield NA rows; method availability does not change truth medians.
      method_x = method_cor[gene_index, partner_pairs, drop = FALSE]
      row_index = which(dataset_scores$focal_cell_type == focal_cell_type)
      dataset_scores[[method_name]][row_index] = unname(apply(
        abs(method_x),
        1,
        median,
        na.rm = TRUE
      ))
      dataset_scores[[count_name]][row_index] = as.integer(
        rowSums(is.finite(method_x))
      )
    }
  }

  dataset_scores = dataset_scores[, c(
    "gene", "focal_cell_type", "truth_median_abs_cor", "in_indep_ref",
    method_include,
    paste0(method_include, "_n_partner_cell_types")
  )]
  rownames(dataset_scores) = NULL
  dataset_scores
}


## selected-dataset results ----

gene_celltype_specificity_list = setNames(
  vector("list", length(dataset_include)),
  dataset_include
)

for (dataset_name in dataset_include) {
  message("Dataset: ", dataset_name)
  gene_celltype_specificity_list[[dataset_name]] = summarize_dataset_specificity(
    dataset_name
  )
  message("  gene/cell-type rows: ", nrow(gene_celltype_specificity_list[[dataset_name]]))
}


## export ----

saveRDS(
  gene_celltype_specificity_list,
  file = file.path(output_dir, paste0(config_include, "_median_abs_celltype_pairwise_cor.RDS"))
)
