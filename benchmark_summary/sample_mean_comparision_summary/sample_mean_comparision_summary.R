
# Compare truth and inferred sample-mean profiles across cell types (config01 by default)

# truth-weighted ordering score: checks whether cell-type ordering is preserved for each gene, giving larger truth differences more weight
# Specifically, load truth and method summaries from their respective deconv_performance/.../sample_mean/ folders and compare expression ordering across matched cell types
# For example, if truth expression is highest in T cells, followed by B cells and Myeloid cells, check whether the inferred profile preserves these relationships
# Each gene receives one score per method, ranging from -1 to 1: 1 means all non-tied truth relationships are preserved, -1 means all are reversed, and 0 means no net weighted agreement
# NA in a method's score may result from one of the following:
# - The method file or gene is missing from the export
# - A matched cell type is missing, or truth/inferred means are non-finite for that gene
# - Truth expression is constant across matched cell types, so its ordering cannot be defined
# in_indep_ref: TRUE when the gene occurs in the phi.cs matrix stored in the assigned independent reference's refPhi.RDS; this is an annotation, not a gene filter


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

config_include = "config01"


## paths and configuration ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

source_repository_module("config_helpers.R", repo_root = repo_root)

summary_dir = file.path(
  repo_root,
  "benchmark_summary",
  "sample_mean_comparision_summary"
)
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
dataset_info = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "benchmark_dataset_info.txt"))
cell_type_mapping = read_repository_table(file.path(repo_root, "Indep_scReference", "cell_type_mapping.txt"))


## shared sample-mean inputs ----

dataset_inputs = setNames(vector("list", length(dataset_include)), dataset_include)

for (dataset_name in dataset_include) {
  message("Dataset: ", dataset_name)

  performance_dir = file.path(
    repo_root, "Benchmarking_obj", dataset_name, "deconv_performance"
  )
  truth_sample_mean = suppressWarnings(read_numeric_matrix(file.path(
    performance_dir,
    paste0("truth_", expected_truth_type),
    "sample_mean",
    "Z_truth.txt"
  )))

  indep_ref_dir = resolve_indep_ref_dir(dataset_name, repo_root = repo_root)
  indep_ref_name = basename(indep_ref_dir)

  # Keep the existing cell-type selection from the signature header and mapping.
  # Read one data row to identify the implicit gene-ID column in signature CSVs.
  indep_ref_cell_types = colnames(read.csv(
    file.path(indep_ref_dir, "rowMeans_sig.csv"),
    row.names = 1,
    nrows = 1L,
    check.names = FALSE
  ))
  dataset_mapping = cell_type_mapping[
    cell_type_mapping$dataset == dataset_name &
      cell_type_mapping$indep_ref == indep_ref_name,
    ,
    drop = FALSE
  ]
  mapped_cell_types = unique(dataset_mapping$target_cell_type[
    dataset_mapping$indep_ref_cell_type %in% indep_ref_cell_types
  ])
  mapped_cell_types = mapped_cell_types[
    !is.na(mapped_cell_types) & nzchar(mapped_cell_types)
  ]
  matched_cell_types = intersect(colnames(truth_sample_mean), mapped_cell_types)

  abundance_rows = dataset_info[
    dataset_info$dataset == dataset_name &
      dataset_info$cell_type_raw %in% matched_cell_types,
    c("cell_type_raw", "ct_abundance")
  ]
  cell_type_meta = aggregate(
    ct_abundance ~ cell_type_raw,
    data = abundance_rows,
    FUN = sum,
    na.rm = TRUE
  )
  cell_type_meta = cell_type_meta[order(
    -cell_type_meta$ct_abundance,
    cell_type_meta$cell_type_raw
  ), ]
  missing_abundance = setdiff(matched_cell_types, cell_type_meta$cell_type_raw)
  if (length(missing_abundance) > 0L) {
    stop(
      dataset_name, " is missing truth-abundance annotations for: ",
      paste(missing_abundance, collapse = ", ")
    )
  }
  matched_cell_types = cell_type_meta$cell_type_raw
  if (length(matched_cell_types) < 2L) {
    stop(dataset_name, " has fewer than two matched cell types")
  }

  # Read the stored phi.cs matrix directly for gene membership.
  indep_ref_phi = readRDS(file.path(indep_ref_dir, "refPhi.RDS"))
  indep_ref_genes = rownames(attr(indep_ref_phi, "phi.cs", exact = TRUE))
  if (is.null(indep_ref_genes)) {
    stop("Missing phi.cs gene names in ", indep_ref_name, "/refPhi.RDS")
  }

  method_paths = setNames(file.path(
    performance_dir, performance_slug, "sample_mean",
    paste0(method_include, ".txt")
  ), method_include)
  missing_methods = names(method_paths)[!file.exists(method_paths)]
  if (length(missing_methods) > 0L) {
    message("  missing method files retained as NA: ", paste(missing_methods, collapse = ", "))
  }
  method_sample_means = lapply(method_paths, function(path) {
    if (file.exists(path)) suppressWarnings(read_numeric_matrix(path)) else NULL
  })

  dataset_inputs[[dataset_name]] = list(
    truth_sample_mean = truth_sample_mean[, matched_cell_types, drop = FALSE],
    method_sample_means = method_sample_means,
    in_indep_ref = rownames(truth_sample_mean) %in% indep_ref_genes
  )
}

rm(indep_ref_phi)


## truth-weighted ordering score ----

# Compare cell-type ordering for each gene, weighted by absolute truth differences.
# An inferred tie contributes zero; shifts and positive rescaling preserve the score.
calculate_truth_weighted_ordering_score = function(truth_matrix, inferred_matrix) {
  output = setNames(rep(NA_real_, nrow(truth_matrix)), rownames(truth_matrix))
  complete = rowSums(
    is.finite(truth_matrix) & is.finite(inferred_matrix)
  ) == ncol(truth_matrix)
  if (!any(complete)) {
    return(output)
  }

  truth_complete = truth_matrix[complete, , drop = FALSE]
  inferred_complete = inferred_matrix[complete, , drop = FALSE]
  pair_index = utils::combn(seq_len(ncol(truth_complete)), 2L)
  truth_difference =
    truth_complete[, pair_index[1L, ], drop = FALSE] -
    truth_complete[, pair_index[2L, ], drop = FALSE]
  inferred_difference =
    inferred_complete[, pair_index[1L, ], drop = FALSE] -
    inferred_complete[, pair_index[2L, ], drop = FALSE]

  truth_weight = abs(truth_difference)
  denominator = rowSums(truth_weight)
  numerator = rowSums(
    truth_weight * sign(truth_difference) * sign(inferred_difference)
  )
  score = rep(NA_real_, nrow(truth_complete))
  truth_has_ordering = is.finite(denominator) & denominator > 0
  score[truth_has_ordering] =
    numerator[truth_has_ordering] / denominator[truth_has_ordering]
  output[rownames(truth_complete)] = score
  output
}

truth_weighted_ordering_score_summary_list = setNames(
  vector("list", length(dataset_include)), dataset_include
)

for (dataset_name in dataset_include) {
  inputs = dataset_inputs[[dataset_name]]
  truth_sample_mean = inputs$truth_sample_mean
  matched_cell_types = colnames(truth_sample_mean)
  score_table = as.data.frame(matrix(
    NA_real_,
    nrow = nrow(truth_sample_mean),
    ncol = length(method_include),
    dimnames = list(rownames(truth_sample_mean), method_include)
  ), check.names = FALSE)

  for (method_name in method_include) {
    method_sample_mean = inputs$method_sample_means[[method_name]]
    if (
      is.null(method_sample_mean) ||
        !all(matched_cell_types %in% colnames(method_sample_mean))
    ) {
      next
    }
    method_genes = intersect(rownames(truth_sample_mean), rownames(method_sample_mean))
    if (length(method_genes) == 0L) {
      next
    }
    score_table[method_genes, method_name] = calculate_truth_weighted_ordering_score(
      truth_sample_mean[method_genes, matched_cell_types, drop = FALSE],
      method_sample_mean[method_genes, matched_cell_types, drop = FALSE]
    )
  }

  score_table$in_indep_ref = inputs$in_indep_ref
  truth_weighted_ordering_score_summary_list[[dataset_name]] = score_table
}

saveRDS(
  truth_weighted_ordering_score_summary_list,
  file.path(summary_dir, "truth_weighted_ordering_score_summary_list.RDS")
)


## legacy concordance correlation coefficient (CCC) ----

# Compare the actual expression profiles across cell types for each gene.
# CCC also penalizes differences in mean level and scale, even if ordering agrees.
# this result is not used in latest visualization
calculate_ccc = function(truth_matrix, inferred_matrix) {
  output = setNames(rep(NA_real_, nrow(truth_matrix)), rownames(truth_matrix))
  complete = rowSums(
    is.finite(truth_matrix) & is.finite(inferred_matrix)
  ) == ncol(truth_matrix)
  if (!any(complete)) {
    return(output)
  }

  truth_complete = truth_matrix[complete, , drop = FALSE]
  inferred_complete = inferred_matrix[complete, , drop = FALSE]
  truth_mean = rowMeans(truth_complete)
  inferred_mean = rowMeans(inferred_complete)
  truth_centered = truth_complete - truth_mean
  inferred_centered = inferred_complete - inferred_mean

  truth_variance = rowMeans(truth_centered^2)
  inferred_variance = rowMeans(inferred_centered^2)
  covariance = rowMeans(truth_centered * inferred_centered)
  denominator =
    truth_variance + inferred_variance + (truth_mean - inferred_mean)^2
  ccc = rep(NA_real_, nrow(truth_complete))
  defined = is.finite(denominator) & denominator > 0
  ccc[defined] = 2 * covariance[defined] / denominator[defined]

  negligible_boundary_error =
    is.finite(ccc) & abs(ccc) > 1 & abs(ccc) <= 1 + 1e-12
  ccc[negligible_boundary_error] = pmax(
    -1, pmin(1, ccc[negligible_boundary_error])
  )
  ccc[is.finite(ccc) & abs(ccc) > 1] = NA_real_
  output[rownames(truth_complete)] = ccc
  output
}

ccc_summary_list = setNames(vector("list", length(dataset_include)), dataset_include)

for (dataset_name in dataset_include) {
  inputs = dataset_inputs[[dataset_name]]
  truth_sample_mean = inputs$truth_sample_mean
  matched_cell_types = colnames(truth_sample_mean)
  score_table = as.data.frame(matrix(
    NA_real_,
    nrow = nrow(truth_sample_mean),
    ncol = length(method_include),
    dimnames = list(rownames(truth_sample_mean), method_include)
  ), check.names = FALSE)

  for (method_name in method_include) {
    method_sample_mean = inputs$method_sample_means[[method_name]]
    if (
      is.null(method_sample_mean) ||
        !all(matched_cell_types %in% colnames(method_sample_mean))
    ) {
      next
    }
    method_genes = intersect(rownames(truth_sample_mean), rownames(method_sample_mean))
    if (length(method_genes) == 0L) {
      next
    }
    score_table[method_genes, method_name] = calculate_ccc(
      truth_sample_mean[method_genes, matched_cell_types, drop = FALSE],
      method_sample_mean[method_genes, matched_cell_types, drop = FALSE]
    )
  }

  score_table$in_indep_ref = inputs$in_indep_ref
  ccc_summary_list[[dataset_name]] = score_table
}

saveRDS(ccc_summary_list, file.path(summary_dir, "ccc_summary_list.RDS"))
