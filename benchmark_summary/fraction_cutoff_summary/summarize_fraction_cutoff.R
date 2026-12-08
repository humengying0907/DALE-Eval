
# Summarize the effect of frac cut choices on gene cor and sample retained after filtering

# Evaluated on selected method and config to illustrate fraction-cutoff effects in Figure 8b
# Gene by cell-type spearman cor are firstly summarized as InstaPrism_frac_cut_<cutoff>.txt, then summarized for downstream visualization


## settings ----

dataset = "PBMC_1k1k"
config_id = "config01"
method = "InstaPrism"
cell_type_include = c("B_cell", "Myeloid", "NK", "T_cell")

frac_cutoffs = c(0, 0.001, 0.01, 0.03, 0.05, 0.1, 0.15)
top_n = 1000L
digits = 6L


## paths and inputs ----

# Run from the repository root or benchmark_summary/fraction_cutoff_summary
repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

source_repository_module("config_helpers.R", repo_root = repo_root)
source_repository_module("evalu.R", repo_root = repo_root)
source_repository_module("performance_summary_helpers.R", repo_root = repo_root)
source_repository_module("celltype_pairwise_cor_helpers.R", repo_root = repo_root)

paths = resolve_deconv_paths(dataset, config_id, repo_root = repo_root)
eval_configs = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "eval_configs.txt"))
eval_config = eval_configs[eval_configs$config_id == config_id, , drop = FALSE]
truth_type = eval_config$expected_truth_type[[1]]
truth_min_frac = eval_config$min_frac[[1]]
min_n_sample = eval_config$min_n_sample[[1]]

output_dir = file.path(repo_root, "benchmark_summary", "fraction_cutoff_summary")
method_dir = file.path(paths$output_dir, method)
truth_dir = file.path(paths$obj_dir, "ctse_truth", truth_type)
baseline_cor_path = file.path(
  paths$obj_dir,
  "deconv_performance",
  paste0(config_slug(paths$config), "__truth-", truth_type),
  "spearman_cor",
  paste0(method, ".txt")
)

baseline_cor = read_summary_numeric_matrix(baseline_cor_path)
baseline_cor = baseline_cor[, cell_type_include, drop = FALSE]
truth_fraction = read_summary_numeric_matrix(file.path(
  paths$obj_dir,
  "frac_input",
  paste0(eval_config$filter_frac[[1]], ".txt")
))
inferred_fraction = read_summary_numeric_matrix(file.path(
  method_dir,
  "InstaPrismfrac.txt"
))
test_samples = read_pairwise_test_samples(paths$obj_dir)$samples

# The fraction export uses independent-reference names, including myeloid for Myeloid
indep_mapping = read_summary_indep_mapping(
  dataset,
  basename(paths$ref_dir),
  repo_root = repo_root
)
fraction_columns = setNames(
  ifelse(
    cell_type_include %in% colnames(inferred_fraction),
    cell_type_include,
    indep_mapping$indep_ref_cell_type[
      match(cell_type_include, indep_mapping$target_cell_type)
    ]
  ),
  cell_type_include
)

# Select the independent-reference top genes once, before cutoff-specific finite-correlation filtering
top_gene_groups = build_top_gene_groups_by_cell_type(
  dataset = dataset,
  config_row = paths$config,
  cell_types_raw = cell_type_include,
  top_n_values = top_n,
  repo_root = repo_root
)
gene_group = paste0("top_", top_n)


## gene correlations and sample counts ----

cutoff_labels = vapply(
  frac_cutoffs,
  function(value) format(value, scientific = FALSE, trim = TRUE),
  character(1)
)
cor_by_cutoff = setNames(lapply(frac_cutoffs, function(cutoff) {
  matrix(
    NA_real_,
    nrow = nrow(baseline_cor),
    ncol = ncol(baseline_cor),
    dimnames = dimnames(baseline_cor)
  )
}), cutoff_labels)
cor_by_cutoff[["0"]] = baseline_cor
summary_rows = list()

for (cell_type in cell_type_include) {
  message("Cell type: ", cell_type)
  truth = read_numeric_matrix(file.path(truth_dir, paste0(cell_type, ".txt.gz")))
  estimate = read_numeric_matrix(file.path(method_dir, paste0(cell_type, ".txt.gz")))

  common_samples = Reduce(intersect, list(
    test_samples,
    colnames(truth),
    colnames(estimate),
    rownames(truth_fraction)
  ))
  truth_fraction_values = truth_fraction[common_samples, cell_type]
  baseline_samples = common_samples[
    is.finite(truth_fraction_values) & truth_fraction_values > truth_min_frac
  ]
  inferred_fraction_values = inferred_fraction[
    baseline_samples,
    fraction_columns[[cell_type]]
  ]

  for (cutoff_index in seq_along(frac_cutoffs)) {
    cutoff = frac_cutoffs[[cutoff_index]]
    cutoff_label = cutoff_labels[[cutoff_index]]
    samples_kept = baseline_samples

    if (cutoff > 0) {
      samples_kept = baseline_samples[
        is.finite(inferred_fraction_values) & inferred_fraction_values > cutoff
      ]

      # Identical sample sets give the same correlations as cut_0
      if (identical(samples_kept, baseline_samples)) {
        cor_by_cutoff[[cutoff_label]][, cell_type] = baseline_cor[, cell_type]
      } else {
        gene_cor = compute_ctse_metric_rows(
          truth = truth,
          estimate = estimate,
          metric = "spearman_cor",
          samples = samples_kept,
          min_n_sample = min_n_sample
        )
        cor_by_cutoff[[cutoff_label]][names(gene_cor), cell_type] = round(
          gene_cor,
          digits = digits
        )
      }
    }

    # Constant truth or inferred expression gives NA at this cutoff
    # Fewer than min_n_sample retained samples gives NA for every gene
    # n_genes_used counts only the finite top-group correlations contributing to avg_cor
    genes = intersect(
      top_gene_groups[[cell_type]][[gene_group]],
      rownames(baseline_cor)
    )
    top_gene_cor = cor_by_cutoff[[cutoff_label]][genes, cell_type]
    top_gene_cor = top_gene_cor[is.finite(top_gene_cor)]

    summary_rows[[length(summary_rows) + 1L]] = data.frame(
      dataset = dataset,
      config_id = config_id,
      truth_type = truth_type,
      method = method,
      cell_type = cell_type,
      group = gene_group,
      frac_cutoff = cutoff,
      n_samples_baseline = length(baseline_samples),
      n_samples = length(samples_kept),
      pct_kept = 100 * length(samples_kept) / length(baseline_samples),
      n_genes_used = length(top_gene_cor),
      avg_cor = summary_mean(top_gene_cor),
      stringsAsFactors = FALSE
    )
  }

  rm(truth, estimate)
}

fraction_cutoff_summary = do.call(rbind, summary_rows)
rownames(fraction_cutoff_summary) = NULL


## export gene-level correlations and summaries ----

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Copy cut_0 directly so its file is identical to the existing benchmark table
file.copy(
  baseline_cor_path,
  file.path(output_dir, paste0(method, "_frac_cut_0.txt")),
  overwrite = TRUE
)

# Every positive-cutoff file has the same gene rows and cell-type columns as cut_0
for (cutoff_label in cutoff_labels[frac_cutoffs > 0]) {
  write_metric_matrix(
    cor_by_cutoff[[cutoff_label]],
    file.path(output_dir, paste0(method, "_frac_cut_", cutoff_label, ".txt")),
    digits = digits
  )
}

# One row per cell type and cutoff, containing the top-gene mean and actual sample retention
write.table(
  fraction_cutoff_summary,
  file.path(output_dir, "InstaPrism_fraction_cutoff_summary.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)
saveRDS(
  fraction_cutoff_summary,
  file.path(output_dir, "InstaPrism_fraction_cutoff_summary.RDS")
)
