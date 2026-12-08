
# Summarize method gene coverage for the main config01 benchmark

# gene_export_coverage: genes supplied in bulk, exported by the method, and exported genes present in the independent reference
# gene_evaluation_coverage: genes used for the all-genes average Spearman correlation, alongside truth-side evaluable gene counts
# constant_gene_summary: constant CTSE profiles among exported genes that are evaluable on the truth side
# reference membership uses each method's input source, as selected by reference_source_by_method
# InstaPrism uses refPhi.RDS phi.cs; ENIGMAL2/ENIGMAtrace use rowMeans_sig.csv; bMIND/EPICunmix use bMIND_profile.csv
# BLUE/scTAPE use the full gene index of the processed reference h5ad under scRNA_datasets
# CIBERSORTx reference membership uses cbsx_sig.txt, although its CTSE export is not restricted to signature genes
# TCA/Unico have no independent-reference gene restriction; their two reference-overlap counts are NA

## settings ----

dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_1k1k",
  "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023",
  "PBMC_refined_1k1k",
  "PBMC_refined_Perez2022"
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
evaluation_scopes = c("all_samples", "filtered_samples")
instaprism_min_frac = 0.1

# h5ad denotes the processed scRNA source resolved from the assigned reference name.
# NA denotes methods without an independent-reference gene restriction.
reference_source_by_method = c(
  "InstaPrism" = "refPhi.RDS",
  "EPICunmix" = "bMIND_profile.csv",
  "ENIGMAtrace" = "rowMeans_sig.csv",
  "Unico" = NA_character_,
  "TCA" = NA_character_,
  "CIBERSORTx" = "cbsx_sig.txt",
  "bMIND" = "bMIND_profile.csv",
  "ENIGMAL2" = "rowMeans_sig.csv",
  "BLUE" = "h5ad",
  "scTAPE" = "h5ad"
)


## paths and configuration ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

source_repository_module("config_helpers.R", repo_root = repo_root)
source_repository_module("performance_summary_helpers.R", repo_root = repo_root)
source_repository_module("evalu.R", repo_root = repo_root)
source_repository_module("celltype_pairwise_cor_helpers.R", repo_root = repo_root)

summary_dir = file.path(repo_root, "benchmark_summary", "method_coverage_summary")
dataset_info = read_benchmark_dataset_info(repo_root)
eval_configs = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "eval_configs.txt"))
eval_config = eval_configs[
  eval_configs$config_id == config_include,
  ,
  drop = FALSE
]
if (nrow(eval_config) != 1L) {
  stop("Expected exactly one evaluation config for ", config_include)
}
truth_type = eval_config$expected_truth_type[[1]]
min_frac = eval_config$min_frac[[1]]
min_n_sample = eval_config$min_n_sample[[1]]

spearman_summary_list = readRDS(file.path(
  repo_root,
  "benchmark_summary",
  "ctse_spearman_cor_summary",
  "spearman_by_top_genes_summary_list.RDS"
))


## small input helpers ----

# Read gene IDs without keeping the expression values in memory.
read_coverage_gene_names = function(path) {
  sep = if (grepl("\\.csv$", path)) "," else "\t"
  unique(read_matrix_gene_names(path, sep = sep))
}

# Read the AnnData var index only; the expression matrix remains on disk.
# Match truth eligibility in the high-fraction comparison workflow.
truth_variable_genes = function(truth, samples) {
  if (length(samples) < min_n_sample) return(character(0))

  truth_eval = truth[, samples, drop = FALSE]
  variable = apply(truth_eval, 1L, function(values) {
    values = values[is.finite(values)]
    length(values) >= min_n_sample && length(unique(values)) > 1L
  })
  rownames(truth_eval)[variable]
}

count_constant_genes = function(x) {
  if (nrow(x) == 0L) return(0L)
  if (ncol(x) < 2L) return(NA_integer_)

  finite_profile = rowSums(is.finite(x)) == ncol(x)
  constant_profile = rowSums(x != x[, 1L], na.rm = TRUE) == 0L
  as.integer(sum(finite_profile & constant_profile))
}


## shared dataset inputs ----

dataset_inputs = setNames(vector("list", length(dataset_include)), dataset_include)

for (dataset_name in dataset_include) {
  paths = resolve_deconv_paths(dataset_name, config_include, repo_root = repo_root)
  method_dirs = setNames(file.path(paths$output_dir, method_include), method_include)
  method_files = lapply(method_dirs, function(path) {
    if (dir.exists(path)) ctse_cell_type_files(path) else character(0)
  })
  available_methods = names(method_files)[lengths(method_files) > 0L]
  missing_methods = setdiff(method_include, available_methods)
  if (length(missing_methods) > 0L) {
    message(dataset_name, ": missing CTSE outputs skipped: ", paste(missing_methods, collapse = ", "))
  }
  method_files = method_files[available_methods]

  all_genes_summary = spearman_summary_list[[dataset_name]]
  all_genes_summary = all_genes_summary[
    all_genes_summary$config_id == config_include &
      all_genes_summary$truth_type == truth_type &
      all_genes_summary$group == "all_genes" &
      all_genes_summary$method %in% available_methods,
    c("method", "cell_type", "n_genes_evaluable", "n_genes_used_for_avg_cor"),
    drop = FALSE
  ]

  truth_files = ctse_cell_type_files(file.path(paths$obj_dir, "ctse_truth", truth_type))
  truth_cell_types = standardize_summary_cell_types(
    dataset_name, names(truth_files), dataset_info
  )
  all_genes_summary$cell_type_raw = names(truth_files)[match(
    all_genes_summary$cell_type, truth_cell_types
  )]
  if (anyNA(all_genes_summary$cell_type_raw)) {
    stop("Cannot match Spearman-summary cell types to truth files for ", dataset_name)
  }

  mask = read_cor_na_acceptable_mask(dataset_name, truth_type, repo_root = repo_root)
  truth_fractions = read_summary_numeric_matrix(file.path(
    paths$obj_dir, "frac_input", paste0(eval_config$filter_frac[[1]], ".txt")
  ))
  test_samples = read_pairwise_test_samples(paths$obj_dir)$samples
  sample_mask = read_summary_numeric_matrix(file.path(
    paths$obj_dir, "evaluation_metadata", "sample_mask",
    paste0(
      "InstaPrismfrac_", config_include, "_gt",
      format(instaprism_min_frac, scientific = FALSE, trim = TRUE), ".txt"
    )
  ))
  cell_types_raw = unique(all_genes_summary$cell_type_raw)
  truth_evaluable_genes = list(
    all_samples = setNames(lapply(cell_types_raw, function(cell_type_raw) {
      rownames(mask)[which(mask[, cell_type_raw] == 0)]
    }), cell_types_raw),
    filtered_samples = setNames(vector("list", length(cell_types_raw)), cell_types_raw)
  )
  eligible_samples = list(
    all_samples = setNames(vector("list", length(cell_types_raw)), cell_types_raw),
    filtered_samples = setNames(vector("list", length(cell_types_raw)), cell_types_raw)
  )

  for (cell_type_raw in cell_types_raw) {
    truth = read_numeric_matrix(truth_files[[cell_type_raw]])
    fraction_values = truth_fractions[, cell_type_raw]
    fraction_samples = rownames(truth_fractions)[
      is.finite(fraction_values) & fraction_values > min_frac
    ]
    all_samples = Reduce(intersect, list(test_samples, colnames(truth), fraction_samples))
    mask_values = sample_mask[, cell_type_raw]
    mask_samples = rownames(sample_mask)[is.finite(mask_values) & mask_values == 1]
    filtered_samples = intersect(all_samples, mask_samples)

    eligible_samples$all_samples[[cell_type_raw]] = all_samples
    eligible_samples$filtered_samples[[cell_type_raw]] = filtered_samples
    truth_evaluable_genes$filtered_samples[[cell_type_raw]] = truth_variable_genes(
      truth, filtered_samples
    )
    rm(truth)
  }

  reference_sources = reference_source_by_method[available_methods]
  indep_ref_genes = setNames(vector("list", length(available_methods)), available_methods)

  # Read each shared source once per dataset; TCA/Unico retain NULL gene sets.
  for (reference_source in unique(reference_sources[!is.na(reference_sources)])) {
    if (reference_source == "refPhi.RDS") {
      indep_ref_phi = readRDS(file.path(paths$ref_dir, reference_source))
      reference_genes = rownames(attr(indep_ref_phi, "phi.cs", exact = TRUE))
      if (is.null(reference_genes)) {
        stop("Missing phi.cs gene names in ", paths$ref_dir, "/refPhi.RDS")
      }
      rm(indep_ref_phi)
    } else if (reference_source == "h5ad") {
      reference_name = basename(paths$ref_dir)
      # Match the shared PBMC source convention used by BLUE/scTAPE runners.
      source_name = if (reference_name == "PBMC_refined_AIDA2024") {
        "PBMC_AIDA2024"
      } else {
        reference_name
      }
      reference_genes = unique(read_h5ad_gene_names(file.path(
        repo_root, "scRNA_datasets", source_name,
        paste0(source_name, "_processed.h5ad")
      )))
    } else {
      reference_genes = read_coverage_gene_names(file.path(paths$ref_dir, reference_source))
    }

    for (method_name in names(reference_sources)[which(reference_sources == reference_source)]) {
      indep_ref_genes[[method_name]] = reference_genes
    }
  }

  dataset_inputs[[dataset_name]] = list(
    bulk_path = paths$bulk_path,
    method_files = method_files,
    all_genes_summary = all_genes_summary,
    truth_evaluable_genes = truth_evaluable_genes,
    eligible_samples = eligible_samples,
    indep_ref_genes = indep_ref_genes,
    filtered_cor_dir = file.path(
      paths$obj_dir, "deconv_performance",
      paste0(config_slug(paths$config), "__truth-", truth_type),
      "spearman_cor_highFrac_sample"
    )
  )
}

rm(mask, truth_fractions, sample_mask)


## 1. overall gene export coverage ----

# Gene sets were checked to match across exported cell types within each method.
# One representative cell-type file therefore supplies the method's export count.
gene_export_rows = list()

for (dataset_name in dataset_include) {
  inputs = dataset_inputs[[dataset_name]]
  n_genes_bulk_input = length(read_coverage_gene_names(inputs$bulk_path))

  for (method_name in names(inputs$method_files)) {
    method_genes = read_coverage_gene_names(inputs$method_files[[method_name]][[1]])
    reference_genes = inputs$indep_ref_genes[[method_name]]
    gene_export_rows[[length(gene_export_rows) + 1L]] = data.frame(
      dataset = dataset_name,
      method = method_name,
      n_genes_bulk_input = n_genes_bulk_input,
      n_genes_ctse_output = length(method_genes),
      n_genes_ctse_output_in_indep_ref = if (is.null(reference_genes)) {
        NA_integer_
      } else {
        length(intersect(method_genes, reference_genes))
      },
      stringsAsFactors = FALSE
    )
  }
}

gene_export_coverage = do.call(rbind, gene_export_rows)
rownames(gene_export_coverage) = NULL


## 2. genes used for correlation and truth-side evaluable genes ----

# Both truth-side counts are independent of the method's export and use the row's sample scope.
# The reference-overlap count uses the method-specific source, or NA for TCA/Unico.
# CIBERSORTx's all-gene correlation count can exceed its signature-restricted truth count.
gene_evaluation_rows = list()

for (dataset_name in dataset_include) {
  inputs = dataset_inputs[[dataset_name]]

  for (method_name in unique(inputs$all_genes_summary$method)) {
    method_rows = inputs$all_genes_summary[
      inputs$all_genes_summary$method == method_name, , drop = FALSE
    ]
    filtered_cor = read_summary_numeric_matrix(file.path(
      inputs$filtered_cor_dir, paste0(method_name, ".txt")
    ))
    reference_genes = inputs$indep_ref_genes[[method_name]]

    for (i in seq_len(nrow(method_rows))) {
      row = method_rows[i, , drop = FALSE]
      for (evaluation_scope in evaluation_scopes) {
        truth_genes = inputs$truth_evaluable_genes[[evaluation_scope]][[row$cell_type_raw]]
        n_genes_used = if (evaluation_scope == "all_samples") {
          row$n_genes_used_for_avg_cor
        } else {
          genes = intersect(truth_genes, rownames(filtered_cor))
          sum(is.finite(filtered_cor[genes, row$cell_type_raw]))
        }

        gene_evaluation_rows[[length(gene_evaluation_rows) + 1L]] = data.frame(
          dataset = dataset_name,
          method = row$method,
          cell_type = row$cell_type,
          evaluation_scope = evaluation_scope,
          n_genes_used_for_avg_cor = n_genes_used,
          n_genes_truth_evaluable = length(truth_genes),
          n_genes_truth_evaluable_in_indep_ref = if (is.null(reference_genes)) {
            NA_integer_
          } else {
            length(intersect(truth_genes, reference_genes))
          },
          stringsAsFactors = FALSE
        )
      }
    }
    rm(filtered_cor)
  }
}

gene_evaluation_coverage = do.call(rbind, gene_evaluation_rows)
rownames(gene_evaluation_coverage) = NULL


## 3. constant profiles among truth-evaluable exported genes ----
# Each scope uses its own truth-evaluable genes and eligible samples.

constant_gene_rows = list()

for (dataset_name in dataset_include) {
  message("Counting constant profiles: ", dataset_name)
  inputs = dataset_inputs[[dataset_name]]

  for (i in seq_len(nrow(inputs$all_genes_summary))) {
    row = inputs$all_genes_summary[i, , drop = FALSE]
    method_file = inputs$method_files[[row$method]][[row$cell_type_raw]]
    ctse = read_numeric_matrix(method_file)
    for (evaluation_scope in evaluation_scopes) {
      evaluable_genes = intersect(
        rownames(ctse), inputs$truth_evaluable_genes[[evaluation_scope]][[row$cell_type_raw]]
      )
      eval_samples = intersect(
        colnames(ctse), inputs$eligible_samples[[evaluation_scope]][[row$cell_type_raw]]
      )

      # A stale summary would mix counts from different CTSE exports.
      if (evaluation_scope == "all_samples" && length(evaluable_genes) != row$n_genes_evaluable) {
        stop(
          "Evaluable gene count differs from the Spearman summary for ",
          dataset_name, "/", row$method, "/", row$cell_type,
          "; refresh the gene-level evaluation and Spearman summary first"
        )
      }

      constant_gene_rows[[length(constant_gene_rows) + 1L]] = data.frame(
        dataset = dataset_name,
        method = row$method,
        cell_type = row$cell_type,
        evaluation_scope = evaluation_scope,
        n_genes_evaluable = length(evaluable_genes),
        n_genes_constant = count_constant_genes(ctse[
          evaluable_genes, eval_samples, drop = FALSE
        ]),
        stringsAsFactors = FALSE
      )
    }
    rm(ctse)
  }
}

constant_gene_summary = do.call(rbind, constant_gene_rows)
rownames(constant_gene_summary) = NULL


## export ----

saveRDS(gene_export_coverage, file.path(summary_dir, "gene_export_coverage.RDS"))
saveRDS(gene_evaluation_coverage, file.path(summary_dir, "gene_evaluation_coverage.RDS"))
saveRDS(constant_gene_summary, file.path(summary_dir, "constant_gene_summary.RDS"))
