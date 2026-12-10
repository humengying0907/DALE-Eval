
# Summarize CTSE Spearman correlations when spearman cor is calculated using all samples vs filtered samples

# highfrac cor was originally computed using DALE_Eval/eval/evaluate_ctse_performance.R
# which evaluated gene cor across samples with inferred InstaPrism frac > 0.1 
# Important note: sample filtering can alter truth-side evaluability, for example by leaving fewer than 10 eligible samples or making truth expression constant
# Therefore, the top N summary includes only genes shared by both correlation tables that remain truth-evaluable after high-fraction filtering
# Results can therefore differ from those in ctse_spearman_cor_summary/


## settings ----

dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_1k1k",
  "PBMC_Perez2022",
  #"PBMC_refined_1k1k",
  #"PBMC_refined_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023"
)

config_include = c("config01", "config02")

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
  "scTAPE",
  "bulk",
  "bulk_truthFrac_regressed",
  "bulk_InstaPrismFrac_regressed"
)

top_n_values = c(10L, 30L, 100L, 300L, 1000L, 3000L, 10000L)
min_frac = 0.001
min_n_sample = 10L
digits = 6L


## paths and configuration ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)
source_repository_module("config_helpers.R", repo_root = repo_root)

validate_values <- function(values, allowed, label) {
  bad <- setdiff(values, allowed)
  if (length(bad) > 0L) {
    stop(label, " contains unsupported values: ", paste(bad, collapse = ", "))
  }
}

validate_values(config_include, c("config01", "config02"), "config_include")

benchmark_root <- file.path(repo_root, "Benchmarking_obj")
assignment_path <- file.path(
  repo_root,
  "DALE_Eval",
  "configs",
  "benchmark_ref_assignment.txt"
)
mapping_path <- file.path(repo_root, "Indep_scReference", "cell_type_mapping.txt")
deconv_config_path <- file.path(
  repo_root,
  "DALE_Eval",
  "configs",
  "deconv_configs.txt"
)

assignments <- read_repository_table(assignment_path)
cell_type_mapping <- read_repository_table(mapping_path)
deconv_configs <- read_repository_table(deconv_config_path)

config_specs <- data.frame(
  config = c("config01", "config02"),
  truth_type = c("meancpm", "sumcount_cpm"),
  filter_frac = c("truth_cellfrac", "truth_transcriptfrac"),
  sample_mask_file = c(
    "InstaPrismfrac_config01_gt0.1.txt",
    "InstaPrismfrac_config02_gt0.1.txt"
  ),
  bulk_recipe = c("bulk-wcpm", "bulk-sumcount__norm-cpm"),
  truth_regress_frac = c("truth_cellfrac", "truth_transcriptfrac"),
  stringsAsFactors = FALSE
)
config_specs <- config_specs[
  config_specs$config %in% config_include,
  ,
  drop = FALSE
]

group_names <- c(
  paste0("top_", top_n_values),
  "all_genes"
)

datasets <- dataset_include
datasets <- datasets[file.exists(file.path(benchmark_root, datasets, "deconv_performance"))]

if (length(datasets) == 0L) {
  stop("No datasets selected")
}


## helpers ----

read_comparison_matrix <- function(path, label, na_to_zero = FALSE) {
  if (!file.exists(path)) {
    stop(label, " not found: ", path)
  }
  x <- read_numeric_matrix(path)
  if (na_to_zero) {
    x[is.na(x)] <- 0
  }
  x
}

read_named_cor_files <- function(cor_dir) {
  if (!dir.exists(cor_dir)) {
    return(character())
  }
  paths <- list.files(
    cor_dir,
    pattern = "[.]txt$",
    full.names = TRUE
  )
  stats::setNames(
    paths,
    sub("[.]txt$", "", basename(paths))
  )
}

mean_correlation <- function(values) {
  values <- as.numeric(values)
  finite_values <- values[is.finite(values)]
  if (length(finite_values) == 0L) {
    return(NA_real_)
  }
  round(mean(finite_values), digits)
}

truth_variable_genes <- function(truth, samples) {
  if (length(samples) < min_n_sample) {
    return(character())
  }

  truth_eval <- truth[, samples, drop = FALSE]
  variable <- apply(
    truth_eval,
    1L,
    function(values) {
      values <- values[is.finite(values)]
      length(values) >= min_n_sample && length(unique(values)) > 1L
    }
  )
  rownames(truth_eval)[variable]
}

empty_summary_table <- function() {
  data.frame(
    method = character(),
    cell_type = character(),
    group = character(),
    n_genes_evaluable = integer(),
    n_genes_used_for_avg_cor_all_samples = integer(),
    n_genes_used_for_avg_cor_filtered_samples = integer(),
    n_eval_samples_all = integer(),
    n_eval_samples_filtered = integer(),
    avg_cor_all_samples = numeric(),
    avg_cor_filtered_samples = numeric(),
    config = character(),
    stringsAsFactors = FALSE
  )
}


## compare all samples and high-fraction samples ----

summary_list <- stats::setNames(vector("list", length(datasets)), datasets)

for (dataset_name in datasets) {
  message("Dataset: ", dataset_name)

  dataset_root <- file.path(benchmark_root, dataset_name)
  split_path <- file.path(dataset_root, "self_reference", "sample_split.txt")
  assignment_row <- assignments[
    assignments$dataset == dataset_name,
    ,
    drop = FALSE
  ]

  if (!file.exists(split_path)) {
    message("  skip dataset: missing sample split ", split_path)
    summary_list[[dataset_name]] <- empty_summary_table()
    next
  }
  if (nrow(assignment_row) != 1L) {
    message("  skip dataset: expected one independent-reference assignment")
    summary_list[[dataset_name]] <- empty_summary_table()
    next
  }

  split_table <- read_repository_table(split_path)
  if (!all(c("group", "sampleIDs") %in% colnames(split_table))) {
    stop("Unexpected sample split columns: ", split_path)
  }
  test_samples <- unique(as.character(
    split_table$sampleIDs[split_table$group == "test"]
  ))

  indep_ref <- assignment_row$indep_ref[[1]]
  limma_path <- file.path(
    repo_root,
    "Indep_scReference",
    indep_ref,
    "limma_top_genes.csv"
  )
  if (!file.exists(limma_path)) {
    message("  skip dataset: missing independent-reference limma file ", limma_path)
    summary_list[[dataset_name]] <- empty_summary_table()
    next
  }

  limma_stats <- read.csv(
    limma_path,
    row.names = 1,
    check.names = FALSE
  )
  limma_stats <- as.matrix(limma_stats)
  storage.mode(limma_stats) <- "numeric"

  dataset_mapping <- cell_type_mapping[
    cell_type_mapping$dataset == dataset_name &
      cell_type_mapping$indep_ref == indep_ref,
    ,
    drop = FALSE
  ]

  dataset_rows <- list()

  for (config_idx in seq_len(nrow(config_specs))) {
    spec <- config_specs[config_idx, , drop = FALSE]
    config_id <- spec$config[[1]]
    truth_type <- spec$truth_type[[1]]
    recipe_id <- spec$bulk_recipe[[1]]
    regress_frac_name <- spec$truth_regress_frac[[1]]

    message("  Config: ", config_id)

    performance_dir <- file.path(
      dataset_root,
      "deconv_performance",
      paste0(config_slug(read_deconv_config(config_id, repo_root = repo_root)), "__truth-", truth_type)
    )
    all_cor_dir <- file.path(performance_dir, "spearman_cor")
    filtered_cor_dir <- file.path(
      performance_dir,
      "spearman_cor_highFrac_sample"
    )
    truth_dir <- file.path(dataset_root, "ctse_truth", truth_type)
    filter_frac_path <- file.path(
      dataset_root,
      "frac_input",
      paste0(spec$filter_frac[[1]], ".txt")
    )
    sample_mask_path <- file.path(
      dataset_root,
      "evaluation_metadata",
      "sample_mask",
      spec$sample_mask_file[[1]]
    )

    baseline_all_dir <- file.path(
      dataset_root,
      "deconv_performance",
      "bulk_baseline",
      "spearman_cor"
    )
    baseline_filtered_dir <- file.path(
      dataset_root,
      "deconv_performance",
      "bulk_baseline",
      "spearman_cor_highFrac_sample"
    )
    baseline_names <- c(
      bulk = paste0(
        "truth-", truth_type, "__", recipe_id, ".txt"
      ),
      bulk_truthFrac_regressed = paste0(
        "truth-", truth_type, "__", recipe_id,
        "__regress-", regress_frac_name, ".txt"
      ),
      bulk_InstaPrismFrac_regressed = paste0(
        "truth-", truth_type, "__", recipe_id,
        "__regress-InstaPrismfrac_", config_id, ".txt"
      )
    )
    baseline_all_paths <- stats::setNames(
      file.path(baseline_all_dir, baseline_names),
      names(baseline_names)
    )
    baseline_filtered_paths <- stats::setNames(
      file.path(baseline_filtered_dir, baseline_names),
      names(baseline_names)
    )

    required_paths <- c(
      "truth directory" = truth_dir,
      "fraction filter" = filter_frac_path,
      "sample mask" = sample_mask_path
    )
    missing_required <- names(required_paths)[!file.exists(required_paths)]
    if (length(missing_required) > 0L) {
      message(
        "    skip config: missing ",
        paste(missing_required, collapse = ", ")
      )
      next
    }

    all_method_files <- read_named_cor_files(all_cor_dir)
    filtered_method_files <- read_named_cor_files(filtered_cor_dir)
    methods <- intersect(
      setdiff(method_include, names(baseline_names)),
      intersect(names(all_method_files), names(filtered_method_files))
    )

    # Every selected method or baseline needs both saved correlation files.
    baseline_selected <- names(baseline_names) %in% method_include
    baseline_available <- file.exists(baseline_all_paths) &
      file.exists(baseline_filtered_paths) & baseline_selected
    if (any(baseline_selected & !baseline_available)) {
      message(
        "    skip baselines without paired correlation files: ",
        paste(names(baseline_names)[baseline_selected & !baseline_available], collapse = ", ")
      )
    }
    all_method_files <- c(
      all_method_files[methods],
      baseline_all_paths[baseline_available]
    )
    filtered_method_files <- c(
      filtered_method_files[methods],
      baseline_filtered_paths[baseline_available]
    )
    methods <- names(all_method_files)
    if (length(methods) == 0L) {
      message("    skip config: no paired method or baseline correlation files")
      next
    }

    truth_files <- if (dir.exists(truth_dir)) find_ctse_files(truth_dir) else stats::setNames(character(), character())
    filter_frac <- read_comparison_matrix(
      filter_frac_path,
      "truth fraction filter"
    )
    sample_mask <- read_comparison_matrix(
      sample_mask_path,
      "high-fraction sample mask"
    )
    mapped_cell_types <- intersect(
      dataset_mapping$target_cell_type,
      names(truth_files)
    )
    mapped_cell_types <- intersect(mapped_cell_types, colnames(filter_frac))
    mapped_cell_types <- intersect(mapped_cell_types, colnames(sample_mask))
    mapped_cell_types <- sort(unique(mapped_cell_types))

    for (cell_type in mapped_cell_types) {
      mapping_row <- dataset_mapping[
        dataset_mapping$target_cell_type == cell_type,
        ,
        drop = FALSE
      ]
      if (nrow(mapping_row) != 1L) {
        message(
          "    skip cell type ", cell_type,
          ": expected one independent-reference mapping"
        )
        next
      }

      indep_cell_type <- mapping_row$indep_ref_cell_type[[1]]
      if (!indep_cell_type %in% colnames(limma_stats)) {
        message(
          "    skip cell type ", cell_type,
          ": limma column not found for ", indep_cell_type
        )
        next
      }

      truth <- read_comparison_matrix(
        truth_files[[cell_type]],
        paste0("truth CTSE for ", cell_type),
        na_to_zero = TRUE
      )
      fraction_values <- filter_frac[, cell_type]
      fraction_pass <- rownames(filter_frac)[
        is.finite(fraction_values) & fraction_values > min_frac
      ]
      all_eval_samples <- Reduce(
        intersect,
        list(test_samples, colnames(truth), fraction_pass)
      )

      mask_values <- sample_mask[, cell_type]
      mask_pass <- rownames(sample_mask)[
        is.finite(mask_values) & mask_values == 1
      ]
      filtered_eval_samples <- intersect(all_eval_samples, mask_pass)

      eligible_genes <- truth_variable_genes(
        truth,
        filtered_eval_samples
      )

      limma_values <- limma_stats[, indep_cell_type]
      ranked_genes <- rownames(limma_stats)[order(
        limma_values,
        decreasing = TRUE,
        na.last = NA
      )]
      ranked_genes <- unique(ranked_genes)

      selected_gene_groups <- lapply(
        top_n_values,
        function(top_n) head(ranked_genes, top_n)
      )
      names(selected_gene_groups) <- paste0("top_", top_n_values)
      # all_genes is selected per method below without a limma gene restriction.

      for (method_name in methods) {
        method_all <- read_comparison_matrix(
          all_method_files[[method_name]],
          paste0("all-sample correlation for ", method_name)
        )
        method_filtered <- read_comparison_matrix(
          filtered_method_files[[method_name]],
          paste0("filtered correlation for ", method_name)
        )

        required_cell_type_matrices <- list(
          method_all,
          method_filtered
        )
        if (!all(vapply(
          required_cell_type_matrices,
          function(x) cell_type %in% colnames(x),
          logical(1)
        ))) {
          next
        }

        available_genes <- Reduce(
          intersect,
          list(
            eligible_genes,
            rownames(method_all),
            rownames(method_filtered)
          )
        )

        for (group_name in group_names) {
          genes <- if (group_name == "all_genes") {
            available_genes
          } else {
            intersect(selected_gene_groups[[group_name]], available_genes)
          }
          n_genes_evaluable <- length(genes)

          if (n_genes_evaluable == 0L) {
            method_all_values <- numeric()
            method_filtered_values <- numeric()
          } else {
            method_all_values <- method_all[genes, cell_type]
            method_filtered_values <- method_filtered[genes, cell_type]
          }

          dataset_rows[[length(dataset_rows) + 1L]] <- data.frame(
            method = method_name,
            cell_type = cell_type,
            group = group_name,
            n_genes_evaluable = n_genes_evaluable,
            n_genes_used_for_avg_cor_all_samples = sum(is.finite(method_all_values)),
            n_genes_used_for_avg_cor_filtered_samples = sum(is.finite(method_filtered_values)),
            n_eval_samples_all = length(all_eval_samples),
            n_eval_samples_filtered = length(filtered_eval_samples),
            avg_cor_all_samples = mean_correlation(method_all_values),
            avg_cor_filtered_samples =
              mean_correlation(method_filtered_values),
            config = config_id,
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }

  summary_list[[dataset_name]] <- if (length(dataset_rows) > 0L) {
    do.call(rbind, dataset_rows)
  } else {
    empty_summary_table()
  }

  message(
    "  Summary rows: ",
    nrow(summary_list[[dataset_name]])
  )
}


## export ----

output_path <- file.path(
  repo_root,
  "benchmark_summary",
  "sample_filter_effect_summary",
  "all_vs_highFrac_samples_summary_list.RDS"
)
saveRDS(summary_list, output_path)
message("Saved: ", output_path)
