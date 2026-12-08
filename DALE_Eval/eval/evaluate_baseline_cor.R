#!/usr/bin/env Rscript

# Gene-level correlations between bulk baselines and CTSE truth.

args0 <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args0, value = TRUE)
script_path <- if (length(file_arg) > 0) {
  normalizePath(sub("^--file=", "", file_arg[[1]]), mustWork = TRUE)
} else {
  normalizePath("DALE_Eval/eval/evaluate_baseline_cor.R", mustWork = FALSE)
}

source(file.path(dirname(script_path), "..", "modules", "repository_helpers.R"))
repo_root <- find_repo_root(dirname(script_path))

source_repository_module("config_helpers.R", repo_root = repo_root)
source_repository_module("runner_helpers.R", repo_root = repo_root)
source_repository_module("evalu.R", repo_root = repo_root)
source_repository_module("performance_summary_helpers.R", repo_root = repo_root)
source_repository_module("celltype_pairwise_cor_helpers.R", repo_root = repo_root)

usage <- function() {
  cat(
    "Usage:\n",
    "  Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset DATASET --config_id CONFIG [options]\n\n",
    "Evaluate gene-level bulk-baseline correlations across eligible test samples.\n",
    "Prepare regressed matrices with benchmark_summary/preparation/build_bulk_baseline.R first.\n\n",
    "Options:\n",
    "  --dataset                One benchmark dataset. Required.\n",
    "  --config_id              config01, config02, config07, config08, or config09. Required.\n",
    "  --baselines              Comma-separated bulk, bulk_truthFrac_regressed,\n",
    "                           bulk_InstaPrismFrac_regressed; or all. Default: all.\n",
    "  --metrics                Comma-separated spearman_cor/pearson_cor. Default: spearman_cor.\n",
    "  --sample_sets            Comma-separated all_samples/highFrac_sample. Default: all_samples.\n",
    "  --instaprism_min_frac     Comma-separated inferred-fraction cutoffs. Default: 0.1.\n",
    "  --min_frac               Truth-fraction cutoff. Default: eval_configs.txt value.\n",
    "  --min_n_sample           Minimum eligible samples. Default: eval_configs.txt value.\n",
    "  --digits                 Output decimal places. Default: 6.\n",
    "Truth type, fraction filter, and baseline identifiers come from eval_configs.txt.\n",
    sep = ""
  )
}

cli_defaults <- list(
  dataset = NULL, config_id = NULL, baselines = "all",
  metrics = "spearman_cor", sample_sets = "all_samples",
  instaprism_min_frac = "0.1", min_frac = NULL, min_n_sample = NULL, digits = "6"
)

split_csv <- function(value) {
  values <- trimws(strsplit(value, ",", fixed = TRUE)[[1L]])
  values[nzchar(values)]
}

select_values <- function(value, choices, label) {
  values <- split_csv(value)
  if (identical(values, "all")) return(choices)
  if (!length(values) || anyDuplicated(values) || !all(values %in% choices)) {
    stop(label, " must select from ", paste(choices, collapse = ", "), ", or all")
  }
  values
}

parse_integer <- function(value, label, minimum = 0L) {
  number <- suppressWarnings(as.numeric(value))
  if (length(number) != 1L || !is.finite(number) || number < minimum ||
      number != floor(number) || number > .Machine$integer.max) {
    stop(label, " must be an integer >= ", minimum)
  }
  as.integer(number)
}

parse_cli_args <- function(args) {
  out <- cli_defaults
  allowed <- names(cli_defaults)
  i <- 1L
  while (i <= length(args)) {
    key_raw <- args[[i]]
    if (key_raw %in% c("--help", "-h")) {
      usage()
      quit(status = 0)
    }
    if (!startsWith(key_raw, "--")) stop("Unexpected positional argument: ", key_raw)
    key <- gsub("-", "_", sub("^--", "", key_raw))
    if (!key %in% allowed) stop("Unsupported argument: ", key_raw)
    if (i == length(args) || startsWith(args[[i + 1L]], "--")) {
      stop("Missing value for argument: ", key_raw)
    }
    out[[key]] <- args[[i + 1L]]
    i <- i + 2L
  }
  required <- c("dataset", "config_id")
  missing <- required[vapply(required, function(key) {
    is.null(out[[key]]) || !nzchar(out[[key]])
  }, logical(1))]
  if (length(missing)) {
    usage()
    stop("Missing required arguments: ", paste(missing, collapse = ", "))
  }
  if (any(vapply(out[required], function(value) grepl(",", value, fixed = TRUE), logical(1)))) {
    stop("Select one --dataset and one --config_id per invocation")
  }
  out$digits <- parse_integer(out$digits, "--digits")
  out
}

args <- parse_cli_args(commandArgs(trailingOnly = TRUE))
if (!dir.exists(file.path(repo_root, "Benchmarking_obj", args$dataset))) {
  stop("Unknown benchmark dataset: ", args$dataset)
}

eval_configs <- read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "eval_configs.txt"))
eval_contract <- eval_configs[eval_configs$config_id == args$config_id, , drop = FALSE]
if (nrow(eval_contract) != 1L) {
  stop("Expected one evaluation contract for config_id=", args$config_id)
}

## selected evaluation settings ----

dataset_include <- args$dataset
config_include <- args$config_id
baseline_include <- select_values(
  args$baselines,
  c("bulk", "bulk_truthFrac_regressed", "bulk_InstaPrismFrac_regressed"),
  "--baselines"
)
metrics <- select_values(args$metrics, c("spearman_cor", "pearson_cor"), "--metrics")
sample_sets <- select_values(args$sample_sets, c("all_samples", "highFrac_sample"), "--sample_sets")
instaprism_min_frac_include <- suppressWarnings(as.numeric(split_csv(args$instaprism_min_frac)))
min_frac <- if (is.null(args$min_frac)) {
  eval_contract$min_frac[[1L]]
} else {
  suppressWarnings(as.numeric(args$min_frac))
}
min_n_sample <- if (is.null(args$min_n_sample)) {
  as.integer(eval_contract$min_n_sample[[1L]])
} else {
  parse_integer(args$min_n_sample, "--min_n_sample", minimum = 1L)
}
digits <- args$digits
export_results <- TRUE

allowed_configs = c("config01", "config02", "config07", "config08", "config09")
if (!length(dataset_include) || !length(config_include) || !all(config_include %in% allowed_configs)) {
  stop("Select datasets and configurations from config01, config02, config07, config08, config09")
}
if (!length(baseline_include) || !all(baseline_include %in% c("bulk", "bulk_truthFrac_regressed", "bulk_InstaPrismFrac_regressed"))) {
  stop("Unknown baseline_include value")
}
if (!length(sample_sets) || !all(sample_sets %in% c("all_samples", "highFrac_sample"))) {
  stop("sample_sets must select all_samples and/or highFrac_sample")
}
if (!length(metrics) || !all(metrics %in% c("spearman_cor", "pearson_cor"))) {
  stop("metrics must select spearman_cor and/or pearson_cor")
}
if (
  length(min_frac) != 1L || !is.finite(min_frac) || min_frac < 0 || min_frac > 1 ||
  !length(instaprism_min_frac_include) || any(!is.finite(instaprism_min_frac_include)) ||
  any(instaprism_min_frac_include < 0 | instaprism_min_frac_include > 1) ||
  length(min_n_sample) != 1L || !is.finite(min_n_sample) || min_n_sample < 1 || min_n_sample != floor(min_n_sample)
) {
  stop("Fraction cutoffs must be between 0 and 1, and min_n_sample must be a positive integer")
}


## selected correlation combinations ----

format_cutoff = function(value) format(value, scientific = FALSE, trim = TRUE)

correlation_specs = expand.grid(
  dataset = dataset_include,
  config_id = config_include,
  baseline = baseline_include,
  sample_set = sample_sets,
  metric = metrics,
  instaprism_min_frac = instaprism_min_frac_include,
  stringsAsFactors = FALSE
)

# Refined PBMC datasets use standard test-sample evaluation only.
correlation_specs = correlation_specs[
  !(correlation_specs$dataset %in% c(
    "PBMC_refined_1k1k", "PBMC_refined_Perez2022"
  ) & correlation_specs$sample_set == "highFrac_sample"),
  , drop = FALSE
]

is_filtered = correlation_specs$sample_set == "highFrac_sample"
correlation_specs$instaprism_min_frac[!is_filtered] = NA_real_
selected_contracts = eval_configs[match(correlation_specs$config_id, eval_configs$config_id), , drop = FALSE]
correlation_specs$truth_type = selected_contracts$expected_truth_type
correlation_specs$baseline_id = ifelse(
  correlation_specs$baseline == "bulk",
  selected_contracts$baseline_bulk_id,
  ifelse(
    correlation_specs$baseline == "bulk_truthFrac_regressed",
    selected_contracts$baseline_truthFrac_regressed_id,
    selected_contracts$baseline_InstaPrismFrac_regressed_id
  )
)
correlation_specs$fraction_config_id = sub(
  "^.*__regress-InstaPrismfrac_", "",
  selected_contracts$baseline_InstaPrismFrac_regressed_id
)

correlation_specs$output_folder = correlation_specs$metric
correlation_specs$output_folder[is_filtered] = paste0(
  correlation_specs$metric[is_filtered], "_highFrac_sample"
)
separate_fraction_config = is_filtered & !correlation_specs$fraction_config_id %in% c("config01", "config02")
correlation_specs$output_folder[separate_fraction_config] = paste0(
  correlation_specs$output_folder[separate_fraction_config], "_",
  correlation_specs$fraction_config_id[separate_fraction_config]
)
custom_cutoff = is_filtered & correlation_specs$instaprism_min_frac != 0.1
correlation_specs$output_folder[custom_cutoff] = paste0(
  correlation_specs$output_folder[custom_cutoff], "_gt",
  vapply(correlation_specs$instaprism_min_frac[custom_cutoff], format_cutoff, character(1))
)
custom_truth_settings = min_frac != selected_contracts$min_frac | min_n_sample != selected_contracts$min_n_sample
correlation_specs$output_folder[custom_truth_settings] = paste0(
  correlation_specs$output_folder[custom_truth_settings],
  "_truthgt", format_cutoff(min_frac), "_n", min_n_sample
)
correlation_specs$output_path = file.path(
  repo_root, "Benchmarking_obj", correlation_specs$dataset,
  "deconv_performance", "bulk_baseline", correlation_specs$output_folder,
  paste0("truth-", correlation_specs$truth_type, "__", correlation_specs$baseline_id, ".txt")
)

# Generate shared outputs once, including all-sample results repeated across selected cutoffs
correlation_specs = correlation_specs[!duplicated(correlation_specs$output_path), , drop = FALSE]
correlation_specs = correlation_specs[order(
  match(correlation_specs$dataset, dataset_include),
  match(correlation_specs$config_id, config_include),
  match(correlation_specs$baseline, baseline_include),
  match(correlation_specs$sample_set, sample_sets),
  match(correlation_specs$metric, metrics),
  match(correlation_specs$instaprism_min_frac, instaprism_min_frac_include)
), , drop = FALSE]
rownames(correlation_specs) = NULL
rm(selected_contracts, is_filtered, separate_fraction_config, custom_cutoff, custom_truth_settings)


## correlation across eligible samples ----

evaluate_baseline_metric = function(truth_files, estimate, filter_frac, metric,
                                   min_frac, min_n_sample, test_samples, sample_mask = NULL) {
  cell_types = intersect(names(truth_files), colnames(filter_frac))
  if (!is.null(sample_mask)) {
    cell_types = intersect(cell_types, colnames(sample_mask))
  }
  cell_types = sort(cell_types)
  if (!length(cell_types)) {
    stop("No overlapping truth, fraction-filter, and sample-mask cell types")
  }

  metric_vectors = setNames(lapply(cell_types, function(cell_type) {
    truth = read_numeric_matrix(truth_files[[cell_type]])
    fraction_values = filter_frac[, cell_type]
    samples = intersect(test_samples, rownames(filter_frac)[
      is.finite(fraction_values) & fraction_values > min_frac
    ])
    if (!is.null(sample_mask)) {
      mask_values = sample_mask[, cell_type]
      samples = intersect(samples, rownames(sample_mask)[is.finite(mask_values) & mask_values == 1])
    }

    compute_ctse_metric_rows(
      truth = truth,
      estimate = estimate,
      metric = metric,
      samples = samples,
      min_n_sample = min_n_sample
    )
  }), cell_types)

  merge_metric_vectors(metric_vectors)
}


## calculate selected baseline correlations ----

for (dataset in dataset_include) {
  for (config_id in config_include) {
    config_specs = correlation_specs[
      correlation_specs$dataset == dataset & correlation_specs$config_id == config_id,
      , drop = FALSE
    ]
    if (!nrow(config_specs)) next

    contract = eval_configs[eval_configs$config_id == config_id, , drop = FALSE]
    paths = resolve_deconv_paths(dataset, config_id, repo_root = repo_root)
    truth_type = contract$expected_truth_type[[1]]
    truth_dir = file.path(paths$obj_dir, "ctse_truth", truth_type)
    filter_frac_path = file.path(paths$obj_dir, "frac_input", paste0(contract$filter_frac[[1]], ".txt"))
    split_path = file.path(paths$obj_dir, "self_reference", "sample_split.txt")
    if (!dir.exists(truth_dir) || !file.exists(filter_frac_path) || !file.exists(split_path)) {
      message("Skip ", dataset, " / ", config_id, ": missing truth, truth fractions, or testing-sample split")
      next
    }
    truth_files = ctse_cell_type_files(truth_dir)
    if (!length(truth_files)) {
      message("Skip ", dataset, " / ", config_id, ": no CTSE truth files")
      next
    }
    filter_frac = read_numeric_matrix(filter_frac_path)
    test_samples = read_pairwise_test_samples(paths$obj_dir)$samples

    # Reuse the same inferred fractions across all selected baselines and cutoffs
    fraction_config_id = config_specs$fraction_config_id[[1]]
    high_frac_available = FALSE
    if (any(config_specs$sample_set == "highFrac_sample")) {
      fraction_paths = resolve_deconv_paths(dataset, fraction_config_id, repo_root = repo_root)
      fraction_path = file.path(fraction_paths$output_dir, "InstaPrism", "InstaPrismfrac.txt")
      if (file.exists(fraction_path)) {
        inferred_fraction = read_numeric_matrix(fraction_path)
        if (fraction_paths$refType == "indep") {
          fraction_mapping = read_summary_indep_mapping(
            dataset, basename(fraction_paths$ref_dir), repo_root = repo_root
          )[, c("target_cell_type", "indep_ref_cell_type"), drop = FALSE]
        } else {
          fraction_mapping = data.frame(
            target_cell_type = names(truth_files),
            indep_ref_cell_type = names(truth_files),
            stringsAsFactors = FALSE
          )
        }
        fraction_mapping = unique(fraction_mapping[
          fraction_mapping$target_cell_type %in% names(truth_files) &
            fraction_mapping$indep_ref_cell_type %in% colnames(inferred_fraction),
          , drop = FALSE
        ])
        if (nrow(fraction_mapping)) {
          mask_samples = intersect(test_samples, rownames(inferred_fraction))
          fraction_values = inferred_fraction[
            mask_samples, fraction_mapping$indep_ref_cell_type, drop = FALSE
          ]
          high_frac_available = TRUE
        } else {
          message("Skip filtered results for ", dataset, " / ", config_id, ": no mapped fraction columns")
        }
      } else {
        message("Skip filtered results for ", dataset, " / ", config_id, ": missing ", fraction_path)
      }
    }

    for (baseline in unique(config_specs$baseline)) {
      baseline_jobs = config_specs[config_specs$baseline == baseline, , drop = FALSE]
      baseline_id = baseline_jobs$baseline_id[[1]]
      estimate_path = if (baseline == "bulk") {
        paths$bulk_path
      } else {
        file.path(paths$obj_dir, "regressed_bulk", paste0(baseline_id, ".txt"))
      }
      if (!file.exists(estimate_path)) {
        message("Skip ", dataset, " / ", baseline_id, ": missing ", estimate_path)
        next
      }
      estimate = if (baseline == "bulk") {
        prepare_bulk_for_deconv(read_numeric_matrix(paths$bulk_path), paths, method = "Bulk baseline")$bulk_expr
      } else {
        read_numeric_matrix(estimate_path)
      }

      for (spec_index in seq_len(nrow(baseline_jobs))) {
        spec = baseline_jobs[spec_index, , drop = FALSE]
        sample_set = spec$sample_set[[1]]
        metric = spec$metric[[1]]
        output_path = spec$output_path[[1]]
        sample_mask = NULL

        if (sample_set == "highFrac_sample") {
          if (!high_frac_available) next
          instaprism_min_frac = spec$instaprism_min_frac[[1]]
          sample_mask = 1L * (is.finite(fraction_values) & fraction_values > instaprism_min_frac)
          colnames(sample_mask) = fraction_mapping$target_cell_type
        }

        message("Dataset: ", dataset, "; config: ", config_id, "; baseline: ", baseline, "; samples: ", sample_set, "; metric: ", metric)
        baseline_cor = evaluate_baseline_metric(
          truth_files = truth_files,
          estimate = estimate,
          filter_frac = filter_frac,
          metric = metric,
          min_frac = min_frac,
          min_n_sample = min_n_sample,
          test_samples = test_samples,
          sample_mask = sample_mask
        )

        # Export the current selected correlation table
        if (export_results) {
          write_metric_matrix(baseline_cor, output_path, digits = digits)
          message("Wrote ", output_path)
        }
      }
    }
  }
}
