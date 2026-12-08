#!/usr/bin/env Rscript

# Within-sample Spearman correlations between bulk baselines and CTSE truth.

args0 <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args0, value = TRUE)
script_path <- if (length(file_arg) > 0) {
  normalizePath(sub("^--file=", "", file_arg[[1]]), mustWork = TRUE)
} else {
  normalizePath("DALE_Eval/eval/evaluate_baseline_sample_cor.R", mustWork = FALSE)
}

source(file.path(dirname(script_path), "..", "modules", "repository_helpers.R"))
repo_root <- find_repo_root(dirname(script_path))

source_repository_module("config_helpers.R", repo_root = repo_root)
source_repository_module("runner_helpers.R", repo_root = repo_root)
source_repository_module("evalu.R", repo_root = repo_root)

usage <- function() {
  cat(
    "Usage:\n",
    "  Rscript ../DALE_Eval/eval/evaluate_baseline_sample_cor.R --dataset DATASET --config_id CONFIG [options]\n\n",
    "Evaluate within-sample Spearman correlation across genes for bulk baselines.\n",
    "Prepare regressed matrices with benchmark_summary/preparation/build_bulk_baseline.R first.\n",
    "Evaluate overlapping test samples without an additional fraction filter.\n\n",
    "Options:\n",
    "  --dataset          One benchmark dataset. Required.\n",
    "  --config_id        One deconvolution configuration. Required.\n",
    "  --baselines        bulk, bulk_InstaPrismFrac_regressed, or all. Default: all.\n",
    "  --gene_scopes      Comma-separated all_genes/hallmark_genes. Default: both.\n",
    "  --hallmark_gmt     Absolute or repository-relative GMT path.\n",
    "                     Default: other_source_data/h.all.v7.5.1.symbols.gmt.\n",
    "  --digits           Output decimal places. Default: 6.\n",
    "Truth type and baseline identifiers come from eval_configs.txt.\n",
    sep = ""
  )
}

cli_defaults <- list(
  dataset = NULL, config_id = NULL, baselines = "all",
  gene_scopes = "all_genes,hallmark_genes",
  hallmark_gmt = "other_source_data/h.all.v7.5.1.symbols.gmt", digits = "6"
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
config_id <- args$config_id
gene_scopes <- select_values(args$gene_scopes, c("all_genes", "hallmark_genes"), "--gene_scopes")
digits <- args$digits
truth_type <- eval_contract$expected_truth_type[[1L]]
baseline_ids <- c(
  bulk = eval_contract$baseline_bulk_id[[1L]],
  bulk_InstaPrismFrac_regressed = eval_contract$baseline_InstaPrismFrac_regressed_id[[1L]]
)
baseline_include <- select_values(args$baselines, names(baseline_ids), "--baselines")
baseline_ids <- baseline_ids[baseline_include]
if (anyNA(baseline_ids) || any(!nzchar(baseline_ids))) {
  stop("Bulk baselines are not defined for config_id=", config_id)
}

hallmark_gmt <- if (startsWith(args$hallmark_gmt, "/")) {
  args$hallmark_gmt
} else {
  file.path(repo_root, args$hallmark_gmt)
}
hallmark_genes <- if ("hallmark_genes" %in% gene_scopes) {
  read_gmt_gene_union(hallmark_gmt)
} else {
  NULL
}

dataset_info <- read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "benchmark_dataset_info.txt"))
if (!dataset_include %in% dataset_info$dataset) {
  stop("Unknown benchmark dataset: ", dataset_include)
}
datasets <- dataset_include

## calculate and export ----

for (dataset_name in datasets) {
  message("Dataset: ", dataset_name, "; config: ", config_id)
  paths <- resolve_deconv_paths(dataset_name, config_id, repo_root = repo_root)
  truth_files <- ctse_cell_type_files(file.path(paths$obj_dir, "ctse_truth", truth_type))
  cell_types <- names(truth_files)
  if (length(cell_types) == 0L) {
    stop("No truth cell types for ", dataset_name)
  }

  output_root <- file.path(paths$obj_dir, "deconv_performance", "bulk_baseline")
  manifest_rows <- list()

  for (baseline_name in names(baseline_ids)) {
    baseline_id <- unname(baseline_ids[[baseline_name]])
    source_file <- if (baseline_name == "bulk") {
      file.path("Benchmarking_obj", dataset_name, "bulk_input",
                paste0(paths$config$bulk_input[[1L]], ".txt"))
    } else {
      file.path("Benchmarking_obj", dataset_name, "regressed_bulk",
                paste0(baseline_id, ".txt"))
    }
    if (baseline_name == "bulk") {
      bulk_prep <- prepare_bulk_for_deconv(read_numeric_matrix(paths$bulk_path), paths, "Bulk baseline")
      estimate <- bulk_prep$bulk_expr
    } else {
      # Regression was fitted by build_bulk_baseline.R on all shared samples,
      # without an intercept, with the original gene means added to residuals.
      estimate <- read_numeric_matrix(file.path(repo_root, source_file))
    }

    # Apply the same declared test split to both raw and regressed baselines.
    # Subsetting an existing regressed matrix does not refit its regression.
    estimate <- restrict_to_test_samples(
      bulk = estimate, paths = paths, use_test_samples = TRUE
    )$bulk

    sample_vectors <- setNames(lapply(gene_scopes, function(x) list()), gene_scopes)
    for (cell_type in cell_types) {
      truth <- read_numeric_matrix(truth_files[[cell_type]])
      samples <- intersect(colnames(truth), colnames(estimate))

      for (gene_scope in gene_scopes) {
        genes <- if (gene_scope == "hallmark_genes") hallmark_genes else NULL
        values <- compute_ctse_sample_cor(truth, estimate, genes = genes, samples = samples)
        sample_vectors[[gene_scope]][[cell_type]] <- values
      }
    }

    for (gene_scope in gene_scopes) {
      sample_cor <- merge_sample_metric_vectors(sample_vectors[[gene_scope]])
      metric_file <- file.path(
        paste0("sample_cor_", gene_scope),
        paste0("truth-", truth_type, "__", baseline_id, ".txt")
      )
      write_metric_matrix(sample_cor, file.path(output_root, metric_file), digits = digits)
      manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(
        dataset = dataset_name,
        config_id = config_id,
        truth_type = truth_type,
        baseline_id = baseline_id,
        gene_scope = gene_scope,
        result_source = "current_inputs",
        source_file = source_file,
        metric_file = metric_file,
        n_samples = nrow(sample_cor),
        n_cell_types = ncol(sample_cor),
        digits = digits,
        sample_policy = "test_samples",
        stringsAsFactors = FALSE
      )
      message("  wrote ", metric_file, ": ", nrow(sample_cor),
              " samples x ", ncol(sample_cor), " cell types")
    }
  }

  # Export provenance for the current run.
  manifest <- do.call(rbind, manifest_rows)
  manifest_path <- file.path(output_root, "sample_cor_manifest.tsv")
  write.table(manifest, manifest_path, sep = "\t", quote = FALSE,
              row.names = FALSE, na = "NA")
}
