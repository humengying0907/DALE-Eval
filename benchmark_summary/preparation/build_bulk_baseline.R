
# Generate bulk expression regressed on truth and InstaPrism-inferred fractions

## settings ----

# Remove entries to generate a subset of these datasets
dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_1k1k",
  "PBMC_Perez2022",
  "PBMC_refined_1k1k",
  "PBMC_refined_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023"
)

config_include = c("config01", "config02", "config07", "config08")

# truth_fraction resolves to truth_cellfrac or truth_transcriptfrac for each configuration
fraction_source_include = c("truth_fraction", "InstaPrism_fraction")
export_results = TRUE


## paths and configuration ----

# Run from the repository root, scripts, benchmark_summary, or its preparation folder
repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

source_repository_module("config_helpers.R", repo_root = repo_root)
source_repository_module("runner_helpers.R", repo_root = repo_root)
source_repository_module("evalu.R", repo_root = repo_root)

allowed_configs = c("config01", "config02", "config07", "config08", "config09")
if (!length(dataset_include) || !length(config_include) || !all(config_include %in% allowed_configs)) {
  stop("Select datasets and configurations from config01, config02, config07, config08, config09")
}
if (!length(fraction_source_include) || !all(fraction_source_include %in% c("truth_fraction", "InstaPrism_fraction"))) {
  stop("fraction_source_include must select truth_fraction and/or InstaPrism_fraction")
}

eval_configs = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "eval_configs.txt"))

## selected regression combinations ----

baseline_specs = expand.grid(
  dataset = dataset_include,
  config_id = config_include,
  fraction_source = fraction_source_include,
  stringsAsFactors = FALSE
)
selected_contracts = eval_configs[match(baseline_specs$config_id, eval_configs$config_id), , drop = FALSE]
baseline_specs$baseline_id = ifelse(
  baseline_specs$fraction_source == "truth_fraction",
  selected_contracts$baseline_truthFrac_regressed_id,
  selected_contracts$baseline_InstaPrismFrac_regressed_id
)
baseline_specs$output_path = file.path(
  repo_root, "Benchmarking_obj", baseline_specs$dataset,
  "regressed_bulk", paste0(baseline_specs$baseline_id, ".txt")
)

# Shared identifiers, including config09's config01 inferred baseline, are generated once per dataset
baseline_specs = baseline_specs[!duplicated(baseline_specs$output_path), , drop = FALSE]
baseline_specs = baseline_specs[order(
  match(baseline_specs$dataset, dataset_include),
  match(baseline_specs$config_id, config_include),
  match(baseline_specs$fraction_source, fraction_source_include)
), , drop = FALSE]
rownames(baseline_specs) = NULL
rm(selected_contracts)


## fraction regression ----

regress_out_fraction = function(bulk_expr, frac) {
  common_samples = intersect(colnames(bulk_expr), rownames(frac))
  if (length(common_samples) < 2L) {
    stop("Too few common samples for fraction regression")
  }

  y = bulk_expr[, common_samples, drop = FALSE]
  mod = frac[common_samples, , drop = FALSE]
  storage.mode(mod) = "numeric"

  keep_cols = colSums(is.finite(mod)) == nrow(mod) & colSums(abs(mod), na.rm = TRUE) > 0
  mod = mod[, keep_cols, drop = FALSE]
  if (ncol(mod) == 0L) {
    stop("No usable fraction columns for regression")
  }

  mod_qr = qr(mod)
  if (mod_qr$rank < ncol(mod)) {
    keep = sort(mod_qr$pivot[seq_len(mod_qr$rank)])
    mod = mod[, keep, drop = FALSE]
    mod_qr = qr(mod)
  }

  beta = qr.coef(mod_qr, t(y))
  fitted = t(mod %*% beta)
  y - fitted + rowMeans(y)
}


## generate selected regressed expressions ----

for (spec_index in seq_len(nrow(baseline_specs))) {
  spec = baseline_specs[spec_index, , drop = FALSE]
  dataset = spec$dataset[[1]]
  config_id = spec$config_id[[1]]
  fraction_source = spec$fraction_source[[1]]
  baseline_id = spec$baseline_id[[1]]
  output_path = spec$output_path[[1]]
  paths = resolve_deconv_paths(dataset, config_id, repo_root = repo_root)

  if (fraction_source == "truth_fraction") {
    fraction_name = sub("^.*__regress-", "", baseline_id)
    fraction_path = file.path(paths$obj_dir, "frac_input", paste0(fraction_name, ".txt"))
  } else {
    fraction_config_id = sub("^.*__regress-InstaPrismfrac_", "", baseline_id)
    fraction_paths = resolve_deconv_paths(dataset, fraction_config_id, repo_root = repo_root)
    fraction_path = file.path(fraction_paths$output_dir, "InstaPrism", "InstaPrismfrac.txt")
  }

  required_inputs = c(paths$bulk_path, fraction_path)
  missing_inputs = required_inputs[!file.exists(required_inputs)]
  if (length(missing_inputs)) {
    message("Skip ", dataset, " / ", baseline_id, ": missing ", paste(missing_inputs, collapse = ", "))
    next
  }

  message("Dataset: ", dataset, "; baseline: ", baseline_id)
  bulk_expr = prepare_bulk_for_deconv(read_numeric_matrix(paths$bulk_path), paths, method = "Bulk regression")$bulk_expr
  fractions = read_numeric_matrix(fraction_path)
  regressed_bulk = regress_out_fraction(bulk_expr, fractions)

  # Export the current selected expression matrix
  if (export_results) {
    dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
    write.table(regressed_bulk, output_path, sep = "\t", quote = FALSE, col.names = NA)
    message("Wrote ", output_path)
  }
}
