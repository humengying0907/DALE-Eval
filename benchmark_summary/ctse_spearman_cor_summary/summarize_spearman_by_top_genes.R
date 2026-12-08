
# Summarize CTSE methods and bulk baselines by limma top-gene groups

# top N genes are ranked by decreasing cell-type-specific limma statistics in limma_top_genes.csv from the reference used for each setting
# config01, config02 → independent-reference limma rankings
# config07, config08, config09 → self-reference limma rankings
# all_genes uses each method or baseline correlation table's own gene rows
# n_genes_evaluable: selected genes present in the method output, after removing genes marked as non-evaluable by the acceptable-NA mask (can also be interpreted as method output + truth-side evaluable)
# n_genes_used_for_avg_cor: evaluable genes with non-NA Spearman correlations, used to calculate avg_cor with mean(..., na.rm = TRUE)
# n_eval_samples: test samples present in the matching truth CTSE with truth fraction >0.001, independent of method and gene group
# truth fraction means truth_cellfrac for meancpm and truth_transcriptfrac for sumcount_cpm
# acceptable-NA mask = 1 when fewer than 10 eligible samples are available or truth expression is constant; these genes are excluded
# check benchmark_summary/preparation/build_cor_na_acceptable_mask.R for details
# masks: Benchmarking_obj/<dataset>/evaluation_metadata/cor_na_acceptable_mask/cor_na_acceptable_mask_truth-<truth_type>.txt
# note: bulk_truthFrac_regressed is identical between config07 and config09

## settings ----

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

config_include = c("config01", "config02", "config07", "config08", "config09")

method_include = c(
  "InstaPrism",
  "BLUE",
  "scTAPE",
  "CIBERSORTx",
  "ENIGMAL2",
  "ENIGMAtrace",
  "bMIND",
  "TCA",
  "Unico",
  "EPICunmix",
  "bulk",
  "bulk_truthFrac_regressed",
  "bulk_InstaPrismFrac_regressed"
)

# Only the expected truth type from eval_configs.txt is used for each config.
truth_type_include = c("meancpm", "sumcount_cpm")
top_n_values = c(10L, 30L, 100L, 300L, 1000L, 3000L, 10000L)


## paths and configuration ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

source_repository_module("config_helpers.R", repo_root = repo_root)
source_repository_module("performance_summary_helpers.R", repo_root = repo_root)

dataset_info = read_benchmark_dataset_info(repo_root)

deconv_configs = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "deconv_configs.txt"))
eval_configs = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "eval_configs.txt"))

config_rows = deconv_configs[
  match(config_include, deconv_configs$config_id),
  ,
  drop = FALSE
]
eval_rows = eval_configs[
  match(config_include, eval_configs$config_id),
  ,
  drop = FALSE
]

if (anyNA(config_rows$config_id) || anyNA(eval_rows$expected_truth_type)) {
  stop("Selected configs must exist in deconv_configs.txt and eval_configs.txt")
}

eval_sample_col_by_truth = c(
  meancpm = "n_eval_samples_meancpm",
  sumcount_cpm = "n_eval_samples_sumcount_cpm"
)
baseline_columns = c(
  bulk = "baseline_bulk_id",
  bulk_truthFrac_regressed = "baseline_truthFrac_regressed_id",
  bulk_InstaPrismFrac_regressed = "baseline_InstaPrismFrac_regressed_id"
)
ctse_methods = setdiff(method_include, names(baseline_columns))
benchmark_root = file.path(repo_root, "Benchmarking_obj")


## summarize selected dataset/config/method results ----

summary_list = setNames(vector("list", length(dataset_include)), dataset_include)

for (dataset_name in dataset_include) {
  message("Dataset: ", dataset_name)

  dataset_tables = list()
  dataset_annotation = dataset_info[
    dataset_info$dataset == dataset_name,
    ,
    drop = FALSE
  ]

  for (i in seq_len(nrow(config_rows))) {
    config_row = config_rows[i, , drop = FALSE]
    eval_row = eval_rows[i, , drop = FALSE]
    config_id = config_row$config_id[[1]]
    truth_type = eval_row$expected_truth_type[[1]]

    if (!truth_type %in% truth_type_include) {
      next
    }

    cor_dir = file.path(
      benchmark_root,
      dataset_name,
      "deconv_performance",
      paste0(config_slug(config_row), "__truth-", truth_type),
      "spearman_cor"
    )
    if (!dir.exists(cor_dir)) {
      message("  skip ", config_id, ": no standard method Spearman directory")
      next
    }

    method_paths = setNames(
      file.path(cor_dir, paste0(ctse_methods, ".txt")),
      ctse_methods
    )
    baseline_ids = unlist(
      eval_row[, unname(baseline_columns), drop = FALSE],
      use.names = FALSE
    )
    baseline_paths = setNames(
      file.path(
        benchmark_root,
        dataset_name,
        "deconv_performance",
        "bulk_baseline",
        "spearman_cor",
        paste0("truth-", truth_type, "__", baseline_ids, ".txt")
      ),
      names(baseline_columns)
    )

    cor_paths = c(method_paths, baseline_paths)
    cor_paths = cor_paths[method_include]
    cor_paths = cor_paths[file.exists(cor_paths)]
    if (length(cor_paths) == 0L) {
      message("  skip ", config_id, ": no selected correlation files")
      next
    }

    message(
      "  ", config_id, " / ", truth_type, " / methods: ",
      paste(names(cor_paths), collapse = ", ")
    )
    missing_methods = setdiff(method_include, names(cor_paths))
    if (length(missing_methods) > 0L) {
      message("    missing files skipped: ", paste(missing_methods, collapse = ", "))
    }

    mask = read_cor_na_acceptable_mask(
      dataset = dataset_name,
      truth_type = truth_type,
      repo_root = repo_root
    )
    all_cell_types = sort(unique(unlist(lapply(cor_paths, function(path) {
      colnames(read_summary_numeric_matrix(path, required = TRUE))
    }))))
    top_groups_by_cell_type = build_top_gene_groups_by_cell_type(
      dataset = dataset_name,
      config_row = config_row,
      cell_types_raw = all_cell_types,
      top_n_values = top_n_values,
      repo_root = repo_root
    )

    for (method_name in names(cor_paths)) {
      table_one = summarize_spearman_file(
        dataset = dataset_name,
        method = method_name,
        cor_path = cor_paths[[method_name]],
        mask = mask,
        config_id = config_id,
        config_row = config_row,
        truth_type = truth_type,
        dataset_info = dataset_info,
        top_groups_by_cell_type = top_groups_by_cell_type,
        top_n_values = top_n_values
      )

      eval_sample_col = unname(eval_sample_col_by_truth[truth_type])
      table_one$n_eval_samples = dataset_annotation[[eval_sample_col]][
        match(table_one$cell_type, dataset_annotation$cell_type)
      ]

      table_one = table_one[, c(
        "method",
        "cell_type",
        "group",
        "avg_cor",
        "avg_cor_with_NA_penalty",
        "n_genes_evaluable",
        "n_genes_used_for_avg_cor",
        "n_eval_samples",
        "refType",
        "bulk_input",
        "bulk_normalization",
        "frac_input",
        "config_id",
        "truth_type"
      )]
      dataset_tables[[length(dataset_tables) + 1L]] = table_one
    }
  }

  summary_list[[dataset_name]] = if (length(dataset_tables) > 0L) {
    dataset_summary = do.call(rbind, dataset_tables)
    rownames(dataset_summary) = NULL
    dataset_summary
  } else {
    data.frame()
  }
}

message("Built summary_list for ", length(summary_list), " dataset(s).")


## export ----

summary_output_path = file.path(
  repo_root,
  "benchmark_summary",
  "ctse_spearman_cor_summary",
  "spearman_by_top_genes_summary_list.RDS"
)
saveRDS(summary_list, file = summary_output_path)
message("Saved summary list: ", summary_output_path)
