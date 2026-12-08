
# Summarize PBMC_Perez2022 DE effect-size and DEG-call agreement between truth CTSE and two-stage/direct results

# Truth and two-stage CTSE DE use two-sided limma tests; direct methods retain their native DE P values and reported q values
# Calls require finite effect_size, p_value, and q_value, with reported q_value < de_q_cutoff (currently 0.05); q values are not recalculated here
# up selects significant positive SLE-versus-Healthy effects; down selects negative effects; both keeps significant calls regardless of direction
# dataset and cell_type identify the benchmark group; compared_family identifies Two-stage/Direct, compared_method the method, and compared_result their combined label

# truth_universe_type identifies the gene universe: 
# - truth_q_evaluable_indep_ref contains truth genes with finite effect_size, p_value, and q_value that occur in the assigned reference's rowMeans_sig.csv
# - truth_q_evaluable_indep_ref_ctse additionally restricts this universe to genes present in the Two-stage result table
# Figures 6b and S7 use truth_q_evaluable_indep_ref for both families, therefore missing genes in the ctse export that are truth DEGs will be counted as false negatives
# n_truth_sig and n_result_sig_in_truth_universe count truth and result positives within the selected universe and direction
# n_shared_deg = TP, n_result_only_deg = FP, and n_missed_truth_deg = FN; shared no-calls are TN
# precision_vs_truth = TP/(TP+FP), recall_vs_truth = TP/(TP+FN), f1_vs_truth = 2*TP/(2*TP+FP+FN), and call_jaccard = TP/(TP+FP+FN)
# Missing method genes or unavailable DE statistics are no-calls; truth positives then count as FN, reducing recall, F1, and Jaccard without directly adding an FP
# Truth-negative no-calls count as TN; genes outside the selected universe do not enter these metrics, and zero denominators give NA

# effect_size_spearman compares effects for truth-q-evaluable independent-reference genes with finite result effect_size and p_value, regardless of significance or effect direction
# n_truth_indep_ref_tested_by_result records this paired gene count; result q_value is not required, and fewer than two genes or a constant effect-size vector gives NA
# truth_indep_ref_tested_coverage is the paired gene count divided by the number of truth-q-evaluable independent-reference genes
# result_indep_ref_tested_rate is the fraction of result genes in the independent reference with finite effect_size and p_value
# coverage_warning flags either coverage rate below its configured threshold (currently 0.5); it annotates rows without removing them
# Figure 6b derives FDR = 1 - precision_vs_truth and FNR = 1 - recall_vs_truth, describing disagreement with the truth calls


## settings ----

dataset_include = "PBMC_Perez2022"
de_q_cutoff = 0.05

truth_folder = "truth_sumcount"
two_stage_folder =
  "config02_bulk-sumcount__frac-InstaPrismfrac__ref-indep"
direct_folder = "direct_ctsDEG_config02_bulk-sumcount"

families_include = c("Two-stage", "Direct")
call_directions = c("both", "up", "down")

# These thresholds create warnings/labels only. They do not remove results.
result_indep_ref_tested_rate_warning = 0.50
truth_indep_ref_tested_coverage_warning = 0.50

write_outputs = T


## paths ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

output_dir = file.path(repo_root, "benchmark_summary", "DE_summary")

ref_assignment = read_repository_table(
  file.path(
    repo_root,
    "DALE_Eval",
    "configs",
    "benchmark_ref_assignment.txt"
  )
)


## helpers ----

read_de_result = function(path, dataset, family, method, cell_type) {
  x = read_repository_table(gzfile(path))

  required_columns = c("gene", "effect_size", "p_value", "q_value")
  missing_columns = setdiff(required_columns, names(x))

  if (length(missing_columns) > 0L) {
    stop(
      "Missing columns in ", path, ": ",
      paste(missing_columns, collapse = ", ")
    )
  }
  if (anyDuplicated(x$gene)) {
    stop("Duplicated gene names in ", path)
  }

  x = x[, required_columns]
  x$dataset = dataset
  x$family = family
  x$method = method
  x$result = if (family == "Truth") {
    "Truth"
  } else {
    paste(family, method, sep = ": ")
  }
  x$cell_type = cell_type
  x$tested = is.finite(x$effect_size) & is.finite(x$p_value)
  x$q_available = x$tested & is.finite(x$q_value)
  x$reported_significant = x$q_available & x$q_value < de_q_cutoff

  x
}

safe_ratio = function(numerator, denominator) {
  if (denominator > 0) numerator / denominator else NA_real_
}

direction_positive = function(effect_size, direction) {
  switch(
    direction,
    both = rep(TRUE, length(effect_size)),
    up = is.finite(effect_size) & effect_size > 0,
    down = is.finite(effect_size) & effect_size < 0
  )
}

compare_reported_deg_calls = function(
    truth,
    result,
    indep_ref_genes,
    direction) {
  truth_q_reference = truth[truth$q_available, , drop = FALSE]
  truth_indep_reference = truth_q_reference[
    truth_q_reference$gene %in% indep_ref_genes,
    ,
    drop = FALSE
  ]
  result_indep_reference = result[
    result$gene %in% indep_ref_genes,
    ,
    drop = FALSE
  ]

  result_tested_genes = result$gene[result$tested]
  common_tested_indep_ref_genes = truth_indep_reference$gene[
    truth_indep_reference$gene %in% result_tested_genes
  ]
  truth_effect = truth_indep_reference$effect_size[
    match(common_tested_indep_ref_genes, truth_indep_reference$gene)
  ]
  result_effect_common = result$effect_size[
    match(common_tested_indep_ref_genes, result$gene)
  ]
  effect_size_spearman = if (
    length(common_tested_indep_ref_genes) > 1L
  ) {
    suppressWarnings(cor(
      truth_effect,
      result_effect_common,
      method = "spearman"
    ))
  } else {
    NA_real_
  }

  truth_universe_list = if (result$family[1] == "Two-stage") {
    list(
      truth_q_evaluable_indep_ref = truth_indep_reference,
      truth_q_evaluable_indep_ref_ctse = truth_indep_reference[
        truth_indep_reference$gene %in% result$gene,
        ,
        drop = FALSE
      ]
    )
  } else {
    list(truth_q_evaluable_indep_ref = truth_indep_reference)
  }

  n_common_input_genes = length(intersect(truth$gene, result$gene))
  n_result_indep_ref_tested = sum(result_indep_reference$tested)
  n_truth_indep_ref_tested_by_result =
    length(common_tested_indep_ref_genes)
  n_result_sig_total = sum(
    result$reported_significant &
      direction_positive(result$effect_size, direction)
  )

  do.call(rbind, lapply(names(truth_universe_list), function(
      truth_universe_type) {
    truth_universe = truth_universe_list[[truth_universe_type]]
    result_match = match(truth_universe$gene, result$gene)
    result_present = !is.na(result_match)

    result_positive = rep(FALSE, nrow(truth_universe))
    result_effect = rep(NA_real_, nrow(truth_universe))
    result_positive[result_present] =
      result$reported_significant[result_match[result_present]] &
      direction_positive(
        result$effect_size[result_match[result_present]],
        direction
      )
    result_effect[result_present] =
      result$effect_size[result_match[result_present]]

    truth_positive = truth_universe$reported_significant &
      direction_positive(truth_universe$effect_size, direction)
    shared_deg = truth_positive & result_positive
    result_only_deg = !truth_positive & result_positive
    missed_truth_deg = truth_positive & !result_positive
    shared_non_deg = !truth_positive & !result_positive

    direction_match = shared_deg &
      is.finite(result_effect) &
      sign(truth_universe$effect_size) == sign(result_effect)

    n_truth_positive = sum(truth_positive)
    n_result_positive = sum(result_positive)
    n_shared_deg = sum(shared_deg)
    n_result_only_deg = sum(result_only_deg)
    n_missed_truth_deg = sum(missed_truth_deg)
    n_shared_non_deg = sum(shared_non_deg)
    n_signed_shared_deg = sum(direction_match)

    precision = safe_ratio(n_shared_deg, n_result_positive)
    recall = safe_ratio(n_shared_deg, n_truth_positive)
    f1 = safe_ratio(
      2 * n_shared_deg,
      2 * n_shared_deg + n_result_only_deg + n_missed_truth_deg
    )

    signed_precision = safe_ratio(n_signed_shared_deg, n_result_positive)
    signed_recall = safe_ratio(n_signed_shared_deg, n_truth_positive)
    signed_f1 = safe_ratio(
      2 * n_signed_shared_deg,
      n_result_positive + n_truth_positive
    )

    data.frame(
      dataset = truth$dataset[1],
      cell_type = truth$cell_type[1],
      compared_family = result$family[1],
      compared_method = result$method[1],
      compared_result = result$result[1],
      truth_universe_type = truth_universe_type,
      n_truth_universe = nrow(truth_universe),
      n_truth_input_genes = nrow(truth),
      n_result_input_genes = nrow(result),
      n_common_input_genes = n_common_input_genes,
      n_truth_tested = sum(truth$tested),
      n_result_tested = sum(result$tested),
      n_truth_indep_ref_q_evaluable = nrow(truth_indep_reference),
      n_result_indep_ref_input = nrow(result_indep_reference),
      n_result_indep_ref_tested = n_result_indep_ref_tested,
      n_truth_indep_ref_tested_by_result =
        n_truth_indep_ref_tested_by_result,
      result_indep_ref_tested_rate = safe_ratio(
        n_result_indep_ref_tested,
        nrow(result_indep_reference)
      ),
      truth_indep_ref_tested_coverage = safe_ratio(
        n_truth_indep_ref_tested_by_result,
        nrow(truth_indep_reference)
      ),
      effect_size_spearman = effect_size_spearman,
      n_truth_sig = n_truth_positive,
      n_result_sig_total = n_result_sig_total,
      n_result_sig_in_truth_universe = n_result_positive,
      n_result_sig_outside_truth_universe =
        n_result_sig_total - n_result_positive,
      n_shared_deg = n_shared_deg,
      n_result_only_deg = n_result_only_deg,
      n_missed_truth_deg = n_missed_truth_deg,
      n_shared_deg_direction_match = n_signed_shared_deg,
      precision_vs_truth = precision,
      recall_vs_truth = recall,
      f1_vs_truth = f1,
      signed_precision_vs_truth = signed_precision,
      signed_recall_vs_truth = signed_recall,
      signed_f1_vs_truth = signed_f1,
      shared_deg_direction_agreement = safe_ratio(
        n_signed_shared_deg,
        n_shared_deg
      ),
      call_jaccard = safe_ratio(
        n_shared_deg,
        n_shared_deg + n_result_only_deg + n_missed_truth_deg
      ),
      specificity_vs_truth = safe_ratio(
        n_shared_non_deg,
        n_shared_non_deg + n_result_only_deg
      ),
      false_positive_rate_vs_truth = safe_ratio(
        n_result_only_deg,
        n_shared_non_deg + n_result_only_deg
      ),
      stringsAsFactors = FALSE
    )
  }))
}


## dataset summaries ----

build_dataset_summary = function(dataset_name) {
  indep_ref = ref_assignment$indep_ref[
    match(dataset_name, ref_assignment$dataset)
  ]
  indep_ref_signature = read.csv(
    file.path(
      repo_root,
      "Indep_scReference",
      indep_ref,
      "rowMeans_sig.csv"
    ),
    row.names = 1,
    check.names = FALSE
  )
  indep_ref_genes = rownames(indep_ref_signature)

  de_root = file.path(
    repo_root,
    "Benchmarking_obj",
    dataset_name,
    "DE_res"
  )
  truth_de_dir = file.path(de_root, truth_folder)
  two_stage_de_dir = file.path(de_root, two_stage_folder)
  direct_de_dir = file.path(de_root, direct_folder)

  stopifnot(
    dir.exists(truth_de_dir),
    dir.exists(two_stage_de_dir),
    dir.exists(direct_de_dir)
  )

  cell_types = sort(sub(
    "\\.txt\\.gz$",
    "",
    list.files(truth_de_dir, pattern = "\\.txt\\.gz$")
  ))

  result_index = data.frame(
    dataset = character(),
    family = character(),
    method = character(),
    cell_type = character(),
    path = character(),
    stringsAsFactors = FALSE
  )

  family_dirs = list(
    `Two-stage` = two_stage_de_dir,
    Direct = direct_de_dir
  )

  for (family in intersect(families_include, names(family_dirs))) {
    family_dir = family_dirs[[family]]
    methods = sort(list.dirs(
      family_dir,
      recursive = FALSE,
      full.names = FALSE
    ))

    for (method in methods) {
      for (cell_type in cell_types) {
        path = file.path(
          family_dir,
          method,
          paste0(cell_type, ".txt.gz")
        )

        if (file.exists(path)) {
          result_index = rbind(
            result_index,
            data.frame(
              dataset = dataset_name,
              family = family,
              method = method,
              cell_type = cell_type,
              path = path,
              stringsAsFactors = FALSE
            )
          )
        }
      }
    }
  }

  truth_results = setNames(lapply(cell_types, function(cell_type) {
    read_de_result(
      file.path(truth_de_dir, paste0(cell_type, ".txt.gz")),
      dataset = dataset_name,
      family = "Truth",
      method = "Truth",
      cell_type = cell_type
    )
  }), cell_types)

  compared_results = lapply(seq_len(nrow(result_index)), function(i) {
    read_de_result(
      result_index$path[i],
      dataset = dataset_name,
      family = result_index$family[i],
      method = result_index$method[i],
      cell_type = result_index$cell_type[i]
    )
  })

  deg_call_agreement = setNames(lapply(call_directions, function(direction) {
    do.call(rbind, lapply(seq_along(compared_results), function(i) {
      result = compared_results[[i]]
      truth = truth_results[[result$cell_type[1]]]
      compare_reported_deg_calls(
        truth,
        result,
        indep_ref_genes,
        direction
      )
    }))
  }), call_directions)

  deg_call_agreement
}


## combine dataset summaries ----

dataset_result_list = setNames(
  lapply(dataset_include, build_dataset_summary),
  dataset_include
)

deg_call_agreement_list = setNames(lapply(call_directions, function(direction) {
  x = do.call(rbind, lapply(dataset_result_list, function(dataset_result) {
    dataset_result[[direction]]
  }))
  rownames(x) = NULL

  x$coverage_warning =
    x$result_indep_ref_tested_rate <
      result_indep_ref_tested_rate_warning |
    x$truth_indep_ref_tested_coverage <
      truth_indep_ref_tested_coverage_warning

  x[order(
    x$dataset,
    x$cell_type,
    x$compared_family,
    x$compared_method,
    x$truth_universe_type
  ), ]
}), call_directions)

deg_call_agreement_both = deg_call_agreement_list$both

direction_redundant_columns = c(
  "n_shared_deg_direction_match",
  "signed_precision_vs_truth",
  "signed_recall_vs_truth",
  "signed_f1_vs_truth",
  "shared_deg_direction_agreement"
)

deg_call_agreement_up = deg_call_agreement_list$up[, setdiff(
  names(deg_call_agreement_list$up),
  direction_redundant_columns
)]
deg_call_agreement_down = deg_call_agreement_list$down[, setdiff(
  names(deg_call_agreement_list$down),
  direction_redundant_columns
)]

## export ----

if (write_outputs) {
  write.table(
    deg_call_agreement_both,
    file.path(output_dir, "DEG_call_agreement_summary_both.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  write.table(
    deg_call_agreement_up,
    file.path(output_dir, "DEG_call_agreement_summary_up.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  write.table(
    deg_call_agreement_down,
    file.path(output_dir, "DEG_call_agreement_summary_down.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
}
