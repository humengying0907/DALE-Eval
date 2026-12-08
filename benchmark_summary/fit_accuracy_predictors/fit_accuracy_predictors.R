# Method-specific predictors of gene-level CTSE accuracy (config01, meancpm truth)

# each observation is one finite gene-level Spearman correlation for a dataset and cell type
# use the seven main benchmark datasets, the ten deconvolution methods, and all eligible genes
# use the saved config01 correlations with the truth cell-fraction filter (> 0.001, minimum 10 samples)
# exclude truth-side non-evaluable genes and genes lacking any of the four predictors
# bulk mean and variance are calculated on log2(CPM + 1) across each dataset's held-out samples
# specificity is the mapped independent-reference limma coefficient, and abundance is mean truth cell fraction
# standardize continuous predictors once using the method-independent eligible predictor data
# scaling weights give datasets equal weight and count each predictor at the level where it is measured
# fit one unweighted mixed model per method with tissue fixed effects and dataset and dataset-cell-type random intercepts
# continuous effects are adjusted changes in Spearman correlation per common SD
# tissue effects are adjusted differences from blood; random-intercept variances are not reported
# use Satterthwaite t tests and pointwise confidence intervals; tissue inference has only a few datasets per group
# adjust all fixed-effect p values across methods using Benjamini-Hochberg
# save effect_df as an RDS; scaling_df and coverage_df remain available in the notebook


## settings ----

config_include = "config01"
conf_level = 0.95
tissue_levels = c("Blood", "Brain", "Tumor")

if (!requireNamespace("lmerTest", quietly = TRUE)) {
  stop("Install the lmerTest package before fitting the tissue models.")
}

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
  "InstaPrism", "EPICunmix", "Unico", "ENIGMAtrace", "TCA",
  "bMIND", "ENIGMAL2", "CIBERSORTx", "BLUE", "scTAPE"
)

predictors = c("bulk_mean", "bulk_variance", "gene_specificity", "cell_type_abundance")


## repository inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
source_repository_module("config_helpers.R", repo_root = repo_root)
source_repository_module("performance_summary_helpers.R", repo_root = repo_root)
rm(repository_helper)

config_row = read_deconv_config(config_include, repo_root = repo_root)
eval_configs = read_repository_table(
  file.path(repo_root, "DALE_Eval", "configs", "eval_configs.txt")
)
eval_config = eval_configs[eval_configs$config_id == config_include, , drop = FALSE]
truth_type = eval_config$expected_truth_type[[1L]]
truth_min_frac = eval_config$min_frac[[1L]]
min_n_sample = eval_config$min_n_sample[[1L]]
performance_slug = paste0(config_slug(config_row), "__truth-", truth_type)
dataset_info = read_benchmark_dataset_info(repo_root = repo_root)


## build gene and cell-type predictors ----

predictor_rows = setNames(lapply(dataset_include, function(dataset_name) {
  message("Reading predictors: ", dataset_name)
  obj_dir = file.path(repo_root, "Benchmarking_obj", dataset_name)
  bulk_path = file.path(obj_dir, "bulk_input", paste0(config_row$bulk_input, ".txt"))
  bulk = read_numeric_matrix(bulk_path)
  split = read_sample_split(file.path(obj_dir, "self_reference", "sample_split.txt"))
  test_samples = intersect(colnames(bulk), split$sampleIDs[tolower(split$group) == "test"])
  if (length(test_samples) < min_n_sample) {
    stop("Too few bulk testing samples for ", dataset_name)
  }
  bulk_log = log2(1 + bulk[, test_samples, drop = FALSE])
  bulk_mean = setNames(rowMeans(bulk_log), rownames(bulk_log))
  bulk_variance = setNames(matrixStats::rowVars(bulk_log), rownames(bulk_log))
  rm(bulk, bulk_log)

  ref_dir = resolve_indep_ref_dir(dataset_name, repo_root = repo_root)
  limma = read_limma_top_genes_csv(ref_dir)
  mapping = read_summary_indep_mapping(dataset_name, basename(ref_dir), repo_root)
  truth_mask = read_cor_na_acceptable_mask(dataset_name, truth_type, repo_root)
  annotation = dataset_info[dataset_info$dataset == dataset_name, , drop = FALSE]
  cell_types = intersect(annotation$cell_type_raw, colnames(truth_mask))
  genes = Reduce(intersect, list(names(bulk_mean), rownames(limma), rownames(truth_mask)))

  candidates = do.call(rbind, lapply(cell_types, function(cell_type) {
    ref_type = resolve_limma_cell_type(cell_type, "indep", limma, mapping)
    if (is.na(ref_type) || !ref_type %in% colnames(limma)) {
      return(NULL)
    }

    eligible = which(truth_mask[genes, cell_type] == 0)
    if (!length(eligible)) {
      return(NULL)
    }
    eligible_genes = genes[eligible]
    annotation_row = match(cell_type, annotation$cell_type_raw)
    data.frame(
      gene = eligible_genes,
      cell_type = cell_type,
      tissue = annotation$tissue[annotation_row],
      bulk_mean = bulk_mean[eligible_genes],
      bulk_variance = bulk_variance[eligible_genes],
      gene_specificity = limma[eligible_genes, ref_type],
      cell_type_abundance = annotation$ct_abundance[annotation_row],
      row.names = NULL
    )
  }))
  if (is.null(candidates)) {
    return(NULL)
  }
  complete_predictors = Reduce("&", lapply(candidates[predictors], is.finite))
  candidates[complete_predictors, , drop = FALSE]
}), dataset_include)


## common scaling across methods ----

scaling_df = do.call(rbind, lapply(predictors, function(predictor) {
  scaling_data = do.call(rbind, lapply(unname(predictor_rows), function(rows) {
    if (is.null(rows) || !nrow(rows)) {
      return(NULL)
    }

    # Bulk measures are per gene, abundance is per cell type, and specificity is per gene and cell type.
    if (predictor %in% c("bulk_mean", "bulk_variance")) {
      rows = rows[!duplicated(rows$gene), , drop = FALSE]
    } else if (predictor == "cell_type_abundance") {
      rows = rows[!duplicated(rows$cell_type), , drop = FALSE]
    }
    weight = rep(1, nrow(rows))
    if (predictor == "gene_specificity") {
      weight = 1 / ave(weight, rows$cell_type, FUN = length)
    }

    data.frame(value = rows[[predictor]], weight = weight / sum(weight))
  }))
  center = weighted.mean(scaling_data$value, scaling_data$weight)
  sd = sqrt(weighted.mean((scaling_data$value - center)^2, scaling_data$weight))
  data.frame(predictor = predictor, predictor_center = center, predictor_sd = sd)
}))
if (any(!is.finite(scaling_df$predictor_sd) | scaling_df$predictor_sd <= 0)) {
  stop("A continuous predictor has no usable variation in the common scaling data.")
}


## fit method-specific models ----

model_formula = spearman ~ bulk_mean + bulk_variance + gene_specificity +
  cell_type_abundance + tissue + (1 | dataset) + (1 | dataset:cell_type)

comparison_tissues = tissue_levels[-1L]
tissue_terms = paste0("tissue", comparison_tissues)
fixed_terms = c(predictors, tissue_terms)

fit_results = setNames(lapply(method_include, function(method_name) {
  message("Fitting accuracy predictors: ", method_name)
  fit_data = do.call(rbind, lapply(dataset_include, function(dataset_name) {
    cor_path = file.path(
      repo_root, "Benchmarking_obj", dataset_name, "deconv_performance",
      performance_slug, "spearman_cor", paste0(method_name, ".txt")
    )
    x = predictor_rows[[dataset_name]]
    if (!file.exists(cor_path) || is.null(x)) {
      return(NULL)
    }

    cor_matrix = read_numeric_matrix(cor_path)
    gene_index = match(x$gene, rownames(cor_matrix))
    cell_type_index = match(x$cell_type, colnames(cor_matrix))
    spearman = cor_matrix[cbind(gene_index, cell_type_index)]
    keep = is.finite(spearman)
    if (!any(keep)) {
      return(NULL)
    }
    data.frame(dataset = dataset_name, x[keep, ], spearman = spearman[keep])
  }))

  datasets = unique(fit_data$dataset)
  n_datasets = length(datasets)
  if (n_datasets < 3L) {
    stop("At least three datasets with evaluable predictor rows are required for ", method_name)
  }
  fit_data$tissue = factor(fit_data$tissue, levels = tissue_levels)
  fit_data$dataset = factor(fit_data$dataset)
  fit_data$cell_type = factor(fit_data$cell_type)
  datasets_per_tissue = table(unique(fit_data[, c("dataset", "tissue")])$tissue)
  if (anyNA(fit_data$tissue) || any(datasets_per_tissue == 0L)) {
    stop("Expected evaluable data for each benchmark tissue for ", method_name)
  }

  for (i in seq_along(predictors)) {
    predictor = predictors[[i]]
    fit_data[[predictor]] = (fit_data[[predictor]] - scaling_df$predictor_center[[i]]) /
      scaling_df$predictor_sd[[i]]
  }

  fit = lmerTest::lmer(
    model_formula,
    data = fit_data,
    REML = TRUE,
    contrasts = list(tissue = stats::contr.treatment(tissue_levels, base = 1L))
  )
  coefficients = summary(fit, ddf = "Satterthwaite")$coefficients
  if (!all(fixed_terms %in% rownames(coefficients)) || !"df" %in% colnames(coefficients)) {
    stop("Could not estimate all fixed effects with Satterthwaite degrees of freedom for ", method_name)
  }
  coefficients = coefficients[fixed_terms, , drop = FALSE]
  effect_size = coefficients[, "Estimate"]
  std_error = coefficients[, "Std. Error"]
  df = coefficients[, "df"]
  ci_margin = stats::qt((1 + conf_level) / 2, df = df) * std_error
  singular_fit = lme4::isSingular(fit)
  n_continuous = length(predictors)
  n_tissue_contrasts = length(tissue_terms)

  effects = data.frame(
    method = method_name,
    predictor = c(predictors, paste(comparison_tissues, "vs", tissue_levels[[1L]])),
    predictor_type = c(rep("continuous", n_continuous), rep("tissue_contrast", n_tissue_contrasts)),
    effect_size = unname(effect_size),
    p = unname(coefficients[, "Pr(>|t|)"]),
    statistic = unname(coefficients[, "t value"]),
    df = unname(df),
    std_error = unname(std_error),
    conf_level = conf_level,
    conf_low = unname(effect_size - ci_margin),
    conf_high = unname(effect_size + ci_margin),
    predictor_center = c(scaling_df$predictor_center, rep(NA_real_, n_tissue_contrasts)),
    predictor_sd = c(scaling_df$predictor_sd, rep(NA_real_, n_tissue_contrasts)),
    effect_size_rank = c(
      unname(rank(-abs(effect_size[predictors]), ties.method = "min", na.last = "keep")),
      rep(NA_integer_, n_tissue_contrasts)
    ),
    n_datasets = n_datasets,
    n_reference_tissue_datasets = c(
      rep(NA_integer_, n_continuous),
      rep(as.integer(datasets_per_tissue[tissue_levels[[1L]]]), n_tissue_contrasts)
    ),
    n_comparison_tissue_datasets = c(
      rep(NA_integer_, n_continuous), as.integer(datasets_per_tissue[comparison_tissues])
    ),
    n_dataset_cell_types = nlevels(interaction(fit_data$dataset, fit_data$cell_type, drop = TRUE)),
    n_gene_cell_type_rows = nrow(fit_data),
    singular_fit = singular_fit,
    row.names = NULL
  )
  coverage = do.call(rbind, lapply(datasets, function(dataset_name) {
    rows = fit_data$dataset == dataset_name
    data.frame(
      method = method_name,
      dataset = as.character(dataset_name),
      tissue = as.character(unique(fit_data$tissue[rows])),
      n_cell_types = length(unique(fit_data$cell_type[rows])),
      n_gene_cell_type_rows = sum(rows)
    )
  }))
  list(effects = effects, coverage = coverage)
}), method_include)

effect_df = do.call(rbind, unname(lapply(fit_results, "[[", "effects")))
coverage_df = do.call(rbind, unname(lapply(fit_results, "[[", "coverage")))
effect_df$q = stats::p.adjust(effect_df$p, method = "BH")
effect_df$config_id = config_include
effect_df$truth_type = truth_type
effect_df$truth_min_frac = truth_min_frac
effect_df = effect_df[, c(
  "method", "predictor", "effect_size", "p", "q",
  setdiff(names(effect_df), c("method", "predictor", "effect_size", "p", "q"))
)]
rm(fit_results)


## export ----

output_path = file.path(
  repo_root, "analysis", "fit_accuracy_predictors", "config01_accuracy_predictor_tissue_effects.RDS"
)
saveRDS(effect_df, output_path)
