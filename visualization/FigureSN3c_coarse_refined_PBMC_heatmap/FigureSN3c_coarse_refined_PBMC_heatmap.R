# CTSE performance and gene coverage across coarse and refined PBMC cell types

# each tile shows one dataset-cell_type-method mean gene-level Spearman correlation over top 1000 indep ref derived marker genes
# top n genes follow each granularity and cell type's own indep ref derived limma ranking, followed by output overlap and truth-side eligibility filtering
# missing genes and undefined correlations are excluded separately for each method

# top bars show median interpretable-gene coverage across displayed dataset-cell_type pairs, without restricting to top 1000 marker genes
# for each dataset and cell type, coverage is the number of genes with finite correlations across all eligible benchmark samples divided by the denominator below
# denominator for Unico, TCA, and CIBERSORTx: truth-evaluable genes present in the method's CTSE export
# denominator for other methods: truth-evaluable genes present in the independent-reference input used by that method
# for these other methods, reference genes missing from the CTSE export remain in the denominator and lower coverage
# genes not exported by Unico, TCA, or CIBERSORTx are outside their denominators
# constant inferred expression or other method-side causes of undefined correlations lower coverage within the relevant gene set
# truth-side non-evaluable genes, such as genes with constant truth expression or insufficient eligible samples, are excluded from both denominator types

# error bars show the 25th–75th percentiles; points show individual dataset-cell_type coverage ratios
# coverage summaries contain 25 observations per method or baseline, except CIBERSORTx with four
# both bulk baselines have coverage fixed at 1
# right annotations show InstaPrism fraction accuracy, measured by Pearson correlation between inferred and truth fractions across shared benchmark samples, and mean truth cell fraction

library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(grid)


## settings ----

dataset_include = c(
  "PBMC_1k1k",
  "PBMC_Perez2022",
  "PBMC_refined_1k1k",
  "PBMC_refined_Perez2022"
)

granularity_by_dataset = c(
  "PBMC_1k1k" = "Coarse",
  "PBMC_Perez2022" = "Coarse",
  "PBMC_refined_1k1k" = "Refined",
  "PBMC_refined_Perez2022" = "Refined"
)
granularity_order = c("Coarse", "Refined")

method_include = c(
  "InstaPrism",
  "EPICunmix",
  "Unico",
  "ENIGMAtrace",
  "TCA",
  "bMIND",
  "ENIGMAL2",
  "CIBERSORTx",
  "BLUE",
  "scTAPE"
)

config_include = "config01"
truth_type_include = "meancpm"

# Every displayed cell type uses the same fixed top-N group.
top_n = 1000L
top_n_group = paste0("top_", top_n)
performance_metric = "avg_cor"
coverage_evaluation_scope = "all_samples"

show_baselines = TRUE
baseline_include = c(
  "bulk",
  "bulk_InstaPrismFrac_regressed"
)
baseline_labels = c(
  "bulk" = "bulk",
  "bulk_InstaPrismFrac_regressed" = "bulk_regressed"
)

config_result_dir =
  "config01_bulk-wcpm__frac-InstaPrismfrac__ref-indep"

performance_breaks = c(0.3, 0.8)
performance_palette = c("#ffebeb", "#ff4e4e")


na_color = "#c5c5c5"

dataset_palette = c(
  "PBMC_1k1k" = "#ed7471",
  "PBMC_Perez2022" = "#f4a52e",
  "PBMC_refined_1k1k" = "#ed7471",
  "PBMC_refined_Perez2022" = "#f4a52e"
)

frac_cor_breaks = c(0.5, 1)
frac_cor_palette = c("#eff4e0", "#8cbc07")

ct_abundance_limits = c(0, 0.7)
ct_abundance_bar_fill = "#eaeaea"
ct_abundance_bar_border = "#4f4f4f"
ct_abundance_bar_width = 1.5

coverage_bar_fill = "#eaeaea"
coverage_bar_border = "#4f4f4f"
coverage_error_bar_color = "#4f4f4f"
reference_independent_methods = c("Unico", "TCA", "CIBERSORTx")
# Choose median or mean for bars, and IQR or range for error bars.
coverage_summary_stat = "median"
coverage_error_type = "IQR"
coverage_annotation_height = 1.5
show_coverage_points = TRUE
coverage_point_size = 1.2

tile_text_size = 8
column_text_size = 10
row_text_size = 10 
annotation_text_size = 10

figure_width = 12
figure_height = 11

# output_dir = "/Users/humengying0907/Desktop/Visualization/FigureSN3_coarse_refined_PBMC_heatmap"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

export_source_data = TRUE
export_figure = TRUE


## repository inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

if (config_include != "config01" || truth_type_include != "meancpm") {
  stop("The method-coverage summaries contain config01 / meancpm counts only")
}
if (!coverage_summary_stat %in% c("median", "mean") || !coverage_error_type %in% c("IQR", "range")) {
  stop("Choose median or mean for coverage_summary_stat, and IQR or range for coverage_error_type")
}

performance_summary_path = file.path(
  repo_root,
  "benchmark_summary",
  "ctse_spearman_cor_summary",
  "spearman_by_top_genes_summary_list.RDS"
)

gene_evaluation_coverage_path = file.path(
  repo_root, "benchmark_summary", "method_coverage_summary",
  "gene_evaluation_coverage.RDS"
)
gene_export_coverage_path = file.path(
  repo_root, "benchmark_summary", "method_coverage_summary",
  "gene_export_coverage.RDS"
)
constant_gene_summary_path = file.path(
  repo_root, "benchmark_summary", "method_coverage_summary",
  "constant_gene_summary.RDS"
)
source_data_dir = file.path(repo_root, "visualization", "Source_data")

dataset_info_path = file.path(
  repo_root,
  "DALE_Eval",
  "configs",
  "benchmark_dataset_info.txt"
)

cell_type_mapping_path = file.path(
  repo_root,
  "Indep_scReference",
  "cell_type_mapping.txt"
)

performance_summary_list = readRDS(performance_summary_path)
gene_evaluation_coverage = readRDS(gene_evaluation_coverage_path) %>%
  filter(evaluation_scope == coverage_evaluation_scope)
gene_export_coverage = readRDS(gene_export_coverage_path)
constant_gene_summary = readRDS(constant_gene_summary_path) %>%
  filter(evaluation_scope == coverage_evaluation_scope)

missing_datasets = setdiff(
  dataset_include,
  Reduce(
    intersect,
    list(
      names(performance_summary_list),
      unique(gene_evaluation_coverage$dataset),
      unique(gene_export_coverage$dataset),
      unique(constant_gene_summary$dataset)
    )
  )
)
if (length(missing_datasets) > 0L) {
  stop(
    "Selected datasets missing from FigureSN3c summaries: ",
    paste(missing_datasets, collapse = ", ")
  )
}

dataset_info = read_repository_table(dataset_info_path)

cell_type_mapping = read_repository_table(cell_type_mapping_path)

performance_df = bind_rows(lapply(dataset_include, function(dataset_name) {
  x = performance_summary_list[[dataset_name]]
  x$dataset = dataset_name
  x
}))

if (!top_n_group %in% performance_df$group) {
  stop("Selected top-N group is unavailable: ", top_n_group)
}


## displayed coarse and refined cell types ----

dataset_annotation = dataset_info %>%
  filter(dataset %in% dataset_include) %>%
  distinct(dataset, cell_type_raw, cell_type, ct_abundance)

performance_scope = performance_df %>%
  filter(
    config_id == config_include,
    truth_type == truth_type_include,
    group == top_n_group
  )

row_meta = performance_scope %>%
  distinct(dataset, cell_type) %>%
  inner_join(
    dataset_annotation,
    by = c("dataset", "cell_type")
  ) %>%
  mutate(
    granularity = unname(granularity_by_dataset[dataset]),
    granularity = factor(granularity, levels = granularity_order),
    dataset_order = factor(dataset, levels = dataset_include)
  ) %>%
  arrange(
    granularity,
    dataset_order,
    desc(ct_abundance)
  ) %>%
  mutate(
    row_id = paste(dataset, cell_type, sep = "\r")
  )


## config01 InstaPrism fraction correlation ----

fraction_cor_rows = vector("list", nrow(row_meta))
fraction_cor_index = 0L

for (dataset_name in dataset_include) {
  truth_fraction_path = file.path(
    repo_root,
    "Benchmarking_obj",
    dataset_name,
    "frac_input",
    "truth_cellfrac.txt"
  )
  inferred_fraction_path = file.path(
    repo_root,
    "Benchmarking_obj",
    dataset_name,
    "deconv_res",
    config_result_dir,
    "InstaPrism",
    "InstaPrismfrac.txt"
  )
  
  truth_fraction = read_repository_table(truth_fraction_path, row.names = 1)
  inferred_fraction = read_repository_table(inferred_fraction_path, row.names = 1)
  sample_split = read_repository_table(
    file.path(repo_root, "Benchmarking_obj", dataset_name, "self_reference", "sample_split.txt"),
    colClasses = c(sampleIDs = "character")
  )
  test_samples = sample_split$sampleIDs[tolower(sample_split$group) == "test"]
  common_samples = Reduce(
    intersect,
    list(test_samples, rownames(truth_fraction), rownames(inferred_fraction))
  )
  
  dataset_mapping = cell_type_mapping %>%
    filter(dataset == dataset_name) %>%
    distinct(target_cell_type, .keep_all = TRUE)
  
  dataset_cell_types = row_meta$cell_type_raw[
    row_meta$dataset == dataset_name
  ]
  
  for (cell_type_raw in dataset_cell_types) {
    mapping_row = dataset_mapping[
      dataset_mapping$target_cell_type == cell_type_raw,
      ,
      drop = FALSE
    ]
    
    inferred_cell_type = if (
      cell_type_raw %in% colnames(inferred_fraction)
    ) {
      cell_type_raw
    } else {
      mapping_row$indep_ref_cell_type[[1]]
    }
    
    truth_values = truth_fraction[common_samples, cell_type_raw]
    inferred_values = inferred_fraction[
      common_samples,
      inferred_cell_type
    ]
    finite_values = is.finite(truth_values) & is.finite(inferred_values)
    
    fraction_cor_index = fraction_cor_index + 1L
    fraction_cor_rows[[fraction_cor_index]] = data.frame(
      dataset = dataset_name,
      cell_type_raw = cell_type_raw,
      frac_cor = if (
        sum(finite_values) >= 2L &&
          length(unique(truth_values[finite_values])) > 1L &&
          length(unique(inferred_values[finite_values])) > 1L
      ) {
        cor(truth_values[finite_values], inferred_values[finite_values], method = "pearson")
      } else {
        NA_real_
      },
      n_frac_samples = sum(finite_values),
      stringsAsFactors = FALSE
    )
  }
}

fraction_cor_summary = bind_rows(fraction_cor_rows)

row_meta = row_meta %>%
  left_join(
    fraction_cor_summary,
    by = c("dataset", "cell_type_raw")
  )


## top-gene all-sample performance matrix ----

performance_source = performance_scope %>%
  inner_join(
    row_meta %>% select(dataset, cell_type, row_id),
    by = c("dataset", "cell_type")
  )

plot_method_order = c(
  method_include,
  if (show_baselines) baseline_include else character(0)
)

performance_long = performance_source %>%
  filter(method %in% plot_method_order) %>%
  transmute(row_id, method, spearman_cor = .data[[performance_metric]])

performance_matrix = matrix(
  NA_real_,
  nrow = nrow(row_meta),
  ncol = length(plot_method_order),
  dimnames = list(row_meta$row_id, plot_method_order)
)

performance_index = cbind(
  match(performance_long$row_id, rownames(performance_matrix)),
  match(performance_long$method, colnames(performance_matrix))
)
performance_matrix[performance_index] = performance_long$spearman_cor


## interpretable-gene coverage by displayed cell type ----

coverage_source = gene_evaluation_coverage %>%
  filter(method %in% method_include) %>%
  inner_join(
    row_meta %>% select(dataset, cell_type, row_id),
    by = c("dataset", "cell_type")
  ) %>%
  select(
    dataset,
    cell_type,
    row_id,
    method,
    evaluation_scope,
    n_genes_used_for_avg_cor,
    n_genes_truth_evaluable,
    n_genes_truth_evaluable_in_indep_ref
  ) %>%
  left_join(
    gene_export_coverage %>% select(dataset, method, n_genes_ctse_output),
    by = c("dataset", "method")
  ) %>%
  left_join(
    constant_gene_summary %>%
      select(
        dataset, cell_type, method, evaluation_scope,
        n_genes_truth_evaluable_in_ctse_output = n_genes_evaluable
      ),
    by = c("dataset", "cell_type", "method", "evaluation_scope")
  ) %>%
  mutate(
    coverage_denominator_type = if_else(
      method %in% reference_independent_methods,
      "n_genes_truth_evaluable_in_ctse_output",
      "n_genes_truth_evaluable_in_indep_ref"
    ),
    coverage_denominator = if_else(
      method %in% reference_independent_methods,
      n_genes_truth_evaluable_in_ctse_output,
      n_genes_truth_evaluable_in_indep_ref
    ),
    interpretable_gene_coverage = n_genes_used_for_avg_cor / coverage_denominator
  )

method_availability = gene_export_coverage %>%
  filter(method %in% method_include) %>%
  distinct(dataset, method) %>%
  mutate(method_result_available = TRUE)

coverage_grid = expand.grid(
  row_id = row_meta$row_id,
  method = method_include,
  stringsAsFactors = FALSE
) %>%
  left_join(
    row_meta %>% select(row_id, dataset, cell_type),
    by = "row_id"
  ) %>%
  left_join(
    coverage_source,
    by = c("dataset", "cell_type", "row_id", "method")
  ) %>%
  left_join(
    method_availability,
    by = c("dataset", "method")
  ) %>%
  mutate(
    method_result_available = !is.na(method_result_available),
    interpretable_gene_coverage = case_when(
      !method_result_available ~ NA_real_,
      is.na(interpretable_gene_coverage) ~ 0,
      TRUE ~ interpretable_gene_coverage
    ),
    dataset = factor(dataset, levels = dataset_include),
    method = factor(method, levels = plot_method_order)
  )

if (show_baselines) {
  baseline_coverage_source = expand.grid(
    row_id = row_meta$row_id,
    method = baseline_include,
    stringsAsFactors = FALSE
  ) %>%
    left_join(row_meta %>% select(row_id, dataset, cell_type), by = "row_id") %>%
    left_join(
      gene_evaluation_coverage %>% distinct(dataset, cell_type, n_genes_truth_evaluable),
      by = c("dataset", "cell_type")
    ) %>%
    mutate(
      evaluation_scope = coverage_evaluation_scope,
      n_genes_used_for_avg_cor = n_genes_truth_evaluable,
      n_genes_ctse_output = NA_integer_,
      n_genes_truth_evaluable_in_ctse_output = NA_integer_,
      n_genes_truth_evaluable_in_indep_ref = NA_integer_,
      coverage_denominator_type = "n_genes_truth_evaluable",
      coverage_denominator = n_genes_truth_evaluable,
      interpretable_gene_coverage = n_genes_used_for_avg_cor / coverage_denominator,
      method_result_available = TRUE,
      dataset = factor(dataset, levels = dataset_include),
      method = factor(method, levels = plot_method_order)
    )
  coverage_grid = bind_rows(coverage_grid, baseline_coverage_source)
}

coverage_method_summary = coverage_grid %>%
  filter(is.finite(interpretable_gene_coverage)) %>%
  group_by(method) %>%
  summarise(
    coverage_center = if (coverage_summary_stat == "median") {
      median(interpretable_gene_coverage)
    } else {
      mean(interpretable_gene_coverage)
    },
    coverage_lower = if (coverage_error_type == "IQR") {
      quantile(interpretable_gene_coverage, probs = 0.25, names = FALSE)
    } else {
      min(interpretable_gene_coverage)
    },
    coverage_upper = if (coverage_error_type == "IQR") {
      quantile(interpretable_gene_coverage, probs = 0.75, names = FALSE)
    } else {
      max(interpretable_gene_coverage)
    },
    n_datasets = n_distinct(dataset),
    n_cell_types = n(),
    .groups = "drop"
  )

coverage_annotation_df = data.frame(
  method = plot_method_order,
  stringsAsFactors = FALSE
) %>%
  left_join(
    coverage_method_summary %>% mutate(method = as.character(method)),
    by = "method"
  )


## source data preparation ----

# Preserve row and method order, full precision, and NA tiles without exporting internal row IDs.
# Baseline identifiers remain unchanged in source data; labels are applied only to the heatmap.
heatmap_df = bind_cols(
  row_meta %>% transmute(dataset, cell_type, granularity, top_n_group = .env$top_n_group),
  as.data.frame(performance_matrix, check.names = FALSE)
)

# These individual cell-type counts and ratios reproduce the coverage bars, error bars, and points.
coverage_annotation_source = coverage_grid %>%
  filter(is.finite(interpretable_gene_coverage)) %>%
  left_join(
    row_meta %>% select(dataset, cell_type, granularity),
    by = c("dataset", "cell_type")
  ) %>%
  select(
    dataset, cell_type, granularity, method, evaluation_scope,
    n_genes_used_for_avg_cor, n_genes_truth_evaluable, n_genes_ctse_output,
    n_genes_truth_evaluable_in_ctse_output,
    n_genes_truth_evaluable_in_indep_ref, coverage_denominator_type,
    coverage_denominator, interpretable_gene_coverage
  ) %>%
  arrange(method, dataset, cell_type)


## heatmap annotations ----

dataset_colors = dataset_palette[dataset_include]

left_annotation = rowAnnotation(
  dataset = factor(row_meta$dataset, levels = dataset_include),
  col = list(dataset = dataset_colors),
  annotation_name_rot = 45,
  annotation_name_gp = gpar(fontsize = annotation_text_size)
)

right_annotation = rowAnnotation(
  fraction_cor = row_meta$frac_cor,
  avg_abundance = anno_barplot(
    row_meta$ct_abundance,
    border = TRUE,
    baseline = 0,
    ylim = ct_abundance_limits,
    gp = gpar(
      fill = ct_abundance_bar_fill,
      col = ct_abundance_bar_border
    ),
    bar_width = 1,
    add_numbers = FALSE,
    width = unit(ct_abundance_bar_width, "cm"),
    axis_param = list(
      at = c(0, 0.25, 0.5, 0.7),
      labels = c("0%", "25%", "50%", "70%"),
      labels_rot = 270
    )
  ),
  col = list(
    fraction_cor = colorRamp2(
      frac_cor_breaks,
      frac_cor_palette
    )
  ),
  na_col = na_color,
  annotation_name_rot = 270,
  annotation_name_gp = gpar(fontsize = annotation_text_size)
)

coverage_annotation_function = AnnotationFunction(
  which = "column",
  n = nrow(coverage_annotation_df),
  height = unit(coverage_annotation_height, "cm"),
  fun = function(index, k, n) {
    center = coverage_annotation_df$coverage_center[index]
    lower = coverage_annotation_df$coverage_lower[index]
    upper = coverage_annotation_df$coverage_upper[index]
    keep = is.finite(center) & is.finite(lower) & is.finite(upper)
    
    pushViewport(viewport(
      xscale = c(0, length(index)),
      yscale = c(0, 1.05),
      clip = "off"
    ))
    
    if (any(keep)) {
      x_position = which(keep) - 0.5
      
      grid.rect(
        x = unit(x_position, "native"),
        y = unit(center[keep] / 2, "native"),
        width = unit(0.8, "native"),
        height = unit(center[keep], "native"),
        gp = gpar(
          fill = coverage_bar_fill,
          col = coverage_bar_border
        )
      )

      grid.segments(
        x0 = unit(x_position, "native"),
        y0 = unit(lower[keep], "native"),
        x1 = unit(x_position, "native"),
        y1 = unit(upper[keep], "native"),
        gp = gpar(col = coverage_error_bar_color)
      )
      grid.segments(
        x0 = unit(x_position - 0.18, "native"),
        y0 = unit(lower[keep], "native"),
        x1 = unit(x_position + 0.18, "native"),
        y1 = unit(lower[keep], "native"),
        gp = gpar(col = coverage_error_bar_color)
      )
      grid.segments(
        x0 = unit(x_position - 0.18, "native"),
        y0 = unit(upper[keep], "native"),
        x1 = unit(x_position + 0.18, "native"),
        y1 = unit(upper[keep], "native"),
        gp = gpar(col = coverage_error_bar_color)
      )
    }

    if (show_coverage_points) {
      for (column_index in seq_along(index)) {
        method_name = coverage_annotation_df$method[index[column_index]]
        point_values = coverage_annotation_source$interpretable_gene_coverage[
          coverage_annotation_source$method == method_name
        ]

        if (length(point_values) > 0L) {
          point_offsets = if (length(point_values) == 1L) {
            0
          } else {
            seq(-0.25, 0.25, length.out = length(point_values))
          }

          grid.points(
            x = unit(column_index - 0.5 + point_offsets, "native"),
            y = unit(point_values, "native"),
            pch = 1,
            size = unit(coverage_point_size, "mm"),
            gp = gpar(col = coverage_bar_border)
          )
        }
      }
    }
    
    if (k == 1L) {
      grid.yaxis(
        at = c(0, 0.5, 1),
        label = c("0%", "50%", "100%"),
        gp = gpar(fontsize = annotation_text_size)
      )
    }
    
    popViewport()
  }
)

coverage_top_annotation = HeatmapAnnotation(
  interpretable_gene_coverage = coverage_annotation_function,
  annotation_label = "Interpretable genes",
  annotation_name_gp = gpar(fontsize = annotation_text_size)
)

column_group = factor(
  c(
    rep("method", length(method_include)),
    if (show_baselines) {
      rep("baseline", length(baseline_include))
    } else {
      character(0)
    }
  ),
  levels = c("method", "baseline")
)


## coarse-versus-refined heatmap ----

performance_color = colorRamp2(
  performance_breaks,
  performance_palette
)

h = Heatmap(
  performance_matrix,
  name = "gene cor",
  col = performance_color,
  na_col = na_color,
  cluster_rows = FALSE,
  cluster_row_slices = FALSE,
  cluster_columns = FALSE,
  row_split = row_meta$granularity,
  row_gap = unit(2, "mm"),
  row_title_rot = 0,
  column_split = column_group,
  column_title = NULL,
  row_labels = row_meta$cell_type,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = row_text_size),
  width = unit(14, "cm"),
  height = unit(16, "cm"),
  column_labels = ifelse(
    plot_method_order %in% names(baseline_labels),
    unname(baseline_labels[plot_method_order]),
    plot_method_order
  ),
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = column_text_size),
  top_annotation = coverage_top_annotation,
  left_annotation = left_annotation,
  right_annotation = right_annotation,
  use_raster = FALSE,
  heatmap_legend_param = list(
    at = performance_breaks,
    labels = format(performance_breaks, trim = TRUE)
  ),
  layer_fun = function(j, i, x, y, width, height, fill) {
    values = performance_matrix[cbind(i, j)]
    keep = is.finite(values)
    if (any(keep)) {
      grid.text(
        sprintf("%.2f", values[keep]),
        x[keep],
        y[keep],
        gp = gpar(fontsize = tile_text_size)
      )
    }
  }
)

rm(
  performance_summary_list,
  missing_datasets,
  performance_index,
  method_availability
)


## export source data ----

if (export_source_data) {
  write.table(
    heatmap_df,
    file.path(source_data_dir, "figSN3c_heatmap_values.txt"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
  write.table(
    coverage_annotation_source,
    file.path(source_data_dir, "figSN3c_top_annotation_source_data.txt"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
}


## export figure ----

drawn_h = NULL

if (export_figure) {
  pdf(
    file.path(
      output_dir,
      "FigureSN3c_coarse_refined_PBMC_heatmap.pdf"
    ),
    width = figure_width,
    height = figure_height,
    useDingbats = FALSE
  )
  
  drawn_h = draw(
    h,
    merge_legends = TRUE
  )
  dev.off()
}
