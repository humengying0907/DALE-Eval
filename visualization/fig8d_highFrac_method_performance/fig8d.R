# High-fraction-sample CTSE performance and interpretable-gene coverage (config01, meancpm truth)

# each heatmap tile shows average finite gene-level Spearman correlation across top 1000 marker genes for one dataset-cell_type-method combination
# top n genes ranked by indep ref derived limma coefficients, then overlapped with each method's output and filtered for truth-side eligibility
# the heatmap contains 24 dataset-cell_type rows from seven datasets; missing CIBERSORTx results for the four PBMC_1k1k cell types are shown in grey
# bulk_regressed denotes bulk regressed on config01 InstaPrism-inferred fractions

# top bars show median interpretable-gene coverage across displayed dataset-cell_type pairs, without restricting to top 1000 marker genes
# for each dataset and cell type, coverage is the number of genes with finite correlations across retained high-fraction samples divided by the denominator below
# denominator for Unico, TCA, and CIBERSORTx: truth-evaluable genes present in the method's CTSE export
# denominator for other methods: truth-evaluable genes present in the independent-reference input used by that method
# for these other methods, reference genes missing from the CTSE export remain in the denominator and lower coverage
# genes not exported by Unico, TCA, or CIBERSORTx are outside their denominators
# constant inferred expression or other method-side causes of undefined correlations lower coverage within the relevant gene set
# truth-side non-evaluable genes, such as genes with constant truth expression or insufficient eligible samples, are excluded from both denominator types

# error bars show the 25th–75th percentiles of dataset-cell_type coverage values
# both bulk baselines have coverage fixed at 1
# each point represents one dataset-cell_type coverage value: 24 per method or baseline, except CIBERSORTx with 20 due to missing PBMC_1k1k results

# right abundance bars show mean inferred fractions among retained high-fraction testing samples
# right sample-retention bars show retained high-fraction samples divided by testing samples with inferred-fraction data
# exported source data contain heatmap values, right annotation values, and individual gene-coverage counts and ratios

library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(grid)


## settings ----

# Include the seven non-refined benchmark datasets
dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_1k1k",
  "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023"
)

tissue_order = c("Blood", "Brain", "Tumor")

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

# The method-coverage summaries currently support config01 with meancpm truth only
config_include = "config01"

# Use one gene group for every displayed cell type and method
fixed_top_n_group = "top_1000"

min_filtered_samples = 10L
performance_metric = "avg_cor_filtered_samples"
coverage_evaluation_scope = "filtered_samples"

# Set show_baselines to FALSE to display only CTSE methods
# Select baseline method rows directly from the summary
show_baselines = TRUE
baseline_include = c(
  "bulk",
  "bulk_InstaPrismFrac_regressed"
)

# These labels apply only to the heatmap; source data retain the original method names
baseline_labels = c(
  "bulk" = "bulk",
  "bulk_InstaPrismFrac_regressed" = "bulk_regressed"
)

# Heatmap and annotation colors
performance_breaks = c(0.4, 0.7, 0.9)
performance_palette = c("#E6F4CC", "#A6D6B3", "#12A2D7")
na_color = "#c5c5c5"

dataset_palette = c(
  "#ed7471",
  "#f4a52e",
  "#9bba43",
  "#758fb0",
  "#82ced2",
  "#fbd46d",
  "#F8B9C2"
)

annotation_bar_fill = "#eaeaea"
coverage_bar_fill = "#eaeaea"
coverage_bar_border = "#4f4f4f"
coverage_error_bar_color = "#4f4f4f"

# These methods export genes independently of the independent-reference gene set
reference_independent_methods = c("Unico", "TCA", "CIBERSORTx")

# Summarize individual cell-type coverage using the median or mean
# Error bars show the cell-type interquartile range (IQR) or full range
coverage_summary_stat = "median"
coverage_error_type = "IQR"
coverage_annotation_height = 1.5

# Set to TRUE to overlay each contributing dataset-cell-type value on its coverage bar
# Point size is in mm; bulk baselines also show one point per displayed cell type
show_coverage_points = TRUE
coverage_point_size = 1.2

# Text sizes
tile_text_size = 8
column_text_size = 10
row_text_size = 8
annotation_text_size = 9

figure_width = 14
figure_height = 15

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig8d_highFrac_method_performance"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

export_figure = TRUE


## repository inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

if (length(config_include) != 1L || config_include != "config01") {
  stop("The method-coverage summaries contain config01 / meancpm counts only")
}

if (!coverage_summary_stat %in% c("median", "mean")) {
  stop("coverage_summary_stat must be median or mean")
}

if (!coverage_error_type %in% c("IQR", "range")) {
  stop("coverage_error_type must be IQR or range")
}

source_repository_module("config_helpers.R", repo_root = repo_root)
source_repository_module("performance_summary_helpers.R", repo_root = repo_root)
source_repository_module("celltype_pairwise_cor_helpers.R", repo_root = repo_root)

performance_summary_path = file.path(
  repo_root,
  "benchmark_summary",
  "sample_filter_effect_summary",
  "all_vs_highFrac_samples_summary_list.RDS"
)

metadata_summary_path = file.path(
  repo_root,
  "benchmark_summary",
  "sample_filter_effect_summary",
  "highFrac_sample_metadata_list.RDS"
)

gene_evaluation_coverage_path = file.path(
  repo_root,
  "benchmark_summary",
  "method_coverage_summary",
  "gene_evaluation_coverage.RDS"
)

gene_export_coverage_path = file.path(
  repo_root,
  "benchmark_summary",
  "method_coverage_summary",
  "gene_export_coverage.RDS"
)

constant_gene_summary_path = file.path(
  repo_root,
  "benchmark_summary",
  "method_coverage_summary",
  "constant_gene_summary.RDS"
)

performance_summary_list = readRDS(performance_summary_path)
metadata_summary_list = readRDS(metadata_summary_path)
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
      names(metadata_summary_list),
      unique(gene_evaluation_coverage$dataset),
      unique(gene_export_coverage$dataset),
      unique(constant_gene_summary$dataset)
    )
  )
)

if (length(missing_datasets) > 0L) {
  stop(
    "Selected datasets missing from one or more fig8d summaries: ",
    paste(missing_datasets, collapse = ", ")
  )
}

bind_selected_summary = function(summary_list) {
  bind_rows(lapply(dataset_include, function(dataset_name) {
    x = summary_list[[dataset_name]]
    if (!"dataset" %in% colnames(x)) {
      x$dataset = dataset_name
    }
    x
  }))
}

performance_df = bind_selected_summary(performance_summary_list)
metadata_df = bind_selected_summary(metadata_summary_list)


## displayed cell types and selected gene group ----

row_meta = metadata_df %>%
  filter(
    config_id == config_include,
    n_eval_samples_filtered >= min_filtered_samples,
    passes_min_n_sample
  ) %>%
  mutate(top_n_group = fixed_top_n_group)

if (!fixed_top_n_group %in% performance_df$group) {
  stop(
    "Selected gene group missing from the high-fraction summary: ",
    fixed_top_n_group
  )
}

row_meta$dataset = factor(row_meta$dataset, levels = dataset_include)
row_meta$tissue = factor(row_meta$tissue, levels = tissue_order)

row_meta = row_meta %>%
  arrange(
    tissue,
    dataset,
    desc(inferred_ct_abundance_all_test_samples)
  ) %>%
  mutate(
    row_id = paste(dataset, cell_type, sep = "\r")
  )


## high-fraction performance matrix ----

performance_source = performance_df %>%
  filter(
    config == config_include,
    group == fixed_top_n_group
  ) %>%
  inner_join(
    row_meta %>%
      select(dataset, cell_type, row_id),
    by = c("dataset", "cell_type")
  )

# Each baseline row already contains the defined top-N mean for this dataset and cell type
performance_long = performance_source %>%
  filter(method %in% c(
    method_include,
    if (show_baselines) baseline_include else character(0)
  )) %>%
  transmute(
    row_id,
    method,
    spearman_cor = .data[[performance_metric]]
  )

used_row_ids = unique(
  performance_long$row_id[is.finite(performance_long$spearman_cor)]
)
row_meta = row_meta[
  row_meta$row_id %in% used_row_ids,
  ,
  drop = FALSE
]
performance_long = performance_long[
  performance_long$row_id %in% row_meta$row_id,
  ,
  drop = FALSE
]

if (nrow(row_meta) == 0L) {
  stop("No eligible dataset/cell-type rows remain for fig8d")
}

plot_method_order = c(
  method_include,
  if (show_baselines) baseline_include else character(0)
)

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
    gene_export_coverage %>%
      select(dataset, method, n_genes_ctse_output),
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

dataset_display_order = unique(as.character(row_meta$dataset))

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
    dataset = factor(dataset, levels = dataset_display_order),
    method = factor(method, levels = plot_method_order)
  )

# Bulk baseline CTSE evaluation is available for all genes. Define coverage as 1
# using each displayed cell type's filtered truth-evaluable count for both numerator and denominator.
if (show_baselines) {
  baseline_coverage_source = expand.grid(
    row_id = row_meta$row_id,
    method = baseline_include,
    stringsAsFactors = FALSE
  ) %>%
    left_join(
      row_meta %>% select(row_id, dataset, cell_type),
      by = "row_id"
    ) %>%
    left_join(
      gene_evaluation_coverage %>%
        distinct(dataset, cell_type, n_genes_truth_evaluable),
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
      dataset = factor(dataset, levels = dataset_display_order),
      method = factor(method, levels = plot_method_order)
    )

  coverage_grid = bind_rows(coverage_grid, baseline_coverage_source)
}

coverage_method_summary = coverage_grid %>%
  filter(is.finite(interpretable_gene_coverage)) %>%
  group_by(method) %>%
  summarize(
    coverage_center = if (coverage_summary_stat == "median") {
      median(interpretable_gene_coverage)
    } else {
      mean(interpretable_gene_coverage)
    },
    coverage_lower = if (coverage_error_type == "IQR") {
      quantile(
        interpretable_gene_coverage,
        probs = 0.25,
        names = FALSE
      )
    } else {
      min(interpretable_gene_coverage)
    },
    coverage_upper = if (coverage_error_type == "IQR") {
      quantile(
        interpretable_gene_coverage,
        probs = 0.75,
        names = FALSE
      )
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

# Preserve the heatmap row and column order, full precision, and NA tiles
# Dataset and cell type replace the internal row_id, which contains a carriage return
# Baseline columns retain bulk_InstaPrismFrac_regressed, displayed as bulk_regressed in the heatmap
heatmap_df = bind_cols(
  row_meta %>% select(dataset, cell_type, top_n_group),
  as.data.frame(performance_matrix, check.names = FALSE)
)

# Individual cell-type values entering the final median or mean and error-bar calculation
# Preserve the counts, denominator definition, and coverage ratio used for every plotted element
# Bulk baselines include every displayed cell type; their numerator and denominator equal n_genes_truth_evaluable
coverage_annotation_source = coverage_grid %>%
  filter(is.finite(interpretable_gene_coverage)) %>%
  select(
    dataset,
    cell_type,
    method,
    evaluation_scope,
    n_genes_used_for_avg_cor,
    n_genes_truth_evaluable,
    n_genes_ctse_output,
    n_genes_truth_evaluable_in_ctse_output,
    n_genes_truth_evaluable_in_indep_ref,
    coverage_denominator_type,
    coverage_denominator,
    interpretable_gene_coverage
  ) %>%
  arrange(method, dataset, cell_type)

# Counts reproduce the sample-retention ratio without exporting per-sample retention indicators
right_annotation_df = row_meta %>%
  select(
    dataset,
    cell_type,
    top_n_group,
    inferred_ct_abundance_after_filtering,
    sample_fraction_left,
    n_highFrac_samples,
    n_test_samples_with_inferred_fraction
  )

# Load only the retained sample fractions contributing to abundance means for displayed rows
# Use the same fraction files, sample masks, and independent-reference cell-type names as the metadata generator
right_annotation_source = bind_rows(lapply(dataset_display_order, function(dataset_name) {
  dataset_rows = row_meta[as.character(row_meta$dataset) == dataset_name, , drop = FALSE]
  paths = resolve_deconv_paths(dataset_name, config_include, repo_root = repo_root)
  inferred_fraction = read_summary_numeric_matrix(file.path(
    paths$output_dir,
    "InstaPrism",
    "InstaPrismfrac.txt"
  ))
  sample_mask = read_summary_numeric_matrix(file.path(
    paths$obj_dir,
    "evaluation_metadata",
    "sample_mask",
    paste0(
      "InstaPrismfrac_", config_include, "_gt",
      format(dataset_rows$instaprism_min_frac[[1]], scientific = FALSE, trim = TRUE),
      ".txt"
    )
  ))
  test_samples = read_pairwise_test_samples(paths$obj_dir)$samples
  sample_universe = Reduce(intersect, list(
    test_samples,
    rownames(inferred_fraction),
    rownames(sample_mask)
  ))

  bind_rows(lapply(seq_len(nrow(dataset_rows)), function(row_index) {
    cell_type_raw = dataset_rows$cell_type_raw[[row_index]]
    fraction_column = dataset_rows$indep_ref_cell_type[[row_index]]
    if (!fraction_column %in% colnames(inferred_fraction)) {
      fraction_column = cell_type_raw
    }

    mask_values = sample_mask[sample_universe, cell_type_raw]
    retained_samples = sample_universe[is.finite(mask_values) & mask_values == 1]
    fractions = inferred_fraction[retained_samples, fraction_column]
    finite = is.finite(fractions)

    # Prevent exporting current fractions beside stale annotation summaries
    if (
      length(sample_universe) != dataset_rows$n_test_samples_with_inferred_fraction[[row_index]] ||
      length(retained_samples) != dataset_rows$n_highFrac_samples[[row_index]] ||
      !isTRUE(all.equal(
        mean(fractions[finite]),
        dataset_rows$inferred_ct_abundance_after_filtering[[row_index]],
        tolerance = 1e-10
      ))
    ) {
      stop("Right-annotation inputs differ from the saved metadata for ", dataset_name, " / ", cell_type_raw)
    }

    data.frame(
      dataset = dataset_name,
      cell_type = dataset_rows$cell_type[[row_index]],
      sample = retained_samples[finite],
      inferred_fraction = fractions[finite],
      stringsAsFactors = FALSE
    )
  }))
}))


## heatmap annotations ----

dataset_colors = setNames(
  dataset_palette[seq_along(dataset_display_order)],
  dataset_display_order
)

left_annotation = rowAnnotation(
  dataset = factor(
    as.character(row_meta$dataset),
    levels = dataset_display_order
  ),
  col = list(dataset = dataset_colors),
  annotation_name_rot = 45,
  annotation_name_gp = gpar(fontsize = annotation_text_size)
)

right_annotation = rowAnnotation(
  abundance_after_filtering = anno_barplot(
    row_meta$inferred_ct_abundance_after_filtering,
    border = TRUE,
    baseline = 0,
    ylim = c(0, 1),
    gp = gpar(fill = annotation_bar_fill),
    bar_width = 1,
    add_numbers = FALSE,
    width = unit(1.5, "cm"),
    axis_param = list(
      at = NULL,
      labels_rot = 270
    )
  ),
  sample_fraction_left = anno_barplot(
    row_meta$sample_fraction_left,
    border = TRUE,
    baseline = 0,
    ylim = c(0, 1),
    gp = gpar(fill = annotation_bar_fill),
    bar_width = 1,
    add_numbers = FALSE,
    width = unit(1.5, "cm"),
    axis_param = list(
      at = NULL,
      labels_rot = 270
    )
  ),
  annotation_name_rot = 270,
  annotation_name_gp = gpar(fontsize = annotation_text_size)
)


## heatmap with coverage top annotation ----

performance_color = colorRamp2(
  performance_breaks,
  performance_palette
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

h = Heatmap(
  performance_matrix,
  name = "gene cor",
  col = performance_color,
  na_col = na_color,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  height = unit(12, "cm"),
  width = unit(20, "cm"),
  row_split = factor(row_meta$tissue, levels = tissue_order),
  column_split = column_group,
  column_title = NULL,
  row_labels = row_meta$cell_type,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = row_text_size),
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



draw(
  h,
  merge_legends = TRUE
)

## export figure ----

drawn_h = NULL

if (export_figure) {
  pdf(
    file.path(output_dir, "fig8d.pdf"),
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


## export source data ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")

# Heatmap values, with dataset-cell_type rows and methods or baselines as columns
write.table(
  heatmap_df,
  file.path(source_data_dir, "fig8d_heatmap_values.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)


# Individual cell-type counts and coverage ratios used in the top annotation
# Bulk baseline CTSE evaluation is available for all genes; truth-evaluable counts supply both numerator and denominator
write.table(
  coverage_annotation_source,
  file.path(source_data_dir, "fig8d_top_annotation_source_data.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)

# Displayed right annotation, including numerator and denominator for the retention ratio
write.table(
  right_annotation_df,
  file.path(source_data_dir, "fig8d_right_annotation.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)


