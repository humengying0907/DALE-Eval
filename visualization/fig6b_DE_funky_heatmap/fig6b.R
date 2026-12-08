# Performance summary of upregulated csDEG calls in SLE vs healthy from PBMC_Perez2022 (config02)

# the summary is evaluated within the truth_q_evaluable_indep_ref universe: truth genes with finite q_value and are present in indep ref
# a gene missing from the CTSE/DE export counts as a false negative when it is a truth-upregulated DEG within this universe
# precision = TP/(TP+FP), recall = TP/(TP+FN), FDR = 1 - precision, and FNR = 1 - recall
# precision and recall bars average finite values across the four cell types
# DEG counts show the number of result-upregulated calls within the selected universe
# effect-size Spearman compares truth and result effect sizes across eligible paired tested genes, regardless of significance or effect direction
# row order uses average ranks of the displayed cell-type performance metrics
# check benchmark_summary/DE_summary/DEG_call_agreement_summary.R for more details

library(dplyr)
library(tidyr)
library(funkyheatmap)
library(ggplot2)


## settings ----

dataset_include = "PBMC_Perez2022"
family_include = c("Two-stage", "Direct")
cell_type_include = c("B_cell", "Myeloid", "NK", "T_cell")

summary_file = "DEG_call_agreement_summary_up.tsv"
truth_universe_include = c(
  "Direct" = "truth_q_evaluable_indep_ref",
  "Two-stage" = "truth_q_evaluable_indep_ref"
)

# NULL keeps every available result. Otherwise use compared_result labels such
# as "Two-stage: InstaPrism" or "Direct: bMIND"
result_include = NULL

# PBMC means show the precision-recall balance only
mean_metric_include = c(
  "precision_vs_truth",
  "recall_vs_truth"
)

# These metrics are expanded into one column per PBMC cell type
cell_type_metric_include = c(
  "effect_size_spearman",
  "FDR",
  "FNR",
  "n_result_sig_in_truth_universe"
)

# Record the individual values used by the mean bars as well as the cell-type panels
summary_metric_include = unique(c(
  mean_metric_include,
  cell_type_metric_include
))

cell_type_labels = c(
  "B_cell" = "B cell",
  "Myeloid" = "Myeloid",
  "NK" = "NK",
  "T_cell" = "T cell"
)

higher_better_colors = c(
  "#FFFFFF",
  "#1A9850"
)
lower_better_colors = c(
  "#2166AC",
  "#FFFFFF"
)
deg_count_colors = c(
  "#FFFFFF",
  "#FFEBEB",
  "#FFD6D3",
  "#FF8178"
)

# Effect-size Spearman values at or below zero share the minimum encoding;
# 0.8 is a full square. Raw correlations remain in plot_df and funky_data
effect_size_ceiling = 0.8

figure_width = 23
figure_height = 8.5

output_dir = "/Users/humengying0907/Desktop/Visualization/fig6b_DE_funky_heatmap"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
# output_dir = "./"

output_filename = paste0(
  "fig6b_DE_funky_heatmap_",
  dataset_include,
  ".pdf"
)
export_figure = TRUE


## data summarization ----

### paths and inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

summary_path = file.path(
  repo_root,
  "benchmark_summary",
  "DE_summary",
  summary_file
)

de_summary = read_repository_table(summary_path)

dataset_info = read_repository_table(
  file.path(
    repo_root,
    "DALE_Eval",
    "configs",
    "benchmark_dataset_info.txt"
  )
)

cell_type_abundance = dataset_info %>%
  filter(
    dataset == dataset_include,
    cell_type %in% cell_type_include
  ) %>%
  distinct(cell_type, ct_abundance) %>%
  arrange(desc(ct_abundance))

cell_type_include = cell_type_abundance$cell_type


### result selection and derived error rates ----

plot_source = de_summary %>%
  filter(
    dataset == dataset_include,
    compared_family %in% family_include,
    cell_type %in% cell_type_include,
    truth_universe_type == unname(
      truth_universe_include[compared_family]
    )
  ) %>%
  mutate(
    FDR = 1 - precision_vs_truth,
    FNR = 1 - recall_vs_truth
  )

if (!is.null(result_include)) {
  plot_source = plot_source %>%
    filter(compared_result %in% result_include)
}

missing_cell_types = setdiff(
  cell_type_include,
  unique(plot_source$cell_type)
)
if (length(missing_cell_types) > 0L) {
  stop(
    "Missing requested PBMC cell types: ",
    paste(missing_cell_types, collapse = ", ")
  )
}

plot_source = plot_source %>%
  mutate(
    compared_family = factor(
      compared_family,
      levels = family_include
    ),
    cell_type = factor(
      cell_type,
      levels = cell_type_include
    )
  )


### finite-cell-type means and per-cell-type values ----

# Only metrics displayed as PBMC means are averaged here
finite_mean = function(x) {
  mean(x[is.finite(x)])
}

method_summary = plot_source %>%
  group_by(
    compared_family,
    compared_method,
    compared_result
  ) %>%
  summarise(
    across(
      all_of(mean_metric_include),
      finite_mean,
      .names = "mean_{.col}"
    ),
    n_cell_types = n_distinct(cell_type),
    n_precision_cell_types = sum(
      is.finite(precision_vs_truth)
    ),
    n_recall_cell_types = sum(
      is.finite(recall_vs_truth)
    ),
    .groups = "drop"
  ) %>%
  mutate(
    across(
      starts_with("mean_"),
      ~ ifelse(is.nan(.x), NA_real_, .x)
    )
  )

cell_type_values = plot_source %>%
  select(
    compared_family,
    compared_method,
    compared_result,
    cell_type,
    all_of(summary_metric_include)
  ) %>%
  pivot_wider(
    id_cols = c(compared_family, compared_method, compared_result),
    names_from = cell_type,
    values_from = all_of(summary_metric_include),
    names_glue = "{.value}__{cell_type}"
  )

plot_df = method_summary %>%
  left_join(
    cell_type_values,
    by = c(
      "compared_family",
      "compared_method",
      "compared_result"
    )
  )


## plotting ----

### displayed metric columns and visual encodings ----

mean_call_columns = paste0(
  "mean_",
  c("precision_vs_truth", "recall_vs_truth")
)

cell_type_columns = unlist(lapply(
  cell_type_metric_include,
  function(metric) {
    paste(metric, cell_type_include, sep = "__")
  }
), use.names = FALSE)

source_cell_type_columns = unlist(lapply(
  summary_metric_include,
  function(metric) {
    paste(metric, cell_type_include, sep = "__")
  }
), use.names = FALSE)

effect_spearman_columns = paste(
  "effect_size_spearman",
  cell_type_include,
  sep = "__"
)
fdr_columns = paste(
  "FDR",
  cell_type_include,
  sep = "__"
)
fnr_columns = paste(
  "FNR",
  cell_type_include,
  sep = "__"
)
deg_count_columns = paste(
  "n_result_sig_in_truth_universe",
  cell_type_include,
  sep = "__"
)

effect_visual_columns = paste(
  "effect_visual",
  cell_type_include,
  sep = "__"
)
deg_count_color_columns = paste(
  "deg_count_color",
  cell_type_include,
  sep = "__"
)
deg_count_label_columns = paste(
  "deg_count_label",
  cell_type_include,
  sep = "__"
)

deg_count_max = max(
  unlist(plot_df[, deg_count_columns, drop = FALSE], use.names = FALSE),
  na.rm = TRUE
)

for (cell_type_name in cell_type_include) {
  effect_column = paste(
    "effect_size_spearman",
    cell_type_name,
    sep = "__"
  )
  effect_visual_column = paste(
    "effect_visual",
    cell_type_name,
    sep = "__"
  )
  deg_count_column = paste(
    "n_result_sig_in_truth_universe",
    cell_type_name,
    sep = "__"
  )
  deg_count_color_column = paste(
    "deg_count_color",
    cell_type_name,
    sep = "__"
  )
  deg_count_label_column = paste(
    "deg_count_label",
    cell_type_name,
    sep = "__"
  )

  # Clip and scale Spearman for its visual encoding and its contribution to row order
  # The raw correlations remain available for inspection and source-data export
  plot_df[[effect_visual_column]] = pmin(
    pmax(plot_df[[effect_column]], 0),
    effect_size_ceiling
  ) / effect_size_ceiling

  # One square-root color scale is shared across all cell types. Labels retain
  # the actual, untransformed number of upregulated DEG calls
  plot_df[[deg_count_color_column]] = sqrt(
    plot_df[[deg_count_column]] / deg_count_max
  )
  plot_df[[deg_count_label_column]] = format(
    plot_df[[deg_count_column]],
    big.mark = ",",
    scientific = FALSE,
    trim = TRUE
  )
}

deg_count_legend_values = round(
  seq(0, 1, length.out = 11)^2 * deg_count_max
)
deg_count_legend_labels = rep("", 11)
deg_count_legend_labels[c(1, 6, 11)] = format(
  deg_count_legend_values[c(1, 6, 11)],
  big.mark = ",",
  scientific = FALSE,
  trim = TRUE
)

### family-wise row order ----

# Average rank determines row order using the cell-type performance metrics
# Descriptive DEG counts and PBMC averages do not affect ranking
higher_better_columns = effect_visual_columns
lower_better_columns = c(fdr_columns, fnr_columns)

plot_df = plot_df %>%
  group_by(compared_family) %>%
  mutate(
    across(
      all_of(higher_better_columns),
      ~ rank(-.x, ties.method = "average", na.last = "keep"),
      .names = "rank__{.col}"
    ),
    across(
      all_of(lower_better_columns),
      ~ rank(.x, ties.method = "average", na.last = "keep"),
      .names = "rank__{.col}"
    )
  ) %>%
  ungroup()

rank_columns = grep("^rank__", names(plot_df), value = TRUE)
plot_df$avg_rank = rowMeans(
  plot_df[, rank_columns, drop = FALSE],
  na.rm = TRUE
)
plot_df$avg_rank[is.nan(plot_df$avg_rank)] = NA_real_

plot_df = plot_df[order(
  match(plot_df$compared_family, family_include),
  plot_df$avg_rank,
  plot_df$compared_method,
  na.last = TRUE
), ]
rownames(plot_df) = NULL
plot_df$display_order = seq_len(nrow(plot_df))


### funky heatmap data ----

funky_data = data.frame(
  id = plot_df$compared_result,
  method = plot_df$compared_method,
  plot_df[, unique(c(
    mean_call_columns,
    cell_type_columns,
    effect_visual_columns,
    deg_count_color_columns,
    deg_count_label_columns
  )), drop = FALSE],
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Raw metrics remain inspectable alongside the transformed visual encodings
# FDR and FNR are passed directly to the plotting package, preserving NA


### funky heatmap annotations ----

deg_count_layer_columns = as.vector(rbind(
  deg_count_color_columns,
  deg_count_label_columns
))
deg_count_layer_names = as.vector(rbind(
  unname(cell_type_labels[cell_type_include]),
  rep("", length(cell_type_include))
))
deg_count_layer_geoms = rep(
  c("rect", "text"),
  length(cell_type_include)
)
deg_count_layer_palettes = rep(
  c("deg_count", NA_character_),
  length(cell_type_include)
)
deg_count_layer_options = unlist(lapply(
  seq_along(cell_type_include),
  function(i) {
    list(
      list(width = 1.3, legend = FALSE),
      list(
        width = 1.3,
        overlay = TRUE,
        hjust = 0.5,
        size = 2.2,
        legend = FALSE
      )
    )
  }
), recursive = FALSE)

column_info = data.frame(
  id = c(
    "method",
    mean_call_columns,
    effect_spearman_columns,
    fdr_columns,
    fnr_columns,
    deg_count_layer_columns
  ),
  id_color = c(
    rep(NA_character_, length(c(
      "method",
      mean_call_columns
    ))),
    effect_visual_columns,
    rep(NA_character_, length(c(
      fdr_columns,
      fnr_columns,
      deg_count_layer_columns
    )))
  ),
  id_size = c(
    rep(NA_character_, length(c(
      "method",
      mean_call_columns
    ))),
    effect_visual_columns,
    fdr_columns,
    fnr_columns,
    rep(NA_character_, length(deg_count_layer_columns))
  ),
  group = c(
    "",
    rep("call_mean", length(mean_call_columns)),
    rep("effect_cell_type", length(effect_spearman_columns)),
    rep("fdr_cell_type", length(fdr_columns)),
    rep("fnr_cell_type", length(fnr_columns)),
    rep("deg_count_cell_type", length(deg_count_layer_columns))
  ),
  name = c(
    "",
    "Precision",
    "Recall",
    unname(cell_type_labels[cell_type_include]),
    unname(cell_type_labels[cell_type_include]),
    unname(cell_type_labels[cell_type_include]),
    deg_count_layer_names
  ),
  geom = c(
    "text",
    rep("bar", length(mean_call_columns)),
    rep("funkyrect", length(effect_spearman_columns)),
    rep("circle", length(fdr_columns)),
    rep("circle", length(fnr_columns)),
    deg_count_layer_geoms
  ),
  palette = c(
    NA_character_,
    rep("higher_metric", length(mean_call_columns)),
    rep("effect_spearman", length(effect_spearman_columns)),
    rep("lower_metric", length(fdr_columns)),
    rep("lower_metric", length(fnr_columns)),
    deg_count_layer_palettes
  ),
  stringsAsFactors = FALSE
)

column_info$options = c(
  list(list(
    hjust = 0,
    width = 6,
    legend = FALSE
  )),
  rep(
    list(list(
      width = 2.2,
      legend = FALSE,
      draw_outline = TRUE
    )),
    length(mean_call_columns)
  ),
  rep(
    list(list(
      width = 1.1,
      legend = FALSE
    )),
    length(effect_spearman_columns)
  ),
  rep(
    list(list(
      width = 1.1,
      legend = FALSE
    )),
    length(fdr_columns)
  ),
  rep(
    list(list(
      width = 1.1,
      legend = FALSE
    )),
    length(fnr_columns)
  ),
  deg_count_layer_options
)

column_groups = data.frame(
  group = c(
    "call_mean",
    "effect_cell_type",
    "fdr_cell_type",
    "fnr_cell_type",
    "deg_count_cell_type"
  ),
  level1 = c(
    "PBMC average",
    "Per cell type",
    "Per cell type",
    "Per cell type",
    "Per cell type"
  ),
  level2 = c(
    "DE-call agreement",
    "Effect Spearman",
    "FDR",
    "FNR",
    "Upregulated DEGs in truth universe"
  ),
  palette = rep(NA_character_, 5),
  stringsAsFactors = FALSE
)

row_info = data.frame(
  id = funky_data$id,
  group = as.character(plot_df$compared_family),
  stringsAsFactors = FALSE
)

row_groups = data.frame(
  group = family_include,
  level1 = family_include,
  stringsAsFactors = FALSE
)

palettes = list(
  higher_metric = colorRampPalette(
    higher_better_colors
  )(11),
  effect_spearman = colorRampPalette(
    higher_better_colors
  )(9),
  lower_metric = colorRampPalette(
    lower_better_colors
  )(11),
  deg_count = colorRampPalette(
    deg_count_colors
  )(11)
)

legends = list(
  list(
    palette = "higher_metric",
    geom = "funkyrect",
    title = "Average precision / recall",
    labels = c(
      "0", "", "", "", "", "0.5", "", "", "", "", "1"
    ),
    size = seq(0, 1, length.out = 11),
    color = palettes$higher_metric
  ),
  list(
    palette = "effect_spearman",
    geom = "funkyrect",
    title = "Effect Spearman",
    labels = c(
      "<=0", "", "0.2", "", "0.4", "", "0.6", "", "0.8"
    ),
    size = seq(0, 1, length.out = 9),
    color = palettes$effect_spearman
  ),
  list(
    palette = "lower_metric",
    geom = "circle",
    title = "FDR / FNR",
    labels = c(
      "0", "", "", "", "", "0.5", "", "", "", "", "1"
    ),
    size = seq(0, 1, length.out = 11),
    color = palettes$lower_metric
  ),
  list(
    palette = "deg_count",
    geom = "rect",
    title = "Upregulated DEGs (sqrt color scale)",
    labels = deg_count_legend_labels,
    size = rep(1, 11),
    color = palettes$deg_count
  )
)

### funky heatmap ----

p = funky_heatmap(
  data = funky_data,
  column_info = column_info,
  row_info = row_info,
  column_groups = column_groups,
  row_groups = row_groups,
  palettes = palettes,
  legends = legends,
  position_args = position_arguments(
    row_height = 0.8,
    row_space = 0.08,
    row_bigspace = 0.9,
    col_width = 1,
    col_space = 0.08,
    col_bigspace = 0.5,
    col_annot_offset = 2.5,
    col_annot_angle = 30,
    expand_xmax = 4
  ),
  scale_column = FALSE,
  add_abc = FALSE
)

p = p + patchwork::plot_annotation(
  title = paste0(
    dataset_include,
    " upregulated-DE agreement with truth; ordered by family-wise average rank"
  ),
  caption = "Undefined metrics are retained as missing values"
)

p


## export figure ----

if (export_figure) {
  ggsave(
    filename = file.path(
      output_dir,
      output_filename
    ),
    plot = p,
    width = figure_width,
    height = figure_height,
    units = "in",
    limitsize = FALSE
  )
}


## export source data ----

source_data = plot_df %>%
  select(
    compared_family,
    compared_method,
    compared_result,
    all_of(mean_call_columns),
    all_of(source_cell_type_columns)
  )

source_data_dir = file.path(repo_root, "visualization", "Source_data")

write.table(
  source_data,
  file = file.path(source_data_dir, "fig6b_source_data.txt"),
  sep = "\t",
  quote = F,
  row.names = FALSE,
  na = "NA"
)

