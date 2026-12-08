# Expression-specificity score distributions across top n marker-gene groups (config01)

# each boxplot observation represents one dataset-gene expression-specificity score, pooled across datasets
# scores follow fig5f: truth-weighted agreement in mean-expression ordering across matched cell types, ranging from -1 to 1
# top n genes are ranked by indep ref derived limma coefficients after restriction to bulk genes, then combined across matched cell types and deduplicated within each dataset
# for comparability, top n groups retain genes with finite scores in all methods except BLUE and CIBERSORTx
# BLUE and CIBERSORTx use their available finite scores within these same shared gene sets
# all_genes uses each method's own finite scores across all truth genes, including genes outside the independent reference
# finite zero and negative scores are included; missing and undefined scores are excluded
# boxplots pool gene-level scores directly, so datasets with more contributing genes provide more observations
# methods are ordered by decreasing all_genes mean score, first averaging within each dataset, then datasets equally
# seven datasets contribute, except CIBERSORTx with six due to missing PBMC_1k1k results
# source data are reused from visualization/Source_data/fig5f_figS6_source_data.txt

# top n groups, in order: top_10 / top_30 / top_100 / top_300 / top_1000 / top_3000
# InstaPrism/EPICunmix/ENIGMAtrace/ENIGMAL2/Unico/TCA/bMIND/scTAPE: 419 / 1,247 / 3,990 / 11,118 / 32,120 / 76,774
# CIBERSORTx: 389 / 1,155 / 3,648 / 10,066 / 28,740 / 67,412
# BLUE: 416 / 1,232 / 3,845 / 9,929 / 18,854 / 23,053

# all_genes:
# InstaPrism: 112,745
# EPICunmix: 107,726
# ENIGMAtrace/ENIGMAL2: 112,767
# Unico/TCA: 140,138
# bMIND: 111,505
# CIBERSORTx: 120,801
# BLUE: 24,962
# scTAPE: 111,848

library(dplyr)
library(ggplot2)


## settings ----

config_include = "config01"

dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_1k1k",
  "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023"
)

top_n_values = c(
  10L,
  30L,
  100L,
  300L,
  1000L,
  3000L
)
top_n_group_include = c(
  paste0("top_", top_n_values),
  "all_genes"
)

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
  "scTAPE"
)

matching_methods = setdiff(method_include, c("BLUE", "CIBERSORTx"))

# Match the original method-colored borders and white box fill.
method_palette = c(
  "InstaPrism" = "#F8766D",
  "EPICunmix" = "#f4a52e",
  "Unico" = "#9bba43",
  "ENIGMAtrace" = "#d2a5c2",
  "TCA" = "#00be67",
  "bMIND" = "#ff62bc",
  "ENIGMAL2" = "#3c6f87",
  "CIBERSORTx" = "#efbae6",
  "BLUE" = "#1E88E5",
  "scTAPE" = "#6A3D9A"
)


# output_dir = "/Users/humengying0907/Desktop/Visualization/FigureS6_expression_specificity_by_top_n"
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

source_data_path = file.path(
  repo_root,
  "visualization",
  "Source_data",
  "fig5f_figS6_source_data.txt"
)
ordering_score_source = read_repository_table(source_data_path)

missing_datasets = setdiff(
  dataset_include,
  unique(ordering_score_source$dataset)
)
if (length(missing_datasets) > 0L) {
  stop(
    "Shared source data are missing datasets: ",
    paste(missing_datasets, collapse = ", ")
  )
}

source_repository_module("config_helpers.R", repo_root = repo_root)
source_repository_module("performance_summary_helpers.R", repo_root = repo_root)

config_row = read_deconv_config(
  config_include,
  repo_root = repo_root
)

eval_configs = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "eval_configs.txt"))
eval_config = eval_configs[
  eval_configs$config_id == config_include,
  ,
  drop = FALSE
]
if (nrow(eval_config) != 1L) {
  stop("Expected exactly one evaluation config for ", config_include)
}
expected_truth_type = eval_config$expected_truth_type[[1]]

cell_type_mapping_all = read_repository_table(
  file.path(
    repo_root,
    "Indep_scReference",
    "cell_type_mapping.txt"
  )
)


## top-N gene groups and score distributions ----

cell_type_gene_groups = setNames(
  vector("list", length(dataset_include)),
  dataset_include
)
top_gene_groups = cell_type_gene_groups

pooled_score_values = setNames(
  lapply(top_n_group_include, function(group_name) {
    setNames(vector("list", length(method_include)), method_include)
  }),
  top_n_group_include
)

dataset_group_rows = vector(
  "list",
  length(dataset_include) *
    length(top_n_group_include) *
    length(method_include)
)
dataset_group_index = 0L

for (dataset_name in dataset_include) {
  dataset_source = ordering_score_source[
    ordering_score_source$dataset == dataset_name,
    ,
    drop = FALSE
  ]
  score_matrix = as.matrix(dataset_source[, method_include, drop = FALSE])
  rownames(score_matrix) = dataset_source$gene
  suppressWarnings(storage.mode(score_matrix) <- "double")

  shared_finite_genes = rownames(score_matrix)[
    rowSums(is.finite(score_matrix[, matching_methods, drop = FALSE])) ==
      length(matching_methods)
  ]

  truth_sample_mean_path = file.path(
    repo_root,
    "Benchmarking_obj",
    dataset_name,
    "deconv_performance",
    paste0("truth_", expected_truth_type),
    "sample_mean",
    "Z_truth.txt"
  )
  truth_sample_mean_header = read_repository_table(truth_sample_mean_path, row.names = 1, nrows = 1)
  truth_cell_types = colnames(truth_sample_mean_header)

  indep_ref_dir = resolve_indep_ref_dir(
    dataset_name,
    repo_root = repo_root
  )
  indep_ref_name = basename(indep_ref_dir)
  limma_stats = read_limma_top_genes_csv(indep_ref_dir)

  dataset_mapping = cell_type_mapping_all[
    cell_type_mapping_all$dataset == dataset_name &
      cell_type_mapping_all$indep_ref == indep_ref_name,
    ,
    drop = FALSE
  ]
  mapped_cell_types = unique(dataset_mapping$target_cell_type[
    dataset_mapping$indep_ref_cell_type %in% colnames(limma_stats)
  ])
  matched_cell_types = intersect(
    truth_cell_types,
    mapped_cell_types
  )

  if (length(matched_cell_types) < 2L) {
    stop(dataset_name, " has fewer than two matched cell types")
  }

  cell_type_gene_groups[[dataset_name]] =
    build_top_gene_groups_by_cell_type(
      dataset = dataset_name,
      config_row = config_row,
      cell_types_raw = matched_cell_types,
      top_n_values = top_n_values,
      repo_root = repo_root
    )

  dataset_gene_groups = setNames(
    lapply(paste0("top_", top_n_values), function(group_name) {
      group_genes = unique(unlist(
        lapply(
          cell_type_gene_groups[[dataset_name]],
          function(cell_type_groups) cell_type_groups[[group_name]]
        ),
        use.names = FALSE
      ))
      # Select markers first, then match finite scores; do not refill the group.
      intersect(
        intersect(group_genes, rownames(score_matrix)),
        shared_finite_genes
      )
    }),
    paste0("top_", top_n_values)
  )
  dataset_gene_groups[["all_genes"]] = rownames(score_matrix)
  top_gene_groups[[dataset_name]] = dataset_gene_groups

  for (group_name in top_n_group_include) {
    group_genes = dataset_gene_groups[[group_name]]

    for (method_name in method_include) {
      dataset_group_index = dataset_group_index + 1L

      scores = score_matrix[group_genes, method_name]
      finite_scores = scores[is.finite(scores)]

      pooled_score_values[[group_name]][[method_name]] = c(
        pooled_score_values[[group_name]][[method_name]],
        finite_scores
      )

      dataset_group_rows[[dataset_group_index]] = data.frame(
        dataset = dataset_name,
        group = group_name,
        method = method_name,
        dataset_mean_score = if (length(finite_scores) > 0L) {
          mean(finite_scores)
        } else {
          NA_real_
        },
        n_group_genes = length(group_genes),
        n_genes_with_score = length(finite_scores),
        stringsAsFactors = FALSE
      )
    }
  }
}

dataset_group_score = bind_rows(dataset_group_rows)


## dataset-balanced method order ----

method_ranking_summary = dataset_group_score %>%
  filter(group == "all_genes") %>%
  group_by(method) %>%
  summarise(
    dataset_balanced_score = if (any(is.finite(dataset_mean_score))) {
      mean(dataset_mean_score, na.rm = TRUE)
    } else {
      NA_real_
    },
    n_datasets_with_score = sum(is.finite(dataset_mean_score)),
    .groups = "drop"
  )

method_ranking = data.frame(
  method = method_include,
  stringsAsFactors = FALSE
) %>%
  left_join(method_ranking_summary, by = "method") %>%
  arrange(
    !is.finite(dataset_balanced_score),
    desc(dataset_balanced_score),
    method
  )

method_order = method_ranking$method


## pooled boxplot summaries ----

calculate_boxplot_stats = function(values) {
  values = values[is.finite(values)]

  if (length(values) == 0L) {
    return(data.frame(
      ymin = NA_real_,
      lower = NA_real_,
      middle = NA_real_,
      upper = NA_real_,
      ymax = NA_real_,
      n_scores = 0L
    ))
  }

  hinges = unname(stats::quantile(
    values,
    probs = c(0.25, 0.5, 0.75),
    type = 7
  ))
  interquartile_range = hinges[[3]] - hinges[[1]]
  lower_limit = hinges[[1]] - 1.5 * interquartile_range
  upper_limit = hinges[[3]] + 1.5 * interquartile_range
  values_within_whiskers = values[
    values >= lower_limit & values <= upper_limit
  ]

  data.frame(
    ymin = min(values_within_whiskers),
    lower = hinges[[1]],
    middle = hinges[[2]],
    upper = hinges[[3]],
    ymax = max(values_within_whiskers),
    n_scores = length(values)
  )
}

boxplot_rows = lapply(top_n_group_include, function(group_name) {
  bind_rows(lapply(method_include, function(method_name) {
    calculate_boxplot_stats(
      pooled_score_values[[group_name]][[method_name]]
    ) %>%
      mutate(
        group = group_name,
        method = method_name,
        .before = 1
      )
  }))
})

plot_df = bind_rows(boxplot_rows) %>%
  mutate(
    group = factor(group, levels = top_n_group_include),
    method = factor(method, levels = method_order)
  ) %>%
  arrange(group, method)

observation_counts = plot_df %>%
  select(method, group, n_scores) %>%
  arrange(method, group) %>%
  tidyr::pivot_wider(
    names_from = group,
    values_from = n_scores
  )

# View(observation_counts)
# Number of observations per boxplot with the current inputs and settings.
# Source       Top_10  Top_30  Top_100  Top_300  Top_1000  Top_3000  All_genes
# BLUE            416   1,232    3,845    9,929    18,854    23,053     24,962
# InstaPrism      419   1,247    3,990   11,118    32,120    76,774    112,745
# ENIGMAL2        419   1,247    3,990   11,118    32,120    76,774    112,767
# bMIND           419   1,247    3,990   11,118    32,120    76,774    111,505
# EPICunmix       419   1,247    3,990   11,118    32,120    76,774    107,726
# ENIGMAtrace     419   1,247    3,990   11,118    32,120    76,774    112,767
# CIBERSORTx      389   1,155    3,648   10,066    28,740    67,412    120,801   # missing PBMC_1k1k results
# Unico           419   1,247    3,990   11,118    32,120    76,774    140,138
# TCA             419   1,247    3,990   11,118    32,120    76,774    140,138
# scTAPE          419   1,247    3,990   11,118    32,120    76,774    111,848

top_n_labels = setNames(
  ifelse(
    top_n_group_include == "all_genes",
    "All genes",
    paste("Top", sub("^top_", "", top_n_group_include))
  ),
  top_n_group_include
)

## plot ----

p = ggplot(plot_df, aes(x = method, color = method)) +
  geom_boxplot(
    aes(
      ymin = ymin,
      lower = lower,
      middle = middle,
      upper = upper,
      ymax = ymax
    ),
    stat = "identity",
    width = 0.72,
    linewidth = 0.65,
    fill = "white",
    na.rm = TRUE
  ) +
  facet_wrap(
    ~ group,
    nrow = 1,
    labeller = labeller(group = top_n_labels),
    drop = FALSE
  ) +
  scale_x_discrete(drop = FALSE) +
  scale_color_manual(
    values = method_palette,
    breaks = method_order,
    drop = FALSE,
    guide = "none"
  ) +
  coord_cartesian(ylim = c(-1, 1)) +
  labs(
    x = "",
    y = "Expression specificity score"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = element_text(size = 12),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 12),
    strip.text = element_text(size = 12),
    strip.background = element_rect(fill = "white"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  )

rm(
  dataset_group_rows, dataset_group_index, method_ranking_summary,
  boxplot_rows, dataset_gene_groups, group_genes,
  dataset_source, score_matrix, scores, finite_scores, limma_stats
)

p_out = gridExtra::grid.arrange(
  grobs = lapply(
    list(p),
    egg::set_panel_size,
    width = unit(4.5, "cm"),
    height = unit(3.75, "cm")
  ),ncol = 1
)


## export figure ----

# Gene-level source data are exported by fig5f.R as fig5f_figS6_source_data.txt.
if (export_figure) {
  ggsave(
    file.path(output_dir, "FigureS6_expression_specificity_by_top_n.pdf"),
    plot = p_out,
    width = 15,
    height = 6
  )
}
