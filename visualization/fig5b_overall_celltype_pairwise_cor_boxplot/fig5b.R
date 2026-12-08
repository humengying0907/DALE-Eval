# Overall cell-type pairwise Pearson-correlation distributions for PBMC_1k1k (config01)

# each measurement is one gene's Pearson correlation between two cell types across shared testing samples (six cell-type pairs in total)
# filtered to common gene-cell-type-pair for comparaibitly between methods
# BLUE, EPICunmix, scTAPE, and TCA can have limited gene coverage or undefined correlations from constant expression, so they do not define the shared set
# the shared gene set for each cell-type pair was selected among these sources: Truth, bMIND, ENIGMAL2, ENIGMAtrace, InstaPrism, and Unico
# this gives 104,491 observations from 17,881 genes and six pairs for each of these six sources
# BLUE, EPICunmix, scTAPE, and TCA are then aligned to this set; missing and undefined correlations are excluded from their boxplots
# BLUE: n = 11,499
# EPICunmix: n = 99,930
# scTAPE: n = 86,794
# TCA: n = 66,020
# source_summary and gene_coverage report counts and coverage for the selected settings

library(dplyr)
library(ggplot2)
library(grid)


## settings ----

dataset_include = "PBMC_1k1k"
config_include = "config01"

# NULL includes every evaluated method available for the selected config
method_include = NULL

# These plotted sources define the shared finite (gene, cell-type pair) set.
# Other sources are aligned to it without restricting its size further.
matching_sources = c(
  "Truth",
  "bMIND",
  "ENIGMAL2",
  "ENIGMAtrace",
  "InstaPrism",
  "Unico"
)

# Select "boxplot" or "violin" for the full pairwise-correlation distribution
distribution_geom = "boxplot"
distribution_geom = match.arg(distribution_geom, c("boxplot", "violin"))
show_boxplot_outliers = F

# Overlay one point per focal cell type. Each point is the median of all finite
# gene-by-partner-cell-type correlations involving that focal cell type
show_cell_type_median_points = F
cell_type_median_jitter_width = 0.14
cell_type_median_point_size = 2.1
jitter_seed = 2025

violin_width = 0.82
violin_scale = "width"

# source_type_palette = c(
#  "Truth" = "#f4a261",
#  "CTSE method" = "#afd2ee"
# )

source_type_palette = c(
  "Truth" = "#afd2ee",
  "CTSE method" = "#f1f2f2"
)

figure_width = 10
figure_height = 4.5

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig5b_overall_celltype_pairwise_cor_boxplot"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

output_filename = paste0(
  "fig5b_overall_celltype_pairwise_cor_",
  distribution_geom,
  ".pdf"
)


## paths and inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

source_repository_module("config_helpers.R", repo_root = repo_root)
source_repository_module("celltype_pairwise_cor_helpers.R", repo_root = repo_root)

config_row = read_deconv_config(config_include, repo_root = repo_root)
eval_config = read_pairwise_eval_config(
  config_include,
  repo_root = repo_root
)
expected_truth_type = eval_config$expected_truth_type[[1]]

performance_slug = paste0(
  config_slug(config_row),
  "__truth-",
  expected_truth_type
)

method_pairwise_dir = file.path(
  repo_root,
  "Benchmarking_obj",
  dataset_include,
  "deconv_performance",
  performance_slug,
  "celltype_pairwise_pearson_cor"
)

truth_pairwise_path = file.path(
  repo_root,
  "Benchmarking_obj",
  dataset_include,
  "deconv_performance",
  paste0("truth_", expected_truth_type),
  "celltype_pairwise_pearson_cor",
  "Z_truth.txt"
)

indep_ref_dir = resolve_indep_ref_dir(
  dataset_include,
  repo_root = repo_root
)
indep_ref_signature_path = file.path(indep_ref_dir, "rowMeans_sig.csv")

truth_cor = read_pairwise_ctse_matrix(
  truth_pairwise_path,
  label = paste0("truth ", expected_truth_type, " pairwise correlation")
)

indep_ref_signature = read.csv(
  indep_ref_signature_path,
  row.names = 1,
  check.names = FALSE
)
indep_ref_genes = rownames(indep_ref_signature)

# Preserve the truth/independent-reference gene universe before shared-set matching.
gene_universe = intersect(rownames(truth_cor), indep_ref_genes)

method_paths = list.files(
  method_pairwise_dir,
  pattern = "\\.txt$",
  full.names = TRUE
)
names(method_paths) = sub("\\.txt$", "", basename(method_paths))
if (length(method_paths) == 0) {
  stop("No evaluated method pairwise-correlation files found: ", method_pairwise_dir)
}


if (!is.null(method_include)) {
  missing_methods = setdiff(method_include, names(method_paths))
  if (length(missing_methods) > 0) {
    stop(
      "Selected methods do not have pairwise-correlation results: ",
      paste(missing_methods, collapse = ", ")
    )
  }
  method_paths = method_paths[method_include]
}

method_matrices = lapply(
  method_paths,
  read_pairwise_ctse_matrix,
  label = "method pairwise correlation"
)

cor_matrices = c(list("Truth" = truth_cor), method_matrices)
source_types = setNames(
  c("Truth", rep("CTSE method", length(method_matrices))),
  names(cor_matrices)
)


## available correlations before shared-set matching ----

prepare_source = function(source_name) {
  cor_matrix = cor_matrices[[source_name]]
  gene_keep = intersect(gene_universe, rownames(cor_matrix))
  pair_keep = intersect(colnames(truth_cor), colnames(cor_matrix))
  cor_keep = cor_matrix[gene_keep, pair_keep, drop = FALSE]
  
  pair_info = parse_celltype_pair_names(pair_keep)
  
  source_df = data.frame(
    gene = rep(rownames(cor_keep), times = ncol(cor_keep)),
    pair = rep(colnames(cor_keep), each = nrow(cor_keep)),
    pearson_r = as.vector(cor_keep),
    stringsAsFactors = FALSE
  ) %>%
    left_join(pair_info, by = "pair") %>%
    mutate(
      source = source_name,
      source_type = source_types[[source_name]]
    )
  
  coverage_df = data.frame(
    source = source_name,
    source_type = source_types[[source_name]],
    n_genes_in_matrix = nrow(cor_matrix),
    n_truth_indep_ref_genes = length(gene_universe),
    n_genes_available = length(gene_keep),
    n_truth_pairs = ncol(truth_cor),
    n_pairs_available = length(pair_keep),
    n_possible_values = length(cor_keep),
    n_available_finite_values = sum(is.finite(cor_keep)),
    stringsAsFactors = FALSE
  )
  
  list(plot_df = source_df, coverage = coverage_df)
}

source_data = lapply(names(cor_matrices), prepare_source)
names(source_data) = names(cor_matrices)

available_df = bind_rows(lapply(source_data, `[[`, "plot_df"))
gene_coverage = bind_rows(lapply(source_data, `[[`, "coverage"))


## shared gene/pair observations defined by the selected matching sources ----

if (!("Truth" %in% matching_sources) ||
    !all(matching_sources %in% names(cor_matrices))) {
  stop("matching_sources must include Truth and contain only plotted sources")
}

common_keys = available_df %>%
  filter(source %in% matching_sources, is.finite(pearson_r)) %>%
  distinct(gene, pair, source) %>%
  count(gene, pair) %>%
  filter(n == length(unique(matching_sources))) %>%
  select(gene, pair)

if (nrow(common_keys) == 0) {
  stop("No finite gene/pair observations are shared by matching_sources")
}

# Give every source every shared key before joining its available correlations.
# in_matrix distinguishes absent gene/pair entries from reported undefined values.
plot_df = tidyr::expand_grid(
  source = names(cor_matrices),
  observation_id = seq_len(nrow(common_keys))
) %>%
  transmute(
    source,
    source_type = unname(source_types[source]),
    gene = common_keys$gene[observation_id],
    pair = common_keys$pair[observation_id]
  ) %>%
  left_join(
    available_df %>%
      transmute(gene, pair, source, pearson_r, in_matrix = TRUE),
    by = c("gene", "pair", "source")
  ) %>%
  left_join(
    parse_celltype_pair_names(unique(common_keys$pair)),
    by = "pair"
  ) %>%
  mutate(
    in_matrix = coalesce(in_matrix, FALSE),
    pearson_r = ifelse(is.finite(pearson_r), pearson_r, NA_real_)
  )


## one median point per focal cell type ----

cell_type_value_df = bind_rows(
  plot_df %>%
    transmute(
      source,
      source_type,
      gene,
      pair,
      focal_cell_type = cell_type_a,
      partner_cell_type = cell_type_b,
      pearson_r
    ),
  plot_df %>%
    transmute(
      source,
      source_type,
      gene,
      pair,
      focal_cell_type = cell_type_b,
      partner_cell_type = cell_type_a,
      pearson_r
    )
) %>%
  filter(is.finite(pearson_r))

cell_type_median_df = cell_type_value_df %>%
  group_by(source, source_type, focal_cell_type) %>%
  summarise(
    median_r = median(pearson_r),
    n_values = n(),
    n_genes = n_distinct(gene),
    n_partner_cell_types = n_distinct(partner_cell_type),
    .groups = "drop"
  )


## source order ----

source_summary = plot_df %>%
  group_by(source, source_type) %>%
  summarise(
    median_r = median(pearson_r, na.rm = TRUE),
    mean_r = mean(pearson_r, na.rm = TRUE),
    n_values = sum(is.finite(pearson_r)),
    n_candidate_values = n(),
    n_absent_values = sum(!in_matrix),
    n_undefined_values = sum(in_matrix & is.na(pearson_r)),
    coverage_fraction = n_values / n_candidate_values,
    .groups = "drop"
  )

method_order = source_summary %>%
  filter(source_type == "CTSE method") %>%
  arrange(median_r, source) %>%
  pull(source)

source_levels = c("Truth", method_order)
cell_type_levels = unique(c(
  parse_celltype_pair_names(colnames(truth_cor))$cell_type_a,
  parse_celltype_pair_names(colnames(truth_cor))$cell_type_b
))

plot_df = plot_df %>%
  mutate(source = factor(source, levels = source_levels))

gene_coverage = gene_coverage %>%
  left_join(
    source_summary %>%
      select(
        source,
        source_type,
        n_shared_candidate_values = n_candidate_values,
        n_shared_finite_values = n_values,
        n_shared_absent_values = n_absent_values,
        n_shared_undefined_values = n_undefined_values,
        shared_coverage_fraction = coverage_fraction
      ),
    by = c("source", "source_type")
  ) %>%
  mutate(source = factor(source, levels = source_levels)) %>%
  arrange(source)

available_df = available_df %>%
  mutate(source = factor(source, levels = source_levels))

cell_type_median_df = cell_type_median_df %>%
  mutate(
    source = factor(source, levels = source_levels),
    focal_cell_type = factor(focal_cell_type, levels = cell_type_levels)
  ) %>%
  arrange(source, focal_cell_type)

source_summary = source_summary %>%
  mutate(source = factor(source, levels = source_levels)) %>%
  arrange(source)


## plot ----

distribution_layer = switch(
  distribution_geom,
  boxplot = geom_boxplot(
    width = 0.68,
    outlier.shape = if (show_boxplot_outliers) 19 else NA,
    outlier.size = 0.7,
    linewidth = 0.4,
    color = "gray25",
    na.rm = TRUE
  ),
  violin = geom_violin(
    width = violin_width,
    scale = violin_scale,
    trim = TRUE,
    linewidth = 0.6,
    color = "gray25",
    na.rm = TRUE
  )
)

p = ggplot(
  plot_df,
  aes(x = source, y = pearson_r, fill = source_type)
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.45,
    linetype = "dashed",
    color = "gray55"
  ) +
  distribution_layer +
  scale_x_discrete(drop = FALSE) +
  scale_fill_manual(
    values = source_type_palette,
    breaks = names(source_type_palette),
    drop = FALSE,
    guide = "none"
  ) +
  coord_cartesian(ylim = c(-1, 1)) +
  labs(
    x = NULL,
    y = "Cell-type pairwise Pearson correlation",
    color = "Focal cell type"
  )

if (show_cell_type_median_points) {
  set.seed(jitter_seed)
  p = p +
    geom_jitter(
      data = cell_type_median_df,
      aes(x = source, y = median_r, color = focal_cell_type),
      inherit.aes = FALSE,
      width = cell_type_median_jitter_width,
      height = 0,
      size = cell_type_median_point_size,
      alpha = 0.95
    )
}

p = p +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = element_text(size = 9),
    axis.title.y = element_text(size = 11),
    legend.position = if (show_cell_type_median_points) "bottom" else "none",
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 10),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  )

rm(
  config_row, eval_config, performance_slug,
  method_pairwise_dir, truth_pairwise_path, indep_ref_dir,
  indep_ref_signature_path, indep_ref_signature, indep_ref_genes,
  method_paths, method_matrices, cor_matrices, source_types, source_data,
  cell_type_value_df, method_order, source_levels, cell_type_levels
)


## export figure ----

p_out=gridExtra::grid.arrange(grobs = lapply(
  list(p),
  egg::set_panel_size,
  width = unit(5, "cm"),
  height = unit(3.5, "cm")),nrow = 1
)


ggsave(
  file.path(
    output_dir,
    output_filename
  ),
  plot = p_out,
  width = figure_width,
  height = figure_height
)


## export source data ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")

# Fig5b: one row per shared gene/pair key, with NA retained for other methods.
plot_df_wide = plot_df %>%
  select(gene, pair, source, pearson_r) %>%
  tidyr::pivot_wider(
    names_from = source,
    values_from = pearson_r
  )

write.table(
  plot_df_wide,
  file = file.path(source_data_dir, "fig5bc_source_data.txt"),
  sep = "\t",
  quote = F,
  na = "NA",
  row.names = FALSE
)

