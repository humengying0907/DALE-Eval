# Gene-level CTSE Spearman correlation versus gene specificity

# scatter plot shown for the selected dataset and cell type: Oli in ROSMAP_AD430_Mathys2023
# x: indep ref derived gene specificity for a cell type, measured by the limma coefficient from a one-versus-rest DE comparison 
# y: gene-level Spearman correlation with truth CTSE across eligible samples
# R^2: proportion of variance in gene-level correlations explained by a linear relationship with gene specificity, equal to the squared Pearson correlation
# all panels use the same 14,066 genes with finite specificity and finite correlations across all displayed methods and both bulk baselines
# note: figS2 uses each method or baseline's own gene set for R^2 calculation, so R^2 values can differ for the same dataset, cell type, and method

library(dplyr)
library(ggplot2)
library(ggpointdensity)
library(ggpubr)
library(grid)


## settings ----

config_include = "config01"
truth_type_include = "meancpm"

# Select the dataset and cell type
dataset_include = "ROSMAP_AD430_Mathys2023"
cell_type_include = "Oli"

# Select the CTSE methods and add the two bulk baselines below
method_include = c(
  "InstaPrism",
  "EPICunmix",
  "Unico",
  "ENIGMAtrace",
  "TCA",
  "bMIND"
)

baseline_labels = c(
  "bulk baseline",
  "bulk-regressed baseline"
)

method_levels = c(method_include, baseline_labels)

output_dir = "/Users/humengying0907/Desktop/Visualization/fig2c_cor_by_gene_specificity"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
# output_dir = "./"

## paths and inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

deconv_config_path = file.path(
  repo_root,
  "DALE_Eval",
  "configs",
  "deconv_configs.txt"
)

ref_assignment_path = file.path(
  repo_root,
  "DALE_Eval",
  "configs",
  "benchmark_ref_assignment.txt"
)

cell_type_mapping_path = file.path(
  repo_root,
  "Indep_scReference",
  "cell_type_mapping.txt"
)

deconv_configs = read_repository_table(deconv_config_path)

config_row = deconv_configs[
  deconv_configs$config_id == config_include,
  ,
  drop = FALSE
]

normalization_suffix = if (
  tolower(config_row$bulk_normalization) == "cpm"
) {
  ""
} else {
  paste0("__norm-", config_row$bulk_normalization)
}

config_slug = paste0(
  config_include,
  "_bulk-", config_row$bulk_input,
  "__frac-", config_row$frac_input,
  "__ref-", config_row$refType,
  normalization_suffix,
  "__truth-", truth_type_include
)

method_cor_dir = file.path(
  repo_root,
  "Benchmarking_obj",
  dataset_include,
  "deconv_performance",
  config_slug,
  "spearman_cor"
)

bulk_baseline_dir = file.path(
  repo_root,
  "Benchmarking_obj",
  dataset_include,
  "deconv_performance",
  "bulk_baseline",
  "spearman_cor"
)

baseline_id = paste0(
  "bulk-",
  config_row$bulk_input,
  normalization_suffix
)

bulk_baseline_path = file.path(
  bulk_baseline_dir,
  paste0(
    "truth-", truth_type_include,
    "__", baseline_id,
    ".txt"
  )
)

bulk_regressed_baseline_path = file.path(
  bulk_baseline_dir,
  paste0(
    "truth-", truth_type_include,
    "__", baseline_id,
    "__regress-", config_row$frac_input,
    "_", config_include,
    ".txt"
  )
)


## independent-reference gene-specificity statistics ----

ref_assignment = read_repository_table(ref_assignment_path)

indep_ref = ref_assignment$indep_ref[
  ref_assignment$dataset == dataset_include
]

cell_type_mapping = read_repository_table(cell_type_mapping_path)

cell_type_mapping = cell_type_mapping[
  cell_type_mapping$dataset == dataset_include &
    cell_type_mapping$indep_ref == indep_ref,
  ,
  drop = FALSE
]

limma_cell_type = cell_type_mapping$indep_ref_cell_type[
  cell_type_mapping$target_cell_type == cell_type_include
]

limma_top_genes = read.csv(
  file.path(
    repo_root,
    "Indep_scReference",
    indep_ref,
    "limma_top_genes.csv"
  ),
  row.names = 1,
  check.names = FALSE
)

limma_statistics = limma_top_genes[, limma_cell_type]
names(limma_statistics) = rownames(limma_top_genes)


## gene-level correlations ----

method_cor_list = lapply(method_include, function(method) {
  cor_mat = read_repository_table(file.path(method_cor_dir, paste0(method, ".txt")), row.names = 1)
  
  cor_vec = cor_mat[, cell_type_include]
  names(cor_vec) = rownames(cor_mat)
  cor_vec
})
names(method_cor_list) = method_include

bulk_cor_mat = read_repository_table(bulk_baseline_path, row.names = 1)

bulk_cor = bulk_cor_mat[, cell_type_include]
names(bulk_cor) = rownames(bulk_cor_mat)

bulk_regressed_cor_mat = read_repository_table(bulk_regressed_baseline_path, row.names = 1)

bulk_regressed_cor = bulk_regressed_cor_mat[, cell_type_include]
names(bulk_regressed_cor) = rownames(bulk_regressed_cor_mat)

cor_list = c(
  method_cor_list,
  setNames(
    list(bulk_cor, bulk_regressed_cor),
    baseline_labels
  )
)


## shared gene set and plotting data ----

# Keep one identical, finite gene set across all methods, both baselines,
# and the gene-specificity vector
common_genes = Reduce(
  intersect,
  c(lapply(cor_list, names), list(names(limma_statistics)))
)

finite_gene = is.finite(limma_statistics[common_genes])
for (method in names(cor_list)) {
  finite_gene = finite_gene & is.finite(cor_list[[method]][common_genes])
}
common_genes = common_genes[finite_gene]

plot_df = bind_rows(lapply(names(cor_list), function(method) {
  data.frame(
    gene = common_genes,
    cor = cor_list[[method]][common_genes],
    limma_statistics = limma_statistics[common_genes],
    method = method,
    stringsAsFactors = FALSE
  )
}))

plot_df$method = factor(
  plot_df$method,
  levels = method_levels
)


## plot ----

p = ggplot(
  plot_df,
  aes(x = limma_statistics, y = cor)
) +
  geom_pointdensity(size = 0.5) +
  scale_color_gradientn(
    colors = c("#85cbcc", "#f9e2ae"),
    guide = "colorbar"
  ) +
  stat_cor(
    aes(
      label = after_stat(
        paste0("~'(R'^2*' = ", signif(rr, 2), ")'")
      )
    ),
    method = "pearson",
    parse = TRUE
  ) +
  facet_wrap(
    ~ method,
    nrow = 2,
    ncol = 4
  ) +
  labs(
    x = "Gene specificity",
    y = "Spearman cor"
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 9, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 9),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 9),
    strip.background = element_blank(),
    strip.text.x = element_text(size = 12),
    strip.text.y = element_text(size = 12)
  )

p_out = gridExtra::grid.arrange(
  grobs = lapply(
    list(p),
    egg::set_panel_size,
    width = unit(3.2, "cm"),
    height = unit(2.9, "cm")
  )
)


## export figure ----

ggsave(
  file.path(output_dir, "fig2c.pdf"),
  plot = p_out,
  width = 7.4,
  height = 5.5
)


## export source data ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")

plot_df_wide = plot_df %>%
  tidyr::pivot_wider(
    id_cols = c(gene, limma_statistics),
    names_from = method,
    values_from = cor
  )

write.table(
  plot_df_wide,
  file = file.path(source_data_dir, "fig2c_source_data.txt"),
  sep = "\t",
  quote = F,
  row.names = FALSE
)

