# Gene specificity versus CTSE predictability

# example shown for Oli from ROSMAP_AD430_Mathys2023 in InstaPrism 
# gene specificity showing cell type specificity of a gene to Oli, defined as limma coefficient from indep ref derived one-versus-rest DE comparison 
# genes are divided into 15 equal-width bins across the specificity range
# each bar shows the average finite gene-level Spearman correlation among truth-evaluable genes in that bin
# bins contain unequal numbers of contributing genes: 1–6,430 genes per bin, with 14,914 genes contributing overall
# bin boundaries, contributing gene counts, and averages are recorded in visualization/Source_data/fig8a_bin_summary.txt

library(dplyr)
library(ggplot2)


## editable settings ----

dataset_include = "ROSMAP_AD430_Mathys2023"
cell_type_include = "Oli"
method_include = "InstaPrism"
config_include = "config01"
truth_type_include = "meancpm"

# Equal-width bins retain the spacing of the observed specificity scores.
n_bins = 15
specificity_colors = c("#DCEAF7", "#4F86C6")
# Editable y-axis limits for the exported correlation plot.
cor_axis_limits = c(0, 1)

# Label each correlation bar with its number of contributing genes.
show_gene_counts = FALSE
gene_count_label_size = 3

figure_width = 7
figure_height = 4.5
export_figure = TRUE


## paths and inputs ----

# Run from the repository root or visualization/fig8a_specificity_vs_predictability.
repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig8a_specificity_vs_predictability"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

source_data_dir = file.path(repo_root, "visualization", "Source_data")

source_repository_module("config_helpers.R", repo_root = repo_root)
source_repository_module("performance_summary_helpers.R", repo_root = repo_root)

config_row = read_deconv_config(config_include, repo_root = repo_root)
eval_configs = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "eval_configs.txt"))

if (config_row$refType != "indep" ||
    truth_type_include != eval_configs$expected_truth_type[
      match(config_include, eval_configs$config_id)
    ]) {
  stop("Select an independent-reference config and its expected truth type.")
}

ref_assignment = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "benchmark_ref_assignment.txt"))
indep_ref = ref_assignment$indep_ref[
  match(dataset_include, ref_assignment$dataset)
]
ref_dir = file.path(repo_root, "Indep_scReference", indep_ref)

indep_mapping = read_summary_indep_mapping(
  dataset_include, indep_ref, repo_root = repo_root
)
limma_stats = read_limma_top_genes_csv(ref_dir)
limma_cell_type = resolve_limma_cell_type(
  cell_type_include, "indep", limma_stats, indep_mapping
)

performance_slug = paste0(
  config_slug(config_row), "__truth-", truth_type_include
)
cor_mat = read_summary_numeric_matrix(file.path(
  repo_root, "Benchmarking_obj", dataset_include, "deconv_performance",
  performance_slug, "spearman_cor", paste0(method_include, ".txt")
))
acceptable_mask = read_cor_na_acceptable_mask(
  dataset_include, truth_type_include, repo_root = repo_root
)


## gene-level plotting data ----

# The mask supplies truth-side genes and evaluability for this cell type.
# Define bin boundaries from all finite reference specificity scores first,
# so dropping non-contributing genes does not shift the categories.
plot_df = data.frame(
  gene = rownames(acceptable_mask),
  specificity = limma_stats[
    match(rownames(acceptable_mask), rownames(limma_stats)), limma_cell_type
  ],
  spearman_cor = cor_mat[
    match(rownames(acceptable_mask), rownames(cor_mat)), cell_type_include
  ],
  truth_na_acceptable = acceptable_mask[, cell_type_include] == 1,
  stringsAsFactors = FALSE
) %>%
  filter(is.finite(specificity))

specificity_range = range(plot_df$specificity)
if (n_bins < 1 || n_bins != as.integer(n_bins) ||
    !all(is.finite(specificity_range)) || diff(specificity_range) <= 0) {
  stop("Binning requires a positive integer n_bins and a varying specificity score.")
}

bin_breaks = seq(
  specificity_range[1], specificity_range[2], length.out = n_bins + 1
)
bin_width = diff(bin_breaks)[1]

# Intervals are left-closed/right-open, with the maximum included in the last bin.
plot_df$bin_id = cut(
  plot_df$specificity,
  breaks = bin_breaks,
  include.lowest = TRUE,
  right = FALSE,
  labels = FALSE
)

# Retain only genes that contribute to the mean. Each row now counts once
# toward n_genes_in_bin and the corresponding mean Spearman correlation.
plot_df = plot_df %>%
  filter(
    !coalesce(truth_na_acceptable, FALSE),
    is.finite(spearman_cor)
  ) %>%
  select(gene, specificity, spearman_cor, bin_id) %>%
  arrange(specificity)

bin_summary = data.frame(
  bin_id = seq_len(n_bins),
  bin_lower = head(bin_breaks, -1),
  bin_upper = tail(bin_breaks, -1)
) %>%
  mutate(bin_midpoint = (bin_lower + bin_upper) / 2) %>%
  left_join(
    plot_df %>%
      group_by(bin_id) %>%
      summarise(
        n_genes_in_bin = n(),
        mean_spearman_cor = mean(spearman_cor),
        .groups = "drop"
      ),
    by = "bin_id"
  ) %>%
  mutate(n_genes_in_bin = coalesce(n_genes_in_bin, 0L)) %>%
  mutate(
    dataset = dataset_include,
    method = method_include,
    config_id = config_include,
    truth_type = truth_type_include,
    cell_type = cell_type_include,
    .before = bin_id
  )

# Keep plot_df and bin_summary directly inspectable in the R environment.
rm(cor_mat, acceptable_mask, limma_stats, indep_mapping, ref_assignment, eval_configs)


## plotting ----

p_cor = ggplot(
  bin_summary,
  aes(x = bin_midpoint, y = mean_spearman_cor, fill = bin_midpoint)
) +
  geom_hline(yintercept = 0, color = "grey75", linewidth = 0.3) +
  geom_col(width = bin_width * 0.9, na.rm = TRUE) +
  scale_x_continuous(
    limits = specificity_range,
    expand = expansion(mult = 0.02)
  ) +
  scale_y_continuous(breaks = scales::breaks_pretty(n = 5)) +
  coord_cartesian(ylim = cor_axis_limits) +
  scale_fill_gradient(
    low = specificity_colors[1], high = specificity_colors[2],
    limits = specificity_range,
    name = "Specificity score"
  ) +
  labs(
    title = paste(dataset_include, cell_type_include, method_include, sep = " | "),
    subtitle = "Observed gene-level correlations, averaged within specificity bins",
    x = "Gene specificity",
    y = "Spearman cor"
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.y = element_text(size = 10),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 10),
    plot.title = element_text(size = 11),
    plot.subtitle = element_text(size = 10),
    legend.position = "right"
  )

if (show_gene_counts) {
  p_cor = p_cor +
    geom_text(
      aes(label = paste0("n = ", scales::comma(n_genes_in_bin))),
      vjust = -0.5,
      size = gene_count_label_size,
      na.rm = TRUE
    )
}

# Separate plot for inspecting the specificity distribution and gene support.
p_count = ggplot(
  bin_summary,
  aes(x = bin_midpoint, y = n_genes_in_bin, fill = bin_midpoint)
) +
  geom_col(width = bin_width * 0.9) +
  scale_x_continuous(
    limits = specificity_range,
    expand = expansion(mult = 0.02)
  ) +
  scale_y_continuous(
    labels = scales::label_comma(),
    expand = expansion(mult = c(0, 0.08))
  ) +
  scale_fill_gradient(
    low = specificity_colors[1], high = specificity_colors[2],
    limits = specificity_range,
    name = "Specificity score"
  ) +
  labs(
    x = "Independent-reference gene specificity score",
    y = "Genes in bin"
  ) +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom")


p_out=gridExtra::grid.arrange(grobs = lapply(
  list(p_cor),
  egg::set_panel_size,
  width = grid::unit(6.3, "cm"),
  height = grid::unit(3.5, "cm")),nrow = 1
)


## export figure ----

if (export_figure) {
  ggsave(
    file.path(output_dir, "fig8a.pdf"),
    plot = p_out,
    width = figure_width,
    height = figure_height
  )
}


## export source data ----

# Source data use meancpm truth.
bin_source_data = bin_summary %>%
  select(
    dataset, method, config_id, cell_type, bin_id,
    bin_lower, bin_upper, bin_midpoint, n_genes_in_bin, mean_spearman_cor
  )

# Every exported gene contributes to its bin mean and n_genes_in_bin.
# Empty bins remain in bin_summary with count zero and mean NA.
write.table(
  plot_df,
  file.path(source_data_dir, "fig8a_source_data.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)
write.table(
  bin_source_data,
  file.path(source_data_dir, "fig8a_bin_summary.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)
