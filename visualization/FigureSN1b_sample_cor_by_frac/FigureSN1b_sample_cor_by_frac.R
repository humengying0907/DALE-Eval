# Cell-type abundance versus within-sample CTSE correlation across Hallmark genes

# example shown for InstaPrism, bMIND, and both bulk baselines in ROSMAP_AD430_Mathys2023 (config01)
# each point represents one benchmark sample for one cell type and method
# x: truth cell fraction
# y: Spearman correlation between truth and inferred expression across the method's truth-overlapping Hallmark genes
# bulk_regressed uses bulk regressed on config01 InstaPrism-inferred fractions

library(dplyr)
library(tidyr)
library(ggplot2)
library(grid)


## settings ----

dataset_name = "ROSMAP_AD430_Mathys2023"
config_include = "config01"
truth_type_include = "meancpm"
performance_dir_name = paste0(
  config_include,
  "_bulk-wcpm__frac-InstaPrismfrac__ref-indep__truth-",
  truth_type_include
)
gene_scope_dir = "sample_cor_hallmark_genes"
gene_scope_label = switch(
  gene_scope_dir,
  sample_cor_hallmark_genes = "Hallmark gene",
  sample_cor_all_genes = "all-gene",
  stop("gene_scope_dir must select Hallmark or all-gene sample correlations")
)

method_include = c("InstaPrism", "bMIND")
baseline_include = c("bulk", "bulk_regressed")
baseline_ids = c(
  bulk = "bulk-wcpm",
  bulk_regressed = paste0("bulk-wcpm__regress-InstaPrismfrac_", config_include)
)

# Use the same method order in every panel and in the legend.
method_order = c(method_include, baseline_include)
cell_type_order = c("Exc", "Oli", "Inh", "Ast", "Opc", "Mic", "Vas")
method_palette = c(
  InstaPrism = "#ff62bc",
  bMIND = "#83bbe7",
  bulk = "#141414",
  bulk_regressed = "#777777"
)
method_linetypes = c(
  InstaPrism = "solid",
  bMIND = "solid",
  bulk = "dashed",
  bulk_regressed = "dashed"
)

point_size = 0.1
smooth_span = 1.5
line_width = 0.5
panel_width_cm = 2.8
panel_height_cm = 2.8
figure_width = 9
figure_height = 5

# output_dir = "/Users/humengying0907/Desktop/Visualization/FigureSN1b_sample_cor_by_frac"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

export_figure = TRUE
export_source_data = TRUE


## paths and inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

obj_dir = file.path(repo_root, "Benchmarking_obj", dataset_name)
dataset_info = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "benchmark_dataset_info.txt"))
dataset_annotation = dataset_info %>%
  filter(dataset == dataset_name, cell_type %in% cell_type_order) %>%
  distinct(cell_type_raw, cell_type, tissue, ct_abundance)

# Apply the declared test split to both CTSE methods and bulk baselines.
sample_split = read_repository_table(file.path(obj_dir, "self_reference", "sample_split.txt"))
test_samples = unique(as.character(sample_split$sampleIDs[
  tolower(sample_split$group) == "test"
]))

truth_fraction = read_repository_table(file.path(obj_dir, "frac_input", "truth_cellfrac.txt"), row.names = 1)
truth_fraction_long = data.frame(
  sample = rownames(truth_fraction),
  truth_fraction,
  check.names = FALSE
) %>%
  pivot_longer(
    cols = -sample,
    names_to = "cell_type_raw",
    values_to = "truth_fraction"
  ) %>%
  filter(sample %in% test_samples)

result_paths = c(
  setNames(
    file.path(
      obj_dir, "deconv_performance", performance_dir_name,
      gene_scope_dir, paste0(method_include, ".txt")
    ),
    method_include
  ),
  setNames(
    file.path(
      obj_dir, "deconv_performance", "bulk_baseline", gene_scope_dir,
      paste0("truth-", truth_type_include, "__", baseline_ids[baseline_include], ".txt")
    ),
    baseline_include
  )
)


## sample correlations and truth fractions ----

sample_cor_rows = list()
for (method_name in names(result_paths)) {
  sample_cor = read_repository_table(result_paths[[method_name]], row.names = 1)
  sample_cor_rows[[method_name]] = data.frame(
    sample = rownames(sample_cor),
    sample_cor,
    check.names = FALSE
  ) %>%
    pivot_longer(
      cols = -sample,
      names_to = "cell_type_raw",
      values_to = "sample_cor"
    ) %>%
    filter(sample %in% test_samples) %>%
    mutate(method = method_name)
}
sample_cor_long = bind_rows(sample_cor_rows)

# Match samples and cell types by ID, then retain finite x/y pairs for plotting.
plot_df = sample_cor_long %>%
  inner_join(truth_fraction_long, by = c("sample", "cell_type_raw")) %>%
  inner_join(dataset_annotation, by = "cell_type_raw") %>%
  filter(is.finite(truth_fraction), is.finite(sample_cor)) %>%
  mutate(
    dataset = dataset_name,
    cell_type = factor(cell_type, levels = cell_type_order),
    method = factor(method, levels = method_order),
    config = config_include,
    truth_type = truth_type_include,
    gene_scope = sub("^sample_cor_", "", gene_scope_dir)
  ) %>%
  arrange(cell_type, method, sample)

sample_counts = plot_df %>%
  count(cell_type, method, name = "n_samples_plotted")

# View(sample_counts)
# Each count is the number of individual sample points for one cell type/method.
# A sample with an undefined correlation contributes no point for that method.

rm(sample_cor_rows, sample_cor, truth_fraction)


## plot ----

p = ggplot(
  plot_df,
  aes(x = truth_fraction, y = sample_cor, color = method)
) +
  geom_point(size = point_size) +
  geom_smooth(
    aes(linetype = method),
    method = "loess",
    span = smooth_span,
    se = FALSE,
    linewidth = line_width
  ) +
  scale_color_manual(values = method_palette, breaks = method_order) +
  scale_linetype_manual(values = method_linetypes, breaks = method_order) +
  facet_wrap(~ cell_type, nrow = 1, scales = "free_x") +
  labs(
    x = "Truth cell fraction",
    y = paste("Within-sample", gene_scope_label, "Spearman cor"),
    color = "Method",
    linetype = "Method"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 8, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 8),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 10),
    strip.text.x = element_text(size = 10),
    strip.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(0.6, "lines"),
    legend.position = "bottom"
  )

p_out = gridExtra::grid.arrange(
  grobs = lapply(
    list(p),
    egg::set_panel_size,
    width = unit(panel_width_cm, "cm"),
    height = unit(panel_height_cm, "cm")
  )
)


## export source data ----

# Source data use meancpm truth for ROSMAP_AD430_Mathys2023 (brain).
source_data = plot_df %>%
  select(
    sample, cell_type, method, config,
    gene_scope, ct_abundance, truth_fraction, sample_cor
  )
source_data_dir = file.path(repo_root, "visualization", "Source_data")

if (export_source_data) {
  write.table(
    source_data,
    file = file.path(source_data_dir, "figSN1b_source_data.txt"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
}


## export figure ----

if (export_figure) {
  ggsave(
    file.path(output_dir, "FigSN1b_sample_cor_by_frac.pdf"),
    plot = p_out,
    width = figure_width,
    height = figure_height
  )
}
