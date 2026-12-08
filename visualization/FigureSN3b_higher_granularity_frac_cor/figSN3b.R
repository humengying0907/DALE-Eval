# Abundance, CTSE accuracy, and fraction accuracy for coarse and refined PBMC cell types in InstaPrism (config01)

# each point represents one dataset-granularity-cell_type combination
# x: mean truth cell fraction across samples
# y: average gene-level CTSE Spearman correlation over top 1000 indep ref derived marker genes
# each granularity and cell type uses its own marker ranking
# point size: Pearson correlation between inferred and truth fractions 

library(dplyr)
library(ggplot2)
library(ggrepel)
library(grid)


## settings ----

config_include = "config01"
config_result_dir = "config01_bulk-wcpm__frac-InstaPrismfrac__ref-indep"
truth_type_include = "meancpm"
method_include = "InstaPrism"
gene_group_include = "top_1000"

dataset_include = c("PBMC_1k1k", "PBMC_Perez2022")
dataset_labels = c(
  "PBMC_1k1k" = "PBMC_1k1k",
  "PBMC_Perez2022" = "PBMC_Perez2022"
)

dataset_map = data.frame(
  source_dataset = c(
    "PBMC_1k1k", "PBMC_refined_1k1k",
    "PBMC_Perez2022", "PBMC_refined_Perez2022"
  ),
  dataset = rep(dataset_include, each = 2),
  granularity = rep(c("Coarse", "Refined"), times = 2),
  stringsAsFactors = FALSE
)

cell_types_by_group = list(
  B_cell = c("B_cell", "Plasma_B"),
  Myeloid = c("Myeloid", "CD14_Mono", "CD16_Mono", "DC"),
  NK = "NK",
  T_cell = c("T_cell", "CD4_T", "CD8_T", "gd_T")
)
cell_group_colors = c(
  "B_cell" = "#F8766D",
  "Myeloid" = "#7CAE00",
  "NK" = "#00BFC4",
  "T_cell" = "#C77CFF"
)
granularity_shapes = c("Coarse" = 11, "Refined" = 17)
point_size_range = c(2, 5)
label_size = 3
label_max_overlaps = 12
panel_width_cm = 5.5
panel_height_cm = 4.7
figure_width = 6
figure_height = 8

# output_dir = "/Users/humengying0907/Desktop/Visualization/FigureSN3b_higher_granularity_frac_cor"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"
export_source_data = TRUE
export_figure = TRUE


## paths and annotations ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)
summary_rds_path = file.path(
  repo_root, "benchmark_summary", "ctse_spearman_cor_summary",
  "spearman_by_top_genes_summary_list.RDS"
)
source_data_dir = file.path(repo_root, "visualization", "Source_data")
source_data_path = file.path(source_data_dir, "figSN3b_source_data.txt")
fraction_source_path = file.path(source_data_dir, "figSN3b_fraction_source_data.txt")

cell_type_groups = bind_rows(lapply(names(cell_types_by_group), function(group_name) {
  data.frame(
    cell_type = cell_types_by_group[[group_name]],
    cell_group = group_name,
    stringsAsFactors = FALSE
  )
}))


## load or prepare source data ----

source_data_exists = all(file.exists(c(source_data_path, fraction_source_path)))

if (source_data_exists) {
  cor_summary = read_repository_table(source_data_path)
  fraction_source = read_repository_table(fraction_source_path, colClasses = c(sample = "character"))
} else {
  cell_type_mapping = read_repository_table(file.path(repo_root, "Indep_scReference", "cell_type_mapping.txt"))
  dataset_info = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "benchmark_dataset_info.txt"))
  fraction_rows = list()

  for (dataset_name in dataset_map$source_dataset) {
    dataset_row = dataset_map[dataset_map$source_dataset == dataset_name, , drop = FALSE]
    dataset_root = file.path(repo_root, "Benchmarking_obj", dataset_name)
    truth_frac = read_repository_table(file.path(dataset_root, "frac_input", "truth_cellfrac.txt"), row.names = 1)
    inferred_frac = read_repository_table(
      file.path(dataset_root, "deconv_res", config_result_dir, method_include, "InstaPrismfrac.txt"),
      row.names = 1
    )
    sample_split = read_repository_table(
      file.path(dataset_root, "self_reference", "sample_split.txt"),
      colClasses = c(sampleIDs = "character")
    )
    test_samples = sample_split$sampleIDs[tolower(sample_split$group) == "test"]
    common_samples = Reduce(
      intersect,
      list(test_samples, rownames(truth_frac), rownames(inferred_frac))
    )

    dataset_mapping = cell_type_mapping %>%
      filter(dataset == dataset_name) %>%
      mutate(
        inferred_cell_type = if_else(
          indep_ref_cell_type %in% colnames(inferred_frac),
          indep_ref_cell_type,
          target_cell_type
        )
      ) %>%
      filter(
        target_cell_type %in% colnames(truth_frac),
        inferred_cell_type %in% colnames(inferred_frac)
      ) %>%
      distinct(target_cell_type, .keep_all = TRUE)

    cell_type_annotation = dataset_info %>%
      filter(dataset == dataset_name) %>%
      select(cell_type_raw, cell_type) %>%
      distinct()
    cell_type_display = cell_type_annotation$cell_type[
      match(dataset_mapping$target_cell_type, cell_type_annotation$cell_type_raw)
    ]
    cell_type_display[is.na(cell_type_display)] = dataset_mapping$target_cell_type[
      is.na(cell_type_display)
    ]

    truth_matched = truth_frac[
      common_samples, dataset_mapping$target_cell_type, drop = FALSE
    ]
    inferred_matched = inferred_frac[
      common_samples, dataset_mapping$inferred_cell_type, drop = FALSE
    ]

    fraction_rows[[dataset_name]] = data.frame(
      dataset = dataset_row$dataset[[1]],
      sample = rep(common_samples, times = nrow(dataset_mapping)),
      cell_type = rep(cell_type_display, each = length(common_samples)),
      config_id = config_include,
      infer_type = "Independent reference",
      granularity = dataset_row$granularity[[1]],
      inferred_fraction = as.vector(as.matrix(inferred_matched)),
      truth_fraction = as.vector(as.matrix(truth_matched)),
      stringsAsFactors = FALSE
    )
  }

  fraction_source = bind_rows(fraction_rows)
  cor_groups = fraction_source %>%
    distinct(dataset, cell_type, config_id, infer_type, granularity)
  fraction_source = fraction_source %>%
    filter(is.finite(inferred_fraction), is.finite(truth_fraction))

  cor_summary = fraction_source %>%
    group_by(dataset, cell_type, config_id, infer_type, granularity) %>%
    summarise(
      n_samples = n(),
      ct_abundance = mean(truth_fraction),
      pearson_r = if (
        n() >= 2L &&
          n_distinct(inferred_fraction) > 1L &&
          n_distinct(truth_fraction) > 1L
      ) {
        cor(inferred_fraction, truth_fraction, method = "pearson")
      } else {
        NA_real_
      },
      .groups = "drop"
    )
  cor_summary = cor_groups %>%
    left_join(
      cor_summary,
      by = c("dataset", "cell_type", "config_id", "infer_type", "granularity")
    ) %>%
    mutate(n_samples = coalesce(n_samples, 0L))

  summary_list = readRDS(summary_rds_path)
  ctse_summary = bind_rows(summary_list[dataset_map$source_dataset], .id = "source_dataset") %>%
    filter(
      config_id == config_include,
      truth_type == truth_type_include,
      method == method_include,
      group == gene_group_include
    ) %>%
    inner_join(dataset_map, by = "source_dataset") %>%
    select(dataset, granularity, cell_type, config_id, method, group, avg_cor)

  cor_summary = cor_summary %>%
    left_join(ctse_summary, by = c("dataset", "granularity", "cell_type", "config_id")) %>%
    left_join(cell_type_groups, by = "cell_type") %>%
    select(
      dataset, method, granularity, cell_type, cell_group, config_id, infer_type,
      group, n_samples, ct_abundance, pearson_r, avg_cor
    )

  rm(fraction_rows, cor_groups, summary_list, ctse_summary)
}

fraction_source = fraction_source %>%
  arrange(match(dataset, dataset_include), match(granularity, c("Coarse", "Refined")), cell_type, sample)
cor_summary = cor_summary %>%
  arrange(match(dataset, dataset_include), match(granularity, c("Coarse", "Refined")), cell_type)


## plotting data ----

plot_df = cor_summary %>%
  filter(
    dataset %in% dataset_include,
    config_id == config_include,
    method == method_include,
    group == gene_group_include,
    is.finite(ct_abundance),
    is.finite(pearson_r),
    is.finite(avg_cor)
  ) %>%
  mutate(
    dataset = factor(dataset, levels = dataset_include),
    granularity = factor(granularity, levels = names(granularity_shapes)),
    cell_group = factor(cell_group, levels = names(cell_types_by_group))
  )


## abundance and correlation scatter ----

p = ggplot(plot_df, aes(x = ct_abundance, y = avg_cor)) +
  geom_point(aes(shape = granularity, size = pearson_r, color = cell_group)) +
  geom_text_repel(
    aes(label = cell_type),
    size = label_size,
    max.overlaps = label_max_overlaps,
    seed = 1
  ) +
  scale_shape_manual(name = "Granularity", values = granularity_shapes, drop = FALSE) +
  scale_size_continuous(name = "Fraction correlation\n(Pearson R)", range = point_size_range) +
  scale_color_manual(name = "Cell group", values = cell_group_colors, drop = FALSE) +
  facet_wrap(~ dataset, nrow = 2, labeller = labeller(dataset = dataset_labels)) +
  labs(
    x = "Mean truth cell fraction",
    y = "Mean gene-level Spearman correlation"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    strip.background = element_rect(fill = "white"),
    legend.position = "right"
  )

p_out = gridExtra::grid.arrange(
  grobs = lapply(
    list(p),
    egg::set_panel_size,
    width = unit(panel_width_cm, "cm"),
    height = unit(panel_height_cm, "cm")
  ),
  nrow = 1
)


## export source data ----

# Fraction observations use config01 with an independent reference.
fraction_source = fraction_source %>%
  select(dataset, sample, cell_type, granularity, inferred_fraction, truth_fraction)

if (export_source_data && !source_data_exists) {
  write.table(
    cor_summary,
    source_data_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
  write.table(
    fraction_source,
    fraction_source_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
}


## export figure ----

if (export_figure) {
  ggsave(
    file.path(output_dir, "figSN3b_higher_granularity_frac_cor.pdf"),
    plot = p_out,
    width = figure_width,
    height = figure_height
  )
}
