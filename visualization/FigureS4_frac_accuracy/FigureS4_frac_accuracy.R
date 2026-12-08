# InstaPrism inferred-fraction accuracy using independent and self references

# each boxplot observation represents one cell type's Pearson correlation between inferred and truth cell fractions
# observations per reference box: PBMC_1k1k (4), PBMC_Perez2022 (4), ROSMAP_AD430_Mathys2023 (7), ROSMAP_AD92_Xiong2023 (7), BRCA_Bassez2021 (6), CRC_Pelka2021 (6), LUAD_Kim2020 (10)
# figS4_source_data.txt records cell-type correlations and sample counts used to calculate frac cor
# figS4_fraction_source_data.txt records inferred and truth fraction pairs used for frac cor calculation

library(dplyr)
library(ggplot2)
library(grid)


## settings ----

dataset_include = c(
  "PBMC_1k1k",
  "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023",
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020"
)

dataset_labels = c(
  "PBMC_1k1k" = "PBMC_1k1k",
  "PBMC_Perez2022" = "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023" = "Brain_Mathys2023",
  "ROSMAP_AD92_Xiong2023" = "Brain_Xiong2023",
  "BRCA_Bassez2021" = "BRCA_Bassez2021",
  "CRC_Pelka2021" = "CRC_Pelka2021",
  "LUAD_Kim2020" = "LUAD_Kim2020"
)

config_slugs = c(
  "Independent reference" =
    "config01_bulk-wcpm__frac-InstaPrismfrac__ref-indep",
  "Self reference" =
    "config07_bulk-wcpm__frac-InstaPrismfrac__ref-self"
)

infer_type_levels = names(config_slugs)
infer_type_palette = c(
  "Independent reference" = "#758FB0",
  "Self reference" = "#9BBA43"
)
boxplot_infer_type_levels = c(
  "Self reference",
  "Independent reference"
)

boxplot_panel_width_cm = 5
boxplot_panel_height_cm = 2.5
boxplot_figure_width = 8
boxplot_figure_height = 5

# output_dir = "/Users/humengying0907/Desktop/Visualization/FigureS4_frac_accuracy"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

export_source_data = TRUE
export_figure = TRUE


## paths and inputs ----

# Run from the repository root or visualization/FigureS4_frac_accuracy_scatter.
repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)
source_data_dir = file.path(repo_root, "visualization", "Source_data")
source_data_path = file.path(source_data_dir, "figS4_source_data.txt")
fraction_source_path = file.path(
  source_data_dir,
  "figS4_fraction_source_data.txt"
)

mapping_path = file.path(
  repo_root,
  "Indep_scReference",
  "cell_type_mapping.txt"
)

dataset_info_path = file.path(
  repo_root,
  "DALE_Eval",
  "configs",
  "benchmark_dataset_info.txt"
)


## load or prepare source data ----

source_data_exists = all(file.exists(c(
  source_data_path,
  fraction_source_path
)))

if (source_data_exists) {
  cor_summary = read_repository_table(source_data_path)

  fraction_source = read_repository_table(fraction_source_path, colClasses = c(sample = "character"))
} else {
  cell_type_mapping = read_repository_table(mapping_path)

  dataset_info = read_repository_table(dataset_info_path)

  fraction_rows = list()

  for (dataset_name in dataset_include) {
    truth_path = file.path(
      repo_root,
      "Benchmarking_obj",
      dataset_name,
      "frac_input",
      "truth_cellfrac.txt"
    )

    independent_path = file.path(
      repo_root,
      "Benchmarking_obj",
      dataset_name,
      "deconv_res",
      config_slugs[["Independent reference"]],
      "InstaPrism",
      "InstaPrismfrac.txt"
    )

    self_path = file.path(
      repo_root,
      "Benchmarking_obj",
      dataset_name,
      "deconv_res",
      config_slugs[["Self reference"]],
      "InstaPrism",
      "InstaPrismfrac.txt"
    )

    truth_frac = read_repository_table(truth_path, row.names = 1)

    independent_frac = read_repository_table(independent_path, row.names = 1)

    self_frac = read_repository_table(self_path, row.names = 1)

    dataset_mapping = cell_type_mapping %>%
      filter(dataset == dataset_name) %>%
      mutate(
        independent_cell_type = if_else(
          indep_ref_cell_type %in% colnames(independent_frac),
          indep_ref_cell_type,
          target_cell_type
        )
      ) %>%
      filter(
        target_cell_type %in% colnames(truth_frac),
        target_cell_type %in% colnames(self_frac),
        independent_cell_type %in% colnames(independent_frac)
      ) %>%
      distinct(target_cell_type, .keep_all = TRUE)

    matched_cell_types = dataset_mapping$target_cell_type
    independent_cell_types = dataset_mapping$independent_cell_type

    common_samples = Reduce(
      intersect,
      list(
        rownames(truth_frac),
        rownames(independent_frac),
        rownames(self_frac)
      )
    )

    truth_matched = truth_frac[
      common_samples,
      matched_cell_types,
      drop = FALSE
    ]

    independent_matched = independent_frac[
      common_samples,
      independent_cell_types,
      drop = FALSE
    ]
    colnames(independent_matched) = matched_cell_types

    self_matched = self_frac[
      common_samples,
      matched_cell_types,
      drop = FALSE
    ]

    cell_type_annotation = dataset_info %>%
      filter(dataset == dataset_name) %>%
      select(cell_type_raw, cell_type) %>%
      distinct()

    cell_type_display = cell_type_annotation$cell_type[
      match(matched_cell_types, cell_type_annotation$cell_type_raw)
    ]
    cell_type_display[is.na(cell_type_display)] = matched_cell_types[
      is.na(cell_type_display)
    ]

    truth_long = as.vector(as.matrix(truth_matched))

    independent_df = data.frame(
      dataset = dataset_name,
      sample = rep(common_samples, times = length(matched_cell_types)),
      cell_type = rep(
        cell_type_display,
        each = length(common_samples)
      ),
      config_id = "config01",
      infer_type = "Independent reference",
      inferred_fraction = as.vector(as.matrix(independent_matched)),
      truth_fraction = truth_long,
      stringsAsFactors = FALSE
    )

    self_df = data.frame(
      dataset = dataset_name,
      sample = rep(common_samples, times = length(matched_cell_types)),
      cell_type = rep(
        cell_type_display,
        each = length(common_samples)
      ),
      config_id = "config07",
      infer_type = "Self reference",
      inferred_fraction = as.vector(as.matrix(self_matched)),
      truth_fraction = truth_long,
      stringsAsFactors = FALSE
    )

    fraction_rows[[dataset_name]] = bind_rows(independent_df, self_df)
  }

  fraction_source = bind_rows(fraction_rows)
  cor_groups = fraction_source %>%
    distinct(dataset, cell_type, config_id, infer_type)

  fraction_source = fraction_source %>%
    filter(
      is.finite(inferred_fraction),
      is.finite(truth_fraction)
    )

  ## cell-type Pearson correlations ----

  cor_summary = fraction_source %>%
    group_by(dataset, cell_type, config_id, infer_type) %>%
    summarise(
      n_samples = n(),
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

  # Retain matched cell types with no finite pairs as n_samples = 0 and pearson_r = NA.
  cor_summary = cor_groups %>%
    left_join(
      cor_summary,
      by = c("dataset", "cell_type", "config_id", "infer_type")
    ) %>%
    mutate(n_samples = coalesce(n_samples, 0L)) %>%
    left_join(
      dataset_info %>% distinct(dataset, tissue),
      by = "dataset"
    )

  rm(fraction_rows, cor_groups)
}


## plotting data ----

fraction_source = fraction_source %>%
  filter(
    dataset %in% dataset_include,
    infer_type %in% infer_type_levels
  ) %>%
  arrange(
    match(dataset, dataset_include),
    cell_type,
    match(infer_type, infer_type_levels),
    sample
  )

cor_summary = cor_summary %>%
  filter(
    dataset %in% dataset_include,
    infer_type %in% infer_type_levels
  ) %>%
  arrange(
    match(dataset, dataset_include),
    cell_type,
    match(infer_type, infer_type_levels)
  )

boxplot_df = cor_summary %>%
  filter(is.finite(pearson_r)) %>%
  mutate(
    dataset_label = factor(
      unname(dataset_labels[dataset]),
      levels = unname(dataset_labels[dataset_include])
    ),
    infer_type = factor(
      infer_type,
      levels = boxplot_infer_type_levels
    )
  )

boxplot_counts = cor_summary %>%
  group_by(dataset, tissue, config_id, infer_type) %>%
  summarise(
    n_matched_cell_types = n(),
    n_observations = sum(is.finite(pearson_r)),
    .groups = "drop"
  ) %>%
  arrange(
    match(dataset, dataset_include),
    match(infer_type, boxplot_infer_type_levels)
  )


## boxplot ----

p_boxplot = ggplot(
  boxplot_df,
  aes(
    x = dataset_label,
    y = pearson_r,
    color = infer_type
  )
) +
  geom_boxplot(outlier.size = 0.5) +
  scale_color_manual(
    values = infer_type_palette,
    breaks = boxplot_infer_type_levels,
    drop = FALSE
  ) +
  labs(
    x = NULL,
    y = "Fraction correlation (Pearson R)",
    color = "Inference type"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = element_text(size = 9),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 9),
    legend.position = "right"
  )

p_boxplot_out = gridExtra::grid.arrange(
  grobs = lapply(
    list(p_boxplot),
    egg::set_panel_size,
    width = unit(boxplot_panel_width_cm, "cm"),
    height = unit(boxplot_panel_height_cm, "cm")
  ),
  nrow = 1
)


## export source data ----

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
    file.path(output_dir, "FigureS4_frac_accuracy_boxplot.pdf"),
    plot = p_boxplot_out,
    width = boxplot_figure_width,
    height = boxplot_figure_height
  )
}
