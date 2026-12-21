
# Changes in ground-truth and InstaPrism-inferred fractions across pseudobulk settings

# each dumbbell represents one of the ten dataset-cell type pairs identified as high abundance in Figure 3b
# which was defined based on truth cellfrac (instead of transcript frac)
# filled dots show config01 (cell-fraction-weighted mixture), open triangles show config02 (UMI-count summation)
# right columns show Pearson r between InstaPrism and ground truth cell type frac under each config

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)


## settings ----

config_labels = c(
  config01 = "cell-count-weighted",
  config02 = "library-size-weighted"
)
config_colors = c(config01 = "#ed7471", config02 = "#ed7471")
config_shapes = c(config01 = 16, config02 = 24)
config_sizes = c(config01 = 3, config02 = 2.5)

panel_widths = c(4, 1)

dataset_labels = c(
  BRCA_Bassez2021 = "BRCA_Bassez2021",
  CRC_Pelka2021 = "CRC_Pelka2021",
  LUAD_Kim2020 = "LUAD_Kim2020",
  PBMC_Perez2022 = "PBMC_Perez2022",
  ROSMAP_AD430_Mathys2023 = "Brain_Mathys2023",
  ROSMAP_AD92_Xiong2023 = "Brain_Xiong2023"
)

axis_text_size = 12
axis_title_size = 12
legend_text_size = 10
legend_title_size = 10
strip_text_size = 12

export_figure = TRUE
export_source_data = TRUE


## repository inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)
source_repository_module("config_helpers.R", repo_root = repo_root)
source_repository_module("celltype_pairwise_cor_helpers.R", repo_root = repo_root)

output_dir = file.path(repo_root, "visualization", "fig3c_data_generation_frac_differ")
source_data_dir = file.path(repo_root, "visualization", "Source_data")

# Figure 3b has one row per method, but each pair contributes only once here
high_pairs = read_repository_table(file.path(source_data_dir, "fig3b_source_data.txt")) %>%
  filter(ct_abundance_group == "high_abundance") %>%
  distinct(dataset, cell_type)

dataset_info = read_repository_table(file.path(
  repo_root, "DALE_Eval", "configs", "benchmark_dataset_info.txt"
))
metadata_list = readRDS(file.path(
  repo_root, "benchmark_summary", "sample_filter_effect_summary",
  "highFrac_sample_metadata_list.RDS"
))


## mean fractions and shared y-axis order ----

truth_df = high_pairs %>%
  left_join(dataset_info, by = c("dataset", "cell_type")) %>%
  transmute(
    dataset, cell_type, n_test_samples = sample_size,
    config01 = ct_abundance, config02 = transcript_abundance,
    pair = paste(dataset_labels[dataset], cell_type, sep = "  /  ")
  ) %>%
  arrange(desc(config02 - config01), dataset, cell_type) %>%
  mutate(pair_order = row_number())

# use the mapped all-test-sample estimates before any high-fraction sample filtering
fraction_meta = bind_rows(metadata_list[unique(truth_df$dataset)]) %>%
  filter(config_id %in% names(config_labels)) %>%
  semi_join(high_pairs, by = c("dataset", "cell_type"))

inferred_means = fraction_meta %>%
  select(
    dataset, cell_type, config_id,
    n_test_samples = n_test_samples_with_inferred_fraction,
    mean_fraction = inferred_ct_abundance_all_test_samples
  ) %>%
  pivot_wider(names_from = config_id, values_from = mean_fraction)

# require full test-sample coverage for both inferred endpoints of every selected pair
instaprism_df = truth_df %>%
  select(-config01, -config02) %>%
  left_join(inferred_means, by = c("dataset", "cell_type", "n_test_samples"))

plot_df = bind_rows(
  "Truth frac" = truth_df,
  "Inferred frac" = instaprism_df,
  .id = "panel"
) %>%
  mutate(
    panel = factor(panel, levels = c("Truth frac", "Inferred frac")),
    pair = factor(pair, levels = rev(truth_df$pair)),
    change_pp = 100 * (config02 - config01)
  ) %>%
  arrange(panel, pair_order)

if (any(!is.finite(plot_df$change_pp))) {
  stop("A Figure 3b pair lacks a mean fraction covering all test samples in one or both settings")
}

endpoints = plot_df %>%
  pivot_longer(c(config01, config02), names_to = "config_id", values_to = "mean_fraction")

rm(high_pairs, dataset_info, metadata_list, inferred_means)


## fraction correlations across test samples ----

# read each dataset and configuration once, matching samples by ID and cell types by reference mapping
fraction_groups = split(fraction_meta, list(fraction_meta$dataset, fraction_meta$config_id), drop = TRUE)
fraction_pairs = bind_rows(lapply(fraction_groups, function(rows) {
  dataset_name = rows$dataset[[1]]
  config = rows$config_id[[1]]
  paths = resolve_deconv_paths(dataset_name, config, repo_root = repo_root)
  eval_config = read_pairwise_eval_config(config, repo_root = repo_root)
  truth = read_numeric_matrix(file.path(
    paths$obj_dir, "frac_input", paste0(eval_config$filter_frac[[1]], ".txt")
  ))
  inferred = read_numeric_matrix(file.path(
    paths$output_dir, "InstaPrism", "InstaPrismfrac.txt"
  ))
  samples = Reduce(intersect, list(
    read_pairwise_test_samples(paths$obj_dir)$samples, rownames(truth), rownames(inferred)
  ))
  inferred_columns = ifelse(
    rows$indep_ref_cell_type %in% colnames(inferred),
    rows$indep_ref_cell_type, rows$cell_type_raw
  )

  data.frame(
    dataset = dataset_name,
    cell_type = rep(rows$cell_type, each = length(samples)),
    config_id = config,
    sample = rep(samples, times = nrow(rows)),
    truth_fraction = as.vector(truth[samples, rows$cell_type_raw, drop = FALSE]),
    inferred_fraction = as.vector(inferred[samples, inferred_columns, drop = FALSE])
  )
}))

cor_summary = fraction_pairs %>%
  filter(is.finite(truth_fraction), is.finite(inferred_fraction)) %>%
  group_by(dataset, cell_type, config_id) %>%
  summarise(
    n_samples = n(),
    pearson_r = if (n_distinct(truth_fraction) > 1L && n_distinct(inferred_fraction) > 1L) {
      cor(truth_fraction, inferred_fraction, method = "pearson")
    } else {
      NA_real_
    },
    .groups = "drop"
  )

# carry the exact row positions of the InstaPrism dumbbells into both correlation columns
cor_df = endpoints %>%
  filter(panel == "Inferred frac") %>%
  select(dataset, cell_type, pair, pair_order, config_id, n_test_samples) %>%
  left_join(cor_summary, by = c("dataset", "cell_type", "config_id")) %>%
  mutate(config_id = factor(config_id, levels = names(config_labels)))

if (anyNA(cor_df$n_samples) || any(cor_df$n_samples != cor_df$n_test_samples)) {
  stop("Fraction correlations and dumbbells must cover the same test samples")
}

rm(fraction_meta, fraction_groups, cor_summary)


## horizontal dumbbells ----

pair_scale = scale_y_discrete(limits = levels(plot_df$pair), expand = expansion(add = 0.5))

p_fractions = ggplot(plot_df, aes(y = pair)) +
  geom_segment(
    aes(x = config01, xend = config02, yend = pair),
    colour = 'grey', linewidth = 0.5
  ) +
  # draw white-filled triangles first so circles stay visible where endpoints overlap
  geom_point(
    data = arrange(endpoints, config_id == "config02"),
    aes(
      x = mean_fraction,
      colour = config_id,
      shape = config_id,
      size = config_id
    ),
    stroke = 0.9,
    fill = "white"
  ) +
  scale_size_manual(
    name = NULL,
    values = config_sizes,
    breaks = names(config_labels),
    labels = config_labels
  ) +
  facet_wrap(vars(panel), nrow = 1, scales = "fixed") +
  pair_scale +
  scale_x_continuous(
    limits = c(0, NA), breaks = seq(0, 1, 0.1),
    labels = scales::label_number(accuracy = 0.1)
  ) +
  scale_colour_manual(
    name = NULL, values = config_colors,
    breaks = names(config_labels), labels = config_labels
  ) +
  scale_shape_manual(
    name = NULL, values = config_shapes,
    breaks = names(config_labels), labels = config_labels
  ) +
  labs(x = "Mean fraction", y = NULL) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 9, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 10),
    axis.title.x = element_text(size = axis_title_size),
    axis.title.y = element_text(size = axis_title_size),
    legend.text = element_text(size = legend_text_size),
    legend.title = element_text(size = legend_title_size),
    legend.position = "bottom",
    strip.background = element_rect(fill = "white"),
    strip.text = element_text(size = strip_text_size)
  )


## aligned Pearson correlation columns ----

p_cor = ggplot(cor_df, aes(x = 1, y = pair)) +
  geom_tile(width = 1, height = 1, fill = "white", colour = "grey80", linewidth = 0.4) +
  geom_text(
    aes(label = ifelse(is.finite(pearson_r), sprintf("%.3f", pearson_r), "NA")),
    size = 3.4, colour = "#4e4e4e"
  ) +
  facet_wrap(vars(config_id), nrow = 1) +
  pair_scale +
  scale_x_continuous(limits = c(0.5, 1.5), breaks = NULL, expand = expansion(mult = 0)) +
  labs(x = "Fraction cor", y = NULL) +
  theme_bw() +
  theme(
    axis.text = element_blank(), axis.ticks = element_blank(),
    axis.title.x = element_text(size = axis_title_size),
    panel.grid = element_blank(), panel.spacing.x = grid::unit(0, "pt"),
    strip.background = element_rect(fill = "white"),
    strip.text = element_text(size = strip_text_size)
  )



p = wrap_plots(
  p_fractions,
  p_cor,
  nrow = 1,
  widths = grid::unit(c(8.8, 3), "cm"),
  heights = grid::unit(5.5, "cm"),
  guides = "collect"
) & theme(legend.position = "bottom")

p

## export figure ----

if (export_figure) {
  ggsave(
    file.path(output_dir, "fig3c.pdf"), plot = p,
    width = 9, height = 5, useDingbats = FALSE
  )
}


## export source data ----

# one row per dumbbell, with both means as fractions and their change in percentage points
# the two Pearson correlations are reported once per pair on its InstaPrism row
cor_values = cor_df %>%
  transmute(dataset, cell_type, panel = "Inferred frac", config_id, pearson_r) %>%
  pivot_wider(names_from = config_id, values_from = pearson_r, names_glue = "{config_id}_pearson_r")

source_data = plot_df %>%
  select(
    panel, pair_order, dataset, cell_type, n_test_samples,
    config01_fraction = config01, config02_fraction = config02, change_pp
  ) %>%
  left_join(cor_values, by = c("dataset", "cell_type", "panel"))


if (export_source_data) {
  write.table(
    source_data, file.path(source_data_dir, "fig3c_source_data.txt"),
    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
  )
}
