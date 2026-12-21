# Dumbbell plot showing average gene correlation before and after sample filtering

# light endpoints use all eligible testing samples; dark endpoints additionally require the cell type's InstaPrism-inferred fraction > 0.1
# the same cell-type-specific sample filter is applied to all methods and bulk baselines
# top n genes ranked by indep ref derived limma coefficients, then overlapped with each method's output and filtered for truth-side eligibility
# all_genes group uses each method or baseline's own correlation-table genes after truth-side eligibility filtering
# each endpoint first averages cell-type mean correlations within each dataset, then averages equally across datasets
# only cell types with finite means before and after filtering contribute to either endpoint
# config01: seven datasets per endpoint, except CIBERSORTx with six due to missing PBMC_1k1k results
# config02: six datasets per endpoint, excluding PBMC_1k1k
# bulk_regressed denotes bulk regressed on the matching configuration's InstaPrism-inferred fractions

library(dplyr)
library(ggplot2)
library(ggalt)
library(grid)


## settings ----

config_include = c("config01", "config02")

config_labels = c(
  "config01" = "linear mixing",
  "config02" = "sumcount"
)

# PBMC_1k1k is retained for config01. Each configuration uses the selected
# datasets for which its high-fraction summary is available
dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_1k1k",
  "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023"
)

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

# Options:
#   "top_n"       compares the selected top-N gene groups
#   "ct_abundance" compares cell-type abundance groups for one top-N group
comparison_mode = "top_n"

top_n_group_include = c(
  "all_genes",
  "top_3000",
  "top_1000"
)

top_n_group_labels = c(
  "all_genes" = "All genes",
  "top_3000" = "Top 3000",
  "top_1000" = "Top 1000"
)

# Order methods by their filtered top-1,000 score in top-N mode
ordering_top_n_group = "top_1000"

# The abundance comparison uses top 1,000 marker genes by default
abundance_top_n_group = "top_1000"

abundance_group_levels = c(
  "High (>25%)",
  "Medium (10-25%)",
  "Low (<=10%)"
)

# Select baseline method rows directly from the summary
baseline_include = c(
  "bulk",
  "bulk_InstaPrismFrac_regressed"
)

# These labels apply only to the plot; source data retain the original method names
baseline_labels = c(
  "bulk" = "bulk",
  "bulk_InstaPrismFrac_regressed" = "bulk_regressed"
)

# Endpoint colors and text sizes
all_samples_color = "#afd2ee"
filtered_samples_color = "#3e92d6"
dumbbell_size = 2

axis_text_size = 12
axis_title_size = 12
legend_text_size = 10
legend_title_size = 10
strip_text_size = 12

panel_width_cm = 4.1
panel_height_cm = 4.55
figure_width = 20
figure_height = 6

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig8c_highFrac_filtering_benefit"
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

if (!comparison_mode %in% c("top_n", "ct_abundance")) {
  stop("comparison_mode must be top_n or ct_abundance")
}

performance_summary_path = file.path(
  repo_root,
  "benchmark_summary",
  "sample_filter_effect_summary",
  "all_vs_highFrac_samples_summary_list.RDS"
)

dataset_info_path = file.path(
  repo_root,
  "DALE_Eval",
  "configs",
  "benchmark_dataset_info.txt"
)

performance_summary_list = readRDS(performance_summary_path)

bind_selected_summary = function(summary_list) {
  bind_rows(lapply(dataset_include, function(dataset_name) {
    x = summary_list[[dataset_name]]
    if (is.null(x)) {
      return(NULL)
    }
    if (!"dataset" %in% colnames(x)) {
      x$dataset = dataset_name
    }
    x
  }))
}

performance_df = bind_selected_summary(performance_summary_list)

dataset_info = read_repository_table(dataset_info_path)

## paired before-and-after values ----

groups_needed = if (comparison_mode == "top_n") {
  top_n_group_include
} else {
  abundance_top_n_group
}

plot_source = performance_df %>%
  filter(
    config %in% config_include,
    group %in% groups_needed,
    method %in% c(method_include, baseline_include)
  )

dataset_availability = plot_source %>%
  distinct(config, dataset) %>%
  arrange(config, match(dataset, dataset_include))

# Each baseline row already contains the defined top-N mean and enters the same averaging as a CTSE method
plot_df = plot_source %>%
  transmute(
    dataset,
    cell_type,
    group,
    config,
    method,
    all_samples = avg_cor_all_samples,
    filtered_samples = avg_cor_filtered_samples,
    n_genes_evaluable,
    n_genes_used_for_avg_cor_all_samples,
    n_genes_used_for_avg_cor_filtered_samples,
    source_type = if_else(
      method %in% baseline_include,
      "Bulk baseline",
      "CTSE method"
    )
  ) %>%
  left_join(
    dataset_info %>%
      select(dataset, cell_type, tissue, ct_abundance) %>%
      distinct(),
    by = c("dataset", "cell_type")
  ) %>%
  filter(
    is.finite(all_samples),
    is.finite(filtered_samples),
    is.finite(ct_abundance)
  )

if (comparison_mode == "top_n") {
  plot_df = plot_df %>%
    mutate(
      comparison_group = unname(top_n_group_labels[group]),
      comparison_group = factor(
        comparison_group,
        levels = unname(top_n_group_labels[top_n_group_include])
      )
    )
} else {
  plot_df = plot_df %>%
    mutate(
      comparison_group = case_when(
        ct_abundance > 0.25 ~ "High (>25%)",
        ct_abundance > 0.10 ~ "Medium (10-25%)",
        TRUE ~ "Low (<=10%)"
      ),
      comparison_group = factor(
        comparison_group,
        levels = abundance_group_levels
      )
    )
}

plot_df$config = factor(
  plot_df$config,
  levels = config_include
)
plot_df$dataset = factor(
  plot_df$dataset,
  levels = dataset_include
)


## dataset-balanced performance summaries ----

dataset_score = plot_df %>%
  group_by(
    config,
    dataset,
    comparison_group,
    method,
    source_type
  ) %>%
  summarize(
    all_samples_dataset_avg = mean(all_samples),
    filtered_samples_dataset_avg = mean(filtered_samples),
    n_cell_types = n_distinct(cell_type),
    .groups = "drop"
  )

plot_summary = dataset_score %>%
  group_by(config, comparison_group, method, source_type) %>%
  summarize(
    all_samples = mean(all_samples_dataset_avg),
    filtered_samples = mean(filtered_samples_dataset_avg),
    n_datasets = n_distinct(dataset),
    .groups = "drop"
  )

# Ordering is calculated independently for each configuration using top_1000
# Abundance mode uses all eligible top_1000 cell types before averaging within each dataset, then equally across datasets
ordering_source = if (comparison_mode == "top_n") {
  plot_df %>% filter(group == ordering_top_n_group)
} else {
  plot_df
}

ordering_dataset_score = ordering_source %>%
  group_by(config, dataset, method, source_type) %>%
  summarize(
    filtered_dataset_avg = mean(filtered_samples),
    .groups = "drop"
  )

ordering_score = ordering_dataset_score %>%
  group_by(config, method, source_type) %>%
  summarize(
    filtered_score = mean(filtered_dataset_avg),
    n_datasets = n_distinct(dataset),
    .groups = "drop"
  ) %>%
  arrange(config, filtered_score, method)


## plotting: before-and-after dumbbells ----

make_config_plot = function(config_id) {
  method_levels = ordering_score %>%
    filter(as.character(config) == config_id) %>%
    arrange(filtered_score, method) %>%
    pull(method)
  
  d = plot_summary %>%
    filter(as.character(config) == config_id) %>%
    mutate(
      method = factor(method, levels = method_levels)
    )
  
  ggplot(
    d,
    aes(
      x = all_samples,
      xend = filtered_samples,
      y = method
    )
  ) +
    ggalt::geom_dumbbell(
      color = all_samples_color,
      size = dumbbell_size,
      colour_xend = filtered_samples_color
    ) +
    facet_wrap(
      vars(comparison_group),
      nrow = 1,
      scales = "free_x"
    ) +
    scale_y_discrete(labels = function(x) {
      matched = match(x, names(baseline_labels))
      ifelse(is.na(matched), x, unname(baseline_labels[matched]))
    }) +
    labs(
      x = "Spearman cor",
      y = NULL,
      title = config_labels[[config_id]]
    ) +
    theme_bw() +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        size = axis_text_size
      ),
      axis.text.y = element_text(size = axis_text_size),
      axis.title.x = element_text(size = axis_title_size),
      axis.title.y = element_text(size = axis_title_size),
      legend.text = element_text(size = legend_text_size),
      legend.title = element_text(size = legend_title_size),
      strip.background = element_rect(fill = "white"),
      strip.text.x = element_text(size = strip_text_size),
      strip.text.y = element_text(size = strip_text_size),
      plot.title = element_text(
        hjust = 0.5,
        size = 15
      )
    )
}

p_config01 = make_config_plot("config01")
p_config02 = make_config_plot("config02")



## export figure ----


p_out=gridExtra::grid.arrange(grobs = lapply(
  list(p_config01,p_config02),
  egg::set_panel_size,
  width = unit(4.3, "cm"),
  height = unit(6, "cm")),nrow = 1
)

if (export_figure) {
  ggsave(
    file.path(output_dir, "fig8c.pdf"),
    plot = p_out,
    width = figure_width,
    height = figure_height
  )
}


## export source data ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")

# Cell-type means used to calculate the dataset means and final endpoints
# method retains bulk_InstaPrismFrac_regressed, displayed as bulk_regressed in the plot
# Both sample sets use the same evaluable genes. Finite counts can differ after filtering.
write.table(
  relocate(plot_df, starts_with("n_genes_"), .after = last_col()),
  file.path(source_data_dir, "fig8c_source_data.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)

# Final dumbbell endpoints after averaging within datasets, then across datasets
write.table(
  plot_summary,
  file.path(source_data_dir, "fig8c_plotted_values.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)
