# CTSE Spearman-correlation distributions across top specifically-expressed gene groups

# each point represents one dataset-cell_type mean correlation within a gene group for all cell types benchmarked (44 dataset-cell_type pairs from 7 datasets)
# methods order averages cell types within each dataset/gene group, then gene groups within each dataset, then datasets equally
# top n genes ranked by indep ref derived limma coefficients, then overlapped with each method's output and filtered for truth-side eligibility
# missing genes and undefined correlations are excluded from avg_cor, so contributing gene counts can differ between methods for the same top n
# all_genes group uses each method or baseline's own correlation-table genes after truth-side eligibility filtering

# each box contains 44 points except:
# CIBERSORTx all 8 groups (39): missing PBMC_1k1k results for four cell types; LUAD_Kim2020_DC has all-NA gene correlations
# EPICunmix top_10 (42): PBMC_1k1k_Myeloid and PBMC_1k1k_NK have all-NA correlations among evaluable genes in this group
# scTAPE top_10 (43): ROSMAP_AD92_Xiong2023_Inh has all-NA correlations among evaluable genes in this group
# TCA top_10 (42): LUAD_Kim2020_Epithelial and LUAD_Kim2020_Plasma_B have all-NA correlations among evaluable genes in this group

library(dplyr)
library(tidyr)
library(ggplot2)


## settings ----

config_include = "config01"
truth_type_include = "meancpm"
metric_col = "avg_cor"

dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_1k1k",
  "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023"
)

top_n_group_include = c(
  "top_10",
  "top_30",
  "top_100",
  "top_300",
  "top_1000",
  "top_3000",
  "top_10000",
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

# Display labels mapped to baseline method names in the summary RDS
baseline_include = c(
  "bulk" = "bulk",
  "bulk_regressed" = "bulk_InstaPrismFrac_regressed"
)

# "right" appends ranked baselines; "mixed" ranks everything together
baseline_order_mode = "right"

abundance_palette = c(
  "high_abundance" = "#ed7471",
  "medium_abundance" = "#f4a52e",
  "low_abundance" = "#9bba43"
)

add_jitter = TRUE
jitter_width = 0.18
jitter_seed = 2025

figure_width = 16
figure_height = 3.5

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig2d_cor_by_group_boxplot"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"


## paths and inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

summary_list = readRDS(file.path(
  repo_root,
  "benchmark_summary",
  "ctse_spearman_cor_summary",
  "spearman_by_top_genes_summary_list.RDS"
))
summary_df = bind_rows(summary_list, .id = "dataset")

dataset_info = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "benchmark_dataset_info.txt"))

## prepare plotting data ----

selected_summary = summary_df %>%
  filter(
    config_id == config_include,
    truth_type == truth_type_include,
    dataset %in% dataset_include,
    group %in% top_n_group_include
  )

plot_source = selected_summary %>%
  filter(method %in% method_include)

method_df = plot_source %>%
  transmute(
    dataset,
    cell_type,
    group,
    method,
    cor = .data[[metric_col]],
    source_type = "CTSE method",
    n_genes_evaluable,
    n_genes_used_for_avg_cor
  )

# Read baseline method rows and keep the dataset/cell-type/group combinations
# represented by the selected CTSE methods.
baseline_df = method_df[0, ]
if (length(baseline_include) > 0) {
  baseline_df = selected_summary %>%
    filter(method %in% unname(baseline_include)) %>%
    semi_join(
      plot_source,
      by = c("dataset", "cell_type", "group")
    ) %>%
    transmute(
      dataset,
      cell_type,
      group,
      method = names(baseline_include)[
        match(method, unname(baseline_include))
      ],
      cor = .data[[metric_col]],
      source_type = "Bulk baseline",
      n_genes_evaluable,
      n_genes_used_for_avg_cor
    )
}

rm(selected_summary)

plot_df = bind_rows(method_df, baseline_df) %>%
  left_join(
    dataset_info %>%
      select(dataset, cell_type, tissue, ct_abundance) %>%
      distinct(),
    by = c("dataset", "cell_type")
  ) %>%
  filter(is.finite(cor), is.finite(ct_abundance)) %>%
  mutate(
    ct_abundance_group = case_when(
      ct_abundance > 0.25 ~ "high_abundance",
      ct_abundance > 0.10 ~ "medium_abundance",
      TRUE ~ "low_abundance"
    ),
    ct_abundance_group = factor(
      ct_abundance_group,
      levels = c("high_abundance", "medium_abundance", "low_abundance")
    ),
    group = factor(group, levels = top_n_group_include)
  )

## method order ----

dataset_group_score = plot_df %>%
  group_by(dataset, group, method, source_type) %>%
  summarise(
    group_mean_cor = mean(cor),
    n_cell_types = n(),
    .groups = "drop"
  )

dataset_method_score = dataset_group_score %>%
  group_by(dataset, method, source_type) %>%
  summarise(
    dataset_mean_cor = mean(group_mean_cor),
    n_groups = n(),
    .groups = "drop"
  )

method_score = dataset_method_score %>%
  filter(source_type == "CTSE method") %>%
  group_by(method) %>%
  summarise(
    mean_avg_cor = mean(dataset_mean_cor),
    median_avg_cor = median(dataset_mean_cor),
    n_datasets = n(),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_avg_cor), method)

baseline_score = dataset_method_score %>%
  filter(source_type == "Bulk baseline") %>%
  group_by(method) %>%
  summarise(
    mean_avg_cor = mean(dataset_mean_cor),
    median_avg_cor = median(dataset_mean_cor),
    n_datasets = n(),
    .groups = "drop"
  )

ordering_score = bind_rows(
  method_score %>% mutate(source_type = "CTSE method"),
  baseline_score %>% mutate(source_type = "Bulk baseline")
) %>%
  arrange(desc(mean_avg_cor), method)

ctse_order = ordering_score %>%
  filter(source_type == "CTSE method") %>%
  pull(method)
baseline_order = ordering_score %>%
  filter(source_type == "Bulk baseline") %>%
  pull(method)

method_levels = if (baseline_order_mode == "right") {
  c(ctse_order, baseline_order)
} else {
  ordering_score$method
}

plot_df$method = factor(plot_df$method, levels = method_levels)
method_score$method = factor(method_score$method, levels = method_levels)
baseline_score$method = factor(baseline_score$method, levels = method_levels)
ordering_score$method = factor(ordering_score$method, levels = method_levels)
ordering_score = arrange(ordering_score, method)

## plot ----

top_n_labels = c(
  "top_10" = "Top 10",
  "top_30" = "Top 30",
  "top_100" = "Top 100",
  "top_300" = "Top 300",
  "top_1000" = "Top 1000",
  "top_3000" = "Top 3000",
  "top_10000" = "Top 10,000",
  "all_genes" = "All genes"
)

abundance_labels = c(
  "high_abundance" = "High (>25%)",
  "medium_abundance" = "Medium (10-25%)",
  "low_abundance" = "Low (<=10%)"
)

p = ggplot(plot_df, aes(x = group, y = cor)) +
  geom_boxplot(
    width = 0.72,
    outlier.shape = NA,
    linewidth = 0.65,
    color = "gray25",
    fill = "white"
  ) +
  facet_wrap(~ method, nrow = 1) +
  scale_x_discrete(
    limits = top_n_group_include,
    labels = top_n_labels,
    drop = FALSE
  )

if (add_jitter) {
  set.seed(jitter_seed)
  p = p +
    geom_jitter(
      aes(color = ct_abundance_group),
      width = jitter_width,
      height = 0,
      size = 0.8,
      alpha = 0.85
    ) +
    scale_color_manual(
      values = abundance_palette,
      breaks = names(abundance_palette),
      labels = abundance_labels,
      drop = FALSE
    )
}

p = p +
  labs(
    x = "Top specifically-expressed gene group",
    y = "Spearman cor",
    color = "Cell-type abundance"
  ) +
  guides(color = guide_legend(nrow = 1, byrow = TRUE)) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = element_text(size = 12),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 12),
    legend.position = "bottom",
    strip.text = element_text(size = 12),
    strip.background = element_rect(fill = "white"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  )

rm(
  summary_list, summary_df, dataset_info, plot_source,
  method_df, baseline_df, method_levels, top_n_labels, abundance_labels
)



## export figure ----

ggsave(
  file.path(output_dir, "fig2d.pdf"),
  plot = p,
  width = figure_width,
  height = figure_height
)


## export source data ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")

# Each method and baseline has its own evaluable genes and finite correlations.
write.table(
  relocate(plot_df, n_genes_evaluable, n_genes_used_for_avg_cor, .after = last_col()),
  file = file.path(source_data_dir, "fig2d_source_data.txt"),
  sep = "\t",
  quote = F,
  row.names = FALSE
)



# notes
# Unless specified below, each boxplot contains 44 points
# Each point is the mean gene-level Spearman correlation for one dataset-cell_type pair within a gene group
# Points with undefined avg_cor are excluded
# CIBERSORTx has 39 points in every group: four PBMC_1k1k cell types have no results, and LUAD_Kim2020 DC has no finite gene correlations
# EPICunmix has 42 points for Top 10: PBMC_1k1k Myeloid and NK have no finite correlations among their three and eight evaluable genes, respectively
# scTAPE has 43 points for Top 10: all ten selected genes for ROSMAP_AD92_Xiong2023 Inh have undefined correlations
# TCA has 42 points for Top 10: all ten selected genes have undefined correlations for LUAD_Kim2020 Epithelial and Plasma_B
# EPICunmix, scTAPE, and TCA have 44 points in the remaining gene groups
# A gene group can contain fewer evaluable genes than requested
# For example, a Top 10 group may contain only three evaluable genes
# If at least one of those three genes has a finite correlation, avg_cor is calculated from the finite values and the point is retained
# If all three correlations are undefined, avg_cor becomes NA and the point is excluded

table(plot_df$method, plot_df$group)

#                 top_10  top_30  top_100  top_300  top_1000  top_3000  top_10000  all_genes
# InstaPrism          44      44       44       44        44        44         44         44
# EPICunmix           42      44       44       44        44        44         44         44
# Unico               44      44       44       44        44        44         44         44
# ENIGMAtrace         44      44       44       44        44        44         44         44
# TCA                 42      44       44       44        44        44         44         44
# bMIND               44      44       44       44        44        44         44         44
# CIBERSORTx          39      39       39       39        39        39         39         39
# ENIGMAL2            44      44       44       44        44        44         44         44
# BLUE                44      44       44       44        44        44         44         44
# scTAPE              43      44       44       44        44        44         44         44
# bulk                44      44       44       44        44        44         44         44
# bulk_regressed      44      44       44       44        44        44         44         44