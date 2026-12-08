# Truth scITD Factor1 sample scores in healthy (n = 81) and SLE (n = 125) samples
# Healthy and SLE scores are compared using an unpaired, two-sided Wilcoxon rank-sum test
# p = 5.258932e-18

library(dplyr)
library(ggplot2)
library(ggpubr)


## settings ----

dataset_include = "PBMC_Perez2022"
truth_result_name = "truth_sumcount"
truth_factor_include = "Factor1"

sle_status_levels = c("Healthy", "SLE")
sle_status_colors = c(
  Healthy = "#0072B2",
  SLE = "#D55E00"
)

figure_width = 4.5
figure_height = 5.2

output_filename = "fig7c_scITD_truth_SLE_score_boxplot.pdf"


output_dir = "/Users/humengying0907/Desktop/Visualization/fig7c_scITD_loading_boxplot"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
# output_dir = "./"

export_figure = TRUE


## paths and inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

truth_scores_path = file.path(
  repo_root,
  "Benchmarking_obj",
  dataset_include,
  "scITD_res",
  truth_result_name,
  "sample_scores.txt"
)

sample_metadata_path = file.path(
  repo_root,
  "Benchmarking_obj",
  dataset_include,
  "metadata",
  "sample_meta.txt"
)

source_data_dir = file.path(repo_root, "visualization", "Source_data")

truth_scores = read_repository_table(truth_scores_path, row.names = 1)

if (!truth_factor_include %in% colnames(truth_scores)) {
  stop("Unknown truth factor: ", truth_factor_include)
}

sample_metadata = read_repository_table(sample_metadata_path) %>%
  select(sample, SLE_status) %>%
  distinct()


## data preparation: sample scores by SLE status ----

# Match saved sample scores to SLE status and retain finite scores in the selected groups
plot_df = data.frame(
  sample = rownames(truth_scores),
  factor_score = truth_scores[[truth_factor_include]],
  stringsAsFactors = FALSE
) %>%
  inner_join(sample_metadata, by = "sample") %>%
  filter(
    SLE_status %in% sle_status_levels,
    is.finite(factor_score)
  ) %>%
  mutate(
    SLE_status = factor(SLE_status, levels = sle_status_levels)
  ) %>%
  select(sample, SLE_status, factor_score)

score_summary = plot_df %>%
  group_by(SLE_status) %>%
  summarise(
    n_samples = n(),
    mean_score = mean(factor_score),
    median_score = median(factor_score),
    q1_score = quantile(factor_score, 0.25),
    q3_score = quantile(factor_score, 0.75),
    .groups = "drop"
  )

rm(truth_scores, sample_metadata)


## statistical comparison ----

wilcox_test = stats::wilcox.test(
  x = plot_df$factor_score[plot_df$SLE_status == sle_status_levels[1]],
  y = plot_df$factor_score[plot_df$SLE_status == sle_status_levels[2]],
  paired = FALSE,
  alternative = "two.sided",
  exact = FALSE,
  correct = TRUE
)

p_value_annotation = data.frame(
  group1 = sle_status_levels[1],
  group2 = sle_status_levels[2],
  p = wilcox_test$p.value,
  label = paste0("P = ", formatC(wilcox_test$p.value, format = "e", digits = 5)),
  y.position = max(plot_df$factor_score) + 0.05 * diff(range(plot_df$factor_score))
)


## plotting: truth sample-score boxplot ----

p = ggplot(
  plot_df,
  aes(x = SLE_status, y = factor_score)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray65",
    linewidth = 0.4
  ) +
  geom_boxplot(
    aes(fill = SLE_status),
    width = 0.6,
    outlier.size = 0.8,
    outlier.alpha = 0.45,
    linewidth = 0.45
  ) +
  ggpubr::stat_pvalue_manual(
    p_value_annotation,
    label = "label",
    tip.length = 0.015,
    bracket.size = 0.45,
    size = 3.5,
    inherit.aes = FALSE
  ) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(
    expand = expansion(mult = c(0.06, 0.16))
  ) +
  scale_fill_manual(
    values = sle_status_colors,
    breaks = sle_status_levels,
    drop = FALSE
  ) +
  labs(
    x = NULL,
    y = "Factor 1 sample score",
    title = paste(dataset_include, truth_factor_include)
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 11),
    axis.text.y = element_text(size = 10),
    axis.title.y = element_text(size = 11),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, size = 12),
    plot.subtitle = element_text(hjust = 0.5, size = 9)
  )



## figure export ----

p_out = gridExtra::grid.arrange(
  grobs = lapply(
    list(p),
    egg::set_panel_size,
    width = grid::unit(2.75, "cm"),
    height = grid::unit(5.5, "cm")
  ),
  nrow = 1
)

if (export_figure) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  ggsave(
    file.path(output_dir, output_filename),
    plot = p_out,
    width = figure_width,
    height = figure_height
  )
}


## source data export ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")

write.table(
  plot_df,
  file.path(source_data_dir, "fig7c_source_data.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)
