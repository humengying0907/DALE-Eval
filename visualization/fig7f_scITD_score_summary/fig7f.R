# Agreement of scITD results in CTSE versus truth across all five truth factors

# each measurement represents one matched truth-method factor pair in one dataset
# where sample-score agreement is the Pearson correlation between truth and sign-aligned method sample scores over shared samples
# and loading matrix agreement is the absolute Pearson correlation between vectorized loading matrices over shared genes and cell types
# each boxplot contains 10 measurements from two datasets, except TCA with five measurements from ROSMAP_AD430_Mathys2023 only
# methods are ordered by decreasing median sample-score agreement across available factor observations

library(dplyr)
library(tidyr)
library(ggplot2)


## settings ----

config_include = "config02"
dataset_include = c("PBMC_Perez2022", "ROSMAP_AD430_Mathys2023")

# TRUE selects _libnorm results for methods with log1p preprocessing
use_libnorm = TRUE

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

figure_width = 14
figure_height = 6.5

output_dir = "/Users/humengying0907/Desktop/Visualization/fig7f_scITD_score_summary"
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

factor_summary_path = file.path(
  repo_root,
  "benchmark_summary",
  "scITD_factor_matching_summary",
  "scITD_factor_matching_summary.RDS"
)
method_preprocessing_path = file.path(
  repo_root,
  "DALE_Eval",
  "configs",
  "scITD_method_preprocessing.txt"
)

factor_matching = readRDS(factor_summary_path)[["factor_matching"]]
method_preprocessing = read_repository_table(method_preprocessing_path)


## data preparation: matched-factor correlation summaries ----

dataset_config_keys = paste(dataset_include, config_include, sep = "__")
libnorm_methods = method_preprocessing$method[
  method_preprocessing$preprocess_mode == "log1p"
]

result_selection = data.frame(
  method = method_include,
  result_name = ifelse(
    use_libnorm & method_include %in% libnorm_methods,
    paste0(method_include, "_libnorm"),
    method_include
  ),
  stringsAsFactors = FALSE
)

# Retain all matched factors, including the method factor and sign correction
# sign_flip = -1 means multiply the method scores by -1; sign_flip = 1 keeps their sign
# sign_flip_applied records the same information as TRUE or FALSE
plot_df = bind_rows(
  factor_matching[dataset_config_keys],
  .id = "dataset_config_key"
) %>%
  mutate(
    dataset = sub(paste0("__", config_include, "$"), "", dataset_config_key)
  ) %>%
  rename(result_name = method) %>%
  inner_join(result_selection, by = "result_name") %>%
  transmute(
    dataset,
    truth_factor,
    method,
    result_name,
    matched_method_factor,
    sign_flip,
    sign_flip_applied = sign_flip < 0,
    sample_score_pearson,
    abs_loading_pearson
  )

if (nrow(plot_df) == 0L) {
  stop("No matching scITD results for the selected settings")
}


## data preparation: method order and plotting values ----

# Order methods by the median sample-score correlation across matched factors and datasets
method_summary = plot_df %>%
  group_by(method) %>%
  summarise(
    median_sample_score_pearson = median(sample_score_pearson, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(median_sample_score_pearson), method)

method_order = method_summary$method

plot_df = plot_df %>%
  pivot_longer(
    cols = c(sample_score_pearson, abs_loading_pearson),
    names_to = "score_type",
    values_to = "score"
  ) %>%
  filter(is.finite(score)) %>%
  mutate(
    method = factor(method, levels = method_order),
    score_type = factor(
      score_type,
      levels = c("sample_score_pearson", "abs_loading_pearson"),
      labels = c("Sample-score agreement", "Loading matrix agreement")
    )
  )

rm(libnorm_methods)


## plotting: loading and sample-score agreement ----

preprocessing_label = if (use_libnorm) {
  "Libnorm where applicable"
} else {
  "Standard preprocessing"
}

p = ggplot(plot_df, aes(x = method, y = score)) +
  geom_boxplot(
    width = 0.62,
    outlier.shape = NA,
    fill = "white",
    color = "black",
    linewidth = 0.45
  ) +
  geom_jitter(
    aes(color = dataset),
    width = 0.14,
    height = 0,
    size = 1.8,
    alpha = 1
  ) +
  facet_wrap(
    ~ score_type,
    nrow = 1,
    drop = FALSE
  ) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(
    limits = c(-0.4, 1),
    breaks = seq(-1, 1, by = 0.2)
  ) +
  scale_color_brewer(
    palette = "Dark2",
    name = "Dataset"
  ) +
  labs(
    x = NULL,
    y = "Pearson correlation with truth",
    title = paste(config_include, "scITD factor recovery"),
    subtitle = preprocessing_label
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10),
    axis.text.y = element_text(size = 8),
    axis.title.y = element_text(size = 10),
    strip.background = element_rect(fill = "white"),
    strip.text = element_text(size = 11),
    legend.position = "bottom",
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )


## figure export ----

p_out = gridExtra::grid.arrange(
  grobs = lapply(
    list(p),
    egg::set_panel_size,
    width = grid::unit(9.5, "cm"),
    height = grid::unit(5, "cm")
  ),
  nrow = 1
)

if (export_figure) {
  ggsave(
    file.path(output_dir, "fig7f_scITD_score_summary.pdf"),
    plot = p_out,
    width = figure_width,
    height = figure_height
  )
}


## source data export ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")
write.table(
  plot_df,
  file.path(source_data_dir, "fig7f_source_data.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)
