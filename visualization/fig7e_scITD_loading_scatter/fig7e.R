# Agreement of scITD results in CTSE versus truth for truth Factor1 in PBMC_Perez2022 

# each point represents one method, showing both loading-matrix and sample-score agreement
# x: agreement between the two gene-by-cell-type loading matrices for this factor, flattened in the same order to calculate the absolute Pearson correlation
# y: Pearson correlation between truth and matched-method sample scores across shared samples, after sign alignment
# method sample scores are multiplied by -1 before calculating y when the signed loading correlation with truth is negative
# check benchmark_summary/scITD_factor_matching_summary/summarize_scITD_factor_matching.R for how factor matching is performed

library(dplyr)
library(ggplot2)
library(ggrepel)


## settings ----

dataset_include = "PBMC_Perez2022"
config_include = "config02"
truth_factor_include = "Factor1"

# TRUE selects _libnorm results for methods with log1p preprocessing
use_libnorm = TRUE

# TCA has no matched result in the current summary and is omitted from plot_df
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

point_color = "red"
x_limits = c(0, 0.8)
figure_width = 7.5
figure_height = 6

output_dir = "/Users/humengying0907/Desktop/Visualization/fig7e_scITD_loading_scatter"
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
source_data_dir = file.path(repo_root, "visualization", "Source_data")

factor_matching = readRDS(factor_summary_path)[["factor_matching"]]
method_preprocessing = read_repository_table(method_preprocessing_path)


## data preparation: matched-factor correlation summaries ----

dataset_config_key = paste(dataset_include, config_include, sep = "__")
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

# Retain the matched factor and the sign correction used for each plotted method
# sign_flip = -1 means multiply the method scores by -1; sign_flip = 1 keeps their sign
# sign_flip_applied records the same information as TRUE or FALSE
plot_df = result_selection %>%
  inner_join(
    factor_matching[[dataset_config_key]] %>%
      filter(truth_factor == truth_factor_include) %>%
      rename(result_name = method),
    by = "result_name"
  ) %>%
  transmute(
    method,
    result_name,
    truth_factor,
    matched_method_factor,
    sign_flip,
    sign_flip_applied = sign_flip < 0,
    abs_loading_pearson,
    sample_score_pearson
  ) %>%
  filter(is.finite(abs_loading_pearson), is.finite(sample_score_pearson))

if (nrow(plot_df) == 0L) {
  stop("No matching scITD results for the selected settings")
}

rm(libnorm_methods)


## plotting: loading and sample-score correlations ----

p = ggplot(plot_df, aes(abs_loading_pearson, sample_score_pearson)) +
  ggrepel::geom_text_repel(
    aes(label = method),
    size = 4,
    nudge_y = 0.03,
    point.padding = 0.3,
    box.padding = 0.3,
    min.segment.length = 0,
    segment.color = "gray50",
    segment.size = 0.3,
    max.overlaps = Inf
  ) +
  geom_point(size = 2, color = point_color) +
  coord_cartesian(xlim = x_limits) +
  theme_bw() +
  theme(
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12),
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  ) +
  labs(
    x = "Loading matrix Pearson correlation",
    y = "Sample-score Pearson correlation"
  )

p


## figure export ----

p_out = gridExtra::grid.arrange(
  grobs = lapply(
    list(p),
    egg::set_panel_size,
    width = grid::unit(7.5, "cm"),
    height = grid::unit(7, "cm")
  ),
  nrow = 1
)

if (export_figure) {
  ggsave(
    file.path(output_dir, "fig7e_scITD_loading_score_scatter.pdf"),
    plot = p_out,
    width = figure_width,
    height = figure_height
  )
}


## source data export ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")
write.table(
  plot_df,
  file.path(source_data_dir, "fig7e_source_data.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)
