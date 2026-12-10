# Raw versus normalized InstaPrism gene correlations across top n marker-gene groups in selected datasets

# top n genes are ranked by indep ref derived limma coefficients after restriction to bulk genes, then overlapped with each output and filtered for truth-side eligibility
# all_genes uses each method or baseline's own truth-evaluable correlation-table genes
# the shared source data contain the mean and sample SD of finite gene-level Spearman correlations for each dataset, cell type, method, and gene group

library(dplyr)
library(ggplot2)
library(grid)


## settings ----

# Shared source-data scope is independent of the panel-a plotting selections.
config_include = "config01"
source_dataset_include = c(
  "PBMC_1k1k",
  "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023",
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020"
)
source_method_include = c("InstaPrism_raw", "InstaPrism", "bulk_regressed")
top_n_values = c(10L, 30L, 100L, 300L, 1000L, 3000L, 10000L)

dataset_include = c("ROSMAP_AD430_Mathys2023", "CRC_Pelka2021")
dataset_labels = c(
  "PBMC_1k1k" = "PBMC_1k1k",
  "PBMC_Perez2022" = "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023" = "Brain_Mathys2023",
  "ROSMAP_AD92_Xiong2023" = "Brain_Xiong2023",
  "BRCA_Bassez2021" = "BRCA_Bassez2021",
  "CRC_Pelka2021" = "CRC_Pelka2021",
  "LUAD_Kim2020" = "LUAD_Kim2020"
)

method_include = c("InstaPrism_raw", "InstaPrism", "bulk_regressed")
method_labels = c(
  "InstaPrism_raw" = "BayesPrism",
  "InstaPrism" = "InstaPrism",
  "bulk_regressed" = "bulk_regressed"
)
method_colors = c(
  "InstaPrism_raw" = "#56B4E9",
  "InstaPrism" = "#F8766D",
  "bulk_regressed" = "#777777"
)
method_shapes = c("InstaPrism_raw" = 16, "InstaPrism" = 16, "bulk_regressed" = 17)
method_linetypes = c(
  "InstaPrism_raw" = "solid",
  "InstaPrism" = "solid",
  "bulk_regressed" = "dashed"
)

gene_group_include = c(
  "top_10", "top_30", "top_100", "top_300",
  "top_1000", "top_3000", "top_10000", "all_genes"
)
gene_group_labels = c(
  "top_10" = "Top 10",
  "top_30" = "Top 30",
  "top_100" = "Top 100",
  "top_300" = "Top 300",
  "top_1000" = "Top 1000",
  "top_3000" = "Top 3000",
  "top_10000" = "Top 10,000",
  "all_genes" = "All genes"
)

# Omit Mathys Vas from panel a; it remains in the shared source.
exclude_mathys_vas = TRUE
y_limits = c(-0.25, 1)
panel_width_cm = 3
panel_height_cm = 2.6


# output_dir = "/Users/humengying0907/Desktop/Visualization/FigureSN2a_InstaPrism_vs_BayesPrism_lineplot"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

export_source_data = TRUE
export_figure = TRUE


## paths ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)
source_data_dir = file.path(repo_root, "visualization", "Source_data")
source_data_path = file.path(source_data_dir, "figSN2_source_data.txt")


## load or calculate shared source data ----

source_data = if (file.exists(source_data_path)) {
  read_repository_table(source_data_path)
} else {
  NULL
}

# Rebuild older tables for panel b when source-data export is enabled.
rebuild_source_data = is.null(source_data) ||
  (export_source_data && !"sd_cor" %in% names(source_data))

if (rebuild_source_data) {
  source_repository_module("config_helpers.R", repo_root = repo_root)
  source_repository_module("evalu.R", repo_root = repo_root)
  source_repository_module("performance_summary_helpers.R", repo_root = repo_root)

  config_row = read_deconv_config(config_include, repo_root = repo_root)
  eval_configs = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "eval_configs.txt"))
  eval_row = eval_configs[eval_configs$config_id == config_include, , drop = FALSE]
  truth_type = eval_row$expected_truth_type[[1]]
  dataset_info = read_benchmark_dataset_info(repo_root)
  source_rows = list()

  for (dataset_name in source_dataset_include) {
    message("Preparing figSN2 source data: ", dataset_name)
    paths = resolve_deconv_paths(dataset_name, config_include, repo_root = repo_root)
    cor_by_method = list(
      InstaPrism = read_summary_numeric_matrix(file.path(
        paths$obj_dir,
        "deconv_performance",
        paste0(config_slug(config_row), "__truth-", truth_type),
        "spearman_cor",
        "InstaPrism.txt"
      )),
      bulk_regressed = read_summary_numeric_matrix(file.path(
        paths$obj_dir,
        "deconv_performance",
        "bulk_baseline",
        "spearman_cor",
        paste0(
          "truth-", truth_type, "__",
          eval_row$baseline_InstaPrismFrac_regressed_id[[1]], ".txt"
        )
      ))
    )

    truth_files = ctse_cell_type_files(file.path(paths$obj_dir, "ctse_truth", truth_type))
    raw_files = ctse_cell_type_files(file.path(paths$output_dir, "InstaPrism_raw"))
    raw_cell_types = intersect(names(truth_files), names(raw_files))
    sample_split = read_repository_table(file.path(paths$obj_dir, "self_reference", "sample_split.txt"))
    test_samples = sample_split$sampleIDs[tolower(sample_split$group) == "test"]
    truth_frac = read_summary_numeric_matrix(file.path(
      paths$obj_dir, "frac_input", paste0(eval_row$filter_frac[[1]], ".txt")
    ))

    raw_cor = setNames(vector("list", length(raw_cell_types)), raw_cell_types)
    for (cell_type_raw in raw_cell_types) {
      truth = read_numeric_matrix(truth_files[[cell_type_raw]])
      estimate = read_numeric_matrix(raw_files[[cell_type_raw]])
      fraction = truth_frac[, cell_type_raw]
      eval_samples = intersect(
        test_samples,
        rownames(truth_frac)[is.finite(fraction) & fraction > eval_row$min_frac[[1]]]
      )
      raw_cor[[cell_type_raw]] = compute_ctse_metric_rows(
        truth = truth,
        estimate = estimate,
        metric = "spearman_cor",
        samples = eval_samples,
        min_n_sample = eval_row$min_n_sample[[1]]
      )
      rm(truth, estimate)
    }
    cor_by_method[["InstaPrism_raw"]] = merge_metric_vectors(raw_cor)

    mask = read_cor_na_acceptable_mask(dataset_name, truth_type, repo_root = repo_root)
    top_groups = build_top_gene_groups_by_cell_type(
      dataset = dataset_name,
      config_row = config_row,
      cell_types_raw = sort(unique(unlist(lapply(cor_by_method, colnames)))),
      top_n_values = top_n_values,
      repo_root = repo_root
    )

    for (method_name in source_method_include) {
      cor_mat = cor_by_method[[method_name]]
      for (cell_type_raw in colnames(cor_mat)) {
        cor_values = setNames(cor_mat[, cell_type_raw], rownames(cor_mat))
        gene_groups = build_gene_groups_for_summary(
          names(cor_values), top_groups[[cell_type_raw]]
        )

        for (group_name in names(gene_groups)) {
          genes = intersect(gene_groups[[group_name]], names(cor_values))
          genes = intersect(genes, rownames(mask))
          genes = genes[mask[genes, cell_type_raw] == 0]
          values = cor_values[genes]
          values = values[is.finite(values)]
          source_rows[[length(source_rows) + 1L]] = data.frame(
            dataset = dataset_name,
            method = method_name,
            cell_type = standardize_summary_cell_types(
              dataset_name, cell_type_raw, dataset_info
            ),
            group = group_name,
            avg_cor = if (length(values) > 0L) mean(values) else NA_real_,
            sd_cor = stats::sd(values),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }

  source_data = bind_rows(source_rows) %>%
    arrange(
      match(dataset, source_dataset_include),
      match(method, source_method_include),
      cell_type,
      match(group, c(paste0("top_", top_n_values), "all_genes"))
    )

  rm(source_rows, raw_cor, raw_files, truth_files, truth_frac, mask, top_groups)
}


## panel-a plotting data ----

cell_type_abundance = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "benchmark_dataset_info.txt")) %>%
  select(dataset, cell_type, ct_abundance)

# Compare raw and normalized CTSE in the same cell-type panels.
# Baseline-only cell types remain in source_data.
comparison_cell_types = source_data %>%
  filter(
    dataset %in% dataset_include,
    method %in% c("InstaPrism_raw", "InstaPrism")
  ) %>%
  distinct(dataset, cell_type, method) %>%
  count(dataset, cell_type) %>%
  filter(n == 2L) %>%
  select(dataset, cell_type)

plot_df = source_data %>%
  filter(
    dataset %in% dataset_include,
    method %in% method_include,
    group %in% gene_group_include,
    !(exclude_mathys_vas & dataset == "ROSMAP_AD430_Mathys2023" & cell_type == "Vas")
  ) %>%
  inner_join(comparison_cell_types, by = c("dataset", "cell_type")) %>%
  left_join(cell_type_abundance, by = c("dataset", "cell_type")) %>%
  mutate(
    dataset = factor(dataset, levels = dataset_include),
    method = factor(method, levels = method_include),
    group = factor(group, levels = gene_group_include)
  ) %>%
  arrange(dataset, cell_type, method, group)


## line plots ----

pd = position_dodge(width = 0.1)
p_list = list()

for (dataset_name in dataset_include) {
  plot_one = plot_df %>%
    filter(dataset == dataset_name) %>%
    arrange(desc(ct_abundance), cell_type) %>%
    mutate(cell_type = factor(cell_type, levels = unique(cell_type)))

  p = ggplot(plot_one, aes(x = group, y = avg_cor, color = method, group = method)) +
    geom_line(aes(linetype = method), position = pd, linewidth = 0.45, na.rm = TRUE) +
    geom_point(aes(shape = method), position = pd, size = 1.2, na.rm = TRUE) +
    facet_grid(
      dataset ~ cell_type,
      scales = "free_x",
      labeller = labeller(dataset = dataset_labels)
    ) +
    scale_x_discrete(limits = gene_group_include, labels = gene_group_labels, drop = FALSE) +
    scale_color_manual(
      name = NULL, values = method_colors, breaks = method_include,
      labels = method_labels, drop = FALSE
    ) +
    scale_shape_manual(
      name = NULL, values = method_shapes, breaks = method_include,
      labels = method_labels, drop = FALSE
    ) +
    scale_linetype_manual(
      name = NULL, values = method_linetypes, breaks = method_include,
      labels = method_labels, drop = FALSE
    ) +
    scale_y_continuous(breaks = seq(-0.25, 1, by = 0.25)) +
    coord_cartesian(ylim = y_limits) +
    labs(x = "Top specifically expressed genes", y = "Mean gene-level Spearman correlation") +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
      axis.text.y = element_text(size = 8),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12),
      legend.text = element_text(size = 8),
      strip.background = element_rect(fill = "white"),
      strip.text.x = element_text(size = 9),
      strip.text.y = element_text(size = 8),
      panel.grid.minor = element_blank(),
      legend.position = "right"
    )

  p_list[[dataset_name]] = p
}

p_out = gridExtra::grid.arrange(
  grobs = lapply(
    p_list,
    egg::set_panel_size,
    width = unit(panel_width_cm, "cm"),
    height = unit(panel_height_cm, "cm")
  ),
  ncol = 1
)

rm(plot_one, pd)


## export figure ----

if (export_figure) {
  ggsave(
    file.path(output_dir, "FigureSN2a_InstaPrism_vs_BayesPrism.pdf"),
    plot = p_out,
    width = 10,
    height = 6
  )
}

## export shared source data ----

if (export_source_data && rebuild_source_data) {
  temporary_source_data = tempfile(".figSN2_source_data-", tmpdir = source_data_dir)
  tryCatch({
    write.table(
      source_data,
      temporary_source_data,
      sep = "\t",
      quote = FALSE,
      row.names = FALSE,
      na = "NA"
    )
    if (!file.rename(temporary_source_data, source_data_path)) {
      stop("Could not replace shared source data: ", source_data_path, call. = FALSE)
    }
  }, finally = unlink(temporary_source_data))
}


