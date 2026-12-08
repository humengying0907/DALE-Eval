# Cell-type-specific pairwise Pearson-correlation distributions for the six datasets outside PBMC_1k1k (config01)

# each measurement is one gene's Pearson correlation between the focal cell type and another cell type across shared testing samples
# similar to fig5b/5c, gene-cell-type-pair selection aims to maximize overlap across methods while limiting observation losses from methods with limited gene coverage; 
# therefore, the shared gene set was selected among these sources: Truth, bMIND, ENIGMAL2, ENIGMAtrace, InstaPrism, and Unico
# red points highlight top 10 genes ranked by decreasing independent-reference limma coefficients among genes with a retained pair involving the focal cell type
# the same selected gene-pair keys are used across sources; missing or undefined correlations receive no replacement

# number of observations per box:

# PBMC_Perez2022
# cell-type order: T_cell, Myeloid, B_cell, NK
# Truth/bMIND/ENIGMAL2/ENIGMAtrace/InstaPrism/Unico: 44,729 / 43,857 / 44,264 / 43,668
# BLUE: 5,276 / 5,243 / 5,138 / 5,127
# EPICunmix: 42,566 / 41,625 / 42,392 / 41,145
# scTAPE: 37,483 / 36,780 / 36,220 / 35,927
# TCA: 27,934 / 27,798 / 21,349 / 18,591

# ROSMAP_AD430_Mathys2023
# cell-type order: Exc, Oli, Inh, Ast, Opc, Mic, Vas
# Truth/bMIND/ENIGMAL2/ENIGMAtrace/InstaPrism/Unico: 88,955 / 88,955 / 88,779 / 88,521 / 88,578 / 88,798 / 87,706
# BLUE: 15,587 / 15,529 / 15,524 / 15,435 / 15,291 / 15,279 / 14,751
# EPICunmix: 87,707 / 87,656 / 87,627 / 87,505 / 87,621 / 87,634 / 86,912
# scTAPE: 58,031 / 59,322 / 54,063 / 48,177 / 2,836 / 47,545 / 42,320
# TCA: 46,175 / 57,021 / 39,790 / 39,612 / 39,386 / 36,463 / 50,597

# ROSMAP_AD92_Xiong2023
# cell-type order: Exc, Oli, Inh, Ast, Opc, Mic, Vas
# Truth/bMIND/ENIGMAL2/ENIGMAtrace/InstaPrism/Unico: 123,494 / 123,484 / 123,288 / 123,129 / 121,530 / 122,025 / 116,434
# BLUE: 20,299 / 20,095 / 20,293 / 20,033 / 19,760 / 19,379 / 17,945
# EPICunmix: 119,042 / 118,990 / 118,945 / 118,806 / 118,697 / 118,565 / 114,377
# scTAPE: 71,814 / 71,781 / 2,187 / 53,834 / 51,496 / 53,461 / 44,523
# TCA: 81,694 / 77,788 / 56,332 / 51,196 / 52,934 / 56,661 / 62,159

# BRCA_Bassez2021
# cell-type order: T_cell, Cancer_cell, Fibroblast, Myeloid_cell, Endothelial_cell, B_cell
# Truth/bMIND/ENIGMAL2/ENIGMAtrace/InstaPrism/Unico: 78,521 / 78,857 / 78,508 / 78,156 / 76,759 / 76,787
# BLUE: 23,092 / 23,200 / 22,987 / 22,942 / 22,696 / 21,839
# EPICunmix: 75,168 / 75,304 / 75,100 / 75,014 / 74,564 / 74,114
# scTAPE: 22,949 / 18,337 / 20,998 / 16,487 / 16,401 / 24,578
# TCA: 46,911 / 52,456 / 50,167 / 36,665 / 41,272 / 37,267

# CRC_Pelka2021
# cell-type order: Malignant, T_cell, Myeloid, B_cell, Endothelial, Fibroblast
# Truth/bMIND/ENIGMAL2/ENIGMAtrace/InstaPrism/Unico: 61,850 / 61,633 / 61,835 / 61,831 / 61,805 / 61,738
# BLUE: 14,573 / 14,445 / 14,428 / 14,053 / 14,389 / 14,422
# EPICunmix: 61,730 / 61,510 / 61,734 / 61,700 / 61,682 / 61,478
# scTAPE: 21,199 / 24,899 / 16,658 / 23,068 / 4,690 / 4,146
# TCA: 37,459 / 33,101 / 26,399 / 32,156 / 22,944 / 12,965

# LUAD_Kim2020
# cell-type order: T_cell, Malignant, Myeloid, B_cell, NK_cell, Epithelial_cell, Dendritic_cell, Fibroblast, Plasma_cell, Mast_cell
# Truth/bMIND/ENIGMAL2/ENIGMAtrace/InstaPrism/Unico: 118,486 / 119,710 / 119,450 / 117,937 / 115,956 / 118,917 / 118,016 / 118,700 / 115,783 / 110,787
# BLUE: 43,466 / 45,273 / 44,830 / 42,442 / 42,209 / 43,956 / 41,682 / 44,975 / 39,212 / 38,555
# EPICunmix: 116,375 / 117,488 / 117,441 / 116,144 / 114,517 / 116,501 / 115,729 / 116,659 / 113,938 / 109,430
# scTAPE: 71,559 / 72,160 / 71,868 / 70,755 / 68,735 / 36,116 / 41,509 / 8,138 / 22,018 / 7,952
# TCA: 45,486 / 48,332 / 39,608 / 30,878 / 34,059 / 295 / 19,678 / 17,119 / 14,151 / 10,558

library(dplyr)
library(ggplot2)
library(grid)


## settings ----

dataset_include = c(
  "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023",
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020"
)

dataset_display_labels = c(
  "PBMC_Perez2022" = "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023" = "Brain_Mathys2023",
  "ROSMAP_AD92_Xiong2023" = "Brain_Xiong2023",
  "BRCA_Bassez2021" = "BRCA_Bassez2021",
  "CRC_Pelka2021" = "CRC_Pelka2021",
  "LUAD_Kim2020" = "LUAD_Kim2020"
)

config_include = "config01"

# Match the correlation-column order in fig5bc_source_data.txt; omit CIBERSORTx.
method_include = c(
  "BLUE", "bMIND", "ENIGMAL2", "ENIGMAtrace", "EPICunmix",
  "InstaPrism", "scTAPE", "TCA", "Unico"
)
matching_sources = c(
  "Truth", "bMIND", "ENIGMAL2", "ENIGMAtrace", "InstaPrism", "Unico"
)

show_jitter = TRUE
top_marker_n = 10L
jitter_seed = 2025
jitter_width = 0.2
jitter_point_size = 0.2
jitter_alpha = 0.55
marker_color = "#d7301f"
show_boxplot_outliers = FALSE

# Retain S5's fixed facet dimensions and one dataset per row.
panel_width_cm = 11.5
panel_height_cm = 7.5
figure_width_per_cell_type = panel_width_cm / 2.54
minimum_figure_width = 18
figure_height_per_dataset = 4.8

# output_dir = "/Users/humengying0907/Desktop/Visualization/FigureS5_celltype_pairwise_cor_boxplot"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

export_figure = TRUE
export_source_data = TRUE

# Reuse saved source data by default. Set TRUE after changing evaluation inputs,
# config_include, dataset_include, method_include, or matching_sources.
# Marker rankings are read from the current independent reference on each run.
refresh_source_data = FALSE


## paths and inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)
source_data_dir = file.path(repo_root, "visualization", "Source_data")
source_data_path = file.path(source_data_dir, "figS5_celltype_pairwise_cor_source_data.txt")
source_names = c("Truth", method_include)

if (!"Truth" %in% matching_sources || !all(matching_sources %in% source_names)) {
  stop("matching_sources must include Truth and contain only plotted sources")
}

source_repository_module("config_helpers.R", repo_root = repo_root)
source_repository_module("celltype_pairwise_cor_helpers.R", repo_root = repo_root)

config_row = read_deconv_config(config_include, repo_root = repo_root)
eval_config = read_pairwise_eval_config(config_include, repo_root = repo_root)
expected_truth_type = eval_config$expected_truth_type[[1]]
performance_slug = paste0(config_slug(config_row), "__truth-", expected_truth_type)

dataset_info_all = read_repository_table(file.path(repo_root, "DALE_Eval", "configs", "benchmark_dataset_info.txt"))
cell_type_mapping_all = read_repository_table(file.path(repo_root, "Indep_scReference", "cell_type_mapping.txt"))


## load or prepare shared source data ----

source_data_prepared = refresh_source_data || !file.exists(source_data_path)

if (!source_data_prepared) {
  source_data_wide = read_repository_table(source_data_path)
  if (!all(dataset_include %in% source_data_wide$dataset)) {
    stop("Selected datasets are absent from the saved table; set refresh_source_data = TRUE")
  }
  source_data_wide = source_data_wide %>%
    filter(dataset %in% dataset_include) %>%
    select(dataset, gene, pair, all_of(source_names))
} else {
  source_data_wide = data.frame()

  for (dataset_name in dataset_include) {
    indep_ref_dir = resolve_indep_ref_dir(dataset_name, repo_root = repo_root)
    indep_ref_name = basename(indep_ref_dir)
    dataset_mapping = cell_type_mapping_all %>%
      filter(dataset == dataset_name, indep_ref == indep_ref_name)
    indep_ref_signature = read.csv(
      file.path(indep_ref_dir, "rowMeans_sig.csv"),
      row.names = 1,
      check.names = FALSE
    )
    truth_cor = read_pairwise_ctse_matrix(file.path(
      repo_root, "Benchmarking_obj", dataset_name, "deconv_performance",
      paste0("truth_", expected_truth_type), "celltype_pairwise_pearson_cor",
      "Z_truth.txt"
    ))

    gene_universe = intersect(rownames(truth_cor), rownames(indep_ref_signature))
    pair_table = parse_celltype_pair_names(colnames(truth_cor)) %>%
      filter(
        cell_type_a %in% dataset_mapping$target_cell_type,
        cell_type_b %in% dataset_mapping$target_cell_type
      )
    pair_keep = pair_table$pair
    dataset_source = data.frame(
      gene = rep(gene_universe, times = length(pair_keep)),
      pair = rep(pair_keep, each = length(gene_universe)),
      Truth = as.vector(truth_cor[gene_universe, pair_keep, drop = FALSE]),
      stringsAsFactors = FALSE
    )

    # Align matrices before filtering, so only matching_sources restrict the keys.
    for (source_name in method_include) {
      cor_matrix = read_pairwise_ctse_matrix(file.path(
        repo_root, "Benchmarking_obj", dataset_name, "deconv_performance",
        performance_slug, "celltype_pairwise_pearson_cor",
        paste0(source_name, ".txt")
      ))
      gene_keep = intersect(gene_universe, rownames(cor_matrix))
      pair_available = intersect(pair_keep, colnames(cor_matrix))
      aligned_cor = matrix(
        NA_real_, nrow = length(gene_universe), ncol = length(pair_keep)
      )
      aligned_cor[match(gene_keep, gene_universe), match(pair_available, pair_keep)] =
        cor_matrix[gene_keep, pair_available, drop = FALSE]
      dataset_source[[source_name]] = as.vector(aligned_cor)
    }

    dataset_source = dataset_source %>%
      filter(if_all(all_of(matching_sources), is.finite)) %>%
      mutate(dataset = dataset_name, .before = gene) %>%
      select(dataset, gene, pair, all_of(source_names))
    if (nrow(dataset_source) == 0L) {
      stop("No finite gene/pair observations shared by matching_sources in ", dataset_name)
    }
    source_data_wide = bind_rows(source_data_wide, dataset_source)
  }

  rm(truth_cor, indep_ref_signature, cor_matrix, aligned_cor, dataset_source)
}


## marker selections and boxplot summaries ----

# Keep the full correlations wide. Summarizing one focal cell type at a time
# avoids retaining a large duplicated long table inside every dataset plot.
boxplot_stats = data.frame()
top_marker_keys = data.frame()
jitter_df = data.frame()
source_summary = data.frame()
cell_type_meta = data.frame()
boxplot_outlier_df = data.frame(
  dataset = character(), source = character(), focal_cell_type = character(),
  pearson_r = numeric()
)

for (dataset_name in dataset_include) {
  dataset_source = source_data_wide %>% filter(dataset == dataset_name)
  pair_table = parse_celltype_pair_names(unique(dataset_source$pair))
  pair_partner_table = bind_rows(
    pair_table %>% transmute(
      pair, focal_cell_type = cell_type_a, partner_cell_type = cell_type_b
    ),
    pair_table %>% transmute(
      pair, focal_cell_type = cell_type_b, partner_cell_type = cell_type_a
    )
  )
  dataset_cell_type_meta = dataset_info_all %>%
    filter(
      dataset == dataset_name,
      cell_type_raw %in% pair_partner_table$focal_cell_type
    ) %>%
    group_by(focal_cell_type = cell_type_raw) %>%
    summarise(truth_abundance = sum(ct_abundance, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(truth_abundance), focal_cell_type) %>%
    mutate(dataset = dataset_name, .before = focal_cell_type)
  cell_type_meta = bind_rows(cell_type_meta, dataset_cell_type_meta)

  indep_ref_dir = resolve_indep_ref_dir(dataset_name, repo_root = repo_root)
  indep_ref_name = basename(indep_ref_dir)
  dataset_mapping = cell_type_mapping_all %>%
    filter(dataset == dataset_name, indep_ref == indep_ref_name)
  limma_specificity = read.csv(
    file.path(indep_ref_dir, "limma_top_genes.csv"),
    row.names = 1,
    check.names = FALSE
  )

  # Each pair appears in both endpoint facets in Fig. 5c. Duplicating every
  # value leaves the median unchanged, so this gives the same method order.
  for (source_name in source_names) {
    values = dataset_source[[source_name]]
    finite_values = values[is.finite(values)]
    source_summary = bind_rows(source_summary, data.frame(
      dataset = dataset_name,
      source = source_name,
      source_type = ifelse(source_name == "Truth", "Truth", "CTSE method"),
      median_pairwise_r = if (length(finite_values)) median(finite_values) else NA_real_
    ))
  }

  for (cell_type in dataset_cell_type_meta$focal_cell_type) {
    focal_pairs = pair_partner_table %>% filter(focal_cell_type == cell_type)
    focal_source = dataset_source %>% filter(pair %in% focal_pairs$pair)
    indep_ref_cell_type = unique(dataset_mapping$indep_ref_cell_type[
      dataset_mapping$target_cell_type == cell_type
    ])
    if (length(indep_ref_cell_type) != 1L ||
        !indep_ref_cell_type %in% colnames(limma_specificity)) {
      stop("Could not resolve one independent-reference specificity column for ",
           dataset_name, ": ", cell_type)
    }

    # Rank only genes with at least one retained pair involving this focal cell type.
    gene_keep = unique(focal_source$gene)
    marker_keys = data.frame(
      gene = gene_keep,
      gene_specificity = limma_specificity[gene_keep, indep_ref_cell_type],
      stringsAsFactors = FALSE
    ) %>%
      filter(is.finite(gene_specificity)) %>%
      arrange(desc(gene_specificity), gene) %>%
      slice_head(n = top_marker_n) %>%
      mutate(
        dataset = dataset_name,
        focal_cell_type = cell_type,
        marker_rank = row_number()
      )
    top_marker_keys = bind_rows(top_marker_keys, marker_keys)
    marker_pairs = focal_source %>%
      inner_join(marker_keys %>% select(gene, gene_specificity, marker_rank), by = "gene") %>%
      left_join(focal_pairs %>% select(pair, partner_cell_type), by = "pair")

    for (source_name in source_names) {
      values = focal_source[[source_name]]
      values = values[is.finite(values)]
      quartiles = if (length(values)) {
        as.numeric(quantile(values, probs = c(0.25, 0.5, 0.75), names = FALSE))
      } else {
        rep(NA_real_, 3L)
      }
      iqr = quartiles[3] - quartiles[1]
      whisker_values = values[
        values >= quartiles[1] - 1.5 * iqr & values <= quartiles[3] + 1.5 * iqr
      ]
      boxplot_stats = bind_rows(boxplot_stats, data.frame(
        dataset = dataset_name,
        source = source_name,
        focal_cell_type = cell_type,
        ymin = if (length(whisker_values)) min(whisker_values) else NA_real_,
        lower = quartiles[1],
        middle = quartiles[2],
        upper = quartiles[3],
        ymax = if (length(whisker_values)) max(whisker_values) else NA_real_,
        n_values = length(values)
      ))

      jitter_df = bind_rows(jitter_df, marker_pairs %>%
        transmute(
          dataset, gene, pair,
          source = source_name,
          focal_cell_type = cell_type,
          partner_cell_type, gene_specificity, marker_rank,
          pearson_r = .data[[source_name]]
        ) %>%
        filter(is.finite(pearson_r)))

      if (show_boxplot_outliers) {
        outlier_values = values[
          values < quartiles[1] - 1.5 * iqr | values > quartiles[3] + 1.5 * iqr
        ]
        boxplot_outlier_df = bind_rows(boxplot_outlier_df, data.frame(
          dataset = rep(dataset_name, length(outlier_values)),
          source = rep(source_name, length(outlier_values)),
          focal_cell_type = rep(cell_type, length(outlier_values)),
          pearson_r = outlier_values
        ))
      }
    }
  }
}

# plot_df holds boxplot statistics; source_data_wide retains every underlying value.
plot_df = boxplot_stats
rm(
  dataset_source, focal_source, limma_specificity, marker_pairs,
  values, finite_values, quartiles, whisker_values
)


## plot dataset rows ----

marker_label = paste0("Top ", top_marker_n)
plot_list = setNames(vector("list", length(dataset_include)), dataset_include)
observation_counts = setNames(vector("list", length(dataset_include)), dataset_include)

for (dataset_name in dataset_include) {
  cell_type_levels = cell_type_meta %>%
    filter(dataset == dataset_name) %>%
    arrange(desc(truth_abundance), focal_cell_type) %>%
    pull(focal_cell_type)
  cell_type_labels = setNames(gsub("_", " ", cell_type_levels), cell_type_levels)
  method_order = source_summary %>%
    filter(dataset == dataset_name, source_type == "CTSE method") %>%
    arrange(median_pairwise_r, source) %>%
    pull(source)
  source_levels = c("Truth", method_order)

  dataset_plot_df = plot_df %>%
    filter(dataset == dataset_name) %>%
    mutate(
      source = factor(source, levels = source_levels),
      focal_cell_type = factor(focal_cell_type, levels = cell_type_levels)
    )

  # Finite observations per boxplot, with rows and columns in plotted order.
  observation_counts[[dataset_name]] = dataset_plot_df %>%
    select(source, focal_cell_type, n_values) %>%
    arrange(source, focal_cell_type) %>%
    tidyr::pivot_wider(names_from = focal_cell_type, values_from = n_values)

  dataset_jitter_df = jitter_df %>%
    filter(dataset == dataset_name) %>%
    mutate(
      source = factor(source, levels = source_levels),
      focal_cell_type = factor(focal_cell_type, levels = cell_type_levels),
      marker_group = marker_label
    ) %>%
    arrange(marker_rank, partner_cell_type)

  p = ggplot() +
    geom_hline(
      yintercept = 0, linewidth = 0.45, linetype = "dashed", color = "gray55"
    )
  if (show_jitter) {
    p = p + geom_jitter(
      data = dataset_jitter_df,
      aes(x = source, y = pearson_r, color = marker_group),
      position = position_jitter(width = jitter_width, height = 0, seed = jitter_seed),
      size = jitter_point_size,
      alpha = jitter_alpha
    )
  }
  if (show_boxplot_outliers) {
    dataset_outlier_df = boxplot_outlier_df %>%
      filter(dataset == dataset_name) %>%
      mutate(
        source = factor(source, levels = source_levels),
        focal_cell_type = factor(focal_cell_type, levels = cell_type_levels)
      )
    p = p + geom_point(
      data = dataset_outlier_df,
      aes(x = source, y = pearson_r),
      size = 0.65,
      color = "gray20"
    )
  }
  p = p +
    geom_boxplot(
      data = dataset_plot_df,
      aes(x = source, ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax),
      stat = "identity",
      width = 0.6,
      linewidth = 0.62,
      color = "gray20",
      fill = NA,
      na.rm = TRUE
    ) +
    scale_x_discrete(drop = FALSE) +
    facet_wrap(
      ~ focal_cell_type, nrow = 1,
      labeller = labeller(focal_cell_type = cell_type_labels)
    ) +
    scale_color_manual(
      values = setNames(marker_color, marker_label),
      breaks = marker_label,
      drop = FALSE,
      name = "Gene specificity group"
    ) +
    coord_cartesian(ylim = c(-1, 1)) +
    labs(
      title = dataset_display_labels[[dataset_name]],
      x = NULL,
      y = "Pearson correlation \n with other cell types"
    ) +
    guides(color = guide_legend(
      nrow = 1, byrow = TRUE, override.aes = list(size = 2, alpha = 1)
    )) +
    # Match Fig. 5c's font family, text sizes, and x-axis label angle.
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = element_text(size = 9),
      axis.title.y = element_text(size = 11),
      # legend.position = if (show_jitter && dataset_name == tail(dataset_include, 1)) "bottom" else "none",
      legend.position = "none",
      legend.text = element_text(size = 9),
      legend.title = element_text(size = 10),
      strip.background = element_rect(fill = "white"),
      strip.text = element_text(size = 10),
      plot.title = element_text(hjust = 0, size = 15),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank()
    )
  plot_list[[dataset_name]] = p
}


plot_grobs = lapply(
  plot_list,
  egg::set_panel_size,
  width = unit(4.5, "cm"),
  height = unit(3.5, "cm")
)

max_plot_width = do.call(
  grid::unit.pmax,
  lapply(plot_grobs, function(g) sum(g$widths))
)

plot_grobs = lapply(plot_grobs, function(g) {
  gtable::gtable_add_cols(
    g,
    widths = max_plot_width - sum(g$widths),
    pos = -1
  )
})

p_out = gridExtra::grid.arrange(
  grobs = plot_grobs,
  ncol = 1
)



## export source data ----

if (export_source_data) {
  if (source_data_prepared) {
    write.table(
      source_data_wide,
      file = source_data_path,
      sep = "\t",
      quote = FALSE,
      na = "NA",
      row.names = FALSE
    )
  }
}


## export figure ----

if (export_figure) {
  ggsave(
    file.path(output_dir, "FigureS5_celltype_pairwise_cor_boxplot.pdf"),
    plot = p_out,
    width = 19.5,
    height = 16.5
  )
}

