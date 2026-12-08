# Association between independent-reference gene specificity and gene-level CTSE performance 

# each heatmap tile shows R^2 for one dataset-cell_type-method combination
# R^2 is the squared Pearson correlation across genes between gene specificity and gene-level CTSE Spearman correlations
# gene specificity uses the focal cell type's limma coefficient from an independent-reference one-versus-rest DE comparison
# each method or baseline uses its own overlapping genes with finite specificity and finite gene correlations, restricted to genes in the bulk-baseline table
# all overlapping genes are considered, without top n selection
# note: fig2c uses one shared gene set across its displayed panels, so R^2 values can differ for the same dataset, cell type, and method

# the heatmap contains 44 dataset-cell_type rows from seven datasets
# CIBERSORTx has 39 finite tiles: missing four PBMC_1k1k cell types and undefined correlations for LUAD_Kim2020_DC
# right concordance bar: mean across methods of Pearson correlations between each method's and bulk_regressed's gene-level correlation profiles
# right avg_gene_cor bar: mean of available method and bulk-baseline average gene correlations, each calculated over its own full correlation table
# cell-type abundance shows the mean truth cell fraction
# bulk_regressed denotes bulk regressed on config01 InstaPrism-inferred fractions
# gene counts used for each R^2 are recorded as n_genes_R2 in visualization/Source_data/figS2_source_data.txt

library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(grid)


## settings ----

config_include = "config01"
truth_type_include = "meancpm"

dataset_include = c(
  "BRCA_Bassez2021",
  "CRC_Pelka2021",
  "LUAD_Kim2020",
  "PBMC_1k1k",
  "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023",
  "ROSMAP_AD92_Xiong2023"
)

dataset_labels = c(
  "BRCA_Bassez2021" = "BRCA_Bassez2021",
  "CRC_Pelka2021" = "CRC_Pelka2021",
  "LUAD_Kim2020" = "LUAD_Kim2020",
  "PBMC_1k1k" = "PBMC_1k1k",
  "PBMC_Perez2022" = "PBMC_Perez2022",
  "ROSMAP_AD430_Mathys2023" = "Brain_Mathys2023",
  "ROSMAP_AD92_Xiong2023" = "Brain_Xiong2023"
)

# Methods are followed by the two bulk baselines.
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

baseline_labels = c("bulk", "bulk_regressed")
method_levels = c(method_include, baseline_labels)
tissue_levels = c("Blood", "Brain", "Tumor")

dataset_palette = c(
  "BRCA_Bassez2021" = "#ed7471",
  "CRC_Pelka2021" = "#f4a52e",
  "LUAD_Kim2020" = "#9bba43",
  "PBMC_1k1k" = "#758fb0",
  "PBMC_Perez2022" = "#82ced2",
  "Brain_Mathys2023" = "#E1D4E6",
  "Brain_Xiong2023" = "#F8B9C2"
)

figure_width = 16
figure_height = 15
heatmap_width_cm = length(method_levels)
heatmap_height_cm = 19

# output_dir = "/Users/humengying0907/Desktop/Visualization/FigureS2_gene_specificity_R2"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

export_source_data = TRUE
export_figure = T


## paths and inputs ----

# Run from the repository root or visualization/FigureS2_gene_specificity_R2.
repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)
source_data_dir = file.path(repo_root, "visualization", "Source_data")
source_data_path = file.path(source_data_dir, "figS2_source_data.txt")

dataset_info = read_repository_table(
  file.path(
    repo_root,
    "DALE_Eval",
    "configs",
    "benchmark_dataset_info.txt"
  )
)


## helpers ----

finite_mean = function(x) {
  x = x[is.finite(x)]
  if (length(x) == 0) {
    return(NA_real_)
  }
  mean(x)
}

pairwise_pearson = function(x, y) {
  if (is.null(x) || is.null(y)) {
    return(NA_real_)
  }

  common_genes = intersect(names(x), names(y))
  keep = is.finite(x[common_genes]) & is.finite(y[common_genes])
  x = x[common_genes][keep]
  y = y[common_genes][keep]

  if (length(x) < 2 || sd(x) == 0 || sd(y) == 0) {
    return(NA_real_)
  }

  cor(x, y, method = "pearson")
}


## load or calculate source data ----

source_data_exists = file.exists(source_data_path)

if (source_data_exists) {
  r2_summary = read_repository_table(source_data_path)

  # Restore internal plotting identifiers omitted from the source-data export.
  r2_summary = r2_summary %>%
    left_join(
      dataset_info %>% select(dataset, cell_type, cell_type_raw),
      by = c("dataset", "cell_type")
    ) %>%
    mutate(
      dataset_label = unname(dataset_labels[dataset]),
      ct_id = paste(dataset, cell_type_raw, sep = "__")
    )
} else {
  source_repository_module("config_helpers.R", repo_root = repo_root)

  ## gene-correlation and specificity inputs ----

  config_row = read_deconv_config(
    config_include,
    repo_root = repo_root
  )

  performance_slug = paste0(
    config_slug(config_row),
    "__truth-",
    truth_type_include
  )

  normalization_suffix = if (
    tolower(config_row$bulk_normalization[[1]]) == "cpm"
  ) {
    ""
  } else {
    paste0("__norm-", config_row$bulk_normalization[[1]])
  }

  baseline_id = paste0(
    "bulk-",
    config_row$bulk_input[[1]],
    normalization_suffix
  )

  baseline_files = c(
    "bulk" = paste0(
      "truth-", truth_type_include,
      "__", baseline_id,
      ".txt"
    ),
    "bulk_regressed" = paste0(
      "truth-", truth_type_include,
      "__", baseline_id,
      "__regress-", config_row$frac_input[[1]],
      "_", config_include,
      ".txt"
    )
  )

  ref_assignment = read_repository_table(
    file.path(
      repo_root,
      "DALE_Eval",
      "configs",
      "benchmark_ref_assignment.txt"
    )
  )

  cell_type_mapping = read_repository_table(
    file.path(
      repo_root,
      "Indep_scReference",
      "cell_type_mapping.txt"
    )
  )


  ## gene-specificity R2 values ----

  r2_rows = list()

  for (dataset in dataset_include) {
    method_cor_dir = file.path(
      repo_root,
      "Benchmarking_obj",
      dataset,
      "deconv_performance",
      performance_slug,
      "spearman_cor"
    )

    method_paths = setNames(
      file.path(method_cor_dir, paste0(method_include, ".txt")),
      method_include
    )

    available_methods = names(method_paths)[file.exists(method_paths)]
    cor_mat_list = lapply(
      method_paths[available_methods],
      read_numeric_matrix
    )
    names(cor_mat_list) = available_methods

    baseline_cor_dir = file.path(
      repo_root,
      "Benchmarking_obj",
      dataset,
      "deconv_performance",
      "bulk_baseline",
      "spearman_cor"
    )

    for (baseline in baseline_labels) {
      cor_mat_list[[baseline]] = read_numeric_matrix(file.path(
        baseline_cor_dir,
        baseline_files[[baseline]]
      ))
    }

    indep_ref = ref_assignment$indep_ref[
      ref_assignment$dataset == dataset
    ]

    limma_top_genes = read_numeric_matrix(
      file.path(
        repo_root,
        "Indep_scReference",
        indep_ref,
        "limma_top_genes.csv"
      ),
      sep = ","
    )

    dataset_mapping = cell_type_mapping[
      cell_type_mapping$dataset == dataset &
        cell_type_mapping$indep_ref == indep_ref,
      ,
      drop = FALSE
    ]

    # Use InstaPrism cell types and restrict specificity statistics to bulk genes.
    cell_types_raw = colnames(cor_mat_list[["InstaPrism"]])
    bulk_genes = rownames(cor_mat_list[["bulk"]])

    for (cell_type_raw in cell_types_raw) {
      limma_cell_type = dataset_mapping$indep_ref_cell_type[
        match(cell_type_raw, dataset_mapping$target_cell_type)
      ]

      if (
        is.na(limma_cell_type) &&
          cell_type_raw %in% colnames(limma_top_genes)
      ) {
        limma_cell_type = cell_type_raw
      }

      if (is.na(limma_cell_type)) {
        stop(
          "No independent-reference specificity column for ",
          dataset,
          " / ",
          cell_type_raw
        )
      }

      limma_statistics = limma_top_genes[, limma_cell_type]
      names(limma_statistics) = rownames(limma_top_genes)
      limma_statistics = limma_statistics[
        names(limma_statistics) %in% bulk_genes
      ]

      cor_vectors = setNames(vector("list", length(method_levels)), method_levels)

      for (method in method_levels) {
        cor_mat = cor_mat_list[[method]]
        if (!is.null(cor_mat) && cell_type_raw %in% colnames(cor_mat)) {
          cor_vectors[[method]] = cor_mat[, cell_type_raw]
          names(cor_vectors[[method]]) = rownames(cor_mat)
        }
      }

      method_avg_cor = vapply(
        cor_vectors,
        finite_mean,
        numeric(1)
      )

      concordance_by_method = vapply(
        method_include,
        function(method) {
          pairwise_pearson(
            cor_vectors[["bulk_regressed"]],
            cor_vectors[[method]]
          )
        },
        numeric(1)
      )

      concordance_score = finite_mean(concordance_by_method)
      ct_avg_cor = finite_mean(method_avg_cor)

      annotation_row = dataset_info[
        dataset_info$dataset == dataset &
          dataset_info$cell_type_raw == cell_type_raw,
        ,
        drop = FALSE
      ]

      if (nrow(annotation_row) != 1) {
        stop(
          "Expected one benchmark annotation row for ",
          dataset,
          " / ",
          cell_type_raw
        )
      }

      for (method in method_levels) {
        cor_values = cor_vectors[[method]]
        common_genes = if (is.null(cor_values)) {
          character(0)
        } else {
          intersect(names(limma_statistics), names(cor_values))
        }

        finite_genes = common_genes[
          is.finite(limma_statistics[common_genes]) &
            is.finite(cor_values[common_genes])
        ]

        r2_value = if (
          length(finite_genes) < 2 ||
            sd(limma_statistics[finite_genes]) == 0 ||
            sd(cor_values[finite_genes]) == 0
        ) {
          NA_real_
        } else {
          cor(
            limma_statistics[finite_genes],
            cor_values[finite_genes],
            method = "pearson"
          )^2
        }

        r2_rows[[length(r2_rows) + 1L]] = data.frame(
          dataset = dataset,
          dataset_label = unname(dataset_labels[dataset]),
          cell_type_raw = cell_type_raw,
          cell_type = annotation_row$cell_type[[1]],
          tissue = annotation_row$tissue[[1]],
          ct_abundance = annotation_row$ct_abundance[[1]],
          method = method,
          R2 = r2_value,
          n_genes_R2 = length(finite_genes),
          avg_cor = unname(method_avg_cor[method]),
          concordance_score = concordance_score,
          ct_avg_cor = ct_avg_cor,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  r2_summary = bind_rows(r2_rows)
  r2_summary$ct_id = paste(
    r2_summary$dataset,
    r2_summary$cell_type_raw,
    sep = "__"
  )

  rm(r2_rows)
}


## heatmap data ----

ct_annotation = r2_summary %>%
  distinct(
    ct_id,
    dataset,
    dataset_label,
    cell_type_raw,
    cell_type,
    tissue,
    ct_abundance,
    concordance_score,
    ct_avg_cor
  )

ct_annotation$dataset_order = factor(
  ct_annotation$dataset,
  levels = dataset_include
)

ct_annotation = ct_annotation %>%
  arrange(dataset_order, desc(ct_abundance))

ct_annotation$tissue = factor(
  ct_annotation$tissue,
  levels = tissue_levels
)

ct_annotation$dataset_label = factor(
  ct_annotation$dataset_label,
  levels = unname(dataset_labels[dataset_include])
)

R2_wide = r2_summary %>%
  select(ct_id, method, R2) %>%
  distinct() %>%
  pivot_wider(names_from = method, values_from = R2)

R2_mat = as.matrix(R2_wide[, method_levels, drop = FALSE])
rownames(R2_mat) = R2_wide$ct_id
R2_mat = R2_mat[ct_annotation$ct_id, , drop = FALSE]

stopifnot(identical(rownames(R2_mat), ct_annotation$ct_id))

plot_source = r2_summary %>%
  arrange(match(ct_id, ct_annotation$ct_id), match(method, method_levels))

rm(R2_wide)


## heatmap ----

h = Heatmap(
  R2_mat,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  na_col = "#c5c5c5",
  row_split = ct_annotation$tissue,
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (!is.na(R2_mat[i, j])) {
      grid.text(
        round(R2_mat[i, j], 2),
        x,
        y,
        gp = gpar(fontsize = 8)
      )
    }
  },
  col = colorRamp2(c(0, 0.5), c("#ffebeb", "#ff4e4e")),
  row_names_side = "left",
  column_names_rot = 45,
  name = "R2",
  row_labels = ct_annotation$cell_type,
  column_names_gp = gpar(fontsize = 10),
  row_names_gp = gpar(fontsize = 9),
  width = unit(heatmap_width_cm, "cm"),
  height = unit(heatmap_height_cm, "cm"),
  left_annotation = rowAnnotation(
    dataset = ct_annotation$dataset_label,
    col = list(dataset = dataset_palette),
    annotation_name_rot = 45,
    annotation_name_gp = gpar(fontsize = 9)
  ),
  right_annotation = rowAnnotation(
    ct_abundance = ct_annotation$ct_abundance,
    concordance = anno_barplot(
      ct_annotation$concordance_score,
      border = TRUE,
      gp = gpar(fill = "#eaeaea"),
      bar_width = 1,
      add_numbers = FALSE,
      width = unit(1.5, "cm"),
      axis_param = list(
        at = NULL,
        labels_rot = 270
      )
    ),
    avg_gene_cor = anno_barplot(
      ct_annotation$ct_avg_cor,
      border = TRUE,
      gp = gpar(fill = "#eaeaea"),
      bar_width = 1,
      add_numbers = FALSE,
      width = unit(1.5, "cm"),
      axis_param = list(
        at = NULL,
        labels_rot = 270
      )
    ),
    col = list(
      ct_abundance = colorRamp2(
        range(ct_annotation$ct_abundance, na.rm = TRUE),
        c("#eff4e0", "#8cbc07")
      )
    ),
    annotation_name_rot = 270,
    annotation_name_gp = gpar(fontsize = 9)
  )
)


## export source data ----

# One row per dataset/cell type/method, including missing R2 values and their finite-gene counts.
# Keep plotting identifiers in memory and export only the reported values and annotations.
plot_source = plot_source %>%
  select(
    dataset,
    cell_type,
    tissue,
    ct_abundance,
    method,
    R2,
    n_genes_R2,
    avg_cor,
    concordance_score,
    ct_avg_cor
  )

if (export_source_data && !source_data_exists) {
  write.table(
    plot_source,
    source_data_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
}


## export figure ----

if (export_figure) {
  pdf(
    file.path(output_dir, "FigureS2_gene_specificity_R2.pdf"),
    width = figure_width,
    height = figure_height
  )
  draw(
    h,
    heatmap_legend_side = "bottom",
    annotation_legend_side = "bottom"
  )
  dev.off()
}
