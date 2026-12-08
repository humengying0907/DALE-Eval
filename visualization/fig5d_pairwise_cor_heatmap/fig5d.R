# Marker-gene cell-type pairwise Pearson-correlation heatmaps for one dataset

# each tile shows one marker gene's correlation between its assigned target cell type and the displayed comparison cell type
# for the default PBMC_1k1k/config01 settings, the following markers are selected: CD3G (T_cell), NCR1 (NK), MS4A1 (B_cell), FCAR (Myeloid)
# a constant expression profile has zero variance, so its Pearson correlation with another cell type is undefined
# all panels have 16 finite values except TCA, which has 13; its three grey tiles arise from constant profiles across 776 testing samples
# TCA FCAR: constant expression in T_cell (0.14), making the Myeloid–T_cell correlation undefined
# TCA NCR1: constant expression in Myeloid (2.98), making the NK–Myeloid correlation undefined
# TCA MS4A1: constant expression in Myeloid (4.17), making the B_cell–Myeloid correlation undefined

library(dplyr)
library(ggplot2)
library(grid)


## settings ----

# dataset_include = "ROSMAP_AD92_Xiong2023"
dataset_include = "PBMC_1k1k"
config_include = "config01"

# Exactly one marker gene per displayed target cell type. The selected cell
# types are ordered by decreasing mean truth abundance before plotting
# ROSMAP_AD92_Xiong2023 markers
# marker_genes = c(
#   "Exc" = "NPTX1",
#   "Inh" = "GAD2",
#   "Ast" = "AQP4",
#   "Mic" = "CSF1R",
#   "Oli" = "MOBP",
#   "Opc" = "CSPG4",
#   "Vas" = "CLDN5"
# )

# PBMC_1k1k markers
marker_genes = c(
  "T_cell" = "CD3G",
  "NK" = "NCR1",
  "B_cell" = "MS4A1",
  "Myeloid" = "FCAR" # CD89; CD163 is constant in EPICunmix Myeloid
)

# Sources are displayed in this order
source_include = c(
  "Truth",
  "InstaPrism",
  "EPICunmix",
  "bMIND",
  "Unico",
  "ENIGMAtrace",
  "TCA",
  "ENIGMAL2",
  "BLUE",
  "scTAPE"
)

correlation_palette = c(
  "negative" = "#82e807",
  "zero" = "#ffffff",
  "positive" = "#fc90cb"
)

tile_text_size = 2
panel_width_cm = 2.75
panel_height_cm = 2.5
figure_width = 25
figure_height = 4.5

# output_dir = "/Users/humengying0907/Desktop/Visualization/fig5d_pairwise_cor_heatmap"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"


## paths and inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

if (
  length(marker_genes) < 2L ||
  is.null(names(marker_genes)) ||
  anyNA(marker_genes) ||
  any(!nzchar(marker_genes)) ||
  any(!nzchar(names(marker_genes))) ||
  anyDuplicated(names(marker_genes)) ||
  anyDuplicated(marker_genes)
) {
  stop("marker_genes must name one non-empty gene for at least two cell types")
}

if (anyDuplicated(source_include) || !"Truth" %in% source_include) {
  stop("source_include must contain unique sources including Truth")
}

source_repository_module("config_helpers.R", repo_root = repo_root)
source_repository_module("celltype_pairwise_cor_helpers.R", repo_root = repo_root)

read_selected_ctse_rows = function(path, genes, chunk_size = 2000L) {
  con = gzfile(path, open = "rt")
  on.exit(close(con))
  
  header = readLines(con, n = 1L, warn = FALSE)
  sample_names = strsplit(header, "\t", fixed = TRUE)[[1]][-1L]
  values = matrix(
    NA_real_,
    nrow = length(genes),
    ncol = length(sample_names),
    dimnames = list(genes, sample_names)
  )
  found = setNames(rep(FALSE, length(genes)), genes)
  
  repeat {
    lines = readLines(con, n = chunk_size, warn = FALSE)
    if (length(lines) == 0L) {
      break
    }
    
    first_tab = regexpr("\t", lines, fixed = TRUE)
    row_names = substr(lines, 1L, first_tab - 1L)
    selected_lines = which(row_names %in% genes)
    
    for (line_index in selected_lines) {
      gene = row_names[[line_index]]
      fields = strsplit(lines[[line_index]], "\t", fixed = TRUE)[[1]]
      values[gene, ] = as.numeric(fields[-1L])
      found[[gene]] = TRUE
    }
    
    if (all(found)) {
      break
    }
  }
  
  values
}

safe_self_pearson = function(values) {
  values = values[is.finite(values)]
  if (length(values) < 2L) {
    return(NA_real_)
  }
  
  centered_sum_squares = sum((values - mean(values))^2)
  if (!is.finite(centered_sum_squares) || centered_sum_squares <= 0) {
    return(NA_real_)
  }
  
  1
}

config_row = read_deconv_config(config_include, repo_root = repo_root)
eval_config = read_pairwise_eval_config(
  config_include,
  repo_root = repo_root
)
expected_truth_type = eval_config$expected_truth_type[[1]]

performance_slug = paste0(
  config_slug(config_row),
  "__truth-",
  expected_truth_type
)

method_pairwise_dir = file.path(
  repo_root,
  "Benchmarking_obj",
  dataset_include,
  "deconv_performance",
  performance_slug,
  "celltype_pairwise_pearson_cor"
)

truth_pairwise_path = file.path(
  repo_root,
  "Benchmarking_obj",
  dataset_include,
  "deconv_performance",
  paste0("truth_", expected_truth_type),
  "celltype_pairwise_pearson_cor",
  "Z_truth.txt"
)

dataset_info = read_repository_table(
  file.path(
    repo_root,
    "DALE_Eval",
    "configs",
    "benchmark_dataset_info.txt"
  )
)

method_include = setdiff(source_include, "Truth")
method_paths = file.path(
  method_pairwise_dir,
  paste0(method_include, ".txt")
)
names(method_paths) = method_include

missing_method_files = method_include[!file.exists(method_paths)]
if (length(missing_method_files) > 0L) {
  stop(
    "Selected methods do not have pairwise-correlation results for ",
    dataset_include,
    ": ",
    paste(missing_method_files, collapse = ", ")
  )
}

truth_cor = read_pairwise_ctse_matrix(
  truth_pairwise_path,
  label = paste0("truth ", expected_truth_type, " pairwise correlation")
)

method_matrices = lapply(
  method_paths,
  read_pairwise_ctse_matrix,
  label = "method pairwise correlation"
)

pairwise_cor_list = c(list("Truth" = truth_cor), method_matrices)
pairwise_cor_list = pairwise_cor_list[source_include]


## order selected cell types by truth abundance ----

cell_type_meta = dataset_info %>%
  filter(
    dataset == dataset_include,
    cell_type_raw %in% names(marker_genes)
  ) %>%
  group_by(cell_type = cell_type_raw) %>%
  summarise(
    truth_abundance = sum(ct_abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(truth_abundance), cell_type)

missing_cell_types = setdiff(names(marker_genes), cell_type_meta$cell_type)
if (length(missing_cell_types) > 0L) {
  stop(
    "Selected cell types lack truth-abundance annotations: ",
    paste(missing_cell_types, collapse = ", ")
  )
}

cell_type_levels = cell_type_meta$cell_type
marker_genes = marker_genes[cell_type_levels]


## calculate marker-gene self correlations from source CTSE ----

obj_dir = file.path(repo_root, "Benchmarking_obj", dataset_include)
test_info = read_pairwise_test_samples(obj_dir)

source_ctse_dirs = c(
  "Truth" = file.path(obj_dir, "ctse_truth", expected_truth_type),
  setNames(
    file.path(
      obj_dir,
      "deconv_res",
      config_slug(config_row),
      method_include
    ),
    method_include
  )
)
source_ctse_dirs = source_ctse_dirs[source_include]

source_ctse_files = lapply(source_ctse_dirs, function(source_dir) {
  paths = file.path(source_dir, paste0(cell_type_levels, ".txt.gz"))
  names(paths) = cell_type_levels
  paths
})

missing_source_ctse_files = lapply(
  source_ctse_files,
  function(paths) names(paths)[!file.exists(paths)]
)
missing_source_ctse_files = missing_source_ctse_files[
  lengths(missing_source_ctse_files) > 0L
]
if (length(missing_source_ctse_files) > 0L) {
  stop(
    "Selected sources are missing CTSE files: ",
    paste(
      vapply(
        names(missing_source_ctse_files),
        function(source_name) paste0(
          source_name,
          " [",
          paste(missing_source_ctse_files[[source_name]], collapse = ", "),
          "]"
        ),
        character(1)
      ),
      collapse = "; "
    )
  )
}

self_cor_result_list = lapply(source_include, function(source_name) {
  marker_values = lapply(
    source_ctse_files[[source_name]],
    read_selected_ctse_rows,
    genes = unname(marker_genes)
  )
  
  common_samples = Reduce(intersect, lapply(marker_values, colnames))
  common_test_samples = test_info$samples[
    test_info$samples %in% common_samples
  ]
  if (length(common_test_samples) < 2L) {
    stop(source_name, " has fewer than two shared testing samples")
  }
  
  self_cor_matrix = vapply(
    marker_values,
    function(x) apply(
      x[, common_test_samples, drop = FALSE],
      1L,
      safe_self_pearson
    ),
    numeric(length(marker_genes))
  )
  rownames(self_cor_matrix) = unname(marker_genes)
  
  list(
    matrix = self_cor_matrix,
    n_samples = length(common_test_samples),
    samples = common_test_samples
  )
})
names(self_cor_result_list) = source_include

self_cor_matrix_list = lapply(
  self_cor_result_list,
  `[[`,
  "matrix"
)
self_cor_sample_counts = vapply(
  self_cor_result_list,
  `[[`,
  integer(1),
  "n_samples"
)


## construct one marker-gene pairwise matrix per source ----

build_marker_pairwise_matrix = function(source_name) {
  cor_matrix = pairwise_cor_list[[source_name]]
  self_cor_matrix = self_cor_matrix_list[[source_name]]
  pair_table = parse_celltype_pair_names(colnames(cor_matrix))
  available_cell_types = unique(c(
    pair_table$cell_type_a,
    pair_table$cell_type_b
  ))
  
  missing_source_cell_types = setdiff(
    cell_type_levels,
    available_cell_types
  )
  if (length(missing_source_cell_types) > 0L) {
    stop(
      source_name,
      " is missing selected cell types: ",
      paste(missing_source_cell_types, collapse = ", ")
    )
  }
  
  marker_matrix = matrix(
    NA_real_,
    nrow = length(cell_type_levels),
    ncol = length(cell_type_levels),
    dimnames = list(unname(marker_genes), cell_type_levels)
  )
  
  coverage_rows = vector("list", length(cell_type_levels))
  for (i in seq_along(cell_type_levels)) {
    target_cell_type = cell_type_levels[[i]]
    marker_gene = marker_genes[[target_cell_type]]
    gene_available = marker_gene %in% rownames(cor_matrix)
    
    n_pair_columns_found = 0L
    if (gene_available) {
      marker_matrix[i, target_cell_type] = self_cor_matrix[
        marker_gene,
        target_cell_type
      ]
      
      for (comparison_cell_type in setdiff(
        cell_type_levels,
        target_cell_type
      )) {
        pair_match = pair_table$pair[
          (
            pair_table$cell_type_a == target_cell_type &
              pair_table$cell_type_b == comparison_cell_type
          ) |
            (
              pair_table$cell_type_a == comparison_cell_type &
                pair_table$cell_type_b == target_cell_type
            )
        ]
        
        if (length(pair_match) == 1L) {
          pairwise_value = cor_matrix[
            marker_gene,
            pair_match
          ]
          self_cor_defined = is.finite(self_cor_matrix[
            marker_gene,
            c(target_cell_type, comparison_cell_type)
          ])
          if (!all(self_cor_defined)) {
            pairwise_value = NA_real_
          }
          marker_matrix[i, comparison_cell_type] = pairwise_value
          n_pair_columns_found = n_pair_columns_found + 1L
        }
      }
    }
    
    coverage_rows[[i]] = data.frame(
      source = source_name,
      target_cell_type = target_cell_type,
      marker_gene = marker_gene,
      gene_available = gene_available,
      target_self_cor = marker_matrix[i, target_cell_type],
      target_vector_variable = is.finite(
        marker_matrix[i, target_cell_type]
      ),
      n_pair_columns_expected = length(cell_type_levels) - 1L,
      n_pair_columns_found = n_pair_columns_found,
      n_finite_pairwise_values = if (gene_available) {
        sum(is.finite(marker_matrix[
          i,
          setdiff(cell_type_levels, target_cell_type)
        ]))
      } else {
        0L
      },
      stringsAsFactors = FALSE
    )
  }
  
  list(
    matrix = marker_matrix,
    coverage = bind_rows(coverage_rows)
  )
}

pairwise_result_list = lapply(
  source_include,
  build_marker_pairwise_matrix
)
names(pairwise_result_list) = source_include

pairwise_matrix_list = lapply(
  pairwise_result_list,
  `[[`,
  "matrix"
)

gene_coverage = bind_rows(lapply(
  pairwise_result_list,
  `[[`,
  "coverage"
))


## reshape heatmap data ----

heatmap_df = bind_rows(lapply(source_include, function(source_name) {
  marker_matrix = pairwise_matrix_list[[source_name]]
  
  data.frame(
    source = source_name,
    marker_gene = rep(
      rownames(marker_matrix),
      times = ncol(marker_matrix)
    ),
    comparison_cell_type = rep(
      colnames(marker_matrix),
      each = nrow(marker_matrix)
    ),
    pearson_r = as.vector(marker_matrix),
    stringsAsFactors = FALSE
  )
})) %>%
  mutate(
    source = factor(source, levels = source_include),
    target_cell_type = names(marker_genes)[
      match(marker_gene, unname(marker_genes))
    ],
    marker_gene = factor(
      marker_gene,
      levels = rev(unname(marker_genes))
    ),
    comparison_cell_type = factor(
      comparison_cell_type,
      levels = cell_type_levels
    )
  )


## heatmaps ----

heatmap_plot_list = lapply(source_include, function(source_name) {
  source_df = heatmap_df %>% filter(source == source_name)
  
  p = ggplot(
    source_df,
    aes(
      x = comparison_cell_type,
      y = marker_gene,
      fill = pearson_r
    )
  ) +
    geom_tile(color = "white") +
    geom_text(
      aes(label = ifelse(is.finite(pearson_r), round(pearson_r, 1), "")),
      size = tile_text_size
    ) +
    scale_fill_gradient2(
      limits = c(-1, 1),
      low = correlation_palette[["negative"]],
      mid = correlation_palette[["zero"]],
      high = correlation_palette[["positive"]],
      midpoint = 0,
      oob = scales::squish,
      na.value = "grey90",
      name = "Pairwise\ncorrelation"
    ) +
    ggtitle(source_name) +
    labs(x = NULL, y = NULL) +
    guides(
      fill = guide_colorbar(
        barwidth = unit(3, "mm"),
        barheight = unit(23, "mm"),
        ticks.linewidth = 0.3
      )
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 12),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
      axis.text.y = element_text(size = 9),
      panel.grid = element_blank(),
      legend.text = element_text(size = 6),
      legend.title = element_text(size = 7)
    )
  
  if (source_name != tail(source_include, 1)) {
    p = p + guides(fill = "none")
  }
  
  p
})
names(heatmap_plot_list) = source_include

p_out = gridExtra::grid.arrange(
  grobs = lapply(
    heatmap_plot_list,
    egg::set_panel_size,
    width = unit(panel_width_cm, "cm"),
    height = unit(panel_height_cm, "cm")
  ),
  nrow = 1,
  top = dataset_include
)

rm(
  config_row, eval_config, performance_slug,
  method_pairwise_dir, truth_pairwise_path, dataset_info, method_include,
  method_paths, missing_method_files, truth_cor, method_matrices,
  pairwise_cor_list, missing_cell_types, cell_type_levels,
  obj_dir, test_info, source_ctse_dirs, source_ctse_files,
  missing_source_ctse_files, self_cor_result_list, pairwise_result_list
)


## export figure ----

ggsave(
  file.path(output_dir, "fig5d.pdf"),
  plot = p_out,
  width = figure_width,
  height = figure_height
)


## export source data ----

source_data_dir = file.path(repo_root, "visualization", "Source_data")

source_data = heatmap_df %>%
  select(marker_gene, target_cell_type, comparison_cell_type, source, pearson_r) %>%
  tidyr::pivot_wider(
    names_from = source,
    values_from = pearson_r
  )

write.table(
  source_data,
  file = file.path(source_data_dir, "fig5d_source_data.txt"),
  sep = "\t",
  quote = F,
  row.names = FALSE
)
