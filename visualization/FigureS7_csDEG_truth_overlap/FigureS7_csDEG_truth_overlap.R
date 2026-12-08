# Overlap of inferred and truth csDEGs in PBMC_Perez2022 (config02)

# upregulated and downregulated calls are shown separately for SLE versus Healthy
# counts show Truth only / shared / Inferred only
# Jaccard = shared / (Truth only + shared + Inferred only)

# truth DEG counts, in order: T_cell / Myeloid / B_cell / NK
# upregulated: 2,137 / 2,043 / 533 / 668
# downregulated: 1,943 / 2,440 / 576 / 614

library(dplyr)
library(ggplot2)


## settings ----

dataset_include = "PBMC_Perez2022"
direction_include = c("up", "down")
direction_labels = c("up" = "Upregulated", "down" = "Downregulated")

family_include = c("Two-stage", "Direct")

# Inclusion is editable; plotting order is set from decreasing abundance below,
# matching Fig. 6b.
cell_type_include = c(
  "B_cell",
  "Myeloid",
  "NK",
  "T_cell"
)

cell_type_labels = c(
  "B_cell" = "B cell",
  "Myeloid" = "Myeloid",
  "NK" = "NK",
  "T_cell" = "T cell"
)

# Match the truth universe used by Fig. 6b. Truth csDEGs outside the
# independent-reference gene universe do not enter these overlaps.
truth_universe_include = c(
  "Direct" = "truth_q_evaluable_indep_ref",
  "Two-stage" = "truth_q_evaluable_indep_ref"
)

# Fig. 6b's realized family-wise average-rank order. This vector also controls
# which results are plotted and may be edited to select or reorder rows.
result_order = c(
  "Two-stage: ENIGMAtrace",
  "Two-stage: Unico",
  "Two-stage: InstaPrism",
  "Two-stage: bMIND",
  "Two-stage: TCA",
  "Two-stage: EPICunmix",
  "Two-stage: CIBERSORTx",
  "Two-stage: ENIGMAL2",
  "Two-stage: scTAPE",
  "Two-stage: BLUE",
  "Direct: ENIGMAtrace",
  "Direct: ENIGMAL2",
  "Direct: bMIND"
)

# TRUE scales areas to counts, sharing one scale across methods within each
# direction/cell type. FALSE uses the same two-circle geometry in every panel.
scale_circle_areas = TRUE

truth_fill = "#80CDC1"
method_fill = "#FC8D62"
circle_alpha = 0.62
circle_outline = "black"
circle_linewidth = 0.35

scaled_max_radius = 0.68
empty_set_radius = 0.08
nonoverlap_gap = 0.08
fixed_circle_radius = 0.68
fixed_center_distance = 0.82
circle_polygon_points = 181L

jaccard_digits = 2L
count_text_size = 2.7
set_label_text_size = 2.7
jaccard_text_size = 2.7

# Keep the set names apart even when circle centers nearly coincide.
set_label_x = c("Truth" = -0.70, "Inferred" = 0.70)
set_label_y = 0.88

panel_width_cm = 4.5
panel_height_cm = 3
panel_x_limits = c(-1.55, 1.55)
panel_y_limits = c(-1.03, 1.03)

# Fraction of each radius used to move its exclusive count outward.
# The minimum gap also separates counts when one circle is very small.
exclusive_count_offset = 1
count_label_min_gap = 0.40
jaccard_y = -0.91


# output_dir = "/Users/humengying0907/Desktop/Visualization/FigureS7_csDEG_truth_overlap"
# dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir = "./"

export_figure = TRUE
export_source_data = TRUE


## repository inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)
source_data_dir = file.path(repo_root, "visualization", "Source_data")

de_summary = bind_rows(lapply(direction_include, function(direction_name) {
  read_repository_table(
    file.path(
      repo_root,
      "benchmark_summary",
      "DE_summary",
      paste0("DEG_call_agreement_summary_", direction_name, ".tsv")
    )
  ) %>%
    mutate(direction = direction_name)
}))

dataset_info = read_repository_table(
  file.path(
    repo_root,
    "DALE_Eval",
    "configs",
    "benchmark_dataset_info.txt"
  )
)

cell_type_abundance = dataset_info %>%
  filter(
    dataset == dataset_include,
    cell_type %in% cell_type_include
  ) %>%
  distinct(cell_type, ct_abundance) %>%
  arrange(desc(ct_abundance))

cell_type_order = cell_type_abundance$cell_type


## PBMC result selection ----

plot_source = de_summary %>%
  filter(
    dataset == dataset_include,
    compared_family %in% family_include,
    compared_result %in% result_order,
    cell_type %in% cell_type_order,
    truth_universe_type == unname(
      truth_universe_include[compared_family]
    )
  )

expected_panels = expand.grid(
  direction = direction_include,
  compared_result = result_order,
  cell_type = cell_type_order,
  stringsAsFactors = FALSE
)

available_panels = plot_source %>%
  count(direction, compared_result, cell_type, name = "n_rows")

missing_panels = expected_panels %>%
  anti_join(
    available_panels,
    by = c("direction", "compared_result", "cell_type")
  )
duplicate_panels = available_panels %>%
  filter(n_rows != 1L)

if (nrow(missing_panels) > 0L || nrow(duplicate_panels) > 0L) {
  stop(
    "Expected one summary row for every selected direction, result, and cell type"
  )
}

panel_df = plot_source %>%
  transmute(
    dataset,
    direction,
    compared_family,
    compared_method,
    compared_result,
    cell_type,
    truth_universe_type,
    n_truth_universe,
    truth_only = n_missed_truth_deg,
    shared = n_shared_deg,
    method_only = n_result_only_deg,
    truth_total = n_truth_sig,
    method_total = n_result_sig_in_truth_universe,
    call_jaccard,
    truth_indep_ref_tested_coverage,
    coverage_warning
  )

invalid_counts = panel_df %>%
  filter(
    truth_total != truth_only + shared |
      method_total != method_only + shared
  )
if (nrow(invalid_counts) > 0L) {
  stop("The summary counts do not form valid two-set overlaps")
}

panel_df = panel_df %>%
  mutate(
    direction = factor(direction, levels = direction_include),
    compared_result = factor(
      compared_result,
      levels = result_order
    ),
    cell_type = factor(
      cell_type,
      levels = cell_type_order
    )
  ) %>%
  arrange(direction, compared_result, cell_type)

truth_call_counts = panel_df %>%
  distinct(direction, cell_type, truth_total)

if (anyDuplicated(truth_call_counts[, c("direction", "cell_type")])) {
  stop("Use a common truth universe so truth totals agree across methods")
}

# View(truth_call_counts)
# Number of truth csDEG calls, shared by all methods within each cell type.
# Cell type      Upregulated  Downregulated
# T_cell              2,137          1,943
# Myeloid             2,043          2,440
# B_cell                533            576
# NK                    668            614

# The largest set in each column determines one common radius scale.
circle_scales = panel_df %>%
  group_by(direction, cell_type) %>%
  summarise(
    max_set_count = max(c(truth_total, method_total)),
    .groups = "drop"
  ) %>%
  mutate(
    radius_scale = scaled_max_radius / sqrt(pmax(max_set_count, 1) / pi)
  )

panel_df = panel_df %>%
  left_join(circle_scales, by = c("direction", "cell_type"))


## two-circle geometry helpers ----

circle_overlap_area = function(distance, radius_a, radius_b) {
  if (radius_a <= 0 || radius_b <= 0) {
    return(0)
  }
  if (distance >= radius_a + radius_b) {
    return(0)
  }
  if (distance <= abs(radius_a - radius_b)) {
    return(pi * min(radius_a, radius_b)^2)
  }

  cosine_a = (
    distance^2 + radius_a^2 - radius_b^2
  ) / (2 * distance * radius_a)
  cosine_b = (
    distance^2 + radius_b^2 - radius_a^2
  ) / (2 * distance * radius_b)
  cosine_a = max(-1, min(1, cosine_a))
  cosine_b = max(-1, min(1, cosine_b))

  triangle_term = (
    -distance + radius_a + radius_b
  ) * (
    distance + radius_a - radius_b
  ) * (
    distance - radius_a + radius_b
  ) * (
    distance + radius_a + radius_b
  )

  radius_a^2 * acos(cosine_a) +
    radius_b^2 * acos(cosine_b) -
    0.5 * sqrt(max(0, triangle_term))
}

solve_circle_distance = function(area_a, area_b, overlap_area) {
  radius_a = sqrt(area_a / pi)
  radius_b = sqrt(area_b / pi)

  if (area_a <= 0 || area_b <= 0 || overlap_area <= 0) {
    return(radius_a + radius_b)
  }
  if (overlap_area >= min(area_a, area_b)) {
    return(abs(radius_a - radius_b))
  }

  uniroot(
    function(distance) {
      circle_overlap_area(distance, radius_a, radius_b) -
        overlap_area
    },
    interval = c(
      abs(radius_a - radius_b),
      radius_a + radius_b
    )
  )$root
}

build_panel_layout = function(truth_total, method_total, shared, radius_scale) {
  if (scale_circle_areas) {
    raw_truth_radius = sqrt(truth_total / pi)
    raw_method_radius = sqrt(method_total / pi)
    truth_radius = raw_truth_radius * radius_scale
    method_radius = raw_method_radius * radius_scale

    if (raw_truth_radius > 0 && raw_method_radius > 0) {
      center_distance = solve_circle_distance(
        truth_total,
        method_total,
        shared
      ) * radius_scale
      if (shared == 0) {
        center_distance = center_distance + nonoverlap_gap
      }
    } else {
      truth_radius = if (
        raw_truth_radius > 0
      ) truth_radius else empty_set_radius
      method_radius = if (
        raw_method_radius > 0
      ) method_radius else empty_set_radius
      center_distance = truth_radius + method_radius + nonoverlap_gap
    }
  } else {
    truth_radius = fixed_circle_radius
    method_radius = fixed_circle_radius
    center_distance = fixed_center_distance
  }

  truth_center_x = 0
  method_center_x = center_distance
  left_edge = min(
    truth_center_x - truth_radius,
    method_center_x - method_radius
  )
  right_edge = max(
    truth_center_x + truth_radius,
    method_center_x + method_radius
  )
  horizontal_center = (left_edge + right_edge) / 2
  truth_center_x = truth_center_x - horizontal_center
  method_center_x = method_center_x - horizontal_center

  shared_center_x = if (
    shared > 0 &&
      center_distance <= abs(truth_radius - method_radius)
  ) {
    if (truth_radius <= method_radius) {
      truth_center_x
    } else {
      method_center_x
    }
  } else {
    (truth_center_x + method_center_x) / 2
  }

  data.frame(
    truth_center_x = truth_center_x,
    method_center_x = method_center_x,
    truth_radius = truth_radius,
    method_radius = method_radius,
    truth_only_x = min(
      truth_center_x - exclusive_count_offset * truth_radius,
      shared_center_x - count_label_min_gap
    ),
    shared_x = shared_center_x,
    method_only_x = max(
      method_center_x + exclusive_count_offset * method_radius,
      shared_center_x + count_label_min_gap
    ),
    stringsAsFactors = FALSE
  )
}


## panel layouts and plotting data ----

layout_rows = vector("list", nrow(panel_df))
circle_rows = vector("list", nrow(panel_df) * 2L)
circle_index = 0L
theta_values = seq(0, 2 * pi, length.out = circle_polygon_points)

for (i in seq_len(nrow(panel_df))) {
  panel_row = panel_df[i, , drop = FALSE]
  panel_layout = build_panel_layout(
    truth_total = panel_row$truth_total,
    method_total = panel_row$method_total,
    shared = panel_row$shared,
    radius_scale = panel_row$radius_scale
  )

  layout_rows[[i]] = cbind(panel_row, panel_layout)

  circle_index = circle_index + 1L
  circle_rows[[circle_index]] = data.frame(
    direction = panel_row$direction,
    compared_result = panel_row$compared_result,
    cell_type = panel_row$cell_type,
    set_type = "Truth",
    x = panel_layout$truth_center_x +
      panel_layout$truth_radius * cos(theta_values),
    y = panel_layout$truth_radius * sin(theta_values),
    stringsAsFactors = FALSE
  )

  circle_index = circle_index + 1L
  circle_rows[[circle_index]] = data.frame(
    direction = panel_row$direction,
    compared_result = panel_row$compared_result,
    cell_type = panel_row$cell_type,
    set_type = "Inferred",
    x = panel_layout$method_center_x +
      panel_layout$method_radius * cos(theta_values),
    y = panel_layout$method_radius * sin(theta_values),
    stringsAsFactors = FALSE
  )
}

venn_layout = bind_rows(layout_rows)
circle_df = bind_rows(circle_rows) %>%
  mutate(
    direction = factor(direction, levels = direction_include),
    compared_result = factor(
      compared_result,
      levels = result_order
    ),
    cell_type = factor(
      cell_type,
      levels = cell_type_order
    ),
    set_type = factor(
      set_type,
      levels = c("Truth", "Inferred")
    )
  )

count_label_df = bind_rows(
  venn_layout %>%
    transmute(
      direction,
      compared_result,
      cell_type,
      region = "Truth only",
      x = truth_only_x,
      y = 0,
      label = as.character(truth_only)
    ),
  venn_layout %>%
    transmute(
      direction,
      compared_result,
      cell_type,
      region = "Shared",
      x = shared_x,
      y = 0,
      label = as.character(shared)
    ),
  venn_layout %>%
    transmute(
      direction,
      compared_result,
      cell_type,
      region = "Inferred only",
      x = method_only_x,
      y = 0,
      label = as.character(method_only)
    )
)

set_label_df = bind_rows(
  venn_layout %>%
    transmute(
      direction,
      compared_result,
      cell_type,
      x = set_label_x[["Truth"]],
      y = set_label_y,
      label = "Truth"
    ),
  venn_layout %>%
    transmute(
      direction,
      compared_result,
      cell_type,
      x = set_label_x[["Inferred"]],
      y = set_label_y,
      label = "Inferred"
    )
)

jaccard_format = paste0(
  "Jaccard = %.",
  jaccard_digits,
  "f"
)
jaccard_label_df = venn_layout %>%
  transmute(
    direction,
    compared_result,
    cell_type,
    x = 0,
    y = jaccard_y,
    label = sprintf(jaccard_format, call_jaccard)
  )

result_labels = setNames(
  ifelse(
    startsWith(result_order, "Two-stage: "),
    sub("Two-stage: ", "", result_order, fixed = TRUE),
    sub("Direct: ", "Direct ", result_order, fixed = TRUE)
  ),
  result_order
)


## overlap grid ----

# Layer subsets inherit the plot data, so the same construction serves both directions.
plot_df = bind_rows(
  circle_df %>% mutate(plot_element = "circle"),
  set_label_df %>% mutate(plot_element = "set_label"),
  count_label_df %>% mutate(plot_element = "count_label"),
  jaccard_label_df %>% mutate(plot_element = "jaccard_label")
)

p = ggplot(
  filter(plot_df, direction == "up"),
  aes(x = x, y = y)
) +
  geom_polygon(
    data = function(data) filter(data, plot_element == "circle"),
    aes(
      group = interaction(
        direction,
        compared_result,
        cell_type,
        set_type,
        drop = TRUE
      ),
      fill = set_type
    ),
    color = circle_outline,
    linewidth = circle_linewidth,
    alpha = circle_alpha
  ) +
  geom_text(
    data = function(data) filter(data, plot_element == "set_label"),
    aes(label = label),
    size = set_label_text_size,
    fontface = "bold"
  ) +
  geom_text(
    data = function(data) filter(data, plot_element == "count_label"),
    aes(label = label),
    size = count_text_size
  ) +
  geom_text(
    data = function(data) filter(data, plot_element == "jaccard_label"),
    aes(label = label),
    size = jaccard_text_size
  ) +
  facet_grid(
    rows = vars(compared_result),
    cols = vars(cell_type),
    labeller = labeller(
      compared_result = result_labels,
      cell_type = cell_type_labels
    ),
    switch = "y",
    drop = FALSE
  ) +
  scale_fill_manual(
    values = c(
      "Truth" = truth_fill,
      "Inferred" = method_fill
    ),
    guide = "none",
    drop = FALSE
  ) +
  coord_fixed(
    xlim = panel_x_limits,
    ylim = panel_y_limits,
    clip = "off"
  ) +
  theme_void() +
  theme(
    panel.border = element_rect(
      color = "gray70",
      fill = NA,
      linewidth = 0.35
    ),
    panel.spacing = grid::unit(1.2, "mm"),
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.x = element_text(size = 12, face = "plain"),
    strip.text.y.left = element_text(
      angle = 0,
      hjust = 1,
      size = 12
    ),
    plot.margin = margin(6, 6, 6, 6)
  )

p_up = p + labs(title = paste(dataset_include, direction_labels[["up"]], "csDEG overlap"))
p_down = p + filter(plot_df, direction == "down") +
  labs(title = paste(dataset_include, direction_labels[["down"]], "csDEG overlap"))

p_up_out = gridExtra::grid.arrange(
  grobs = lapply(
    list(p_up),
    egg::set_panel_size,
    width = grid::unit(panel_width_cm, "cm"),
    height = grid::unit(panel_height_cm, "cm")
  ),ncol = 1
)

p_down_out = gridExtra::grid.arrange(
  grobs = lapply(
    list(p_down),
    egg::set_panel_size,
    width = grid::unit(panel_width_cm, "cm"),
    height = grid::unit(panel_height_cm, "cm")
  ),ncol = 1
)

rm(
  dataset_info,
  expected_panels, available_panels, missing_panels,
  duplicate_panels, invalid_counts, layout_rows, circle_rows,
  circle_index, theta_values, panel_row, panel_layout,
  jaccard_format, result_labels
)


## export source data ----

# One row per direction/result/cell type; counts reproduce each Venn panel.
source_data = panel_df %>%
  select(
    dataset, direction, compared_family, compared_method,
    cell_type,truth_total, method_total, truth_only, shared, method_only, call_jaccard
  )

if (export_source_data) {
  write.table(
    source_data,
    file = file.path(source_data_dir, "figS7_source_data.txt"),
    sep = "\t",
    quote = FALSE,
    na = "NA",
    row.names = FALSE
  )
}


## export figures ----

# Export the assembled panels using the chosen page dimensions.
if (export_figure) {
  ggsave(
    filename = file.path(
      output_dir,
      "FigureS7_csDEG_truth_overlap_up.pdf"
    ),
    plot = p_up_out,
    width = 10,
    height = 20
    )
  
  ggsave(
    filename = file.path(
      output_dir,
      "FigureS7_csDEG_truth_overlap_down.pdf"
    ),
    plot = p_down_out,
    width = 10,
    height = 20
  )
}
