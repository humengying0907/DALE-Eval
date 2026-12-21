# Changes in cell-type fractions and gene expression prediction accuracy

# each panel shows the 40 dataset-cell type pairs with finite Figure 3b values in both settings
# x shows the mean ground-truth RNA fraction (config02) minus the mean cell fraction (config01)
# both fractions are averaged across all test samples and the difference is in percentage points
# y shows config02 minus config01 for the mean gene-wise Spearman correlation across samples
# each mean uses eligible top 1,000 independent-reference markers with finite correlations in that setting
# fraction-regressed bulk uses the InstaPrism fractions inferred separately for each setting
# shaded quadrants indicate two increases or two decreases, with exact ties excluded from agreement

library(dplyr)
library(ggplot2)
library(ggrepel)


## settings ----

method_include = c("InstaPrism", "bulk_regressed")

# Figure 3b uses solid symbols for tissue and colour for mean cell fraction
tissue_shapes = c(Blood = 16, Brain = 17, Tumor = 15)
abundance_palette = c(
  high_abundance = "#ed7471", medium_abundance = "#f4a52e", low_abundance = "#9bba43"
)
abundance_labels = c(
  high_abundance = "High (>25%)",
  medium_abundance = "Medium (10-25%)",
  low_abundance = "Low (<=10%)"
)

quadrant_fill = "#E8F4F1"
point_size = 2.8
label_examples = TRUE

figure_width = 10.5
figure_height = 5.8
export_figure = TRUE
export_source_data = TRUE


## repository inputs ----

repository_helper = file.path(
  c(".", "..", "../.."), "DALE_Eval", "modules", "repository_helpers.R"
)
source(repository_helper[file.exists(repository_helper)][1L])
repo_root = find_repo_root()
rm(repository_helper)

output_dir = file.path(repo_root, "visualization", "fig3d_data_generation_differ_explain_quadrants")
source_data_dir = file.path(repo_root, "visualization", "Source_data")

fig3b_df = read_repository_table(file.path(source_data_dir, "fig3b_source_data.txt"))
fraction_df = read_repository_table(file.path(
  repo_root, "DALE_Eval", "configs", "benchmark_dataset_info.txt"
)) %>%
  select(dataset, cell_type, transcript_abundance)


## paired changes ----

# keep Figure 3b's cell fractions, abundance groups and paired top 1,000 marker summaries
plot_df = fig3b_df %>%
  filter(
    method %in% method_include,
    is.finite(cor_config01), is.finite(cor_config02)
  ) %>%
  left_join(fraction_df, by = c("dataset", "cell_type")) %>%
  mutate(
    method = factor(method, levels = method_include),
    tissue = factor(tissue, levels = names(tissue_shapes)),
    ct_abundance_group = factor(ct_abundance_group, levels = names(abundance_palette)),
    frac_change_pp = 100 * (transcript_abundance - ct_abundance),
    cor_change = cor_config02 - cor_config01,
    agree = frac_change_pp * cor_change > 0,
    example = case_when(
      dataset == "CRC_Pelka2021" & cell_type %in% c("T_cell", "Malignant") ~
        paste(dataset, cell_type, sep = "  /  "),
      dataset == "ROSMAP_AD430_Mathys2023" & cell_type %in% c("Oli", "Exc") ~
        paste("Brain_Mathys2023", cell_type, sep = "  /  "),
      TRUE ~ ""
    )
  ) %>%
  arrange(method, dataset, cell_type)

rm(fig3b_df, fraction_df)

# a missing or duplicated fraction would change the agreement counts
stopifnot(
  all(is.finite(plot_df$frac_change_pp)),
  !anyDuplicated(plot_df[c("dataset", "cell_type", "method")])
)

panel_df = plot_df %>%
  group_by(method) %>%
  summarise(
    n_up = sum(agree & frac_change_pp > 0),
    n_down = sum(agree & frac_change_pp < 0),
    n_agree = sum(agree),
    n_pairs = n(),
    .groups = "drop"
  )


## quadrant plots ----

p = ggplot(plot_df, aes(x = frac_change_pp, y = cor_change)) +
  annotate(
    "rect", xmin = c(-Inf, 0), xmax = c(0, Inf),
    ymin = c(-Inf, 0), ymax = c(0, Inf), fill = quadrant_fill
  ) +
  geom_vline(xintercept = 0, colour = "#667582", linewidth = 0.4) +
  geom_hline(yintercept = 0, colour = "#667582", linewidth = 0.4) +
  geom_point(
    aes(colour = ct_abundance_group, shape = tissue),
    size = point_size, alpha = 0.88, stroke = 0.55
  ) +
  facet_wrap(vars(method), nrow = 1, scales = "fixed") +
  scale_x_continuous(breaks = scales::breaks_width(10), expand = expansion(mult = 0.13)) +
  scale_y_continuous(expand = expansion(mult = 0.16)) +
  scale_shape_manual("Tissue", values = tissue_shapes) +
  scale_colour_manual(
    "Cell-type abundance", values = abundance_palette,
    breaks = names(abundance_palette), labels = abundance_labels
  ) +
  guides(shape = guide_legend(order = 1), colour = guide_legend(order = 2)) +
  labs(
    x = "Change in cell-type abundance",
    y = "Change in Spearman cor"  ) +
  theme_bw() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 11),
    strip.background = element_blank(),
    strip.text = element_text(size = 14, lineheight = 1.1),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "#EBEFF2"),
    legend.position = "bottom",
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 9),
    plot.caption = element_text(hjust = 0, size = 9)
  )

if (label_examples) {
  p = p + geom_text_repel(
    aes(label = example), seed = 31, size = 3, colour = "#263746",
    min.segment.length = 0, segment.colour = "#88949D",
    point.padding = 0.35, box.padding = 0.45, max.overlaps = Inf
  )
}


p_out=gridExtra::grid.arrange(grobs = lapply(
  list(p),
  egg::set_panel_size,
  width = unit(6.5, "cm"),
  height = unit(7, "cm")),nrow = 1
)



## export figure ----

if (export_figure) {
  ggsave(
    file.path(output_dir, "fig3d.pdf"), plot = p_out,
    width = figure_width, height = figure_height, useDingbats = FALSE
  )
}


## export source data ----

source_data = plot_df %>%
  select(
    dataset, cell_type, method, tissue, ct_abundance_group,
    config01_cell_fraction = ct_abundance, config02_rna_fraction = transcript_abundance,
    frac_change_pp, cor_config01, cor_config02, cor_change
  )

if (export_source_data) {
  write.table(
    source_data, file.path(source_data_dir, "fig3d_source_data.txt"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
}
