# DALE-Eval

**DALE-Eval** is a comprehensive benchmark evaluating ten cell type-specific expression (CTSE) deconvolution methods and model variants across diverse tissues, disease contexts, evaluation settings, and downstream tasks.

This repository provides the source code and configuration files for reproducing the benchmark. The complete DALE-Eval benchmark release is available on [Zenodo](https://doi.org/10.5281/zenodo.16649010).


### Benchmark methods

DALE-Eval evaluates the following ten methods and model variants.

| Method | Inference methodology | Paper | Source code |
|---|---|---|---|
| BLUE | U-Net and multilayer perceptron jointly trained on simulated pseudobulk samples with known CTSE and fractions; direct prediction of CTSE and fractions. | [Zhu et al., 2026](https://doi.org/10.1371/journal.pcbi.1014101) | [GitHub](https://github.com/SichenZhu/BLUE) |
| bMIND | Bayesian Gaussian mixed-effects model with optional reference-informed priors; posterior mean estimation via MCMC. | [Wang et al., 2021](https://doi.org/10.1101/gr.268722.120) | [GitHub](https://github.com/randel/MIND) |
| CIBERSORTx | Gene-wise expression purification using bootstrapped non-negative least squares over sliding windows of samples with similar bulk expression. | [Newman et al., 2019](https://doi.org/10.1038/s41587-019-0114-2) | [Official website](https://cibersortx.stanford.edu/) |
| ENIGMAL2 | Reference-guided matrix reconstruction with maximum ℓ₂-norm regularization. | [Wang et al., 2023](https://doi.org/10.1093/bib/bbad273) | [GitHub](https://github.com/WWXkenmo/ENIGMA) |
| ENIGMAtrace | Reference-guided matrix reconstruction with trace-norm regularization to promote low-rank expression matrices. | [Wang et al., 2023](https://doi.org/10.1093/bib/bbad273) | [GitHub](https://github.com/WWXkenmo/ENIGMA) |
| EPICunmix | Two-stage empirical Bayesian inference via MCMC, with mean and covariance priors updated using first-stage bMIND CTSE estimates. | [Tang et al., 2025](https://doi.org/10.1186/s13059-025-03847-5) | [GitHub](https://github.com/quansun98/EPICunmix) |
| InstaPrism | Bayesian multinomial read allocation using deterministic fixed-point iteration within the BayesPrism framework. | [Hu and Chikina, 2024](https://doi.org/10.1093/bioinformatics/btae440) | [GitHub](https://github.com/humengying0907/InstaPrism) |
| scTAPE | Autoencoder trained on simulated pseudobulk samples to predict fractions and reconstruct bulk expression; sample-specific fine-tuning with CTSE extracted from adapted decoder weights. | [Chen et al., 2022](https://doi.org/10.1038/s41467-022-34550-9) | [GitHub](https://github.com/poseidonchan/TAPE) |
| TCA | Gaussian latent-expression model with diagonal cross-cell-type covariance and conditional mean estimation. | [Rahmani et al., 2019](https://doi.org/10.1038/s41467-019-11052-9) | [GitHub](https://github.com/cozygene/TCA) |
| Unico | Moment-based estimation of cell-type means and full cross-cell-type covariance, followed by covariance-informed linear estimation of CTSE. | [Chen et al., 2025](https://doi.org/10.1186/s13059-025-03776-3) | [GitHub](https://github.com/cozygene/Unico) |

## Full benchmark directory layout

The directory structure below serves as a guide to the **complete DALE-Eval benchmark workspace**. This GitHub repository contains the relevant scripts, configuration files, and documentation, while large data files, intermediate objects, and benchmark results are available separately in the complete benchmark release.


```text
DALE-Eval/
├── README.md
├── Benchmarking_obj/
│   ├── BRCA_Bassez2021/
│   ├── CRC_Pelka2021/
│   ├── LUAD_Kim2020/
│   ├── PBMC_1k1k/
│   ├── PBMC_Perez2022/
│   ├── PBMC_refined_1k1k/
│   ├── PBMC_refined_Perez2022/
│   ├── ROSMAP_AD430_Mathys2023/
│   └── ROSMAP_AD92_Xiong2023/
├── DALE_Eval/
├── Indep_scReference/
├── scRNA_datasets/
├── scripts/
├── benchmark_summary/
├── visualization/
└── other_source_data/

```

### Per-dataset benchmark objects

Each dataset directory contains benchmark inputs, ground-truth CTSE, references, deconvolution outputs, evaluation metrics, and downstream analysis results. The following tree is a shared template; available inputs, truth definitions, configurations, methods, and evaluation products vary by dataset.

```text
Benchmarking_obj/
└── <dataset>/
    ├── metadata/
    │   ├── sample_meta.txt
    │   └── ctse_meta.txt
    ├── bulk_input/
    │   ├── wcpm.txt
    │   └── sumcount.txt
    ├── ctse_truth/
    │   ├── meancpm/
    │   │   └── <cell_type>.txt.gz
    │   ├── sumcount/
    │   │   └── <cell_type>.txt.gz
    │   └── sumcount_cpm/
    │       └── <cell_type>.txt.gz
    ├── frac_input/
    │   ├── truth_cellfrac.txt
    │   └── truth_transcriptfrac.txt
    ├── self_reference/
    │   ├── sample_split.txt
    │   ├── limma_top_genes.csv
    │   ├── refPhi.RDS
    │   ├── cbsx_sig.txt
    │   ├── bMIND_profile.csv
    │   └── rowMeans_sig.csv
    ├── deconv_res/
    │   └── <config_slug>/
    │       └── <method>/
    │           ├── <cell_type>.txt.gz
    │           ├── InstaPrismfrac.txt       # InstaPrism only
    │           ├── BLUEfrac.txt             # BLUE only
    │           ├── scTAPEfrac.txt           # scTAPE only
    │           └── bMIND_posterior.RDS      # bMIND only, when posterior export is enabled
    ├── logs/
    │   └── deconv_runs.txt
    ├── regressed_bulk/
    │   └── <baseline_id>.txt
    ├── evaluation_metadata/
    │   ├── cor_na_acceptable_mask/
    │   │   └── cor_na_acceptable_mask_truth-<truth_type>.txt
    │   └── sample_mask/
    │       └── InstaPrismfrac_<config_id>_gt0.1.txt
    ├── deconv_performance/
    │   ├── <config_slug>__truth-<truth_type>/
    │   │   ├── spearman_cor/
    │   │   │   └── <method>.txt
    │   │   ├── pearson_cor/
    │   │   │   └── <method>.txt
    │   │   ├── spearman_cor_highFrac_sample/
    │   │   │   └── <method>.txt
    │   │   ├── sample_cor_all_genes/
    │   │   │   └── <method>.txt
    │   │   ├── sample_cor_hallmark_genes/
    │   │   │   └── <method>.txt
    │   │   ├── sample_logmean/
    │   │   │   └── <method>.txt
    │   │   ├── celltype_pairwise_pearson_cor/
    │   │   │   └── <method>.txt
    │   │   ├── sample_mean/
    │   │   │   └── <method>[_libnorm].txt
    │   │   ├── normalized_variance/
    │   │   │   └── <method>[_libnorm].txt
    │   │   └── sample_cor_metadata.txt
    │   ├── truth_<truth_type>/
    │   │   ├── celltype_pairwise_pearson_cor/
    │   │   │   └── Z_truth.txt
    │   │   ├── sample_mean/
    │   │   │   └── Z_truth.txt
    │   │   └── normalized_variance/
    │   │       └── Z_truth.txt
    │   └── bulk_baseline/
    │       ├── sample_cor_all_genes/
    │       │   ├── truth-meancpm__bulk-wcpm.txt
    │       │   └── truth-meancpm__bulk-wcpm__regress-InstaPrismfrac_config01.txt
    │       ├── sample_cor_hallmark_genes/
    │       │   ├── truth-meancpm__bulk-wcpm.txt
    │       │   └── truth-meancpm__bulk-wcpm__regress-InstaPrismfrac_config01.txt
    │       ├── spearman_cor/
    │       │   └── truth-<truth_type>__<baseline_id>.txt
    │       ├── pearson_cor/
    │       │   └── truth-<truth_type>__<baseline_id>.txt
    │       └── spearman_cor_highFrac_sample/
    │           └── truth-<truth_type>__<baseline_id>.txt
    ├── gene_prioritization/
    │   └── <config_slug>/
    │       ├── post_hoc_logmean_contrast/
    │       │   └── <method>.txt.gz
    │       ├── post_hoc_logmean_margin/
    │       │   └── <method>.txt.gz
    │       ├── post_hoc_meanlog_margin/
    │       │   └── <method>[_libnorm].txt.gz
    │       ├── post_hoc_meanlog_mean_contrast/
    │       │   └── <method>[_libnorm].txt.gz
    │       ├── post_hoc_partial_r2/
    │       │   └── <method>[_libnorm].txt.gz
    │       └── genesigtest_adapted_fdr/
    │           └── GeneSigTest_adapted.txt.gz
    ├── scITD_res/                          # available for PBMC_Perez2022 and ROSMAP_AD430_Mathys2023
    │   ├── truth_sumcount/
    │   │   ├── sample_scores.txt
    │   │   └── gene_celltype_loading_Factor<K>.txt
    │   └── <config_slug>/
    │       └── <method>[_libnorm]/
    │           ├── sample_scores.txt
    │           ├── gene_celltype_loading_Factor<K>.txt
    │           └── negative_gene_shifts.txt
    └── DE_res/                             # available for PBMC_Perez2022 and ROSMAP_AD430_Mathys2023
        ├── truth_sumcount/
        │   └── <cell_type>.txt.gz
        ├── <config_slug>/
        │   └── <method>/
        │       └── <cell_type>.txt.gz
        ├── baseline/
        │   ├── bulk_limma/
        │   │   └── bulk.txt.gz
        │   └── bulk_truthfrac_adjusted_limma/
        │       └── bulk.txt.gz
        └── direct_ctsDEG_config02_bulk-sumcount/
            ├── bMIND/
            │   └── <cell_type>.txt.gz
            ├── ENIGMAL2/
            │   └── <cell_type>.txt.gz
            ├── ENIGMAtrace/
            │   └── <cell_type>.txt.gz
            └── runtime.txt
```


#### Evaluation results in `deconv_performance/`

The `deconv_performance/` folder contains CTSE accuracy metrics and expression summaries. Results are stored separately for deconvolution methods, bulk baselines, and ground truth, where applicable.

| Folder | Main content and purpose |
|---|---|
| `spearman_cor/` | Gene-by-cell-type Spearman correlations between inferred and truth CTSE across eligible samples; the main CTSE-accuracy measure. |
| `pearson_cor/` | Gene-by-cell-type Pearson correlations between inferred and truth CTSE across eligible samples (available for config01 only). |
| `spearman_cor_highFrac_sample/` | The same gene-level comparison after additionally retaining samples with the relevant InstaPrism fraction greater than 0.1. |
| `sample_cor_all_genes/` | Sample-by-cell-type Spearman correlations between inferred and truth expression across all overlapping genes. |
| `sample_cor_hallmark_genes/` | The same within-sample comparison restricted to overlapping Hallmark genes. |
| `celltype_pairwise_pearson_cor/` | For each gene, Pearson correlations across samples between pairs of cell types. |
| `sample_mean/` | Gene-by-cell-type averages across samples after preprocessing (mean-of-log for expression-scale inputs); used to compare cell-type expression patterns, generate marker-expression heatmaps, and calculate `meanlog_*` gene-prioritization scores. |
| `sample_logmean/` | Log-of-mean expression summaries used for `logmean_*` gene-prioritization scores, including the post-hoc gene ranking evaluated in Figure 8e. |
| `normalized_variance/` | Gene variability relative to the fitted mean–variance trend, calculated separately for each cell type using scITD. |
| `truth_<truth_type>/` | Truth-only counterparts of cell-type-pairwise correlation, sample mean, and normalized variance, stored as `Z_truth.txt` in the corresponding metric subfolders. |
| `bulk_baseline/` | Raw and fraction-regressed bulk comparisons against CTSE truth, with gene-level Spearman/Pearson correlations and within-sample Spearman correlations in the corresponding metric subfolders. |

Mean-of-log versus log-of-mean: For expression-scale methods (CIBERSORTx, ENIGMAL2, ENIGMAtrace, InstaPrism, and Unico), `sample_mean/` averages `log1p` expression across samples after any required negative-value correction. In contrast, `sample_logmean/` first averages the original estimates, then applies `log2`, using a per-gene shift if needed and a floor of `1e-10`.

For methods with already-transformed outputs (BLUE, bMIND, EPICunmix, scTAPE, and TCA), both summaries average the estimates without an additional logarithm; negative-value handling can still differ between the two summaries.

#### Deconvolution configuration options


DALE-Eval compares methods across configurations that differ in bulk generation assumptions, normalization, cell-fraction inputs, and reference type; deconvolution outputs and performance summaries are therefore grouped by configuration for each benchmarked method. In DALE-Eval, each configuration ID defines the deconvolution settings as follows:

Deconvolution result folders use the following configuration slug:

```text
<config_id>_bulk-<bulk_input>__frac-<frac_input>__ref-<refType>
```

For normalization other than CPM, `__norm-<bulk_normalization>` is appended. Evaluation folders append `__truth-<truth_type>` to the configuration slug.


| Config ID | Bulk input | Scale | Normalization | Fraction input | Reference |
|---|---|---|---|---|---|
| `config01` | `wcpm` | CPM | CPM | `InstaPrismfrac` | independent |
| `config02` | `sumcount` | counts | CPM | `InstaPrismfrac` | independent |
| `config03` (exploratory) | `wcpm_centered_noise` | CPM | CPM | `InstaPrismfrac` | independent |
| `config04` (exploratory) | `wcpm_mushift_noise` | CPM | CPM | `InstaPrismfrac` | independent |
| `config05` (exploratory) | `sumcount_centered_noise` | counts | CPM | `InstaPrismfrac` | independent |
| `config06` (exploratory) | `sumcount_mushift_noise` | counts | CPM | `InstaPrismfrac` | independent |
| `config07` | `wcpm` | CPM | CPM | `InstaPrismfrac` | self |
| `config08` | `sumcount` | counts | CPM | `InstaPrismfrac` | self |
| `config09` | `wcpm` | CPM | CPM | `truth_cellfrac` | self |
| `config02_tmm`  (exploratory) | `sumcount` | counts | TMM | `InstaPrismfrac` | independent |
| `config02_uq`  (exploratory) | `sumcount` | counts | upper quartile | `InstaPrismfrac` | independent |


Exploratory configurations are supported by the benchmark workflow to enable additional evaluation settings; associated results are not included in this release.


### Evaluation framework and configs

`DALE_Eval/` contains the core benchmarking framework.
 `configs/` defines dataset assignments, deconvolution settings, evaluation settings, downstream-analysis settings, and method-specific parameters. `modules/` contains shared implementation functions, `run/` contains executable method-specific deconvolution scripts, and `eval/` contains executable scripts for evaluating results and generating expression summaries.


```text
DALE_Eval/
├── configs/
│   ├── benchmark_dataset_info.txt
│   ├── benchmark_ref_assignment.txt
│   ├── deconv_configs.txt
│   ├── eval_configs.txt
│   ├── method_configs.txt
│   ├── method_default_extra_configs.txt
│   ├── scITD_configs.txt
│   ├── scITD_method_preprocessing.txt
│   ├── ctse_de_configs.txt
│   ├── BLUE_hyperparameters.yaml
│   └── scTAPE_hyperparameters.yaml
├── modules/
│   ├── repository_helpers.R
│   ├── config_helpers.R
│   ├── runner_helpers.R
│   ├── runner_helpers.py
│   ├── marker_helpers.R
│   ├── mapping_helpers.R
│   ├── performance_summary_helpers.R
│   ├── reference_prep_helpers.R
│   ├── scITD_helpers.R
│   ├── ctse_de_helpers.R
│   ├── direct_ctse_de_helpers.R
│   ├── pseudobulk.R
│   ├── pseudobulk.py
│   ├── evalu.R
│   ├── celltype_pairwise_cor_helpers.R
│   ├── sample_mean_nv_helpers.R
│   ├── gene_prioritization_helpers.R
│   ├── utils.py
│   └── visual_helpers.py
├── eval/
│   ├── evaluate_baseline_cor.R
│   ├── evaluate_baseline_sample_cor.R
│   ├── evaluate_ctse_performance.R
│   ├── evaluate_ctse_sample_cor.R
│   ├── evaluate_method_celltype_pairwise_cor.R
│   ├── evaluate_truth_celltype_pairwise_cor.R
│   ├── evaluate_method_sample_mean_nv.R
│   ├── evaluate_truth_sample_mean_nv.R
│   └── build_gene_prioritization_scores.R
└── run/
    ├── run_InstaPrism.R
    ├── run_BLUE.py
    ├── run_scTAPE.py
    ├── run_CIBERSORTx.R
    ├── run_ENIGMA.R
    ├── run_bMIND.R
    ├── run_EPICunmix_with_posterior.R
    ├── run_TCA.R
    └── run_Unico.R
```



### Independent reference 

`Indep_scReference/<indep_ref>/` contains method-specific reference inputs derived from independent sc/snRNA-seq datasets.

```text
Indep_scReference/
├── cell_type_mapping.txt
├── refPhi_map.xlsx
├── refPhi_summary.R
└── <indep_ref>/
    ├── celltype_mapping.yaml
    ├── limma_top_genes.csv
    ├── refPhi.RDS
    ├── cbsx_sig.txt
    ├── bMIND_profile.csv
    └── rowMeans_sig.csv
```

### Single-cell source data

DALE-Eval expects scRNA datasets to follow the directory structure below. Data access and preprocessing instructions are provided in each dataset folder (`data_preparation.md`).

```text
scRNA_datasets/
├── BRCA_Bassez2021/
├── BRCA_Wu2021/
├── CRC_Lee2020/
├── CRC_Pelka2021/
├── LUAD_Kim2020/
├── LUAD_Laughney2020/
├── PBMC_1k1k/
├── PBMC_AIDA2024/
├── PBMC_Perez2022/
├── ROSMAP_AD430_Mathys2023/
├── ROSMAP_AD92_Xiong2023/
└── ROSMAP_MultiregionAD_Mathys2024/
```

### Scripts

`scripts/` contains the workflow code used to generate the benchmark results.

```text
scripts/
├── step1_indep_reference_construction.ipynb
├── step2_benchmarking_input.ipynb
├── step3_deconvolution_commands.sh
├── step4_run_add_bulk_noise.R # optional
├── step5_scITD_benchmark.R
├── step6_ctse_DE_benchmark.R
└── downstream_evaluation_commands.sh
```

The workflow also requires the following software at these default locations:

- scTAPE: [TAPE source code](https://github.com/poseidonchan/TAPE) in `DALE_Eval/external_modules/TAPE/`.
- BLUE: [BLUE source code](https://github.com/SichenZhu/BLUE) in `DALE_Eval/external_modules/BLUE/`.
- CIBERSORTx: containers from the [CIBERSORTx website](https://cibersortx.stanford.edu/) in `DALE_Eval/external_modules/CIBERSORTx/`: `fractions_latest.sif` for signature-matrix construction and `hires.sif` for CTSE inference. A registered account and container access token are required.

### Benchmark summary

After running the deconvolution and evaluation scripts, performance results are summarized by analysis task in `benchmark_summary`.

```text
benchmark_summary/
├── preparation/
│   ├── build_benchmark_dataset_info.R
│   ├── build_bulk_baseline.R
│   ├── build_cor_na_acceptable_mask.R
│   └── build_highFrac_sample_masks.R
├── ctse_spearman_cor_summary/
│   ├── spearman_by_top_genes_summary_list.RDS
│   └── summarize_spearman_by_top_genes.R
├── fit_accuracy_predictors/
│   ├── config01_accuracy_predictor_tissue_effects.RDS
│   └── fit_accuracy_predictors.R
├── ref_type_comparison_summary/
│   ├── config01_vs_config07_self_top_genes_summary_list.RDS
│   ├── config02_vs_config08_self_top_genes_summary_list.RDS
│   └── ref_type_comparison_self_top_genes.R
├── sample_filter_effect_summary/
│   ├── all_vs_highFrac_samples_summary_list.RDS
│   ├── highFrac_sample_metadata_list.RDS
│   ├── summarize_all_vs_highFrac_samples.R
│   └── summarize_highFrac_sample_metadata.R
├── covariance_specificity_summary/
│   ├── config01_median_abs_celltype_pairwise_cor.RDS
│   └── summarize_gene_celltype_covariance_specificity.R
├── gene_prioritization_summary/
│   ├── posthoc_vs_indep_ref_summary_list.RDS
│   └── summarize_posthoc_vs_indep_ref.R
├── sample_mean_comparision_summary/
│   ├── ccc_summary_list.RDS
│   ├── sample_mean_comparision_summary.R
│   └── truth_weighted_ordering_score_summary_list.RDS
├── method_coverage_summary/
│   ├── constant_gene_summary.RDS
│   ├── gene_evaluation_coverage.RDS
│   ├── gene_export_coverage.RDS
│   └── summarize_method_coverage.R
├── fraction_cutoff_summary/
│   ├── InstaPrism_frac_cut_0.001.txt
│   ├── InstaPrism_frac_cut_0.01.txt
│   ├── InstaPrism_frac_cut_0.03.txt
│   ├── InstaPrism_frac_cut_0.05.txt
│   ├── InstaPrism_frac_cut_0.1.txt
│   ├── InstaPrism_frac_cut_0.15.txt
│   ├── InstaPrism_frac_cut_0.txt
│   ├── InstaPrism_fraction_cutoff_summary.RDS
│   ├── InstaPrism_fraction_cutoff_summary.txt
│   └── summarize_fraction_cutoff.R
├── runtime_summary/
│   ├── runtime_summary.R
│   └── runtime_summary.RDS
├── scITD_factor_matching_summary/
│   ├── scITD_factor_matching_summary.RDS
│   └── summarize_scITD_factor_matching.R
└── DE_summary/
    ├── DEG_call_agreement_summary.R
    ├── DEG_call_agreement_summary_both.tsv
    ├── DEG_call_agreement_summary_down.tsv
    └── DEG_call_agreement_summary_up.tsv
```



### Figure code and source data

`visualization/` contains the plotting code and numerical source data for the figures in the paper. The files under `visualization/Source_data/` will be provided with the paper as a Source Data file upon publication.

```text
visualization/
├── fig2a_UpSetR_like/
├── fig2b_cor_by_ct_abundance/
├── fig2c_cor_by_gene_specificity/
├── fig2d_cor_by_group_boxplot/
├── fig3b_data_generation_comparison_scatter/
├── fig3c_data_generation_frac_differ/
├── fig3d_data_generation_differ_explain_quadrants/
├── fig3e_data_generation_comparison_boxplot/
├── fig4a_ref_type_comparison_scatter/
├── fig4b_frac_input_comparison_scatter/
├── fig4c_frac_input_comparison_boxplot/
├── fig5b_overall_celltype_pairwise_cor_boxplot/
├── fig5c_celltype_pairwise_cor_boxplot/
├── fig5d_pairwise_cor_heatmap/
├── fig5f_sample_mean_concordance/
├── fig5g_sample_mean_heatmap/
├── fig6b_DE_funky_heatmap/
├── fig7b_scITD_gene_loading_truth/
├── fig7c_scITD_loading_boxplot/
├── fig7d_scITD_gene_loading_inferred/
├── fig7e_scITD_loading_scatter/
├── fig7f_scITD_score_summary/
├── fig8a_specificity_vs_predictability/
├── fig8b_frac_cutoff_tradeoff/
├── fig8c_highFrac_filtering_benefit/
├── fig8d_highFrac_method_performance/
├── fig8e_posthoc_gene_prioritization/
├── fig9_overall_method_performance_funky_heatmap/
├── FigureS1_runtime_summary/
├── FigureS2_gene_specificity_R2/
├── FigureS3_top_n_gene_summary/
├── FigureS4_frac_accuracy/
├── FigureS5_celltype_pairwise_cor_boxplot/
├── FigureS6_expression_specificity_by_top_n/
├── FigureS7_csDEG_truth_overlap/
├── FigureS8_sample_filtering_benefit_lineplot/
├── FigureSN1a_sample_correlation/
├── FigureSN1b_sample_cor_by_frac/
├── FigureSN1c_pathway_correlation/
├── FigureSN2a_InstaPrism_vs_BayesPrism_lineplot/
├── FigureSN2b_InstaPrism_vs_BayesPrism_barplot/
├── FigureSN3a_coarse_refined_PBMC_lineplot/
├── FigureSN3b_higher_granularity_frac_cor/
├── FigureSN3c_coarse_refined_PBMC_heatmap/
└── Source_data/
    ├── fig2a_heatmap_color_baseline_improvement.txt
    ├── fig2a_heatmap_value_method_avg_cor.txt
    ├── fig2a_upper_bar.txt
    ├── fig2a_upper_bar_source_data.txt
    ├── fig2b_source_data.txt
    ├── fig2c_source_data.txt
    ├── fig2d_source_data.txt
    ├── fig3b_source_data.txt
    ├── fig3c_source_data.txt
    ├── fig3d_source_data.txt
    ├── fig3e_source_data.txt
    ├── fig4a_source_data.txt
    ├── fig4b_source_data.txt
    ├── fig4c_source_data.txt
    ├── fig5bc_source_data.txt
    ├── fig5d_source_data.txt
    ├── fig5f_coverage_source_data.txt
    ├── fig5f_figS6_source_data.txt
    ├── fig5f_heatmap_values.txt
    ├── fig5g_source_data.txt
    ├── fig6b_source_data.txt
    ├── fig7b_gene_factor_association_significance.txt
    ├── fig7b_gsea_full_results.txt
    ├── fig7b_gsea_gene_callouts.txt
    ├── fig7b_gsea_rank_scores.txt
    ├── fig7b_gsea_selected_results.txt
    ├── fig7b_heatmap_values.txt
    ├── fig7b_loading_scores_source_data.txt
    ├── fig7c_source_data.txt
    ├── fig7d_gene_factor_association_significance.txt
    ├── fig7d_heatmap_values.txt
    ├── fig7d_loading_scores_source_data.txt
    ├── fig7e_source_data.txt
    ├── fig7f_source_data.txt
    ├── fig8a_bin_summary.txt
    ├── fig8a_source_data.txt
    ├── fig8b_source_data.txt
    ├── fig8c_plotted_values.txt
    ├── fig8c_source_data.txt
    ├── fig8d_heatmap_values.txt
    ├── fig8d_right_annotation.txt
    ├── fig8d_top_annotation_source_data.txt
    ├── fig8e_source_data.txt
    ├── fig9_gene_cor_source_data.txt
    ├── fig9_heatmap_values.txt
    ├── fig9_rank_source_data.txt
    ├── fig9_runtime_source_data.txt
    ├── fig9_specificity_source_data.txt
    ├── fig9_uninterpretable_gene_source_data.txt
    ├── figS1_gene_overlap_source_data.txt
    ├── figS1_runtime_source_data.txt
    ├── figS2_source_data.txt
    ├── figS3_source_data.txt
    ├── figS4_fraction_source_data.txt
    ├── figS4_source_data.txt
    ├── figS5_celltype_pairwise_cor_source_data.txt
    ├── figS7_source_data.txt
    ├── figS8_source_data.txt
    ├── figSN1a_source_data.txt
    ├── figSN1b_source_data.txt
    ├── figSN1c_sample_cor_source_data.txt
    ├── figSN1c_source_data.txt
    ├── figSN1c_ssgsea_scores.txt
    ├── figSN2_source_data.txt
    ├── figSN3a_source_data.txt
    ├── figSN3b_fraction_source_data.txt
    ├── figSN3b_source_data.txt
    ├── figSN3c_heatmap_values.txt
    └── figSN3c_top_annotation_source_data.txt
```


### Other source data

`other_source_data/` contains gene sets and annotation resources used by the benchmark scripts.

```text
other_source_data/
├── BRCA_Bassez2021_celltype_program_genes.tsv # cell-type program genes used by FigureSN1c_pathway_correlation.R
├── h.all.v7.5.1.symbols.gmt # Hallmark gene sets
└── t2g.RData # transcript-to-gene mapping
```

## Citation

If you use DALE-Eval, its framework, or its benchmark data, please cite:

> **DALE-Eval: A comprehensive cell type-specific expression deconvolution benchmark for transcriptomics data**  
> Mengying Hu, Maria Chikina, Martin Jinye Zhang  
> bioRxiv 2025.07.31.667984; https://doi.org/10.1101/2025.07.31.667984
