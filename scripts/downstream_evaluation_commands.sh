#!/usr/bin/env bash
# CTSE benchmark command catalog: evaluation preparation and evaluation

# =============================================================================
# EVALUATION PREPARATION
# Build truth-evaluability masks before the dataset annotation, then prepare the high-fraction sample masks and regressed bulk expression matrices.
# =============================================================================
Rscript ../benchmark_summary/preparation/build_cor_na_acceptable_mask.R # Flag truth-explained correlation NAs; writes evaluation_metadata/cor_na_acceptable_mask/*.txt.
Rscript ../benchmark_summary/preparation/build_benchmark_dataset_info.R # Summarize dataset/cell-type annotations and evaluation counts; writes DALE_Eval/configs/benchmark_dataset_info.txt.
Rscript ../benchmark_summary/preparation/build_highFrac_sample_masks.R # Select test samples with InstaPrism fraction >0.1; writes evaluation_metadata/sample_mask/InstaPrismfrac_config*_gt0.1.txt.
Rscript ../benchmark_summary/preparation/build_bulk_baseline.R # Regress bulk expression on truth/InstaPrism fractions; writes regressed_bulk/*.txt. 

# =============================================================================
# BULK-BASELINE EVALUATION
# Regressed bulk matrices are prepared by build_bulk_baseline.R above.
# Truth definitions and baseline identifiers come from eval_configs.txt.
# =============================================================================

# BRCA_Bassez2021 — gene-level baseline correlations
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset BRCA_Bassez2021 --config_id config01 --baselines all --metrics spearman_cor --sample_sets all_samples,highFrac_sample --instaprism_min_frac 0.1 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset BRCA_Bassez2021 --config_id config02 --baselines all --metrics spearman_cor --sample_sets all_samples,highFrac_sample --instaprism_min_frac 0.1 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset BRCA_Bassez2021 --config_id config07 --baselines bulk_InstaPrismFrac_regressed --metrics spearman_cor --sample_sets all_samples --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset BRCA_Bassez2021 --config_id config08 --baselines bulk_InstaPrismFrac_regressed --metrics spearman_cor --sample_sets all_samples --digits 6

# CRC_Pelka2021 — gene-level baseline correlations
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset CRC_Pelka2021 --config_id config01 --baselines all --metrics spearman_cor --sample_sets all_samples,highFrac_sample --instaprism_min_frac 0.1 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset CRC_Pelka2021 --config_id config02 --baselines all --metrics spearman_cor --sample_sets all_samples,highFrac_sample --instaprism_min_frac 0.1 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset CRC_Pelka2021 --config_id config07 --baselines bulk_InstaPrismFrac_regressed --metrics spearman_cor --sample_sets all_samples --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset CRC_Pelka2021 --config_id config08 --baselines bulk_InstaPrismFrac_regressed --metrics spearman_cor --sample_sets all_samples --digits 6

# LUAD_Kim2020 — gene-level baseline correlations
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset LUAD_Kim2020 --config_id config01 --baselines all --metrics spearman_cor --sample_sets all_samples,highFrac_sample --instaprism_min_frac 0.1 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset LUAD_Kim2020 --config_id config02 --baselines all --metrics spearman_cor --sample_sets all_samples,highFrac_sample --instaprism_min_frac 0.1 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset LUAD_Kim2020 --config_id config07 --baselines bulk_InstaPrismFrac_regressed --metrics spearman_cor --sample_sets all_samples --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset LUAD_Kim2020 --config_id config08 --baselines bulk_InstaPrismFrac_regressed --metrics spearman_cor --sample_sets all_samples --digits 6

# PBMC_1k1k — gene-level baseline correlations
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset PBMC_1k1k --config_id config01 --baselines all --metrics spearman_cor --sample_sets all_samples,highFrac_sample --instaprism_min_frac 0.1 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset PBMC_1k1k --config_id config07 --baselines bulk_InstaPrismFrac_regressed --metrics spearman_cor --sample_sets all_samples --digits 6

# PBMC_Perez2022 — gene-level baseline correlations
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset PBMC_Perez2022 --config_id config01 --baselines all --metrics spearman_cor --sample_sets all_samples,highFrac_sample --instaprism_min_frac 0.1 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset PBMC_Perez2022 --config_id config02 --baselines all --metrics spearman_cor --sample_sets all_samples,highFrac_sample --instaprism_min_frac 0.1 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset PBMC_Perez2022 --config_id config07 --baselines bulk_InstaPrismFrac_regressed --metrics spearman_cor --sample_sets all_samples --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset PBMC_Perez2022 --config_id config08 --baselines bulk_InstaPrismFrac_regressed --metrics spearman_cor --sample_sets all_samples --digits 6

# PBMC_refined_1k1k — gene-level baseline correlations
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset PBMC_refined_1k1k --config_id config01 --baselines all --metrics spearman_cor --sample_sets all_samples --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset PBMC_refined_1k1k --config_id config07 --baselines bulk_InstaPrismFrac_regressed --metrics spearman_cor --sample_sets all_samples --digits 6

# PBMC_refined_Perez2022 — gene-level baseline correlations
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset PBMC_refined_Perez2022 --config_id config01 --baselines all --metrics spearman_cor --sample_sets all_samples --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset PBMC_refined_Perez2022 --config_id config02 --baselines bulk,bulk_truthFrac_regressed --metrics spearman_cor --sample_sets all_samples --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset PBMC_refined_Perez2022 --config_id config07 --baselines bulk_InstaPrismFrac_regressed --metrics spearman_cor --sample_sets all_samples --digits 6

# ROSMAP_AD430_Mathys2023 — gene-level baseline correlations
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset ROSMAP_AD430_Mathys2023 --config_id config01 --baselines all --metrics spearman_cor --sample_sets all_samples,highFrac_sample --instaprism_min_frac 0.1 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset ROSMAP_AD430_Mathys2023 --config_id config02 --baselines all --metrics spearman_cor --sample_sets all_samples,highFrac_sample --instaprism_min_frac 0.1 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset ROSMAP_AD430_Mathys2023 --config_id config07 --baselines bulk_InstaPrismFrac_regressed --metrics spearman_cor --sample_sets all_samples --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset ROSMAP_AD430_Mathys2023 --config_id config08 --baselines bulk_InstaPrismFrac_regressed --metrics spearman_cor --sample_sets all_samples --digits 6

# ROSMAP_AD92_Xiong2023 — gene-level baseline correlations
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset ROSMAP_AD92_Xiong2023 --config_id config01 --baselines all --metrics spearman_cor --sample_sets all_samples,highFrac_sample --instaprism_min_frac 0.1 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset ROSMAP_AD92_Xiong2023 --config_id config02 --baselines all --metrics spearman_cor --sample_sets all_samples,highFrac_sample --instaprism_min_frac 0.1 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset ROSMAP_AD92_Xiong2023 --config_id config07 --baselines bulk_InstaPrismFrac_regressed --metrics spearman_cor --sample_sets all_samples --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset ROSMAP_AD92_Xiong2023 --config_id config08 --baselines bulk_InstaPrismFrac_regressed --metrics spearman_cor --sample_sets all_samples --digits 6

# Within-sample baseline correlations — config01, all genes and Hallmark genes
Rscript ../DALE_Eval/eval/evaluate_baseline_sample_cor.R --dataset BRCA_Bassez2021 --config_id config01 --baselines all --gene_scopes all_genes,hallmark_genes --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_sample_cor.R --dataset CRC_Pelka2021 --config_id config01 --baselines all --gene_scopes all_genes,hallmark_genes --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_sample_cor.R --dataset LUAD_Kim2020 --config_id config01 --baselines all --gene_scopes all_genes,hallmark_genes --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_sample_cor.R --dataset PBMC_1k1k --config_id config01 --baselines all --gene_scopes all_genes,hallmark_genes --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_sample_cor.R --dataset PBMC_Perez2022 --config_id config01 --baselines all --gene_scopes all_genes,hallmark_genes --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_sample_cor.R --dataset PBMC_refined_1k1k --config_id config01 --baselines all --gene_scopes all_genes,hallmark_genes --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_sample_cor.R --dataset PBMC_refined_Perez2022 --config_id config01 --baselines all --gene_scopes all_genes,hallmark_genes --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_sample_cor.R --dataset ROSMAP_AD430_Mathys2023 --config_id config01 --baselines all --gene_scopes all_genes,hallmark_genes --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_sample_cor.R --dataset ROSMAP_AD92_Xiong2023 --config_id config01 --baselines all --gene_scopes all_genes,hallmark_genes --digits 6

# =============================================================================
# STANDARD CTSE SPEARMAN EVALUATION — ALL RETAINED DATASET/CONFIG RESULTS
# Evaluate every dataset/config combination currently represented in deconv_res/.
# =============================================================================
# BRCA_Bassez2021 — standard CTSE Spearman evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset BRCA_Bassez2021 --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset BRCA_Bassez2021 --config_id config02 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset BRCA_Bassez2021 --config_id config07 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset BRCA_Bassez2021 --config_id config08 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset BRCA_Bassez2021 --config_id config09 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
# CRC_Pelka2021 — standard CTSE Spearman evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset CRC_Pelka2021 --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset CRC_Pelka2021 --config_id config02 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset CRC_Pelka2021 --config_id config07 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset CRC_Pelka2021 --config_id config08 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset CRC_Pelka2021 --config_id config09 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
# LUAD_Kim2020 — standard CTSE Spearman evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset LUAD_Kim2020 --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset LUAD_Kim2020 --config_id config02 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset LUAD_Kim2020 --config_id config07 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset LUAD_Kim2020 --config_id config08 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset LUAD_Kim2020 --config_id config09 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
# PBMC_1k1k — standard CTSE Spearman evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_1k1k --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_1k1k --config_id config07 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
# PBMC_Perez2022 — standard CTSE Spearman evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_Perez2022 --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_Perez2022 --config_id config02 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_Perez2022 --config_id config07 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_Perez2022 --config_id config08 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_Perez2022 --config_id config09 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
# PBMC_refined_1k1k — standard CTSE Spearman evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_refined_1k1k --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_refined_1k1k --config_id config07 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
# PBMC_refined_Perez2022 — standard CTSE Spearman evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_refined_Perez2022 --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_refined_Perez2022 --config_id config07 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_refined_Perez2022 --config_id config09 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
# ROSMAP_AD430_Mathys2023 — standard CTSE Spearman evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset ROSMAP_AD430_Mathys2023 --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset ROSMAP_AD430_Mathys2023 --config_id config02 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset ROSMAP_AD430_Mathys2023 --config_id config07 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset ROSMAP_AD430_Mathys2023 --config_id config08 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --min_n_sample 10 --digits 6
# ROSMAP_AD92_Xiong2023 — standard CTSE Spearman evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset ROSMAP_AD92_Xiong2023 --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset ROSMAP_AD92_Xiong2023 --config_id config02 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset ROSMAP_AD92_Xiong2023 --config_id config07 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset ROSMAP_AD92_Xiong2023 --config_id config08 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset ROSMAP_AD92_Xiong2023 --config_id config09 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6

# =============================================================================
# CONFIG01 PEARSON EVALUATION — SEVEN NON-REFINED DATASETS
# Correlate stored CTSE values across samples without additional transformations.
# Retain truth_cellfrac >0.001 and at least 10 eligible samples; apply no high-fraction sample filter.
# Explicit method lists exclude InstaPrism_raw; CIBERSORTx is unavailable for PBMC_1k1k.
# Evaluate raw bulk and the existing InstaPrism-fraction-regressed bulk matrices.
# =============================================================================
# BRCA_Bassez2021 — CTSE methods and bulk baselines
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset BRCA_Bassez2021 --config_id config01 --truth_type meancpm --methods BLUE,CIBERSORTx,ENIGMAL2,ENIGMAtrace,EPICunmix,InstaPrism,TCA,Unico,bMIND,scTAPE --metrics pearson_cor --truth_transform none --estimate_transform none --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset BRCA_Bassez2021 --config_id config01 --baselines bulk,bulk_InstaPrismFrac_regressed --metrics pearson_cor --sample_sets all_samples --min_frac 0.001 --min_n_sample 10 --digits 6
# CRC_Pelka2021 — CTSE methods and bulk baselines
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset CRC_Pelka2021 --config_id config01 --truth_type meancpm --methods BLUE,CIBERSORTx,ENIGMAL2,ENIGMAtrace,EPICunmix,InstaPrism,TCA,Unico,bMIND,scTAPE --metrics pearson_cor --truth_transform none --estimate_transform none --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset CRC_Pelka2021 --config_id config01 --baselines bulk,bulk_InstaPrismFrac_regressed --metrics pearson_cor --sample_sets all_samples --min_frac 0.001 --min_n_sample 10 --digits 6
# LUAD_Kim2020 — CTSE methods and bulk baselines
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset LUAD_Kim2020 --config_id config01 --truth_type meancpm --methods BLUE,CIBERSORTx,ENIGMAL2,ENIGMAtrace,EPICunmix,InstaPrism,TCA,Unico,bMIND,scTAPE --metrics pearson_cor --truth_transform none --estimate_transform none --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset LUAD_Kim2020 --config_id config01 --baselines bulk,bulk_InstaPrismFrac_regressed --metrics pearson_cor --sample_sets all_samples --min_frac 0.001 --min_n_sample 10 --digits 6
# PBMC_1k1k — CTSE methods and bulk baselines
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_1k1k --config_id config01 --truth_type meancpm --methods BLUE,ENIGMAL2,ENIGMAtrace,EPICunmix,InstaPrism,TCA,Unico,bMIND,scTAPE --metrics pearson_cor --truth_transform none --estimate_transform none --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset PBMC_1k1k --config_id config01 --baselines bulk,bulk_InstaPrismFrac_regressed --metrics pearson_cor --sample_sets all_samples --min_frac 0.001 --min_n_sample 10 --digits 6
# PBMC_Perez2022 — CTSE methods and bulk baselines
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_Perez2022 --config_id config01 --truth_type meancpm --methods BLUE,CIBERSORTx,ENIGMAL2,ENIGMAtrace,EPICunmix,InstaPrism,TCA,Unico,bMIND,scTAPE --metrics pearson_cor --truth_transform none --estimate_transform none --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset PBMC_Perez2022 --config_id config01 --baselines bulk,bulk_InstaPrismFrac_regressed --metrics pearson_cor --sample_sets all_samples --min_frac 0.001 --min_n_sample 10 --digits 6
# ROSMAP_AD430_Mathys2023 — CTSE methods and bulk baselines
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset ROSMAP_AD430_Mathys2023 --config_id config01 --truth_type meancpm --methods BLUE,CIBERSORTx,ENIGMAL2,ENIGMAtrace,EPICunmix,InstaPrism,TCA,Unico,bMIND,scTAPE --metrics pearson_cor --truth_transform none --estimate_transform none --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset ROSMAP_AD430_Mathys2023 --config_id config01 --baselines bulk,bulk_InstaPrismFrac_regressed --metrics pearson_cor --sample_sets all_samples --min_frac 0.001 --min_n_sample 10 --digits 6
# ROSMAP_AD92_Xiong2023 — CTSE methods and bulk baselines
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset ROSMAP_AD92_Xiong2023 --config_id config01 --truth_type meancpm --methods BLUE,CIBERSORTx,ENIGMAL2,ENIGMAtrace,EPICunmix,InstaPrism,TCA,Unico,bMIND,scTAPE --metrics pearson_cor --truth_transform none --estimate_transform none --filter_frac truth_cellfrac --min_frac 0.001 --min_n_sample 10 --digits 6
Rscript ../DALE_Eval/eval/evaluate_baseline_cor.R --dataset ROSMAP_AD92_Xiong2023 --config_id config01 --baselines bulk,bulk_InstaPrismFrac_regressed --metrics pearson_cor --sample_sets all_samples --min_frac 0.001 --min_n_sample 10 --digits 6

# =============================================================================
# HIGH-FRACTION-SAMPLE CTSE SPEARMAN EVALUATION
# Evaluate config01/config02 result sets using InstaPrism >0.1 masks.
# =============================================================================
# BRCA_Bassez2021 — high-fraction sample evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset BRCA_Bassez2021 --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --sample_mask ../Benchmarking_obj/BRCA_Bassez2021/evaluation_metadata/sample_mask/InstaPrismfrac_config01_gt0.1.txt --min_n_sample 10 --output_tag highFrac_sample --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset BRCA_Bassez2021 --config_id config02 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --sample_mask ../Benchmarking_obj/BRCA_Bassez2021/evaluation_metadata/sample_mask/InstaPrismfrac_config02_gt0.1.txt --min_n_sample 10 --output_tag highFrac_sample --digits 6
# CRC_Pelka2021 — high-fraction sample evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset CRC_Pelka2021 --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --sample_mask ../Benchmarking_obj/CRC_Pelka2021/evaluation_metadata/sample_mask/InstaPrismfrac_config01_gt0.1.txt --min_n_sample 10 --output_tag highFrac_sample --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset CRC_Pelka2021 --config_id config02 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --sample_mask ../Benchmarking_obj/CRC_Pelka2021/evaluation_metadata/sample_mask/InstaPrismfrac_config02_gt0.1.txt --min_n_sample 10 --output_tag highFrac_sample --digits 6
# LUAD_Kim2020 — high-fraction sample evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset LUAD_Kim2020 --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --sample_mask ../Benchmarking_obj/LUAD_Kim2020/evaluation_metadata/sample_mask/InstaPrismfrac_config01_gt0.1.txt --min_n_sample 10 --output_tag highFrac_sample --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset LUAD_Kim2020 --config_id config02 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --sample_mask ../Benchmarking_obj/LUAD_Kim2020/evaluation_metadata/sample_mask/InstaPrismfrac_config02_gt0.1.txt --min_n_sample 10 --output_tag highFrac_sample --digits 6
# PBMC_1k1k — high-fraction sample evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_1k1k --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --sample_mask ../Benchmarking_obj/PBMC_1k1k/evaluation_metadata/sample_mask/InstaPrismfrac_config01_gt0.1.txt --min_n_sample 10 --output_tag highFrac_sample --digits 6
# PBMC_Perez2022 — high-fraction sample evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_Perez2022 --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --sample_mask ../Benchmarking_obj/PBMC_Perez2022/evaluation_metadata/sample_mask/InstaPrismfrac_config01_gt0.1.txt --min_n_sample 10 --output_tag highFrac_sample --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_Perez2022 --config_id config02 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --sample_mask ../Benchmarking_obj/PBMC_Perez2022/evaluation_metadata/sample_mask/InstaPrismfrac_config02_gt0.1.txt --min_n_sample 10 --output_tag highFrac_sample --digits 6
# PBMC_refined_1k1k — high-fraction sample evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_refined_1k1k --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --sample_mask ../Benchmarking_obj/PBMC_refined_1k1k/evaluation_metadata/sample_mask/InstaPrismfrac_config01_gt0.1.txt --min_n_sample 10 --output_tag highFrac_sample --digits 6
# PBMC_refined_Perez2022 — high-fraction sample evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset PBMC_refined_Perez2022 --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --sample_mask ../Benchmarking_obj/PBMC_refined_Perez2022/evaluation_metadata/sample_mask/InstaPrismfrac_config01_gt0.1.txt --min_n_sample 10 --output_tag highFrac_sample --digits 6
# ROSMAP_AD430_Mathys2023 — high-fraction sample evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset ROSMAP_AD430_Mathys2023 --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --sample_mask ../Benchmarking_obj/ROSMAP_AD430_Mathys2023/evaluation_metadata/sample_mask/InstaPrismfrac_config01_gt0.1.txt --min_n_sample 10 --output_tag highFrac_sample --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset ROSMAP_AD430_Mathys2023 --config_id config02 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --sample_mask ../Benchmarking_obj/ROSMAP_AD430_Mathys2023/evaluation_metadata/sample_mask/InstaPrismfrac_config02_gt0.1.txt --min_n_sample 10 --output_tag highFrac_sample --digits 6
# ROSMAP_AD92_Xiong2023 — high-fraction sample evaluation
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset ROSMAP_AD92_Xiong2023 --config_id config01 --truth_type meancpm --methods all --metrics spearman_cor --filter_frac truth_cellfrac --min_frac 0.001 --sample_mask ../Benchmarking_obj/ROSMAP_AD92_Xiong2023/evaluation_metadata/sample_mask/InstaPrismfrac_config01_gt0.1.txt --min_n_sample 10 --output_tag highFrac_sample --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_performance.R --dataset ROSMAP_AD92_Xiong2023 --config_id config02 --truth_type sumcount_cpm --methods all --metrics spearman_cor --filter_frac truth_transcriptfrac --min_frac 0.001 --sample_mask ../Benchmarking_obj/ROSMAP_AD92_Xiong2023/evaluation_metadata/sample_mask/InstaPrismfrac_config02_gt0.1.txt --min_n_sample 10 --output_tag highFrac_sample --digits 6



# =============================================================================
# CELL-TYPE PAIRWISE CORRELATION 
# Compare cell-type profiles within each method and within the truth matrices for config01
# =============================================================================
# BRCA_Bassez2021 — method and truth cell-type pairwise correlations
Rscript ../DALE_Eval/eval/evaluate_method_celltype_pairwise_cor.R --dataset BRCA_Bassez2021 --config_id config01 --methods all --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_celltype_pairwise_cor.R --dataset BRCA_Bassez2021 --truth_type meancpm --digits 6
# CRC_Pelka2021 — method and truth cell-type pairwise correlations
Rscript ../DALE_Eval/eval/evaluate_method_celltype_pairwise_cor.R --dataset CRC_Pelka2021 --config_id config01 --methods all --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_celltype_pairwise_cor.R --dataset CRC_Pelka2021 --truth_type meancpm --digits 6
# LUAD_Kim2020 — method and truth cell-type pairwise correlations
Rscript ../DALE_Eval/eval/evaluate_method_celltype_pairwise_cor.R --dataset LUAD_Kim2020 --config_id config01 --methods all --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_celltype_pairwise_cor.R --dataset LUAD_Kim2020 --truth_type meancpm --digits 6
# PBMC_1k1k — method and truth cell-type pairwise correlations
Rscript ../DALE_Eval/eval/evaluate_method_celltype_pairwise_cor.R --dataset PBMC_1k1k --config_id config01 --methods all --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_celltype_pairwise_cor.R --dataset PBMC_1k1k --truth_type meancpm --digits 6
# PBMC_Perez2022 — method and truth cell-type pairwise correlations
Rscript ../DALE_Eval/eval/evaluate_method_celltype_pairwise_cor.R --dataset PBMC_Perez2022 --config_id config01 --methods all --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_celltype_pairwise_cor.R --dataset PBMC_Perez2022 --truth_type meancpm --digits 6
# ROSMAP_AD430_Mathys2023 — method and truth cell-type pairwise correlations
Rscript ../DALE_Eval/eval/evaluate_method_celltype_pairwise_cor.R --dataset ROSMAP_AD430_Mathys2023 --config_id config01 --methods all --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_celltype_pairwise_cor.R --dataset ROSMAP_AD430_Mathys2023 --truth_type meancpm --digits 6
# ROSMAP_AD92_Xiong2023 — method and truth cell-type pairwise correlations
Rscript ../DALE_Eval/eval/evaluate_method_celltype_pairwise_cor.R --dataset ROSMAP_AD92_Xiong2023 --config_id config01 --methods all --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_celltype_pairwise_cor.R --dataset ROSMAP_AD92_Xiong2023 --truth_type meancpm --digits 6



# =============================================================================
# SAMPLE-MEAN AND NOISE-VARIANCE EVALUATION
# Build method summaries alongside the corresponding truth summaries.
# =============================================================================
# BRCA_Bassez2021 — method and truth sample-mean/noise-variance summaries
Rscript ../DALE_Eval/eval/evaluate_method_sample_mean_nv.R --dataset BRCA_Bassez2021 --config_id config01 --methods all --lib_norm false --digits 6
Rscript ../DALE_Eval/eval/evaluate_method_sample_mean_nv.R --dataset BRCA_Bassez2021 --config_id config02 --methods all --lib_norm false --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_sample_mean_nv.R --dataset BRCA_Bassez2021 --truth_type sumcount --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_sample_mean_nv.R --dataset BRCA_Bassez2021 --truth_type meancpm --digits 6
# CRC_Pelka2021 — method and truth sample-mean/noise-variance summaries
Rscript ../DALE_Eval/eval/evaluate_method_sample_mean_nv.R --dataset CRC_Pelka2021 --config_id config01 --methods all --lib_norm false --digits 6
Rscript ../DALE_Eval/eval/evaluate_method_sample_mean_nv.R --dataset CRC_Pelka2021 --config_id config02 --methods all --lib_norm false --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_sample_mean_nv.R --dataset CRC_Pelka2021 --truth_type sumcount --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_sample_mean_nv.R --dataset CRC_Pelka2021 --truth_type meancpm --digits 6
# LUAD_Kim2020 — method and truth sample-mean/noise-variance summaries
Rscript ../DALE_Eval/eval/evaluate_method_sample_mean_nv.R --dataset LUAD_Kim2020 --config_id config01 --methods all --lib_norm false --digits 6
Rscript ../DALE_Eval/eval/evaluate_method_sample_mean_nv.R --dataset LUAD_Kim2020 --config_id config02 --methods all --lib_norm false --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_sample_mean_nv.R --dataset LUAD_Kim2020 --truth_type sumcount --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_sample_mean_nv.R --dataset LUAD_Kim2020 --truth_type meancpm --digits 6
# PBMC_1k1k — method and truth sample-mean/noise-variance summaries
Rscript ../DALE_Eval/eval/evaluate_method_sample_mean_nv.R --dataset PBMC_1k1k --config_id config01 --methods all --lib_norm false --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_sample_mean_nv.R --dataset PBMC_1k1k --truth_type meancpm --digits 6
# PBMC_Perez2022 — method and truth sample-mean/noise-variance summaries
Rscript ../DALE_Eval/eval/evaluate_method_sample_mean_nv.R --dataset PBMC_Perez2022 --config_id config01 --methods all --lib_norm false --digits 6
Rscript ../DALE_Eval/eval/evaluate_method_sample_mean_nv.R --dataset PBMC_Perez2022 --config_id config02 --methods BLUE,CIBERSORTx,ENIGMAL2,ENIGMAtrace,EPICunmix,InstaPrism,TCA,Unico,bMIND,scTAPE --lib_norm false --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_sample_mean_nv.R --dataset PBMC_Perez2022 --truth_type sumcount --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_sample_mean_nv.R --dataset PBMC_Perez2022 --truth_type meancpm --digits 6
# ROSMAP_AD430_Mathys2023 — method and truth sample-mean/noise-variance summaries
Rscript ../DALE_Eval/eval/evaluate_method_sample_mean_nv.R --dataset ROSMAP_AD430_Mathys2023 --config_id config01 --methods all --lib_norm false --digits 6
Rscript ../DALE_Eval/eval/evaluate_method_sample_mean_nv.R --dataset ROSMAP_AD430_Mathys2023 --config_id config02 --methods all --lib_norm false --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_sample_mean_nv.R --dataset ROSMAP_AD430_Mathys2023 --truth_type sumcount --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_sample_mean_nv.R --dataset ROSMAP_AD430_Mathys2023 --truth_type meancpm --digits 6
# ROSMAP_AD92_Xiong2023 — method and truth sample-mean/noise-variance summaries
Rscript ../DALE_Eval/eval/evaluate_method_sample_mean_nv.R --dataset ROSMAP_AD92_Xiong2023 --config_id config01 --methods all --lib_norm false --digits 6
Rscript ../DALE_Eval/eval/evaluate_method_sample_mean_nv.R --dataset ROSMAP_AD92_Xiong2023 --config_id config02 --methods all --lib_norm false --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_sample_mean_nv.R --dataset ROSMAP_AD92_Xiong2023 --truth_type sumcount --digits 6
Rscript ../DALE_Eval/eval/evaluate_truth_sample_mean_nv.R --dataset ROSMAP_AD92_Xiong2023 --truth_type meancpm --digits 6

# =============================================================================
# WITHIN-SAMPLE CROSS-GENE SPEARMAN CORRELATION — CONFIG01
# =============================================================================
# Corresponding bulk-baseline tables are produced in the baseline-evaluation section above.

# BRCA_Bassez2021 — within-sample cross-gene correlation
Rscript ../DALE_Eval/eval/evaluate_ctse_sample_cor.R --dataset BRCA_Bassez2021 --config_id config01 --truth_type meancpm --methods all --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_sample_cor.R --dataset CRC_Pelka2021 --config_id config01 --truth_type meancpm --methods all --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_sample_cor.R --dataset LUAD_Kim2020 --config_id config01 --truth_type meancpm --methods all --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_sample_cor.R --dataset PBMC_1k1k --config_id config01 --truth_type meancpm --methods all --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_sample_cor.R --dataset PBMC_Perez2022 --config_id config01 --truth_type meancpm --methods all --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_sample_cor.R --dataset PBMC_refined_1k1k --config_id config01 --truth_type meancpm --methods all --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_sample_cor.R --dataset PBMC_refined_Perez2022 --config_id config01 --truth_type meancpm --methods all --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_sample_cor.R --dataset ROSMAP_AD430_Mathys2023 --config_id config01 --truth_type meancpm --methods all --digits 6
Rscript ../DALE_Eval/eval/evaluate_ctse_sample_cor.R --dataset ROSMAP_AD92_Xiong2023 --config_id config01 --truth_type meancpm --methods all --digits 6

# =============================================================================
# TRUTH-INDEPENDENT GENE PRIORITIZATION
# Build scores for available config01/config02 sample-mean results.
# =============================================================================
# BRCA_Bassez2021 — gene-prioritization scores
Rscript ../DALE_Eval/eval/build_gene_prioritization_scores.R --dataset BRCA_Bassez2021 --config_id config01 --scores all --methods all --lib_norm false --n_core 15 --digits 6
Rscript ../DALE_Eval/eval/build_gene_prioritization_scores.R --dataset BRCA_Bassez2021 --config_id config02 --scores all --methods all --lib_norm false --n_core 15 --digits 6
# CRC_Pelka2021 — gene-prioritization scores
Rscript ../DALE_Eval/eval/build_gene_prioritization_scores.R --dataset CRC_Pelka2021 --config_id config01 --scores all --methods all --lib_norm false --n_core 15 --digits 6
Rscript ../DALE_Eval/eval/build_gene_prioritization_scores.R --dataset CRC_Pelka2021 --config_id config02 --scores all --methods all --lib_norm false --n_core 15 --digits 6
# LUAD_Kim2020 — gene-prioritization scores
Rscript ../DALE_Eval/eval/build_gene_prioritization_scores.R --dataset LUAD_Kim2020 --config_id config01 --scores all --methods all --lib_norm false --n_core 15 --digits 6
Rscript ../DALE_Eval/eval/build_gene_prioritization_scores.R --dataset LUAD_Kim2020 --config_id config02 --scores all --methods all --lib_norm false --n_core 15 --digits 6
# PBMC_1k1k — gene-prioritization scores
Rscript ../DALE_Eval/eval/build_gene_prioritization_scores.R --dataset PBMC_1k1k --config_id config01 --scores all --methods all --lib_norm false --n_core 15 --digits 6
# PBMC_Perez2022 — gene-prioritization scores
Rscript ../DALE_Eval/eval/build_gene_prioritization_scores.R --dataset PBMC_Perez2022 --config_id config01 --scores all --methods all --lib_norm false --n_core 15 --digits 6
Rscript ../DALE_Eval/eval/build_gene_prioritization_scores.R --dataset PBMC_Perez2022 --config_id config02 --scores all --methods all --lib_norm false --n_core 15 --digits 6
# ROSMAP_AD430_Mathys2023 — gene-prioritization scores
Rscript ../DALE_Eval/eval/build_gene_prioritization_scores.R --dataset ROSMAP_AD430_Mathys2023 --config_id config01 --scores all --methods all --lib_norm false --n_core 15 --digits 6
Rscript ../DALE_Eval/eval/build_gene_prioritization_scores.R --dataset ROSMAP_AD430_Mathys2023 --config_id config02 --scores all --methods all --lib_norm false --n_core 15 --digits 6
# ROSMAP_AD92_Xiong2023 — gene-prioritization scores
Rscript ../DALE_Eval/eval/build_gene_prioritization_scores.R --dataset ROSMAP_AD92_Xiong2023 --config_id config01 --scores all --methods all --lib_norm false --n_core 15 --digits 6
Rscript ../DALE_Eval/eval/build_gene_prioritization_scores.R --dataset ROSMAP_AD92_Xiong2023 --config_id config02 --scores all --methods all --lib_norm false --n_core 15 --digits 6


