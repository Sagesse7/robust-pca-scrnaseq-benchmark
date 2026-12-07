# Source Data

> **Final validated status (2026-07-29):** The clustering and stability
> simulations, the PBMC RNA-only correction, Pancreas, and Bhattacherjee have
> all been updated or reconfirmed
> from completed formal reruns. The real-data PCP results use loadings estimated
> from the PCP low-rank component and the common score rule `X %*% V`. Files
> combining the three real datasets use the validated result for every dataset.

This directory contains curated CSV files underlying the current manuscript
and Supplementary Material. `figure_manifest.csv` maps each item to its
source-data file and generating script.

## Main manuscript

| Item | Source-data file(s) |
|---|---|
| Figure 1 | Manual workflow artwork; no numerical Source Data. |
| Figure 2 | `Figure02_weight_functions_source_data.csv` |
| Figure 3 | `Figure03_simulation1_gmm_pc10_clustering_ari_nmi_maximum_source_data.csv` (plotted values with the column-maximum flag); the same values without the flag in `Figure03_simulation1_gmm_pc10_clustering_ari_nmi_source_data.csv`; replicate-level values in `simulation_figures_input_alpha005.csv` |
| Figures 4–5 | `subspace_figures_input_alpha005.csv` |
| Figure 6 | `Figure06_realdata_gmm_pc10_ari_source_data.csv`; this file retains the outer `Replicate` and inner `ClusterRep` identifiers. The two main panels plot 20 within-subset means for FULL-vs-subset and subset-vs-labels; the FULL-vs-labels mean and range from 10 clustering runs on one FULL embedding are overlaid as references in the label-agreement panel. PCP scores use `X %*% V`. |
| Figure 7 | `Figure07_realdata_subspace_pc10_source_data.csv`; unchanged by the PCP score correction because the loading vectors are unchanged. |
| Figure 8 | `Figure08_runtime_scaling_source_data.csv`; replicate-level values in `runtime_benchmark_results_matched.csv` and the unduplicated seven-setting summary in `runtime_benchmark_summary_matched.csv` |
| Figure 9 | `Figure09_method_summary_source_data.csv` (author-curated qualitative ratings); `Figure09_evidence_table.csv` (60 method-dimension rows with quantitative evidence derived from the upstream simulation, real-data, and Figure 8 runtime Source Data) |
| Figure 10 | Manual method-selection flowchart; no numerical Source Data. |

## Supplementary Material

| Item | Source-data file(s) |
|---|---|
| Figure S1 | `FigureS01_simulation1_gmm_pc10_ari_with_k_maximum_source_data.csv` (plotted values with the column-maximum flag); the same values without the flag in `FigureS01_simulation1_gmm_pc10_ari_with_k_source_data.csv`; replicate-level values in `simulation_figures_input_alpha005.csv` |
| Figure S2 | `FigureS02_simulation1_kmeans_pc10_ari_nmi_source_data.csv`; `simulation_figures_input_alpha005.csv` |
| Figure S3 | `FigureS03_simulation1_louvain_pc10_ari_nmi_source_data.csv`; `simulation_figures_input_alpha005.csv` |
| Figure S4 | `FigureS04_simulation2_pcwise_pc10_source_data.csv`; replicate-level values in `FigureS04_simulation2_pcwise_pc10_replicate_source_data.csv`; individual PC1--PC20 values in `FigureS04_simulation2_pcwise_pc1_pc20_source_data.csv`; validation against the authoritative subspace results in `FigureS04_simulation2_pcwise_validation.csv` |
| Figure S5 | `FigureS05_simulation2_pcwise_rank_source_data.csv` |
| Figure S6 | `FigureS06_simulation1_pc10_vs_pc20_gmm_ari_source_data.csv` |
| Figure S7 | `FigureS07_realdata_pc10_vs_pc20_gmm_reproducibility_source_data.csv` |
| Figure S8 | `FigureS08_alpha_sensitivity_source_data.csv` |
| Figure S9 | `FigureS09a_pcagrid_gene_mad_source_data.csv`; `FigureS09b-d_pcagrid_replicate_metrics_source_data.csv` |
| Figure S10 | `FigureS10a_combined_gmm_pc10_ari_source_data.csv`; `FigureS10b_combined_subspace_pc10_source_data.csv`; replicate-level values in `combined_simulation_clustering_input_alpha005.csv` and `combined_simulation_subspace_input_alpha005.csv` |
| Figure S11 | `FigureS11_no_dropout_baseline_source_data.csv` |
| Figure S12 | `FigureS12_no_dropout_gmm_pc10_source_data.csv` |
| Figures S11--S12, all summaries | `no_dropout_clustering_summary.csv`; replicate-level values in `no_dropout_simulation_clustering_input_alpha005.csv` |
| Comparison without background dropout versus midpoint 0 (Supplementary text) | `no_dropout_vs_midpoint0_paired_comparison.csv` |
| Table S1 | `simulation_figures_input_alpha005.csv`; `subspace_figures_input_alpha005.csv`; for the eight combined settings, `combined_simulation_clustering_input_alpha005.csv` and `combined_simulation_subspace_input_alpha005.csv`; for the no-dropout conditions, `no_dropout_simulation_clustering_input_alpha005.csv` |
| Table S2 | `Appendix_simulation1_dropout_pcp_ktau_paired_difference.csv` |
| Table S3 | `TableS03_subspace_clustering_correlations_source_data.csv` |
| Table S4 | `Table_PcaGrid_QC_source_data.csv` |

Supplementary Tables S2, S3 and S4 were Tables S3, S4 and S2 in release
v1.0.2; their contents are unchanged.

Raw third-party data and historical or diagnostic result versions are not part
of this curated directory. Compute-node hostnames are operational metadata and
have been removed from the public replicate-level runtime aggregate.

## Column notes

For the files below, all values are for alpha = 0.05, and means and SDs, where
given, are over the 10 simulation replicates (`N`). Method names are the
publication names (PcaGrid, PcaHubert, K's tau).

**Figure 3 and Figure S1 (`..._maximum_source_data.csv`).** The columns of the
corresponding files without the suffix, with values unchanged, plus
`IsMaximum`: `TRUE` for the highest unrounded mean in each column of the
heatmap (Figure 3: each metric, perturbation and level; Figure S1: each
perturbation and level). Every column has exactly one maximum, and the
Figure S1 maxima are the Figure 3 ARI maxima.

**Figure S9a.** Genes of replicate 1 (base seed 13346) after the benchmark
gene filter. `ZeroFraction`: fraction of cells with zero counts before
normalization. `MAD`: median absolute deviation after log-CPM transformation
and gene-wise standardization. `DominantComponent`: the components among
PC1--PC10 of PcaGrid (default) whose largest absolute loading is on this gene
(comma-separated; empty for other genes).

**Figure S9b--d.** One row per replicate and method. `Method`:
PcaGrid (default), PcaGrid (SVD-rotated) or PCA. `Genes`: genes after
filtering. `MedianLargestSquaredLoading_PC1toPC10`: median over PC1--PC10 of
each component's largest squared gene loading (panel b).
`MinLargestSquaredLoading_PC1toPC10`: smallest of these ten values.
`PC1_MAD`: MAD of the PC1 scores (panel c). `BestSingleGeneMAD`: largest
single-gene MAD in the replicate (the dotted line in panel c is its mean over
replicates).
`GMM_ARI_PC10` (panel d) and `KMeans_ARI_PC10` (mean over 20 k-means seeds).
`DominantGeneZeroFractionMin`/`Max`: range of `ZeroFraction` over the genes
that dominate PC1--PC10 of PcaGrid (default); empty for the other methods.

**Figure S10a.** Mean GMM ARI (PC10) for each condition and method.
`DoubletFractionPct` and `ShiftedSourceSingletPct` define the condition
(0 = absent); `IsMaximum` marks the highest unrounded mean of each condition.

**Figure S10b.** Replicate-level PC10 subspace similarity for the conditions
with doublets. `Series` is the shift setting shown by box colour.

**Figures S11 and S12, `no_dropout_clustering_summary.csv`.** `Metric`: ARI or
NMI; `Algorithm`: GMM, k-means or Louvain; `PCs`: 10 or 20; `Min`/`Max`: range
over replicates. Figure S11 is the unperturbed data (`Condition = clean`,
ParamID 1); Figure S12 is GMM on PC10 for the single-perturbation sweeps, with
`IsMaximum` marking the highest unrounded mean of each metric and level.

**`no_dropout_vs_midpoint0_paired_comparison.csv`.** Mean over the 10 paired
replicates without background dropout (`NoDropoutMean`) and with the
midpoint-0 background of the formal simulation (`Midpoint0Mean`, from `simulation_figures_input_alpha005.csv`),
and `Difference = NoDropoutMean - Midpoint0Mean`. `Metric`
includes `k_gmm_pc10`, the number of GMM components selected by BIC.
ParamID 18 (2% shifted cells, shift magnitude 2) repeats the setting of
ParamID 12 in both designs; `UniqueCondition = FALSE` marks it so that
summaries over conditions count it once (15 unique conditions).

**Replicate-level inputs of the combined and no-dropout simulations.** One row per condition,
replicate and method, as written by the aggregation scripts, with `SourceFile`
naming the aggregate.
In the combined files, `Role`, `Tier`, `DoubletControlParamID` and
`ShiftControlParamID` describe the design (see
`scripts/simulation/combined_perturbations/code/config/condition_map.csv`);
`RDS_Path` and `CleanPath` are relative to the run root. `NoiseDesign`,
`NoiseDesignDiagnostic`, `CodeVersion` and `CleanCodeVersion` use the labels
written by the distributed code. In
`no_dropout_simulation_clustering_input_alpha005.csv`, `BackgroundDropoutMid`
is empty and `NoiseDesign` is `no_background_dropout`; `pcp_svd_fallbacks` and
`pcp_pca_fallback` record the PCP fallback (see
`scripts/simulation/no_background_dropout/README.md`) and are empty for fits
that ran without it.
