# Changes from release v1.0.2 to v1.1.0

Everything not listed here is unchanged from release v1.0.2.

## New analyses

| Analysis | Manuscript item | Directory |
|---|---|---|
| Combined synthetic doublets and gene-subset mean shifts | Supplementary Figure S10; Table S1 | `scripts/simulation/combined_perturbations/` |
| Clustering without background dropout | Supplementary Figures S11 and S12 | `scripts/simulation/no_background_dropout/` |
| Default versus SVD-rotated PcaGrid | Supplementary Figure S9 | `scripts/pcagrid_diagnostics/` |

Their code relative to `scripts/simulation/formal_background_dropout_simulation/`,
which itself is unchanged:

| File | Combined perturbations | No background dropout | PcaGrid diagnostic (`canonical_sources/`) |
|---|---|---|---|
| `R/simulation_utils.R` | identical | identical | identical |
| `R/dimensionality_reduction_methods.R` | identical | PCP fallback added | identical |
| `R/combined_conditions.R` | new | -- | -- |
| `scripts/simulation1/run_simulation1.R` | extended | `--background-dropout-mid=none` added | -- |
| `scripts/simulation1/aggregate_simulation1.R` | extended | identical | -- |
| `scripts/simulation2/run_simulation2.R` | extended | -- | -- |
| `scripts/simulation2/aggregate_simulation2.R` | extended | -- | -- |
| `config/sim_params_1_v3.xlsx` | replaced by `parameters/sim_params_combined.xlsx` | identical | -- |

"Extended" runners build the combined conditions and record their design
diagnostics; the extended aggregation scripts add these columns and check that
perturbed and reference runs share the same background and protocol. The PCP
fallback and the `--background-dropout-mid=none` option are described in
`scripts/simulation/no_background_dropout/README.md`.

## Figures

| Item | Change |
|---|---|
| Figure 2 | Colourblind-friendly method colours and line types shared with Figure 8; label for the unit-weight segment shared by Winsor, Quad, Ball and LR. |
| Figure 3 | Black outline on the highest mean in each column; finer colour bar. |
| Figure 8 | Method colours and line types shared with Figure 2; new panels c and d show the 0–7 s range on a linear axis; plain-number labels on the logarithmic axes. |
| Figure 9 | Evidence row cites Supplementary Table S2 (renumbered) for the dropout GMM column and Figure 3 only for the doublet/mean-shift GMM column. Ratings unchanged. |
| Figure 10 | New method-selection flowchart (manual artwork, with its `.drawio` source). |
| Figure S1 | Black outline on the highest mean ARI in each column; finer colour bar. |
| Figures S9--S12 | New. |

The plotted values of Figures 2, 3, 8 and S1 are unchanged. Revised figure
files replace the v1.0.2 files at the same paths in `figures/`.

## Scripts

New in `scripts/figures/`: one script for each revised or new figure (see
`scripts/README.md`), `figure02_08_method_styles.R`,
`prepare_revision_source_data.R` and `check_revision_text_values.R`. The v1.0.2
scripts that draw the earlier Figures 2, 3, 8, 9 and S1 are unchanged; the
new scripts are run after them. Three v1.0.2 scripts were updated for the
table renumbering:

| Script | Change |
|---|---|
| `build_figure09_evidence.R` | Cites Supplementary Table S2 instead of S3 in `Figure09_evidence_table.csv`. |
| `build_subspace_clustering_correlations.R` | Writes `TableS03_...` instead of `TableS04_...`. |
| `build_dropout_paired_comparison.R` | Message only. |

## Source Data and table numbering

New Source Data files are listed in `Source_Data/README.md`.
`Figure09_evidence_table.csv` now cites Table S2, and
`TableS04_subspace_clustering_correlations_source_data.csv` is renamed
`TableS03_...`. Table contents are unchanged.

| v1.0.2 | v1.1.0 | Source-data file |
|---|---|---|
| Table S1 | Table S1 (eight combined settings and the no-dropout conditions added) | `simulation_figures_input_alpha005.csv`, `subspace_figures_input_alpha005.csv`, `combined_simulation_*_input_alpha005.csv`, `no_dropout_simulation_clustering_input_alpha005.csv` |
| Table S2 | Table S4 | `Table_PcaGrid_QC_source_data.csv` |
| Table S3 | Table S2 | `Appendix_simulation1_dropout_pcp_ktau_paired_difference.csv` |
| Table S4 | Table S3 | `TableS03_subspace_clustering_correlations_source_data.csv` |
