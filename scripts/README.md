# Scripts

| Subdirectory | Purpose |
|---|---|
| `simulation/` | Clustering and stability simulations, including the combined perturbations and the simulation without background dropout. |
| `pcagrid_diagnostics/` | Default versus SVD-rotated PcaGrid diagnostic. |
| `real_data/` | PBMC, Pancreas, and Bhattacherjee analyses. |
| `runtime/` | Matched runtime benchmark. |
| `figures/` | Manuscript figure and derived-summary generation, Source Data preparation for the new analyses, and the check of values quoted in the manuscript. |
| `utils/` | Shared plotting helpers. |

## Replot the supplied Source Data

This route does not rerun the experiments. Place the manuscript CSV files in
`Source_Data/` and run the commands below from the repository root. Some
scripts rewrite derived CSVs, so use a working copy of Source Data. Figure
outputs go to `figures/`, replacing the supplied copies when run in place.

Use a UTF-8 locale and install Arial for the recorded figure layout. Check
`Rscript -e 'stopifnot(l10n_info()[["UTF-8"]])'` before plotting. On Linux,
select an installed UTF-8 locale, such as `C.UTF-8`; the package versions are
recorded in `environment/figure_generation_package_versions.csv`.

The v1.0.2 plotting environment is additionally recorded in
`environment/figure_presentation_20260922_packages.csv` and
`environment/figure_presentation_20260922_sessionInfo.txt`.
The export helper uses `xml2` and `systemfonts` to align the ARI/Score title
with the horizontal colorbar in Figures 3 and S1--S3. This step is included
automatically in the commands below; no manual figure editing is needed.

The updated figure export also requires `xml2` and `systemfonts` for precise
colorbar-title alignment. The helper `scripts/utils/axis_spacing.R` equalizes
the bottom-axis space in Figures 4 and S4. The normal commands below apply
these layout adjustments automatically; no manual editing of the exported
figures is required. Each plotting script exports PDF, editable SVG, and PNG;
the repository distributes the final PDFs.

```bash
Rscript scripts/figures/plot_simulation1_clustering_combined.R
Rscript scripts/figures/plot_simulation_support_from_source_data.R
Rscript scripts/figures/plot_simulation2_pcwise_from_source_data.R
Rscript scripts/figures/plot_realdata_from_source_data.R
Rscript scripts/figures/plot_runtime_from_source_data.R
Rscript scripts/figures/build_figure09_evidence.R
Rscript scripts/figures/plot_main_figures_02_09.R
Rscript scripts/figures/plot_alpha_sensitivity_from_source_data.R
Rscript scripts/figures/build_dropout_paired_comparison.R
Rscript scripts/figures/build_subspace_clustering_correlations.R
```

Figures S4/S5 are replotted by `plot_simulation2_pcwise_from_source_data.R`.
The separate RDS builder below is needed only when recalculating their
underlying PC-wise values. Figure 9 uses the supplied author-curated rating
table; `build_figure09_evidence.R` recalculates its quantitative evidence,
not the ratings themselves.

### Figures 2, 3, 8, 9, S1 and S9--S12

Run these commands after the commands above. They draw Figures 2, 3, 8 and 9
and Supplementary Figure S1 as shown in the manuscript, replacing the earlier
versions written by the commands above, and Supplementary Figures S9--S12. They read
`Source_Data/` (`--source-data=<directory>` to change) and write to `figures/`
(`--output-dir=<directory>` to change). Besides the packages above they use
`ragg`, `scales` and `farver`; the recorded versions are in
`environment/figures_and_source_data_sessionInfo.txt`. The Figure 9 script
must be run in a UTF-8 locale.

```bash
Rscript scripts/figures/plot_figure02_overlap_label.R
Rscript scripts/figures/plot_figure03_S01_maximum_outlines.R
Rscript scripts/figures/plot_figure08_panel_links.R
LANG=en_US.UTF-8 Rscript scripts/figures/plot_figure09_table_reference.R
Rscript scripts/figures/plot_figureS09_pcagrid_diagnostics.R
Rscript scripts/figures/plot_figureS10_combined_perturbations.R
Rscript scripts/figures/plot_figureS11_S12_no_dropout.R
```

| Script | Output | Source Data |
|---|---|---|
| `plot_figure02_overlap_label.R` | Figure 2 | `Figure02_weight_functions_source_data.csv` |
| `plot_figure03_S01_maximum_outlines.R` | Figure 3, Supplementary Figure S1 | `Figure03_..._maximum_source_data.csv`, `FigureS01_..._maximum_source_data.csv` |
| `plot_figure08_panel_links.R` | Figure 8 | `Figure08_runtime_scaling_source_data.csv` |
| `plot_figure09_table_reference.R` | Figure 9 | `Figure09_method_summary_source_data.csv` |
| `plot_figureS09_pcagrid_diagnostics.R` | Supplementary Figure S9 | `FigureS09a_...`, `FigureS09b-d_...` |
| `plot_figureS10_combined_perturbations.R` | Supplementary Figure S10 | `FigureS10a_...`, `FigureS10b_...` |
| `plot_figureS11_S12_no_dropout.R` | Supplementary Figures S11 and S12 | `FigureS11_...`, `FigureS12_...` |

`figure02_08_method_styles.R` holds the method colours and line types shared
by Figures 2 and 8. The Figure 9 script uses the drawing code of
`plot_main_figures_02_09.R`; its evidence row is written in the script and
matches `Figure09_evidence_table.csv` (Figure 3 only for the doublet/mean-shift
GMM column; Table S2 for the dropout GMM column). The
heatmap scripts recompute the column maxima from the unrounded means and stop
if they differ from the stored `IsMaximum` flags.

Figure 10 (method-selection flowchart) was drawn manually;
`figures/main_paper/Figure10_method_selection_flowchart.drawio` is the
editable diagrams.net source.

### Values quoted in the text

```bash
Rscript scripts/figures/check_revision_text_values.R
```

This recomputes, from `Source_Data/` only, the values behind 24 statements in
the Supplementary sections on PcaGrid, combined perturbations and clustering
without background dropout and in the captions of Figures 3, S1, S10 and S12, prints each next to its wording, and
exits with status 1 if any value no longer matches or a comparison does not
cover the expected conditions, methods and replicates.

## Prepare Source Data after a full rerun

First follow the [simulation](simulation/formal_background_dropout_simulation/README.md),
[real-data](real_data/formal_realdata_pairwise_calibration/README.md), and
[runtime](runtime/matched_runtime_benchmark/README.md) run instructions.
The commands here use their default `results/` layout and do not fit models.
Run them from the repository root in the same Bash session, using a fresh
`results/publication/` directory to avoid mixing runs.

### Simulation aggregates

```bash
set -euo pipefail
RESULTS_ROOT="$PWD/results"
PUBLICATION_ROOT="$RESULTS_ROOT/publication"
PUBLICATION_SD="$PUBLICATION_ROOT/Source_Data"
Rscript scripts/figures/prepare_simulation_source_data.R \
  --simulation1-dir="$RESULTS_ROOT/simulation1" --simulation2-dir="$RESULTS_ROOT/simulation2" \
  --rds-root="$RESULTS_ROOT" --output-dir="$PUBLICATION_SD"
```

This exports the two main simulation inputs, Figure S6 PC10/PC20 values,
Figure S8 alpha comparisons, and Table S4 (PcaGrid quality-control) diagnostics. It selects the primary
alpha where appropriate, preserves all displayed settings, standardizes method
labels, and makes RDS paths relative to `--rds-root`. No fitted results are
changed. For archived aggregates, `--rds-root` must match the original common
path prefix recorded in their `CleanPath` and `RDS_Path` columns. The optional
`--qc-source` changes only the diagnostic table's provenance label; the supplied
manuscript table uses `Formal 2026-07-18/19 rerun`.

### PC-wise values from saved loadings

```bash
Rscript scripts/figures/build_simulation2_pcwise_from_formal_rds.R \
  "$RESULTS_ROOT" "$PUBLICATION_SD/subspace_figures_input_alpha005.csv" "$PUBLICATION_ROOT"
```

The three positional arguments are the RDS path root, the primary stability
CSV, and an output root. The last argument is named `latex_journal_root` in
the script, but no LaTeX files are required. The script writes S4/S5 CSVs
under `Source_Data/` and preview figures under `Appendix/`. It verifies
reference/perturbed metadata and checks recomputed subspace values against
the stability aggregate. Saved RDS files are generated by the simulation
runners and are not distributed with the code package.

### Real-data results

```bash
Rscript scripts/figures/prepare_figure06_hierarchical_source_data.R \
  --pbmc-dir="$RESULTS_ROOT/real_data/pbmcs" \
  --pancreas-dir="$RESULTS_ROOT/real_data/pancreas" \
  --bhattacherjee-dir="$RESULTS_ROOT/real_data/bhattacherjee" \
  --output="$PUBLICATION_SD/Figure06_realdata_gmm_pc10_ari_source_data.csv" \
  --subspace-output="$PUBLICATION_SD/Figure07_realdata_subspace_pc10_source_data.csv" \
  --sensitivity-output="$PUBLICATION_SD/FigureS07_realdata_pc10_vs_pc20_gmm_reproducibility_source_data.csv"
```

The builder retains the Figure 6 clustering-run hierarchy and exports one
Figure 7 subspace value per subset. Figure S7 uses the same repeated-clustering
CSV inputs. Optional `--pbmc-status`, `--pancreas-status`, and
`--bhattacherjee-status` set provenance text only. For the supplied manuscript
files, all three were `validated merged formal result; PCP XV corrected`;
new runs use `manuscript analysis` unless a status is explicitly supplied.

### Runtime and final plots

After the runtime README's export step:

```bash
cp "$RESULTS_ROOT/runtime/Source_Data/runtime_benchmark_results_matched.csv" "$PUBLICATION_SD/"
cp "$RESULTS_ROOT/runtime/Source_Data/runtime_benchmark_summary_matched.csv" "$PUBLICATION_SD/"
cp "$RESULTS_ROOT/runtime/Source_Data/Figure08_runtime_scaling_source_data.csv" "$PUBLICATION_SD/"
```

For final plotting, use a separate working copy of this repository containing
the supplied Source Data, replace the regenerated CSVs with those from `$PUBLICATION_SD`,
and run the replot commands above. Keep the supplied Figure 9 rating table as
an author-assigned input rather than treating it as an automatically derived
result. Compare regenerated scientific values before replacing manuscript
files; runtime measurements and run-specific metadata can differ on a new run.

Figures 3 and S1 are drawn from the `_maximum_source_data.csv` files, which add
the `IsMaximum` column to `Figure03_..._source_data.csv` and
`FigureS01_..._source_data.csv`. If these two files are replaced, rebuild the
`_maximum_source_data.csv` files from them in the same way (section 2 of
`prepare_revision_source_data.R`) before replotting.

### Combined perturbations, no background dropout and PcaGrid diagnostic

The run outputs of these three analyses are not distributed. After running
the [combined-perturbation](simulation/combined_perturbations/README.md),
[no-background-dropout](simulation/no_background_dropout/README.md) and
[PcaGrid diagnostic](pcagrid_diagnostics/README.md) workflows:

```bash
Rscript scripts/figures/prepare_revision_source_data.R --combined-results=<combined run root> --no-dropout-results=<no-dropout run root> --pcagrid-run=<PcaGrid diagnostic directory> --v102-source-data=<Source_Data of release v1.0.2> --output-dir=<new empty directory>
```

| Argument | Files read |
|---|---|
| `--combined-results` | `clustering/simulation1_background_metrics_long.csv`, `subspace/simulation2_background_similarity_long.csv` |
| `--no-dropout-results` | `clustering/simulation1_background_metrics_long.csv` |
| `--pcagrid-run` | `merged_10_replicates.csv`, `gene_MAD_replicate1.csv` |
| `--v102-source-data` | `Figure03_..._source_data.csv`, `FigureS01_..._source_data.csv`, `simulation_figures_input_alpha005.csv`, `TableS04_subspace_clustering_correlations_source_data.csv`, `Figure09_evidence_table.csv` |

`--v102-source-data` must be the `Source_Data/` directory of release v1.0.2
(tag `v1.0.2`), because the script derives the renumbered Table S3 file and
the current `Figure09_evidence_table.csv` from the v1.0.2 files.
`build_subspace_clustering_correlations.R` and `build_figure09_evidence.R`
write these two files directly under their current names and table numbers.

The script fits no model; it filters, relabels and averages the run outputs,
and stops if a condition, replicate or method is missing, a metric is not
finite, a run setting differs from the design, or a column maximum is not
unique. Internal method names are converted to publication names (Grid to
PcaGrid, Hubert to PcaHubert, Tau to K's tau), only alpha = 0.05 rows are kept,
and RDS paths are made relative to the run root. The design and code-version
labels (`NoiseDesign`, `NoiseDesignDiagnostic`, `CodeVersion`,
`CleanCodeVersion`) are set to the names written by the distributed code; the
formal runs recorded earlier internal names for the same settings.
