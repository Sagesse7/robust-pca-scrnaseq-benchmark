# Release changes

## v1.1.0 - Revised manuscript

- Added the combined synthetic-doublet and gene-subset mean-shift simulation
  (`scripts/simulation/combined_perturbations/`; Supplementary Figure S10 and
  eight settings of Table S1), the clustering simulation without background
  dropout (`scripts/simulation/no_background_dropout/`; Supplementary Figures
  S11 and S12 and the no-dropout conditions of Table S1), and the default
  versus SVD-rotated PcaGrid diagnostic (`scripts/pcagrid_diagnostics/`;
  Supplementary Figure S9), with their Source Data and recorded environments.
- Revised Figures 2, 3, 8 and 9 and Supplementary Figure S1. Plotted values
  and Figure 9 ratings are unchanged.
- Added the method-selection flowchart (Figure 10, manual artwork, with its
  editable diagrams.net source).
- Renumbered Supplementary Tables S2--S4 (v1.0.2 Tables S2, S3 and S4 are now
  Tables S4, S2 and S3). `TableS04_subspace_clustering_correlations_source_data.csv`
  is renamed `TableS03_...`, and `Figure09_evidence_table.csv` cites the
  replicate-level table as Table S2. Table contents are unchanged.
- Added `scripts/figures/check_revision_text_values.R`, which recomputes the
  values quoted in the revised text from Source Data.
- Code, Source Data and figures not listed in `docs/changes_from_v1.0.2.md`
  are unchanged.

The three new analyses were run for this release; the v1.0.2 simulations,
real-data analyses and runtime benchmark were not rerun.

## v1.0.2 - Figure presentation update

- Updated Figures 2--8 and S1--S8 to match the revised manuscript artwork.
- Increased small labels and adjusted panel dimensions and spacing.
- Arranged Figure S1 in a two-by-two layout.
- Used horizontal numeric axis labels where appropriate, retaining angled
  method names in Figures 6, 7a, S6, and S8.
- Aligned ARI/Score titles with their colorbars in Figures 3 and S1--S3.
- Updated plotting scripts and shared export/axis-spacing helpers so these
  adjustments are reproduced automatically.
- Preserved numerical Source Data, model-fitting code, random-seed logic,
  preprocessing, reported results, and the appearance of Figures 1 and 9.

The validation is a figure-regeneration check, not a new execution of the
simulation, real-data model-fitting, or runtime experiments.
