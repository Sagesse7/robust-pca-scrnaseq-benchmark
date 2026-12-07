# Code and figure validation

Initial validation date: 2026-08-07

## Revised-manuscript release, 2026-12-06/07 (v1.1.0)

- Started from public GitHub main commit `ea8a146`.
- Ran, from the repository root and in order, every command in the "Replot
  the supplied Source Data" section of `scripts/README.md`, including
  `check_revision_text_values.R`; all completed, and every file in
  `Source_Data/` was byte-identical before and after the run.
- The 22 distributed figure PDFs (Figures 1--10 and S1--S12) were
  pixel-identical at 300 dpi to the figures of the revised manuscript.
- `check_revision_text_values.R` reproduced all 24 values it checks in the
  text and captions.
- The Source Data of the three new analyses, rebuilt from the full-rerun
  outputs with `prepare_revision_source_data.R`, matched the distributed files
  byte-for-byte.
- The distributed simulation code was rerun locally for one replicate of a
  combined condition and of a condition without background dropout. ARI values
  and selected component counts matched the Source Data exactly; other metrics
  differed by less than 1e-13.
- All 59 distributed R files parsed successfully.

This check did not rerun the full simulations, the PcaGrid model fits, or the
real-data and runtime experiments. Pixel identity was checked in the recorded
environment (`environment/figures_and_source_data_sessionInfo.txt`).

## Figure presentation validation, 2026-09-22 (v1.0.2)

- Started from public GitHub main commit `458dfb7`; earlier validation sections
  below describe the previous release and are retained as history.
- Successfully ran all seven plotting scripts covering Figures 2--9 and S1--S8.
- Compared all 17 distributed figure PDFs with the current manuscript artwork
  at 150 dpi: every figure was pixel-identical, including the unchanged Figure 1.
- Confirmed all 27 files in `Source_Data/` were byte-identical to the public
  baseline after regeneration (25 numerical CSVs, a CSV manifest, and README).
- Confirmed every file under `scripts/simulation/`, `scripts/real_data/`, and
  `scripts/runtime/` was byte-identical to the public baseline.
- Parsed all distributed R scripts successfully.
- Added recorded plotting-package versions and session information under
  `environment/figure_presentation_20260922_*`.

This check changed figure presentation and documentation only. It did not
repeat model fitting, runtime measurements, or the earlier method smoke test.
Pixel identity was checked in the recorded environment; font availability or
different rendering-library versions can affect reproduction elsewhere.

This repository was validated against the manuscript, Supplementary Material,
manuscript Source Data, and final quantitative figure files. The validation
regenerated figures and derived summaries; it did not rerun the simulation or
real-data experiments.

## Manuscript-aligned analysis settings

- Main pairwise calibration: `alpha = 0.05`; `0.10` and `0.20` are sensitivity
  settings only.
- Main retained dimensionality: PC10; PC20 is a sensitivity setting.
- Real-data GMM candidate component range: `G = 1:15`.
- Real-data design: 2,000 HVGs, 20 independently sampled subsets, and 10
  clustering runs per embedding.
- Louvain shared-nearest-neighbor parameter: `k = 15`.
- PCP loadings are estimated from the low-rank component, but all downstream
  PCP scores use the common preprocessed matrix through `X %*% V`, as stated in
  the manuscript.
- PBMC preprocessing retains only features annotated as `Gene Expression`
  before normalization and HVG selection.
- Figure display order: PCA, PcaGrid, PcaHubert, PCP, K's tau,
  Winsor, Quad, Ball, Shell, and LR.

## Initial checks completed (historical)

- All distributed R scripts parsed successfully.
- The distributed method smoke test completed successfully for the checks
  implemented in that script.
- Figures 2--9 and Supplementary Figures S1--S8 were regenerated from the
  manuscript Source Data.
- All 16 regenerated quantitative PDF figures were pixel-identical to the
  corresponding manuscript figure files at 150 dpi.
- CSV files regenerated or rewritten by the figure workflow matched the
  manuscript Source Data exactly.
- Figure 1 is a manually assembled study-design schematic and is therefore not
  claimed as a code-generated figure.

## Documentation and export check, 2026-08-30

- All 31 distributed R files parsed successfully; the distributed smoke test
  passed.
- All 13 Bash examples passed syntax checks. Command recording confirmed 21
  clustering-simulation tasks, one reference plus 20 perturbed stability tasks,
  three real-data runners, and 350 distinct runtime tasks without executing
  those full experiments.
- Eight simulation/real-data CSVs exported from retained formal aggregates,
  and the runtime plot-input CSV exported from its retained summary, matched
  the manuscript files byte-for-byte when using the recorded provenance labels.
- The complete replot workflow preserved all 25 numerical Source Data CSVs;
  all 16 quantitative figures were pixel-identical to the manuscript at 150 dpi.
- Export guards rejected duplicate simulation keys, a mismatched RDS path root,
  and nonempty simulation-export destinations.

This check did not repeat raw-input model fitting or runtime measurement in a
fresh formal environment. Analysis algorithms, seed logic, and reported
scientific values were not changed.

## Distribution boundary

The repository includes the curated manuscript Source Data and final figure
files used for submission. It does not include raw third-party datasets, frozen
intermediate results, scheduler logs, or institution-specific job-submission
scripts. Input accessions and checksums are documented under `data/`.
