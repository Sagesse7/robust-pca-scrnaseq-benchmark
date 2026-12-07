# Benchmarking and Generalizing Robust Principal Component Analysis for Single-Cell RNA Sequencing

This repository is the reproducibility companion for the manuscript of the
same title. It contains the analysis and figure-generation code, curated Source
Data underlying the reported figures and tables, final figure files, and the
recorded R environment.

Release v1.1.0 corresponds to the revised manuscript. Changes from release
v1.0.2 are listed in [`CHANGELOG.md`](CHANGELOG.md) and
[`docs/changes_from_v1.0.2.md`](docs/changes_from_v1.0.2.md).

## Contents

| Path | Contents |
|---|---|
| `scripts/simulation/` | Clustering- and stability-simulation workflows, including the combined perturbations and the simulation without background dropout. |
| `scripts/pcagrid_diagnostics/` | Default versus SVD-rotated PcaGrid diagnostic. |
| `scripts/real_data/` | PBMC, Pancreas, and Bhattacherjee analyses. |
| `scripts/runtime/` | Matched runtime benchmark. |
| `scripts/figures/` | Source Data preparation, figure-generation scripts, and the check of values quoted in the manuscript. |
| `Source_Data/` | Curated CSV files underlying manuscript and Supplementary results. |
| `figures/` | Final manuscript and Supplementary figure files. |
| `data/` | Data sources, expected file layout, and checksums. |
| `docs/` | Reproducibility notes and file-level changes from v1.0.2. |
| `environment/` | Recorded R environments. |
| `figure_manifest.csv` | Mapping from each figure or table to its Source Data and generating script. |

Raw third-party data, frozen intermediate results, raw simulation outputs,
server logs, and computing-system-specific job scripts are not included.

Software-version records are in [`environment/`](environment/). The commands
below assume the required R packages have been installed.

## Analysis overview

The benchmark compares PCA, PcaGrid, PcaHubert, PCP, K's tau, Winsor, Quad,
Ball, Shell, and LR. The primary analyses use `alpha = 0.05`, the first 10
principal components, and Gaussian mixture model clustering with candidate
component counts `G = 1:15`. Additional settings are documented in
[`docs/reproducibility_notes.md`](docs/reproducibility_notes.md).

## Running the analyses

Data accessions, download links, checksums, and the required local layout are
given in [`data/README.md`](data/README.md). Analysis commands are provided in:

- [`scripts/simulation/formal_background_dropout_simulation/README.md`](scripts/simulation/formal_background_dropout_simulation/README.md)
- [`scripts/simulation/combined_perturbations/README.md`](scripts/simulation/combined_perturbations/README.md)
- [`scripts/simulation/no_background_dropout/README.md`](scripts/simulation/no_background_dropout/README.md)
- [`scripts/pcagrid_diagnostics/README.md`](scripts/pcagrid_diagnostics/README.md)
- [`scripts/real_data/formal_realdata_pairwise_calibration/README.md`](scripts/real_data/formal_realdata_pairwise_calibration/README.md)
- [`scripts/runtime/matched_runtime_benchmark/README.md`](scripts/runtime/matched_runtime_benchmark/README.md)

To regenerate manuscript figures from the supplied CSV files in
`Source_Data/`, use the scripts described in
[`scripts/README.md`](scripts/README.md). Figures are written to `figures/`,
replacing the supplied copies. Figures 1 and 10 are manually drawn
schematics; Figures 2--9 and Supplementary Figures S1--S12 are
script-generated.

The same guide documents conversion of full-rerun outputs into Source Data.

The values quoted in the Supplementary sections on PcaGrid, combined
perturbations and clustering without background dropout and in the captions of
Figures 3, S1, S10 and S12 can be recomputed from `Source_Data/` with:

```bash
Rscript scripts/figures/check_revision_text_values.R
```

## Validation

The release checks are summarized in
[`VALIDATION_REPORT.md`](VALIDATION_REPORT.md).

## License

Code and documentation are distributed under the BSD 3-Clause License. See
`LICENSE`. Third-party data and software retain their original terms.
