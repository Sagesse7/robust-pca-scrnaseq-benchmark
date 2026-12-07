# PcaGrid diagnostic

This workflow produced Supplementary Figure S9 and the values in the
Supplementary section on PcaGrid. It compares, in the baseline datasets of the
10 clustering-simulation replicates (base seeds 13346--13355, background
dropout midpoint 0):

- `PcaGrid_original`: PcaGrid as used in the benchmark (`fit_grid`), labelled
  "PcaGrid (default)" in the figure;
- `PcaGrid_full_SVD`: the same algorithm applied after rotating the data by a
  full singular value decomposition (all dimensions retained), with the
  loadings mapped back to genes, labelled "PcaGrid (SVD-rotated)"; this variant
  is a diagnostic and not part of the benchmark;
- `PCA` (`fit_pca`).

Data generation, preprocessing and gene filtering are those of the benchmark:
`canonical_sources/simulation_utils.R` and
`canonical_sources/dimensionality_reduction_methods.R` are byte-identical to
`scripts/simulation/formal_background_dropout_simulation/R/`.

## Running

The scripts write their inputs and outputs next to themselves, so copy this
directory to a working location first. Then, from that copy:

```bash
Rscript generate_inputs.R
```
```bash
bash run_all.sh
```
```bash
Rscript merge_results.R --benchmark-input=<repository root>/Source_Data/simulation_figures_input_alpha005.csv
```

| Step | Output |
|---|---|
| `generate_inputs.R` | `inputs/seed_<seed>.rds`, `input_manifest.csv`, `task_grid.csv`, `generation_sessionInfo.txt`. Refuses to overwrite existing inputs. |
| `run_all.sh` | Runs `run_task.R --task-index=1..10` (five at a time, each single-threaded) and writes `tasks/seed_<seed>_background_mid0/`. |
| `merge_results.R` | `merged_10_replicates.csv` (replicate-level metrics), `gene_MAD_replicate1.csv` (genes of replicate 1) and `benchmark_reproduction_check.csv`. |

`run_task.R` checks each input against its recorded hash, verifies the full
SVD rotation (orthogonality, reconstruction and energy errors below 1e-10),
fits the three methods with 20 components and evaluates k-means
(5 clusters, 10 starts, at most 100 iterations; mean ARI over 20 seeds) and
GMM (`G = 1:15`, at most 1,000 EM iterations) on PC10 and PC20.

`benchmark_reproduction_check.csv` compares the diagnostic with the benchmark
values in `Source_Data/simulation_figures_input_alpha005.csv` (formal runs on Linux, R 4.4.1). The number of
analysed genes matches in every replicate; PCA GMM ARI matches exactly. Default
PcaGrid GMM ARI matches in 7 of the 10 replicates and differs by at most 0.0042
in the other three; all these values are near zero (mean 0.0007 in the diagnostic and
0.0009 in the benchmark), where small floating-point differences between
computers can change individual cluster assignments. The diagnostic ran on
macOS with R 4.5.0 (`environment/`).

The merged outputs are the inputs of `scripts/figures/prepare_revision_source_data.R`
(`--pcagrid-run=<this directory>`).
