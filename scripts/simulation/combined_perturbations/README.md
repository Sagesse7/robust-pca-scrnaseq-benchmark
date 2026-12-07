# Combined synthetic doublets and gene-subset mean shifts

This workflow produced the combined-perturbation results (Supplementary
Figure S10 and the eight combined settings in Supplementary Table S1). It
extends the clustering and stability simulations in
`scripts/simulation/formal_background_dropout_simulation/`.

## Design

| ParamID | Role | Doublet fraction | Shifted source singlets |
|---|---|---|---|
| 1 | Shared reference (unperturbed) | -- | -- |
| 7, 8, 9, 11 | Doublets only | 2%, 5%, 8%, 15% | -- |
| 12, 16 | Shifts only | -- | 2%, 10% |
| 22--29 | Combined | 2%, 5%, 8%, 15% | 2% or 10% |

- ParamIDs 1, 7, 8, 9, 11, 12 and 16 have the same settings as in the
  parameter table of the formal simulation (`config/sim_params_1_v3.xlsx`). The
  mean shift of ParamIDs 12, 16 and 22--29 uses the shift settings of the formal
  simulation: 10% of genes multiplied by a log-normal factor with median 2 and
  `sdlog = 0.3`.
  The `meanlog` column of the parameter table holds the median factor (2),
  which the code passes to `rlnorm` as `meanlog = log(2)`.
- All conditions share the background dropout of the formal simulation
  (`dropout.mid = 0`), applied to the same base data.
- Order of operations in each replicate: background dropout, then the mean
  shift of the selected source singlets, then synthetic doublets formed by
  summing the counts of two donor cells after the shift
  (`config/run_settings.csv`). Shift sources and doublet replacement targets
  are sampled independently, so a doublet may contain shifted donors.
- Doublets are excluded from ARI and NMI; shifted singlets remain included.
- 10 replicates; alpha = 0.05; PC10 and PC20; GMM with at most 1,000 EM
  iterations; common clustering seeds; the ten methods of the benchmark.

## Files

| Path | Contents |
|---|---|
| `code/run_all.R` | Runs the clustering and stability simulations and their aggregation. |
| `code/R/combined_conditions.R` | New: combined conditions, run defaults and parameter-table checks. |
| `code/R/simulation_utils.R`, `code/R/dimensionality_reduction_methods.R` | Identical to those of the formal simulation. |
| `code/scripts/simulation1/`, `code/scripts/simulation2/` | Runners of the formal simulation, extended to build the combined conditions and record their diagnostics. |
| `code/config/run_settings.csv` | Fixed run settings and protocol. |
| `code/config/condition_map.csv`, `code/config/task_map.csv` | ParamID roles and the matching single-perturbation controls. |
| `parameters/sim_params_combined.xlsx` | Parameter table for ParamIDs 1, 7--9, 11, 12, 16 and 22--29. |

Differences from the formal simulation code are listed in `../../../docs/changes_from_v1.0.2.md`.

## Running

From `code/`:

```bash
Rscript run_all.R --output-root=<new empty directory>
```

This runs all 15 conditions (clustering) and the 14 perturbed conditions
against the shared reference (stability), then writes the aggregates to
`<output-root>/clustering/` and `<output-root>/subspace/`. Options:
`--phase=clustering|subspace` and `--param-ids=<comma-separated ParamIDs>`
(the reference is added automatically). The formal runs used the same scripts
as array jobs, one task per ParamID:

```bash
Rscript scripts/simulation1/run_simulation1.R --task-index=<1-15> --output-dir=<run>/formal/simulation1/task_<NN>
Rscript scripts/simulation2/run_simulation2.R --mode=clean-reference --task-index=1 --output-dir=<run>/formal/simulation2_reference/task_01
Rscript scripts/simulation2/run_simulation2.R --mode=perturbed --task-index=<2-15> --output-dir=<run>/formal/simulation2_perturbed/task_<NN>
Rscript scripts/simulation1/aggregate_simulation1.R --input-root=<run>/formal/simulation1 --output-dir=<run>/clustering
Rscript scripts/simulation2/aggregate_simulation2.R --clean-root=<run>/formal/simulation2_reference --perturbed-root=<run>/formal/simulation2_perturbed --output-dir=<run>/subspace
```

`--task-index` is the row of `code/config/task_map.csv`. The default parameter
table is `../parameters/sim_params_combined.xlsx`; the run settings are read
from `code/config/run_settings.csv`.

The aggregated files `clustering/simulation1_background_metrics_long.csv` and
`subspace/simulation2_background_similarity_long.csv` are the inputs of
`scripts/figures/prepare_revision_source_data.R`.
