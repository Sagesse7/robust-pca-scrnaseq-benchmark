# Clustering simulation without background dropout

This workflow produced the results without background dropout (Supplementary
Figures S11 and S12). It is the clustering simulation in
`scripts/simulation/formal_background_dropout_simulation/` with two
additions.

1. `--background-dropout-mid=none` (`scripts/simulation1/run_simulation1.R`)
   skips the shared background dropout. Base data, perturbation seeds and all
   other settings are those of the formal simulation, so each condition is
   paired with the formal-simulation condition (`dropout.mid = 0`) of the same
   ParamID. The option is defined for the unperturbed data (ParamID 1),
   doublet fraction (7--11), shifted-cell fraction (12--16) and shift magnitude
   (17--21). Without the option, the script behaves as the formal simulation.
2. A fallback for PCP (`R/dimensionality_reduction_methods.R`, `fit_pcp`).
   The final `prcomp()` of the low-rank component L needs another LAPACK SVD,
   which can fail to converge because L is rank-deficient. If `prcomp()` fails,
   the singular value decomposition that `rpca` already returns for L
   (`rp$L.svd`, L = U diag(d) V') is used instead: rotation V and standard
   deviations d / sqrt(n - 1). If an SVD inside the `rpca` iterations fails, the
   same decomposition is computed from the transposed matrix or a pivoted QR
   decomposition. Neither fallback changes the computation when LAPACK
   succeeds. The output records `pcp_svd_fallbacks` and `pcp_pca_fallback`.

In the formal run (16 ParamIDs x 10 replicates x 10 methods), one PCP fit
failed in the final `prcomp()` step: ParamID 8 (5% doublets), replicate 10.
That task was rerun with the fallback (`pcp_pca_fallback = TRUE`,
`pcp_svd_fallbacks = 0`); the nine other methods reproduced the first run
exactly. In this row `EigenBackend` still reads `rpca::rpca+stats::prcomp`,
because the code writes a fixed label; the loadings came from the SVD of the
low-rank component returned by `rpca` (`rp$L.svd`). The other 159 tasks ran with the same code without the fallback;
their `pcp_svd_fallbacks` and `pcp_pca_fallback` values are therefore empty.

`config/sim_params_1_v3.xlsx`, `R/simulation_utils.R` and
`scripts/simulation1/aggregate_simulation1.R` are identical to those of the formal simulation.

## Running

From `code/`, one task per ParamID and replicate:

```bash
Rscript scripts/simulation1/run_simulation1.R --param-file=config/sim_params_1_v3.xlsx --task-index=<ParamID> --repeat-ids=<1-10> --repeats=10 --base-seed=12345 --kpc=20 --alphas=0.05 --de-fac-loc=0.1 --clustering-seed-mode=common --gmm-itmax=1000 --methods=Grid,Hubert,PCP,PCA,Tau,Winsor,Quad,Ball,Shell,LR --background-dropout-mid=none --output-dir=<run>/formal/simulation1/param_<NN>/rep_<RR>
```

with ParamID in 1, 7--21. Then:

```bash
Rscript scripts/simulation1/aggregate_simulation1.R --input-root=<run>/formal/simulation1 --output-dir=<run>/clustering
```

The aggregate summary reports 16 of the 21 parameter settings because the
dropout sweep (ParamIDs 2--6) is not part of this design.
`clustering/simulation1_background_metrics_long.csv` is the input of
`scripts/figures/prepare_revision_source_data.R`.

ParamID 18 (2% shifted cells, shift magnitude 2) is the same setting as
ParamID 12, as in the formal simulation; the two give identical results, and
summaries over conditions count it once (15 unique conditions).
