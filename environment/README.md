# Computational environments

The formal large-scale analyses ran under R 4.4.1 on x86_64 Rocky Linux. The
corresponding records are:

- `formal_server_sessionInfo.txt`;
- `formal_server_packages.csv`;
- `formal_server_conda_environment.yml`.

Figure generation and local package verification used R 4.5.0 on macOS. Those
records are:

- `figure_generation_sessionInfo.txt`;
- `figure_generation_package_versions.csv`.

CPU-based execution was used throughout. Numerical-library threading was fixed
to one thread per method process for the formal simulation and benchmark jobs;
real-data runners used the explicitly recorded worker count. No GPU is required.

## Combined perturbations, no background dropout and PcaGrid diagnostic

| File | Analysis | Environment |
|---|---|---|
| `server_simulations_sessionInfo.txt` | Combined-perturbation simulations; clustering simulation without background dropout | R 4.4.1, x86_64 Rocky Linux 8.9 |
| `server_simulations_packages.csv` | As above (required packages) | as above |
| `pcagrid_diagnostics_input_generation_sessionInfo.txt` | PcaGrid diagnostic, input generation (`generate_inputs.R`) | R 4.5.0, macOS (arm64) |
| `pcagrid_diagnostics_task_sessionInfo.txt` | PcaGrid diagnostic, model fitting (`run_task.R`) | R 4.5.0, macOS (arm64) |
| `figures_and_source_data_sessionInfo.txt` | Source Data preparation, Figures 2, 3, 8, 9, S1 and S9--S12, and text-value checks | R 4.5.0, macOS (arm64) |

Both simulation analyses used the same server environment as the formal
analyses. The BLAS library path in `server_simulations_sessionInfo.txt` has
been shortened to `<conda-env>/lib/`.
