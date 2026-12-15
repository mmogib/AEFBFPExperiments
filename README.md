# AEFBFPExperiments

## Overview

This repository reproduces the compressed-sensing and optimal-control experiments for the adaptive extrapolated forward–backward–forward method (AEFBFP), compared with VAFBS, MDITSM, RFBSM, IRFBSM, and IFRAB. It accompanies Mohammed Alshahrani and Moin Uddin, “A Strongly Convergent Forward–Backward–Forward Method with Past Extrapolation and Adaptive Stepsize for Variational Inclusion Problems.”

## Requirements

- Julia 1.12.6
- Tested on 64-bit Windows 11 Pro; the commands are also portable to Linux and macOS
- About 3 GB of free disk space, including the Julia package depot
- At least 4 GB RAM
- One Julia thread and one BLAS thread for the reported runs

On the tested workstation, earlier full benchmark and timing logs totalled about 30 minutes; the 101-point parameter search brings the complete workflow to roughly 45 minutes. Plot compilation and machine speed can change this substantially.

## Installation

PowerShell:

```powershell
git clone https://github.com/mmogib/AEFBFPExperiments.git
Set-Location AEFBFPExperiments
$env:JULIA_NUM_THREADS = "1"
julia --project=. -e "using Pkg; Pkg.instantiate()"
```

bash:

```bash
git clone https://github.com/mmogib/AEFBFPExperiments.git
cd AEFBFPExperiments
export JULIA_NUM_THREADS=1
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

## Quick check

These commands exercise every numerical and table pipeline on reduced cases. The first run may take a few minutes because Julia precompiles packages.

```text
julia --project=. -e "using Pkg; Pkg.test()"
julia --project=. scripts/optimal_control/double_integrator_control/s20_aefbfp_parameter_search.jl --quick
julia --project=. scripts/s70_parameters_table.jl
julia --project=. scripts/compressed_sensing/s30_benchmark.jl --quick
julia --project=. scripts/compressed_sensing/s35_timing_v2.jl --quick
julia --project=. scripts/compressed_sensing/s55_matched_tolerance.jl --quick --no-timing
julia --project=. scripts/compressed_sensing/s70_tables.jl --quick
julia --project=. scripts/optimal_control/double_integrator_control/s30_benchmark.jl --quick
julia --project=. scripts/optimal_control/double_integrator_control/s35_timing_v2.jl --quick
julia --project=. scripts/optimal_control/double_integrator_control/s70_tables.jl --quick
julia --project=. scripts/optimal_control/harmonic_oscillator/s30_benchmark.jl --quick
julia --project=. scripts/optimal_control/harmonic_oscillator/s35_timing_v2.jl --quick
julia --project=. scripts/optimal_control/harmonic_oscillator/s55_stepsize_summary.jl --quick
julia --project=. scripts/optimal_control/harmonic_oscillator/s70_tables.jl --quick
```

Successful runs print benchmark or timing summaries and write databases, logs, run manifests, and LaTeX tables below `results/`.

## Reproducing the article

### Parameter selection and parameter table

```text
julia --project=. scripts/optimal_control/double_integrator_control/s20_aefbfp_parameter_search.jl
julia --project=. scripts/s70_parameters_table.jl
```

The search evaluates 101 Latin-hypercube points on the double-integrator problem at `K=100`, using five starts and tolerance `1e-6`. It stores candidate rows and the selected configuration in `results/optimal_control/double_integrator_control/experiments.db`; the log is under the adjacent `logs/` folder. The second command writes `results/tables/algorithm_parameters.tex`, containing the parameter settings used by all methods. Expect roughly 10–15 minutes; this estimate is based on the scale of earlier production runs.

### Compressed sensing

```text
julia --project=. scripts/compressed_sensing/s30_benchmark.jl
julia --project=. scripts/compressed_sensing/s35_timing_v2.jl
julia --project=. scripts/compressed_sensing/s55_matched_tolerance.jl
julia --project=. scripts/compressed_sensing/s70_tables.jl
```

The commands create `results/compressed_sensing/experiments.db`, run manifests, a timing summary CSV, and `tables/cs_results_12.tex`, `tables/cs_results_34.tex`, and `tables/cs_accuracy.tex`. The matched-tolerance command writes per-start data, residual histories, summaries, and ready-to-use LaTeX rows below `results/compressed_sensing/matched_tolerance/`, with manifests under `results/compressed_sensing/manifests/`. These files contain the four compressed-sensing case comparisons, terminal-accuracy summaries, and the comparison at common residual tolerances. The earlier production benchmark took about 7 minutes and its timing pass about 11 minutes. A full matched-tolerance run with elapsed-time replays took about 24 minutes on the reference machine.

### Double integrator

```text
julia --project=. scripts/optimal_control/double_integrator_control/s30_benchmark.jl
julia --project=. scripts/optimal_control/double_integrator_control/s35_timing_v2.jl
julia --project=. scripts/optimal_control/double_integrator_control/s70_tables.jl
```

This produces the `K=50,100,200` comparison and `results/optimal_control/double_integrator_control/tables/oc_double_integrator.tex`. Earlier production runs took about 2 minutes including the separate timing pass.

For the fine mesh:

```text
julia --project=. scripts/optimal_control/double_integrator_control/s30_benchmark.jl --dims=10000 --initial-points=1
julia --project=. scripts/optimal_control/double_integrator_control/s35_timing_v2.jl --dims=10000 --starts=1
julia --project=. scripts/optimal_control/double_integrator_control/s70_tables.jl
```

The last command additionally writes `oc_di_fine.tex`. Earlier production logs measured about 5 minutes for the fine-mesh benchmark and timing pass.

### Harmonic oscillator

```text
julia --project=. scripts/optimal_control/harmonic_oscillator/s30_benchmark.jl
julia --project=. scripts/optimal_control/harmonic_oscillator/s35_timing_v2.jl
julia --project=. scripts/optimal_control/harmonic_oscillator/s55_stepsize_summary.jl
julia --project=. scripts/optimal_control/harmonic_oscillator/s70_tables.jl
```

This creates the `K=50,100,200` comparison and `results/optimal_control/harmonic_oscillator/tables/oc_harmonic.tex`. The stepsize command writes all per-start terminal and maximum stepsizes and a grouped summary below `results/optimal_control/harmonic_oscillator/stepsizes/`, with manifests in the adjacent `manifests/` folder. Earlier production runs took about 2 minutes including timing.

## Figures

Plotting is isolated from the numerical and table entry points. After the full benchmark runs, generate the reported signal, convergence, control, and state figures with:

```text
julia --project=. scripts/compressed_sensing/s70_figures_tables.jl --figures=signal_panels --png
julia --project=. scripts/optimal_control/double_integrator_control/s70_figures_tables.jl --png
julia --project=. scripts/optimal_control/harmonic_oscillator/s70_figures_tables.jl --png
```

The PDF and optional PNG files are written to each family’s `figures/` folder. The compressed-sensing output is `cs_signal_panels`; the optimal-control outputs are `di_convergence`, `di_control`, `di_state`, `ho_convergence`, `ho_control`, and `ho_state`.

## Reproducibility details

Run with `JULIA_NUM_THREADS=1`; `configure_reproducible_runtime!` also sets BLAS to one thread and records the runtime fingerprint. Compressed-sensing seeds are defined in `scripts/compressed_sensing/s30_benchmark.jl`; optimal-control data and start seeds are defined in the two `problem_definition.jl` files. Every run manifest records the realized-array SHA-256 hashes, parameters, seeds, and the `Manifest.toml` hash.

Reported CPU values come from the `s35_timing_v2.jl` entry points. They disable observers and residual monitoring, perform two warm-up solves, retain three timing batches of at least 0.1 seconds, and report the median milliseconds per solve. Benchmark scripts resume by skipping matching database keys; pass `--force` to recompute benchmark or search rows. Timing scripts likewise skip complete timing keys. To start over, preview ignored outputs with `git clean -ndX results/`, then remove them with `git clean -fdX results/`; tracked `.gitkeep` files remain.

## Parameters

The fixed AEFBFP tuple is `AEFBFP_PRESETS[:reference]` in `src/algorithm_types.jl`. It records the rounded selection from the Latin-hypercube procedure above and is shared by every experiment. Literature settings for VAFBS, MDITSM, RFBSM, IRFBSM, and IFRAB are in `configs/baseline_parameters.jl`.

## Repository layout

- `src/`: solver implementations, callbacks, persistence, timing, and reproducibility helpers
- `configs/`: baseline parameter presets
- `scripts/compressed_sensing/`: compressed-sensing benchmark, timing, tables, and figures
- `scripts/optimal_control/`: double-integrator and harmonic-oscillator problems and pipelines
- `test/`: unit and protocol tests
- `results/`: ignored generated outputs, with tracked placeholder directories

## Troubleshooting

- If a script reports a thread mismatch, set `JULIA_NUM_THREADS=1` before starting Julia.
- If a package or plotting backend is missing, rerun `julia --project=. -e "using Pkg; Pkg.instantiate()"`.
- If a table reports missing timing rows, run the matching `s35_timing_v2.jl` command after its benchmark command.
- If stale rows are being reused, pass `--force` to the benchmark or clean `results/` as described above.

## License

This code is released under the MIT License; see `LICENSE`.
