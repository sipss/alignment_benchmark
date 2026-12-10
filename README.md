# Chromatographic alignment benchmark: PTW, STW, and NPTW

## Overview

This repository contains the MATLAB code and input data for the synthetic and experimental benchmarks reported in *Non-Parametric Time Warping: A Framework for Chromatographic Alignment Based on Curvature Regularization*.

The benchmark compares polynomial parametric time warping (PTW), spline-based time warping (STW), and regularized non-parametric time warping (NPTW). Synthetic experiments assess alignment accuracy as deformation complexity changes and quantify the effect of initialization, additive noise, baseline variation, and combined perturbations. The experimental benchmark uses gas chromatography–ion mobility spectrometry (GC–IMS) chromatograms.

The scripts reproduce the analyses underlying the manuscript and Supporting Information (SI). Generated numerical results and figures are written to a local `results/` directory, which is excluded from version control and is not included in a fresh clone.

## Repository structure

```text
alignment_benchmark/
├── .gitignore
├── .gitmodules
├── methods/
│   ├── common/
│   ├── ptw/
│   ├── signal-align/
│   ├── stw/
│   └── stw_original/
├── synthetic/
│   ├── data/
│   ├── generate_synthetic_rho_benchmark.m
│   ├── run_synthetic_benchmark.m
│   ├── run_synthetic_affine_ablation.m
│   ├── run_nptw_noise_sensitivity.m
│   ├── run_nptw_baseline_sensitivity.m
│   └── run_nptw_mixed_sensitivity.m
├── real_data/
│   ├── data/
│   └── run_real_benchmark.m
├── results/                 # Generated locally; not tracked by Git
│   ├── synthetic/
│   ├── synthetic_affine_ablation/
│   ├── si_nptw_noise/
│   ├── si_nptw_baseline/
│   ├── si_nptw_mixed/
│   └── real/
└── README.md
```

`methods/common/` contains shared benchmark utilities. `methods/ptw/` and `methods/stw/` contain the comparison implementations. `methods/signal-align/` is a Git submodule containing the SignalAlign functions used by the benchmark, pinned to commit `0d5e8dad5cf0dd48de8c92669617a885f5060681` (SignalAlign 1.0.0). `methods/stw_original/` retains material associated with the original STW implementation; its provenance and license should be preserved.

The `synthetic/data/` directory contains generated chromatographic cohorts. The `real_data/data/` directory contains the inputs required by the experimental benchmark. When experiments are run, the six directories under `results/` hold numerical outputs and figures; these directories are not tracked by Git.

### Software requirements

The benchmark was developed and evaluated using MATLAB R2024b. The following MATLAB toolboxes are required:

- **Signal Processing Toolbox**, for Savitzky–Golay filtering.
- **Parallel Computing Toolbox**, for parallel execution of alignment computations.

The benchmark includes the PTW and STW comparison implementations under `methods/`. SignalAlign is obtained through the submodule in `methods/signal-align/`.

## Installation

Clone the benchmark together with its SignalAlign submodule:

```bash
git clone --recurse-submodules https://github.com/sipss/alignment_benchmark.git
```

If you have already cloned the benchmark without submodules, run from its root directory:

```bash
git submodule update --init --recursive
```

The submodule records the exact SignalAlign commit used for these experiments. The MATLAB scripts add `methods/signal-align/` to the path using relative locations, so no separate SignalAlign installation is required. Generated results are saved under `results/`, which is ignored by Git and is not downloaded with the repository.

## Running the experiments

All commands below are MATLAB commands. Start MATLAB, change to the corresponding script directory, and execute the script or function by name.

The scripts locate their input and output directories relative to their own file locations. The recommended order is to generate the synthetic cohorts, run the main synthetic benchmark, run the initialization ablation, run the three SI sensitivity experiments, and finally run the experimental benchmark. The distributed input data permit rerunning the experiments; generated results are not included in the repository.

### 1. Generate the synthetic cohorts

In MATLAB, change to the `synthetic/` directory:

```matlab
cd('C:\path\to\alignment_benchmark\synthetic')
generate_synthetic_rho_benchmark
```

The generator produces five deformation scenarios, with `rho = 0, 0.25, 0.50, 0.75, 1.00`, and stores the resulting MAT files under `synthetic/data/`. Each synthetic scenario contains 60 samples with a fixed calibration/test split. The generator also produces clean and perturbed cohorts. The main benchmark and the SI sensitivity scripts use the **clean** cohorts; the sensitivity scripts add their own perturbations.

The main benchmark expects these clean files:

```text
synthetic_rho_000_clean.mat
synthetic_rho_025_clean.mat
synthetic_rho_050_clean.mat
synthetic_rho_075_clean.mat
synthetic_rho_100_clean.mat
```

### 2. Run the main synthetic benchmark

With the MATLAB current folder set to `synthetic/`, execute:

```matlab
run_synthetic_benchmark("affine")
```

The default call `run_synthetic_benchmark` is equivalent to `"affine"`.

The program calibrates PTW, STW, and NPTW separately for each deformation scenario, selects hyperparameters using the calibration set, and evaluates the selected configurations on independent test chromatograms.

Results are saved to `results/synthetic/`, including:

- `synthetic_benchmark_results.mat`: complete numerical results;
- `synthetic_primary_metrics.csv`: principal test-set metrics;
- `synthetic_numerical_diagnostics.csv`: diagnostics for SI Table S5;
- `figures/`: synthetic chromatogram overlays (manuscript Figure 3) and quantitative comparisons (manuscript Figure 4).

### 3. Run the affine-versus-identity initialization ablation

Run the main affine benchmark first, because the ablation reads its saved results. Then execute, from `synthetic/`:

```matlab
run_synthetic_affine_ablation
```

The program compares affine and identity initializations under the same synthetic data partitions. Hyperparameters are selected independently for the two initializations. If an identity-initialized result file is not already present, the script invokes `run_synthetic_benchmark("identity")`.

Outputs are saved to `results/synthetic_affine_ablation/`. They include `synthetic_affine_ablation_summary.csv`, a MAT file of the comparison, and PNG/FIG versions of **SI Figure S1**. Identity-initialized benchmark results are stored in the `identity/` subdirectory.

To explicitly regenerate the identity condition, rather than reuse a previously saved result, execute:

```matlab
run_synthetic_benchmark("identity")
run_synthetic_affine_ablation
```

### 4. Run the NPTW noise sensitivity experiment

From `synthetic/`, execute:

```matlab
run_nptw_noise_sensitivity
```

The experiment uses the clean `rho = 0.50` cohort and compares NPTW warp estimation using unfiltered signals with estimation using Savitzky–Golay-filtered signals. Independent Gaussian noise is added to the reference and samples at levels of 0%, 1%, 2%, 4%, and 6%. The estimated warp is applied to the original noisy signal for evaluation.

Results are saved in `results/si_nptw_noise/`. Numerical summaries, MAT results, and chromatogram and error-metric figures correspond to the SI noise sensitivity analysis.

### 5. Run the NPTW baseline sensitivity experiment

From `synthetic/`, execute:

```matlab
run_nptw_baseline_sensitivity
```

The experiment compares NPTW estimation with and without baseline correction, using the clean `rho = 0.50` synthetic geometry. Baseline correction is used for calibration and warp estimation; the final warps are applied to the original baseline-perturbed chromatograms for evaluation.

Results are saved in `results/si_nptw_baseline/`. The outputs include summary metrics, the NRMSE diagnostic analysis, chromatogram overlays, and true-versus-estimated baseline figures.

### 6. Run the NPTW mixed-perturbation experiment

From `synthetic/`, execute:

```matlab
run_nptw_mixed_sensitivity
```

The mixed study combines additive noise and baseline variation. It compares an unprocessed NPTW pipeline with a pipeline using AsLS baseline removal and Savitzky–Golay filtering. The same original perturbed signals are used to evaluate the final estimated warps.

Results are saved in `results/si_nptw_mixed/`. The main comparison includes four noise/baseline conditions, with numerical summaries and chromatogram overlays.

### 7. Run the experimental GC–IMS benchmark

Change the MATLAB current folder to `real_data/`:

```matlab
cd('C:\path\to\alignment_benchmark\real_data')
run_real_benchmark
```

The script requires the experimental input files under `real_data/data/`, including:

```text
ric.csv
ric_sample_peaks.mat
real_benchmark_split.mat
```

It compares PTW, STW, and NPTW using the fixed experimental calibration/test partition and peak correspondences. The primary evaluation measures are signal NRMSE and peak-position RMSE calculated using independent, spectrally confirmed peak correspondences. A ground-truth warp RMSE is not available for experimental chromatograms.

Results are saved to `results/real/`, including numerical summaries and the chromatogram overlays and quantitative performance plots in **manuscript Figures 5 and 6**.

## Generated results

The six `results/` subdirectories are populated when the corresponding scripts run. They are excluded from Git and are not part of the repository download. The analyses generate numerical results as CSV files and MAT files, along with **300 dpi PNG** and **MATLAB FIG** figures.

| Results directory | Corresponding analysis | Manuscript or SI |
| --- | --- | --- |
| `results/synthetic/` | Main synthetic benchmark | Figures 3–4; SI Tables S4–S5 (selected parameters and diagnostics) |
| `results/synthetic_affine_ablation/` | Affine versus identity initialization | SI Figure S1 |
| `results/si_nptw_noise/` | Noise sensitivity | SI noise figures |
| `results/si_nptw_baseline/` | Baseline sensitivity | SI baseline figures |
| `results/si_nptw_mixed/` | Joint noise and baseline sensitivity | SI mixed-perturbation figures |
| `results/real/` | Experimental GC–IMS benchmark | Figures 5–6 |

Generated MAT files preserve information that is not displayed in the figures, including calibration sweeps, selected parameters, individual test results, and diagnostics where applicable. Computation times and numerical outputs may be affected by MATLAB version, hardware, and available toolboxes.

## Benchmark methods and warp convention

PTW uses a polynomial warp representation with Gauss–Newton optimization in coefficient space. The comparison implementation is informed by the PTW formulation of Eilers (2004), but is not a line-by-line translation of the public R `ptw` package.

STW uses a linear component and cubic B-spline basis, based on the public MATLAB STW implementation by Christina de Bruyn Kops. The comparison implementation includes damping, step control, and geometry diagnostics. Preserve the original implementation's attribution and license when redistributing this material.

NPTW is implemented using the SignalAlign functions in `methods/signal-align/`, with a pointwise warp representation and regularization of warp curvature.

The benchmark uses a consistent **reference-to-sample sampling convention** for aligned chromatograms:

```matlab
aligned(i) = sample(w(i));
```

Individual method implementations may represent or return deformation mappings differently. The common benchmark wrapper handles the conversion needed for comparison. The estimated transformation, numerical interpolation, and signal metrics should be interpreted using the convention implemented in the corresponding script.

## Reproducibility notes

The synthetic generator fixes the random seeds and calibration/test split. The sensitivity scripts specify their own random seeds and perturbation parameters. Hyperparameter selection is performed using calibration data; the independent test data are used for evaluation.

The affine initialization is constructed from the fixed anchor positions. In the initialization ablation, affine and identity starts are evaluated separately; the identity experiment does not reuse the affine condition's selected hyperparameters.

For comparison with the reported numerical results, use the distributed input files, the stated MATLAB environment, the pinned SignalAlign submodule, and the parameter configurations in the scripts. Regenerating the cohorts also permits testing the data-generation stage. The input cohorts are included, but computed metrics, MAT result files, and figures must be generated locally.

## Experimental data provenance

The experimental benchmark uses pooled-urine GC–IMS data. See the dataset record at:

https://zenodo.org/records/18910120

The repository's experimental input files should be checked against the dataset's licensing and redistribution conditions before publication. The README documents the files consumed by the benchmark; it does not imply that all files in the original dataset are automatically redistributable.

## Citation and software availability

The associated manuscript, *Non-Parametric Time Warping: A Framework for Chromatographic Alignment Based on Curvature Regularization*, has been submitted to *Chemometrics and Intelligent Laboratory Systems*. If you use this benchmark, please acknowledge the associated manuscript and cite the experimental dataset. The definitive article citation will be added after publication. SignalAlign is available at https://github.com/sipss/SignalAlign and is pinned as a submodule for this benchmark.

The benchmark implementation and the SignalAlign software are maintained as distinct code resources. This repository is the reproducibility package for the comparisons reported in the article, not a replacement for the standalone SignalAlign toolbox.
