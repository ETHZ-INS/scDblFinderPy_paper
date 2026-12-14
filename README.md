# scDblFinderPy paper

This is the data as well as the code to reproduce the figures from the scDblFinderPy paper, including the snakefile used to track the performance and resource usage of the different packages.

For the `scDblFinderPy` package itself, visit the package's [github page](https://github.com/ETHZ-INS/scDblFinderPy).

## Repository structure

```
scDblFinderPy_paper/
├── benchmarking/
│   ├── datasets/                         # benchmark datasets + convert_rds_to_h5ad.R
│   ├── run_scDblFinderPy_benchmark.py    # scDblFinderPy, clustered + random mode (CPU or --gpu)
│   ├── run_scrublet_benchmark.py         # Scrublet
│   ├── run_vaeda_benchmark.py            # Vaeda
│   ├── run_py_scdblfinder_benchmark.py   # pyscdblfinder
│   ├── run_R_benchmark.R                 # R-native methods (scDblFinder, scds, DoubletFinder, ...)
│   ├── plot_benchmark.R                  # comparison figures
│   ├── analyze_averaging_gain.R          # checks if averaging scores across seeds helps
│   ├── significance_tests/               # scDblFinderPy vs pyscdblfinder: binomial + paired Wilcoxon on AUPRC
│   ├── results/                          # per-method AUPRC, AUROC and runtime
│   ├── percell_scores/                   # per-cell doublet scores 
│   └── figures/                          # paper figures
└── monitoring/
    ├── Snakefile                         # automated pipeline
    ├── gpu_monitor.py                    # samples nvidia-smi during the GPU run
    ├── envs/                             # one pinned, isolated conda env per method
    └── benchmarks/                       # per-run resource usage
```

The results and figures in the paper are already committed under
`benchmarking/results/` and `benchmarking/figures/`. You only need the steps
below to regenerate them. The contents of three folders are not committed;
they are filled in when you follow the steps:

- `benchmarking/datasets/`: the datasets themselves, downloaded from Zenodo
  (only the conversion script and a README are committed).
- `benchmarking/percell_scores/`: too large for git. Every `run_*` script
  creates the folder and writes its own file.
- `monitoring/benchmarks/`: resource usage depends on the machine, so it is
  only meaningful for your own runs. Snakemake creates it.

## Reproducing the benchmark

Every method is run on each benchmark dataset with 3 seeds (`42, 0, 1`) and
scored by AUPRC, AUROC and runtime. The per-seed results are then averaged
into the comparison figures. You can run it in one of two ways:

- [**Manual reproduction**](#manual-reproduction): run each script yourself.
- [**Automated pipeline (Snakemake)**](#automated-pipeline-snakemake) (recommended): one command
  runs everything, builds the pinned environments and records resource usage.

A GPU is optional in both cases. Without one, everything except the GPU
scDblFinderPy run is reproduced, and the figures show the CPU results only.
  - [Setup](#setup)
  - [First run](#first-run)
  - [Full rerun](#full-rerun)
  - [Individual method rerun](#individual-method-rerun)
  - [Outputs](#outputs)
  - [Troubleshooting and notes](#troubleshooting-and-notes)

### Manual reproduction

#### 1. Clone this repository

```bash
git clone https://github.com/ETHZ-INS/scDblFinderPy_paper.git
```

#### 2. Build the environments

Every method, including scDblFinderPy (installed from a fixed GitHub commit),
runs in its own pinned, isolated conda environment (see
[Pinned environments](#pinned-environments)). `PYTHONNOUSERSITE=1` keeps
packages in your `~/.local` out of the environments (the Snakemake pipeline
sets it for you). From the repo root:

```bash
cd scDblFinderPy_paper
export PYTHONNOUSERSITE=1
conda env create -p envs/r_benchmark       -f monitoring/envs/r_benchmark.yaml
conda run -p envs/r_benchmark bash monitoring/envs/r_benchmark.post-deploy.sh   # compiles R packages: slow
conda env create -p envs/scdblfinderpy_cpu -f monitoring/envs/scdblfinderpy_cpu.yaml
conda env create -p envs/scdblfinderpy_gpu -f monitoring/envs/scdblfinderpy_gpu.yaml   # GPU runs only
conda env create -p envs/scrublet          -f monitoring/envs/scrublet.yaml
conda env create -p envs/pyscdblfinder     -f monitoring/envs/pyscdblfinder.yaml
conda env create -p envs/vaeda             -f monitoring/envs/vaeda.yaml
conda run -p envs/vaeda bash monitoring/envs/vaeda.post-deploy.sh
```

#### 3. Download and convert the datasets

```bash
cd benchmarking/datasets
curl -L -S "https://zenodo.org/record/4562782/files/real_datasets.zip?download=1" -o real_datasets.zip
unzip real_datasets.zip && rm real_datasets.zip
../../envs/r_benchmark/bin/Rscript convert_rds_to_h5ad.R   # .rds -> .h5ad, takes a while
cd ..
```

#### 4. Run every method

From `benchmarking/`. Each script accepts `--seeds 1,2,3` to change the seeds.

```bash
export PYTHONNOUSERSITE=1
../envs/scdblfinderpy_cpu/bin/python run_scDblFinderPy_benchmark.py
../envs/scdblfinderpy_gpu/bin/python run_scDblFinderPy_benchmark.py --gpu   # GPU runs only
../envs/scrublet/bin/python run_scrublet_benchmark.py
../envs/pyscdblfinder/bin/python run_py_scdblfinder_benchmark.py
../envs/vaeda/bin/python run_vaeda_benchmark.py
../envs/r_benchmark/bin/Rscript run_R_benchmark.R
```

Each writes its metrics to `results/` and its per-cell scores to
`percell_scores/`. `run_R_benchmark.R` always runs every R method; nothing is
carried over from an earlier run.

#### 5. Make the figures

```bash
../envs/r_benchmark/bin/Rscript plot_benchmark.R           # figures/benchmark.pdf, figures/benchmark_implementation_comparison.pdf
../envs/r_benchmark/bin/Rscript analyze_averaging_gain.R   # figures/benchmark_averaging_gain.pdf, results/averaging_gain_summary.csv
../envs/r_benchmark/bin/Rscript significance_tests/compare_python_implementations.R   # significance_tests/significance_*.{csv,txt}
```

If you skipped the GPU run, add `--no-gpu` to all three commands. Otherwise
`plot_benchmark.R` would include the GPU results committed with the paper next
to your own CPU results. See [Outputs](#outputs) for what each file contains.

### Automated pipeline (Snakemake)

`monitoring/Snakefile` runs steps 2–5 above for you: it builds the pinned
environments, converts the datasets, runs every method (scDblFinderPy on CPU and,
optionally, GPU) and makes the figures. It also records each run's wall time,
memory and CPU load, plus GPU usage for the GPU run. Every method runs on a
single CPU core so that runtimes are comparable.

#### Setup

You need conda (Miniconda, Miniforge, ...). The GPU run also needs an NVIDIA
GPU with `nvidia-smi` on your `PATH`. Without one, add `--config gpu=false` to
every `snakemake` command below.

```bash
# 1. Clone this repository
git clone https://github.com/ETHZ-INS/scDblFinderPy_paper.git

# 2. Install Snakemake (6 or newer) in an environment of your choice; every
#    rule runs in its own pinned env, never in this one
conda create -n snakemake -c conda-forge -c bioconda snakemake
conda activate snakemake

# 3. Download the datasets (Snakemake converts them to .h5ad itself)
cd scDblFinderPy_paper/benchmarking/datasets
curl -L -S "https://zenodo.org/record/4562782/files/real_datasets.zip?download=1" -o real_datasets.zip
unzip real_datasets.zip && rm real_datasets.zip
cd ../..
```

All commands are run from the repo root. They work the same on every
Snakemake version from 6 on (tested with 6.15.1 and 9.23.1).

[↑ Back to contents](#reproducing-the-benchmark)

#### First run

```bash
snakemake --cores 1 --use-conda --conda-frontend conda -s monitoring/Snakefile
```

- The first run builds the conda environments, which takes a long time because
  every R package is compiled from source. To build only the environments
  first, add `--conda-create-envs-only`.
- The whole run takes many hours, so start it inside `tmux`/`screen`.
- **No GPU?** Add `--config gpu=false`. The GPU run is skipped, and the figures
  and averaging analysis use the CPU results only.
- To change the seeds, add `--config seeds=1,2,3`. Several settings go in one
  `--config`, e.g. `--config gpu=false seeds=1,2,3`.
- To see what would run without running it, add `-n`.
- `--conda-frontend conda` builds the environments with conda. Snakemake < 8
  uses mamba by default, which fails if mamba isn't installed properly.

[↑ Back to contents](#reproducing-the-benchmark)

#### Full rerun

Snakemake only reruns a step when something it depends on changed: on every
version, an input file newer than its outputs; on Snakemake >= 8, also its
code, parameters or environment file. scDblFinderPy is pinned to a GitHub commit in `monitoring/envs/scdblfinderpy_{cpu,gpu}.yaml`,
so moving to a new version means updating that commit. To regenerate every
result from scratch (the datasets are not converted again):

```bash
snakemake --cores 1 --use-conda --conda-frontend conda -s monitoring/Snakefile \
  --rerun-incomplete \
  --forcerun run_benchmark_cpu run_benchmark_gpu run_scrublet_benchmark \
             run_py_scdblfinder_benchmark run_vaeda_benchmark run_r_benchmark \
  --allowed-rules run_benchmark_cpu run_benchmark_gpu run_scrublet_benchmark \
             run_py_scdblfinder_benchmark run_vaeda_benchmark run_r_benchmark \
             plot analyze_averaging_gain all
```

The figures and the averaging analysis are then rebuilt automatically.
`--allowed-rules` leaves out `convert_datasets`, so the datasets are never
reconverted. Without a GPU, add `--config gpu=false` and remove
`run_benchmark_gpu` from both lists, because `--forcerun` runs any rule it
names.

[↑ Back to contents](#reproducing-the-benchmark)

#### Individual method rerun

Force the rule for the method you want, and allow only that rule plus the
figure steps to run. The figures are rebuilt afterwards:

```bash
snakemake --cores 1 --use-conda --conda-frontend conda -s monitoring/Snakefile \
  --forcerun <rule> --allowed-rules <rule> plot analyze_averaging_gain all
```

`--allowed-rules` stops Snakemake from also rerunning other steps it considers
out of date: any step whose script is newer than its outputs, and on
Snakemake >= 8 any step whose environment file changed. Without it, a change
to e.g. `r_benchmark.yaml` (which `convert_datasets` uses too) reconverts the
datasets and so reruns every method. Add `-n` first to check what will run:
if `plot` and `analyze_averaging_gain` are missing from the list, a result
they need doesn't exist yet (e.g. the GPU results without
`--config gpu=false`), so add that method's rule to both lists.
Several rules can be given at once, e.g. to rerun Scrublet, pyscdblfinder and
the R methods while keeping all other results:

```bash
snakemake --cores 1 --use-conda --conda-frontend conda -s monitoring/Snakefile \
  --forcerun run_scrublet_benchmark run_py_scdblfinder_benchmark run_r_benchmark \
  --allowed-rules run_scrublet_benchmark run_py_scdblfinder_benchmark run_r_benchmark \
                  plot analyze_averaging_gain all
```

| Method | `<rule>` |
| --- | --- |
| scDblFinderPy (CPU) | `run_benchmark_cpu` |
| scDblFinderPy (GPU) | `run_benchmark_gpu` (needs a GPU) |
| Scrublet | `run_scrublet_benchmark` |
| pyscdblfinder | `run_py_scdblfinder_benchmark` |
| Vaeda | `run_vaeda_benchmark` |
| R-native methods | `run_r_benchmark` (all R methods together) |

`run_r_benchmark` always reruns all R methods (`scDblFinder.clusters`,
`scDblFinder.random`, `bcds`, `cxds`, `hybrid`, `computeDoubletDensity` and
`DoubletFinder`) together. Individual R methods can't be rerun on their own,
because a change to one R package often affects several methods.

[↑ Back to contents](#reproducing-the-benchmark)

#### Outputs

| File (under `benchmarking/` unless noted) | Contents |
| --- | --- |
| `results/*_benchmark_metrics*.csv`, `results/benchmark.results_R.rds` | AUPRC / AUROC / runtime per dataset, method and seed |
| `percell_scores/` | every cell's doublet score per seed |
| `figures/benchmark.pdf` | main comparison figure; each method is averaged over its 3 seeds and scDblFinderPy CPU and GPU are shown as separate rows (GPU only if it was run) |
| `figures/benchmark_implementation_comparison.pdf` | scDblFinderPy (CPU/GPU) vs. `pyscdblfinder`, compared seed by seed |
| `figures/benchmark_averaging_gain.pdf`, `results/averaging_gain_summary.csv` | AUPRC of the cell-wise mean score across seeds vs. the mean of the per-seed AUPRCs |
| `significance_tests/significance_report.txt`, `significance_results.csv`, `significance_per_dataset.csv` | scDblFinderPy random mode (CPU and GPU, tested separately) vs. `pyscdblfinder` on seed-averaged AUPRC across the 16 datasets: two-sided binomial sign test on dataset wins and paired Wilcoxon signed-rank test |
| `monitoring/benchmarks/*.tsv` | Snakemake resource profile per run (wall time, max RSS, mean CPU load, I/O) |
| `monitoring/benchmarks/gpu_usage_GPU.csv` | GPU utilization and memory, sampled every second during the GPU run (GPU runs only) |

[↑ Back to contents](#reproducing-the-benchmark)

#### Troubleshooting and notes

##### Pinned environments

Every method runs in its own isolated conda environment from
`monitoring/envs/`. In the Python environments every package version is
pinned. In the R environment, R, the compilers and every R package are pinned;
the system libraries the R packages build against (`zlib`, `hdf5`, ...) are not:

| Environment | Used by | Pinned |
| --- | --- | --- |
| `scdblfinderpy_cpu.yaml` | `run_scDblFinderPy_benchmark.py` (CPU run) | Python 3.14, pip only, runs without a GPU; `scDblFinderPy` at a fixed GitHub commit with the versions its `pyproject.toml` pins |
| `scdblfinderpy_gpu.yaml` | `run_scDblFinderPy_benchmark.py --gpu` (GPU run) | Python 3.14, RAPIDS 26.04, CUDA 13.1, `rapids-singlecell` 0.15.0, `xgboost` 3.2.0 (CUDA build); `scDblFinderPy` at the same commit |
| `scrublet.yaml` | `run_scrublet_benchmark.py` | Python 3.13, `scanpy[scrublet]` 1.13.0 (Scrublet runs via `sc.pp.scrublet`) |
| `pyscdblfinder.yaml` | `run_py_scdblfinder_benchmark.py` | Python 3.13, `pyscdblfinder` 0.3.2, `scanpy` 1.13.0 |
| `vaeda.yaml` | `run_vaeda_benchmark.py` | Python 3.8, TensorFlow 2.8, `vaeda` 0.0.30 (from TestPyPI, `--no-deps`) |
| `r_benchmark.yaml` + `r_benchmark.renv.lock` | `run_R_benchmark.R`, `plot_benchmark.R`, `analyze_averaging_gain.R`, `convert_rds_to_h5ad.R` | R 4.6.2; every R package via the renv lockfile (CRAN from a dated Posit snapshot, Bioconductor 3.24, `scDblFinder`/`DoubletFinder` at fixed GitHub commits) |

- The scDblFinderPy envs use the same package versions as the environment
  scDblFinderPy was developed in. The GPU env uses only the `rapidsai` and
  `conda-forge` channels, so it builds with conda's default strict channel
  priority. Only the GPU env needs an NVIDIA GPU (driver supporting CUDA 13.x);
  `--config gpu=false` skips it entirely.
- The compared methods (Scrublet, pyscdblfinder, Vaeda and the R packages) are
  at their latest releases.
- `scDblFinder` comes from its GitHub `devel` branch (at a fixed commit) so that
  it matches the algorithm scDblFinderPy reimplements.
- Python packages installed in your `~/.local` are kept out of every
  environment (`PYTHONNOUSERSITE=1`; the Snakefile sets this for its own runs).
- To move to newer R packages, edit the constants in
  `monitoring/envs/r_benchmark_make_lock.R`, regenerate the lockfile as its
  header describes, and update `LOCK_SHA256` in `r_benchmark.post-deploy.sh`.

##### Common problems

- **The R environment build looks stuck.** The `Running post-deploy script`
  step prints nothing until it finishes. To check that it is progressing, watch
  `ls .snakemake/conda/<hash>/lib/R/library | wc -l` grow. Set `R_BUILD_JOBS`
  (default 8) to change how many packages compile in parallel.
- **`CondaToSNonInteractiveError`.** Your conda config still lists Anaconda's
  `defaults` channel. Either accept its terms (`conda tos accept ...`) or point
  it at conda-forge with
  `export CONDA_DEFAULT_CHANNELS=https://conda.anaconda.org/conda-forge`.
- **`ModuleNotFoundError: No module named 'mamba'`.** Snakemake < 8 uses mamba
  by default, and the `mamba` on your `PATH` is broken. Add
  `--conda-frontend conda` to the command (the commands above already do).
- **`unrecognized arguments: --rerun-triggers`.** That flag only exists in
  Snakemake >= 7.8. The commands above don't need it: use `--allowed-rules`
  as shown in [Individual method rerun](#individual-method-rerun).
- **Snakemake wants to rerun everything** (e.g. reason: "Software environment
  definition has changed"). An env file or script changed since the last run.
  `--forcerun` the rules you want and limit what runs with `--allowed-rules`
  (see [Individual method rerun](#individual-method-rerun)).
- **"Run this workflow with --use-conda".** `--use-conda` is required, so that
  no method silently runs in the wrong environment. Snakemake < 8 can't check
  for it, so there a forgotten `--use-conda` runs the methods in whatever
  environment Snakemake was started from, without an error.

[↑ Back to contents](#reproducing-the-benchmark)
