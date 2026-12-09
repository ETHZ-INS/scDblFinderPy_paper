# Benchmark datasets

The 16 real datasets with known doublets, from
[Zenodo record 4562782](https://zenodo.org/record/4562782). They are not
committed to git. The benchmark scripts read the `.h5ad` versions, and
`run_R_benchmark.R` reads the `.rds` files.

## 1. Download

From this directory (`benchmarking/datasets/`):

```bash
curl -L -S "https://zenodo.org/record/4562782/files/real_datasets.zip?download=1" -o real_datasets.zip
unzip real_datasets.zip && rm real_datasets.zip
```

## 2. Convert `.rds` to `.h5ad`

**Using the Snakemake pipeline?** Skip this step. The pipeline converts the
datasets itself, in the pinned R environment.

**Running the steps manually?** Use the pinned R environment from step 2 of
the main README's
[Manual reproduction](../../README.md#manual-reproduction) section, which
already contains `SingleCellExperiment` and `zellkonverter`. From this
directory:

```bash
../../envs/r_benchmark/bin/Rscript convert_rds_to_h5ad.R
```

This takes a while. The first time, `zellkonverter` also downloads the small
Python environment it uses to write `.h5ad` files, so it needs internet
access.
