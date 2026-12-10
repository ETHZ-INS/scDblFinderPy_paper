import scanpy as sc
import pandas as pd
import time
import sys
import os
import glob
from sklearn.metrics import roc_auc_score, precision_recall_curve, auc

from pyscdblfinder import ScDblFinder

# scanpy 1.13 raised the default n_jobs from 1 to 4, which pynndescent (used
# for scanpy's kNN graphs) passes to numba.set_num_threads. With
# NUMBA_NUM_THREADS=1 (set by the Snakefile for single-core benchmarking) that
# raises "The number of threads must be between 1 and 1", so pin it to 1.
sc.settings.n_jobs = 1


def parse_seeds(argv, default="42,0,1"):
    if '--seeds' in argv:
        raw = argv[argv.index('--seeds') + 1]
    else:
        raw = default
    return [int(s) for s in raw.split(',')]


def eval_py_scdblfinder(adata, ds_name, seed):
    st = time.time()
    try:
        work = adata.copy()
        sdf = ScDblFinder(work, random_state=seed)
        sdf.run(dbr=0.07, verbose=False, progress=False)
    except Exception as e:
        print(f"    Failed on pyscDblFinder for {ds_name} (seed={seed}): {e}")
        return None, None

    elapsed = time.time() - st

    truth_labels = (adata.obs['type'] == 'doublet').astype(int)
    scores = work.obs['scDblFinder_score']

    auroc = roc_auc_score(truth_labels, scores)
    precision, recall, _ = precision_recall_curve(truth_labels, scores)
    auprc = auc(recall, precision)

    metrics_row = {
        "dataset": ds_name,
        "method": "pyscDblFinder",
        "seed": seed,
        "AUPRC": auprc,
        "AUROC": auroc,
        "elapsed": elapsed
    }
    percell_rows = pd.DataFrame({
        "dataset": ds_name,
        "method": "pyscDblFinder",
        "seed": seed,
        "cell": work.obs_names,
        "score": scores.values,
        "truth": truth_labels.values,
    })
    return metrics_row, percell_rows


def main():
    seeds = parse_seeds(sys.argv)
    datasets = glob.glob(os.path.join(os.path.dirname(__file__), "datasets", "*.h5ad"))
    all_results = []
    all_percell = []

    print(f"Running pyscDblFinder benchmark (seeds={seeds})...")
    for ds in datasets:
        ds_name = os.path.basename(ds).replace(".h5ad", "")
        print(f"Evaluating {ds_name}...")

        adata = sc.read_h5ad(ds)
        if 'type' in adata.obs:
            adata.obs['type'] = adata.obs['type'].str.lower()

        for seed in seeds:
            res, pc = eval_py_scdblfinder(adata, ds_name, seed)
            if res:
                all_results.append(res)
                all_percell.append(pc)

    df = pd.DataFrame(all_results)
    results_dir = os.path.join(os.path.dirname(__file__), "results")
    os.makedirs(results_dir, exist_ok=True)
    out_path = os.path.join(results_dir, "py_scdblfinder_benchmark_metrics.csv")
    df.to_csv(out_path, index=False)
    print(f"Saved pyscDblFinder benchmark scores across all datasets to {out_path}")

    percell_df = pd.concat(all_percell, ignore_index=True)
    percell_dir = os.path.join(os.path.dirname(__file__), "percell_scores")
    os.makedirs(percell_dir, exist_ok=True)
    percell_path = os.path.join(percell_dir, "py_scdblfinder_percell_scores.csv")
    percell_df.to_csv(percell_path, index=False)
    print(f"Saved per-cell doublet scores to {percell_path}")


if __name__ == "__main__":
    main()
