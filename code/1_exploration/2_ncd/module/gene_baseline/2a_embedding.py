"""Gene-baseline task, step 2a: embedding and clustering of the tumor cells on their NCD scores, one sample and one
feature set per run, over a grid of settings (plans/ncd_module_gene_baseline.md, 5.2). Single cells only: no
pooling over neighbouring cells. The review of the settings, the annotation of the substates and all figures are
step 2b.

Feature sets (--features), scored against the gene baselines of all transcripts of the sample:
  pooled   46 programs, z = sum e / sqrt(sum v) over the genes of a program; each program standardised over the cells
  equal    46 programs, equal weight per gene: sum of the gene-level z over the genes of the program with a
           transcript in the cell / sqrt(their number); each program standardised over the cells
  genes    gene-level z of the abundant genes (at least 0.03 transcripts per cell); not rescaled, sparse

Versions of the data: all transcripts, and the two halves of the transcripts (each transcript to half 1 with
probability 0.5).

Stage 1, per version: feature matrix and PCA (the largest number of components of the grid), three processes.
Stage 2, per setting (components used x neighbours, GRID_PCS x GRID_NN) and version: neighbour graph on the leading
components, clustering at every resolution of RESOLUTIONS (Leiden; Louvain if leidenalg is not installed), UMAP for
all transcripts only. The jobs run as a pool of processes with THREADS threads each.

Output: output/1_exploration/ncd/module/gene_baseline/2a_embedding/parts/<sample>/<set>/ (2a_embedding_quick/ with
--quick); a run empties this part only
  cells.csv.gz       cell ids; the row order of all other files
  labels.npz         resolutions, and per setting and version pc<k>_nn<n>_<version>: cells x resolutions (int16;
                     clusters numbered by decreasing size)
  umap.npz           per setting pc<k>_nn<n>: cells x 2 (single precision), all transcripts
  pca.npy            cells x components, single precision, all transcripts
  pca_variance.csv   version, component, variance_ratio (share of the total variance of the feature matrix)
  clusters.csv       components, neighbours, version, resolution, cluster, cells
  done.txt           settings, clustering method, package versions, peak memory of the main process, run time
                     (written last)

Run from this folder: python 2a_embedding.py --sample 0|1|2 --features pooled|equal|genes [--jobs N] [--quick]
On HGCC: sbatch 2a_embedding.sh (array of 9 tasks). Needs output/1_exploration/ncd/pathway/0_programs/programs.gmt
(make ncd-module-push).
"""
import argparse
import os
import shutil
import sys
import time

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "shared"))

import residual_utils as ru

import numpy as np
import pandas as pd
from joblib import Parallel, delayed, parallel_backend
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, svds

GRID_PCS = {"pooled": [2, 5, 10, 15, 30], "equal": [2, 5, 10, 15, 30], "genes": [5, 10, 30, 50]}   # components used
GRID_NN = [15, 30]                                                                                # neighbours
RESOLUTIONS = [0.1, 0.2, 0.3, 0.4, 0.6, 0.8, 1.0, 1.5, 2.0]
VERSIONS = ["all", "half1", "half2"]
THREADS = 2          # threads of a stage 2 job (the clustering itself uses one)


def cluster_method():
    try:
        import leidenalg  # noqa: F401
        return "leiden"
    except Exception:
        import louvain  # noqa: F401
        return "louvain"


def pca(X, k, seed):
    """Principal components of the columns of X (dense or sparse; a sparse matrix is centred implicitly and not
    densified). Returns the scores (cells x k, by decreasing variance) and the share of each component in the
    total variance."""
    n = X.shape[0]
    mean = np.asarray(X.mean(axis=0)).ravel()
    if sparse.issparse(X):
        total = (np.asarray(X.multiply(X).sum(axis=0)).ravel() - n * mean ** 2).sum()
    else:
        total = ((X - mean) ** 2).sum()
    ones = np.ones(n)
    op = LinearOperator(X.shape, dtype=np.float64,
                        matvec=lambda v: X @ np.ravel(v) - ones * (mean @ np.ravel(v)),
                        rmatvec=lambda u: X.T @ np.ravel(u) - mean * np.ravel(u).sum())
    U, S, Vt = svds(op, k=k, v0=np.random.default_rng(seed).standard_normal(min(X.shape)))
    order = np.argsort(-S)
    U, S, Vt = U[:, order], S[order], Vt[order]
    sign = np.sign(Vt[np.arange(k), np.abs(Vt).argmax(axis=1)])      # fixed orientation of every component
    return (U * S) * sign, S ** 2 / total


def reduce(X, k, seed):
    """Stage 1 for one version: standardise a dense (program) matrix, PCA. Returns scores (single precision) and
    variance shares."""
    if not sparse.issparse(X):
        X = (X - X.mean(axis=0)) / X.std(axis=0)
    pcs, ratio = pca(X, k, seed)
    return pcs.astype(np.float32), ratio


def embed(pcs, n_neighbors, with_umap, method, seed, tag):
    """Stage 2 for one setting and version: neighbour graph on the components given, clustering at every
    resolution, UMAP if asked. Runs in its own process; it uses nothing of residual_utils, which the worker
    processes cannot import. Returns the labels (cells x resolutions, int16) and the UMAP (or None)."""
    import numba
    numba.set_num_threads(max(1, min(THREADS, numba.config.NUMBA_NUM_THREADS)))
    import anndata as ad
    import scanpy as sc
    t0 = time.time()
    adata = ad.AnnData(np.zeros((pcs.shape[0], 1), dtype=np.float32))
    adata.obsm["X_pca"] = pcs
    sc.pp.neighbors(adata, n_neighbors=n_neighbors, use_rep="X_pca", random_state=seed)
    labels = np.zeros((pcs.shape[0], len(RESOLUTIONS)), dtype=np.int16)
    for j, res in enumerate(RESOLUTIONS):
        (sc.tl.leiden if method == "leiden" else sc.tl.louvain)(adata, resolution=res, key_added="k", random_state=seed)
        labels[:, j] = adata.obs["k"].astype(int).values
    umap = None
    if with_umap:
        sc.tl.umap(adata, random_state=seed)
        umap = adata.obsm["X_umap"].astype(np.float32)
    print(f"  {tag}: clusters " + " ".join(str(labels[:, j].max() + 1) for j in range(len(RESOLUTIONS)))
          + f" ({time.time() - t0:.0f} s)", flush=True)
    return labels, umap


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", type=int, required=True, choices=range(len(ru.SAMPLES)))
    ap.add_argument("--features", required=True, choices=ru.FEATURE_SETS)
    ap.add_argument("--jobs", type=int, default=os.cpu_count(), help="cores of the run")
    ap.add_argument("--quick", action="store_true", help="development run on a subsample of the cells")
    args = ap.parse_args()
    t0 = time.time()
    sample, kind = ru.SAMPLES[args.sample], args.features
    s = ru.short(sample)
    out = os.path.join(ru.step_dir("gene_baseline", "2a_embedding", args.quick), "parts", s, kind) + os.sep
    method = cluster_method()      # fails here, before any computation, if no clustering package is installed
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)

    # counts, baselines and the feature matrix of the three versions (the same cells for every feature set)
    Xc, Xn, cells, genes = ru.load_counts(sample, ru.QUICK_CELLS if args.quick else None,
                                          np.random.default_rng([ru.SEED, args.sample]))
    base = ru.gene_baseline(Xc, Xn)
    pi = base["pi"].values
    abundant = np.where(base["per_cell"].values >= ru.MIN_PER_CELL)[0]
    M = ru.load_programs(genes)[1]
    rng = np.random.default_rng([ru.SEED, args.sample, ru.FEATURE_SETS.index(kind)])
    H1, H2 = ru.thin(Xc, Xn, rng)
    feats = [ru.feature_matrix(kind, a, b, pi, M, abundant) for a, b in ((Xc, Xn), H1, H2)]
    n_feat = feats[0].shape[1]
    print(f"{s}, {kind}: {len(cells):,} cells x {n_feat} features ({time.time() - t0:.0f} s)", flush=True)
    step1 = os.path.join(ru.step_dir("gene_baseline", "1_scores", args.quick), f"{s}_scores.npz")
    if kind == "pooled" and os.path.exists(step1):
        f = np.load(step1, allow_pickle=True)
        assert np.array_equal(f["cells"].astype(str), cells) and np.abs(f["z"] - feats[0]).max() < 1e-4, "scores differ from step 1"
        print("  equal to the scores of step 1", flush=True)
    del Xc, Xn, H1, H2

    # stage 1: PCA of the three versions side by side
    k_max = max(GRID_PCS[kind])
    with parallel_backend("loky", inner_max_num_threads=max(1, args.jobs // len(VERSIONS))):
        red = Parallel(n_jobs=min(len(VERSIONS), args.jobs))(delayed(reduce)(X, k_max, ru.SEED) for X in feats)
    pcs = {v: r[0] for v, r in zip(VERSIONS, red)}
    del feats
    print(f"  PCA, {k_max} components ({time.time() - t0:.0f} s)", flush=True)

    # stage 2: every setting on every version; the jobs with a UMAP (the longest) first
    jobs = [(k, nn, v) for v in VERSIONS for k in GRID_PCS[kind] for nn in GRID_NN]
    processes = max(1, min(len(jobs), args.jobs // THREADS))
    with parallel_backend("loky", inner_max_num_threads=THREADS):
        res = Parallel(n_jobs=processes)(delayed(embed)(pcs[v][:, :k], nn, v == "all", method, ru.SEED, f"pc{k}_nn{nn}_{v}")
                                         for k, nn, v in jobs)

    pd.DataFrame({"cell": cells}).to_csv(out + "cells.csv.gz", index=False)
    labels, umaps, sizes = {"resolutions": np.array(RESOLUTIONS)}, {}, []
    for (k, nn, v), (lab, um) in zip(jobs, res):
        labels[f"pc{k}_nn{nn}_{v}"] = lab
        if um is not None:
            umaps[f"pc{k}_nn{nn}"] = um
        for j, r in enumerate(RESOLUTIONS):
            n = np.bincount(lab[:, j])
            sizes.append(pd.DataFrame({"components": k, "neighbours": nn, "version": v, "resolution": r,
                                       "cluster": np.arange(len(n)), "cells": n}))
    np.savez_compressed(out + "labels.npz", **labels)
    np.savez_compressed(out + "umap.npz", **umaps)
    pd.concat(sizes, ignore_index=True).to_csv(out + "clusters.csv", index=False)
    np.save(out + "pca.npy", pcs["all"])
    pd.concat([pd.DataFrame({"version": v, "component": np.arange(1, k_max + 1), "variance_ratio": r[1]})
               for v, r in zip(VERSIONS, red)], ignore_index=True).to_csv(out + "pca_variance.csv", index=False)

    import anndata, joblib, resource, scanpy, scipy, umap
    unit = 1024 ** 3 if sys.platform == "darwin" else 1024 ** 2      # ru_maxrss: bytes on macOS, kilobytes on Linux
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / unit
    L = [f"Gene-baseline task, step 2a: {s}, feature set {kind}{' -- QUICK RUN' if args.quick else ''} ({time.strftime('%Y-%m-%d %H:%M')})",
         f"cells {len(cells):,}; features {n_feat}; components computed {k_max}, used {GRID_PCS[kind]}; neighbours {GRID_NN}; "
         f"resolutions {RESOLUTIONS}; clustering {method}",
         f"cores {args.jobs}: stage 2 with {processes} processes x {THREADS} threads, {len(jobs)} jobs",
         f"peak memory of the main process {peak:.1f} G (the worker processes are not included)",
         f"scanpy {scanpy.__version__}, anndata {anndata.__version__}, umap {umap.__version__}, scipy {scipy.__version__}, "
         f"numpy {np.__version__}, joblib {joblib.__version__}",
         f"run time {time.time() - t0:.0f} s"]
    open(out + "done.txt", "w").write("\n".join(L) + "\n")
    print("\n".join(L), flush=True)


if __name__ == "__main__":
    main()
