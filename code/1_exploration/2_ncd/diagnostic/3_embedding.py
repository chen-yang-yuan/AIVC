"""NCD diagnostic check, last step: pooled embedding and clustering of the tumor cells on the raw ratio grouped by
gene programs (plans/ncd_diagnosis.md, section 3). The raw-ratio analysis embedded the score on single genes
(../raw_ratio/4_embedding.py); the pathway analysis grouped it by programs without an embedding. This script is the
combination: the procedure, parameters, checks and options of ../raw_ratio/4_embedding.py with the 46 primary
programs as features in place of the 500 genes.

Score (set_utils.py): per cell and program the counts of the program's genes are summed (C, N), then
L = log2(C / N) with the rules of the raw ratio (no transcript 0, one compartment only +-3.32, limited to +-3.32).
Single cells, five samples pooled, the cell-wide lean kept.

Heavy: runs on HGCC as a SLURM array (3_embedding.sh), one task per combination of
  correction  zscore, depth            (ncd_ratio_utils.correct_within_sample; parallel approaches)
  run         data, null, half_a, half_b
= 2 x 4 = 8 tasks (task id = index in set_utils.TASKS: 0 to 3 zscore, 4 to 7 depth; --status prints them).

Procedure of one task
1. Per sample: counts of the run (set_utils.sample_counts: observed; count-preserving null drawn per gene before
   the genes are summed; the two transcript halves), C and N per cell and program, L.
2. Correction within the sample, per program: z-score of L over the cells (zscore), or the residual of the OLS of
   L on log10(depth + 1), then z-score (depth). Clipped at +- SCALE_MAX.
3. Pooled: the five corrected matrices stacked; PCA (min(N_COMPS_PCA, programs - 1) components, arpack);
   neighbours (N_NEIGHBORS on N_PCS PCs); UMAP (not for the halves); clustering on the neighbour graph at every
   resolution of RES_GRID (Louvain; Leiden if the louvain package is not installed, recorded in summary.txt).
4. Checks: Spearman of PC1 to PC10 with the cell covariates (pooled and per sample); sample effect (share of the
   variance of each PC between samples; share of a cell's neighbours from its own sample against the sample's
   share of the cells); the correction itself (mean, SD and slope on depth per program after clipping).

Output: output/1_exploration/ncd/diagnostic/3_embedding/<correction>/<run>/   (--quick: 3_embedding_quick/)
  cells.csv.gz                 per cell: sample, cell_id, coordinates, areas, depth, nuclear share, programs with a
                               transcript, UMAP, cluster at each resolution (cluster_r<resolution>)
  pca.npy, pca_variance.csv    cells x components (float32, order of cells.csv.gz); variance ratio per PC
  program_scaling.csv          per sample and program: mean and SD of L (mean_L, sd_L), slope of L on depth, SD
                               before the final scaling, share of the cells with a transcript, with transcripts in
                               both compartments, mean transcripts, and mean, SD and slope on depth after clipping
  cluster_program_means.csv.gz per resolution, cluster and program: mean corrected score, mean L, share of the
                               cells with a transcript, with both compartments, mean transcripts
  cluster_sizes.csv            per resolution and cluster: cells per sample, median covariates
  checks.csv                   the correlations and the sample effect
  connectivities.npz           the neighbour graph (data runs only)
  summary.txt                  written last; its presence marks the task as complete

Usage (from this folder):
    python 3_embedding.py --task 0                       # one task by id (the SLURM array uses this)
    python 3_embedding.py --correction depth --run data
    python 3_embedding.py --all --quick [--quick-cells 4000]   # development: all tasks on a subsample, local
    python 3_embedding.py --status                       # which tasks are complete
    add --force to recompute a complete task
"""
import argparse
import os
import shutil
import time
import warnings

warnings.filterwarnings("ignore")

import anndata
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

import set_utils as su

nr = su.nr
sc.settings.verbosity = 0
N_JOBS = int(os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count() or 1))
sc.settings.n_jobs = N_JOBS

TASKS = su.TASKS
STEP = "3_embedding"
COVARIATES = su.COVARIATES
N_PC_CHECK = 10


def cluster_method():
    try:
        import louvain  # noqa: F401
        return "louvain"
    except Exception:
        import leidenalg  # noqa: F401
        return "leiden"


def task_dir(task, quick):
    return su.step_dir(STEP, quick) + "/".join(task) + "/"


def is_done(task, quick):
    return os.path.exists(task_dir(task, quick) + "summary.txt")


def spearman_table(pcs, cov):
    """Spearman of every column of pcs with every column of cov (rows with a missing covariate dropped; NaN for a
    covariate that is constant over the cells)."""
    out = {}
    rp = pd.DataFrame(pcs).rank().values
    for k in cov.columns:
        v = cov[k].values.astype(float)
        ok = np.isfinite(v)
        rv = pd.Series(v[ok]).rank().values
        a = rp[ok] if ok.all() else pd.DataFrame(pcs[ok]).rank().values
        a = a - a.mean(axis=0); rv = rv - rv.mean()
        den = np.sqrt((a ** 2).sum(axis=0) * (rv ** 2).sum())
        out[k] = np.where(den > 0, (a * rv[:, None]).sum(axis=0) / np.where(den > 0, den, 1.0), np.nan)   # constant covariate: NaN
    return pd.DataFrame(out)


def run_task(task, quick_cells, force):
    correction, run = task
    quick = quick_cells is not None
    out = task_dir(task, quick)
    if is_done(task, quick) and not force:
        print(f"[{'/'.join(task)}] complete, skipped (--force to recompute)", flush=True)
        return
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out, exist_ok=True)
    t0 = time.time()
    method = cluster_method()
    tag = f"[{'/'.join(task)}]"
    print(f"{tag} n_jobs {N_JOBS}; clustering {method}{'; QUICK ' + str(quick_cells) if quick else ''}", flush=True)

    Xs, Ls, Ts, Bs, tables, scalings = [], [], [], [], [], []
    for j, sample in enumerate(su.SAMPLES):
        C, N, table, names, cats = su.sample_counts(j, sample, run, quick_cells)
        L = su.program_score(C, N)
        X, sc_ = su.corrected(L, table["log_depth"].values, correction)
        T = C + N
        sc_ = {"mean_L": sc_["mean_r"], "sd_L": sc_["sd_r"], "depth_slope": sc_["depth_slope"], "sd_corrected": sc_["sd_corrected"]}
        scaling = pd.DataFrame({"sample": nr.short(sample), "program": names, **sc_,
                                "detection_rate": (T > 0).mean(axis=0), "two_sided_rate": ((C > 0) & (N > 0)).mean(axis=0),
                                "mean_transcripts": T.mean(axis=0),
                                "mean_corrected": X.mean(axis=0), "sd_corrected_final": X.std(axis=0, ddof=1)})
        d = table["log_depth"].values - table["log_depth"].values.mean()
        scaling["slope_after"] = (d @ X.astype(np.float64)) / (d @ d)
        Xs.append(X); Ls.append(L); Ts.append(T.astype(np.float32)); Bs.append(((C > 0) & (N > 0)).astype(np.float32))
        tables.append(table); scalings.append(scaling)
        print(f"{tag} {nr.short(sample)}: {len(table)} cells, {(T > 0).mean():.3f} of (cell, program) pairs with a transcript, "
              f"{((C > 0) & (N > 0)).mean():.3f} with both compartments ({time.time() - t0:.0f} s)", flush=True)
    cells = pd.concat(tables, ignore_index=True)
    scaling = pd.concat(scalings, ignore_index=True)
    scaling.to_csv(out + "program_scaling.csv", index=False)
    X, L, T, B = np.vstack(Xs), np.vstack(Ls), np.vstack(Ts), np.vstack(Bs)
    del Xs, Ls, Ts, Bs
    n_cells, P = X.shape
    assert n_cells == len(cells) and (cells["sample"] + ":" + cells["cell_id"]).is_unique

    live = scaling["sd_corrected"] > 1e-12
    check_corr = {"programs_without_variance_in_a_sample": int((~live).sum()),
                  "share_of_scores_clipped": float((np.abs(X) >= nr.SCALE_MAX).mean()),
                  "max_abs_mean_after_clipping": float(scaling.loc[live, "mean_corrected"].abs().max()),
                  "sd_after_clipping_min": float(scaling.loc[live, "sd_corrected_final"].min()),
                  "sd_after_clipping_max": float(scaling.loc[live, "sd_corrected_final"].max()),
                  "max_abs_slope_on_depth_after_clipping": float(scaling.loc[live, "slope_after"].abs().max()),
                  "median_abs_slope_on_depth_before": float(scaling["depth_slope"].abs().median())}

    adata = anndata.AnnData(X=X, obs=pd.DataFrame(index=(cells["sample"] + ":" + cells["cell_id"]).values), var=pd.DataFrame(index=names))
    sc.tl.pca(adata, n_comps=min(nr.N_COMPS_PCA, P - 1), svd_solver="arpack")
    pcs = adata.obsm["X_pca"]
    np.save(out + "pca.npy", pcs.astype(np.float32))
    vr = adata.uns["pca"]["variance_ratio"]
    n_pcs = min(nr.N_PCS, pcs.shape[1])
    pd.DataFrame({"pc": np.arange(1, len(vr) + 1), "variance_ratio": vr, "cumulative": np.cumsum(vr)}).to_csv(out + "pca_variance.csv", index=False)
    print(f"{tag} PCA: first {n_pcs} PCs explain {vr[:n_pcs].sum():.1%} ({time.time() - t0:.0f} s)", flush=True)

    sc.pp.neighbors(adata, n_neighbors=nr.N_NEIGHBORS, n_pcs=n_pcs, random_state=nr.SEED)
    print(f"{tag} neighbours ({time.time() - t0:.0f} s)", flush=True)
    if run in ("data", "null"):
        sc.tl.umap(adata, random_state=nr.SEED)
        cells["umap_1"], cells["umap_2"] = adata.obsm["X_umap"][:, 0], adata.obsm["X_umap"][:, 1]
        print(f"{tag} UMAP ({time.time() - t0:.0f} s)", flush=True)
    for res in nr.RES_GRID:
        key = f"cluster_r{res}"
        (sc.tl.louvain if method == "louvain" else sc.tl.leiden)(adata, resolution=res, key_added=key, random_state=nr.SEED)
        cells[key] = adata.obs[key].astype(int).values
        print(f"{tag} resolution {res}: {cells[key].nunique()} clusters ({time.time() - t0:.0f} s)", flush=True)
    cells.to_csv(out + "cells.csv.gz", index=False)
    if run == "data":
        sparse.save_npz(out + "connectivities.npz", adata.obsp["connectivities"].tocsr().astype(np.float32))

    # ---- checks
    npc = min(N_PC_CHECK, pcs.shape[1])
    rows = []
    rho = spearman_table(pcs[:, :npc], cells[COVARIATES])
    for k in COVARIATES:
        for i in range(npc):
            rows.append({"check": "spearman_pc_covariate", "sample": "pooled", "covariate": k, "pc": i + 1, "value": rho[k].iloc[i]})
    codes = cells["sample"].astype("category").cat.codes.values
    shorts = list(cells["sample"].astype("category").cat.categories)
    for s_i, s in enumerate(shorts):
        m = codes == s_i
        rs = spearman_table(pcs[m, :npc], cells.loc[m, COVARIATES])
        for k in COVARIATES:
            for i in range(npc):
                rows.append({"check": "spearman_pc_covariate", "sample": s, "covariate": k, "pc": i + 1, "value": rs[k].iloc[i]})
    onehot = sparse.csr_matrix((np.ones(n_cells), (np.arange(n_cells), codes)), shape=(n_cells, len(shorts)))
    share = np.asarray(onehot.sum(axis=0)).ravel() / n_cells
    grand = pcs.mean(axis=0)
    means = (onehot.T @ pcs) / (share[:, None] * n_cells)
    eta = (share[:, None] * n_cells * (means - grand) ** 2).sum(axis=0) / ((pcs - grand) ** 2).sum(axis=0)
    for i in range(pcs.shape[1]):
        rows.append({"check": "variance_between_samples", "sample": "pooled", "covariate": "sample", "pc": i + 1, "value": eta[i]})
    eta_w = float((eta[:n_pcs] * vr[:n_pcs]).sum() / vr[:n_pcs].sum())
    knn = (adata.obsp["distances"] > 0).astype(np.float32)      # the neighbours of every cell
    same = np.asarray((knn @ onehot).multiply(onehot).sum(axis=1)).ravel() / np.maximum(np.asarray(knn.sum(axis=1)).ravel(), 1)
    for s_i, s in enumerate(shorts):
        rows.append({"check": "same_sample_neighbour_share", "sample": s, "covariate": "sample", "pc": 0, "value": same[codes == s_i].mean()})
        rows.append({"check": "sample_share_of_cells", "sample": s, "covariate": "sample", "pc": 0, "value": share[s_i]})
    for k, v in check_corr.items():
        rows.append({"check": k, "sample": "pooled", "covariate": "", "pc": 0, "value": v})
    checks = pd.DataFrame(rows)
    checks.to_csv(out + "checks.csv", index=False)

    # ---- clusters: sizes by sample, means by program
    size_rows, mean_parts = [], []
    D = (T > 0).astype(np.float32)
    for res in nr.RES_GRID:
        lab = cells[f"cluster_r{res}"].values
        K = lab.max() + 1
        M = sparse.csr_matrix((np.ones(n_cells), (lab, np.arange(n_cells))), shape=(K, n_cells))
        sizes = np.asarray(M.sum(axis=1)).ravel()
        by_sample = np.asarray((M @ onehot).todense())
        for k in range(K):
            size_rows.append({"resolution": res, "cluster": k, "cells": int(sizes[k]), **{s: int(by_sample[k, i]) for i, s in enumerate(shorts)},
                              **{f"median_{c_}": float(np.nanmedian(cells[c_].values[lab == k])) for c_ in COVARIATES}})
        part = {"resolution": res, "cluster": np.repeat(np.arange(K), P), "program": np.tile(names, K)}
        for col, A in (("mean_corrected", X), ("mean_L", L), ("detection_rate", D), ("two_sided_rate", B), ("mean_transcripts", T)):
            part[col] = ((M @ A) / sizes[:, None]).ravel().astype(np.float32)
        mean_parts.append(pd.DataFrame(part))
    sizes_table = pd.DataFrame(size_rows)
    sizes_table.to_csv(out + "cluster_sizes.csv", index=False)
    pd.concat(mean_parts, ignore_index=True).to_csv(out + "cluster_program_means.csv.gz", index=False, float_format="%.5g")

    # ---- summary (written last: marks the task as complete)
    pd.set_option("display.width", 250)
    pooled = checks[(checks["check"] == "spearman_pc_covariate") & (checks["sample"] == "pooled")].pivot(index="covariate", columns="pc", values="value").loc[COVARIATES]
    nn = checks[checks["check"].isin(["same_sample_neighbour_share", "sample_share_of_cells"])].pivot(index="sample", columns="check", values="value").loc[shorts]
    lines = [f"NCD diagnostic check, last step: pooled embedding and clustering on L of the raw ratio of gene programs (cap {nr.CAP:g}){' (QUICK RUN)' if quick else ''}",
             "plans/ncd_diagnosis.md, section 3", "",
             f"Task: {P} primary programs, correction {correction}, run {run}",
             f"Cells: {n_cells} (" + ", ".join(f"{s} {int(round(share[i] * n_cells))}" for i, s in enumerate(shorts)) + ")",
             f"(cell, program) pairs: {float(D.mean()):.3f} with a transcript, {float(B.mean()):.3f} with transcripts in both compartments; "
             f"mean transcripts per pair {float(T.mean()):.2f}",
             f"Parameters: PCA {pcs.shape[1]} components (arpack), neighbours {nr.N_NEIGHBORS} on {n_pcs} PCs, clustering {method} at {nr.RES_GRID}, clip +-{nr.SCALE_MAX:g}, seed {nr.SEED}", "",
             "Correction check", "\n".join(f"  {k}: {v:.4g}" for k, v in check_corr.items()), "",
             "PCA: variance explained by PC1 to PC10: " + " ".join(f"{v:.3f}" for v in vr[:10]) + f"; first {n_pcs} PCs: {vr[:n_pcs].sum():.3f}", "",
             "Spearman of the PCs with the cell covariates (pooled)", pooled.to_string(float_format=lambda v: f"{v:+.2f}"), "",
             "Sample effect",
             "  share of the variance between samples, PC1 to PC10: " + " ".join(f"{v:.3f}" for v in eta[:10]),
             f"  the same, weighted over the first {n_pcs} PCs: {eta_w:.4f}",
             nn.to_string(float_format=lambda v: f"{v:.3f}"), "",
             "Clusters by resolution (cells per sample)", sizes_table[["resolution", "cluster", "cells"] + shorts].to_string(index=False), "",
             f"done in {(time.time() - t0) / 60:.1f} min"]
    with open(out + "summary.txt", "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--task", type=int, help=f"task id, 0 to {len(TASKS) - 1}")
    ap.add_argument("--correction", choices=su.CORRECTIONS)
    ap.add_argument("--run", choices=su.RUNS)
    ap.add_argument("--all", action="store_true", help="all tasks one after the other (development, with --quick)")
    ap.add_argument("--quick", action="store_true", help="subsample of the cells, output in 3_embedding_quick/")
    ap.add_argument("--quick-cells", type=int, default=nr.QUICK_CELLS, help="cells per sample of a quick run")
    ap.add_argument("--force", action="store_true", help="recompute a complete task")
    ap.add_argument("--status", action="store_true", help="list the tasks and whether they are complete")
    args = ap.parse_args()
    if args.status:
        done = [is_done(t, args.quick) for t in TASKS]
        for i, (t, d) in enumerate(zip(TASKS, done)):
            print(f"{i:2d}  {'/'.join(t):18s} {'complete' if d else 'MISSING'}")
        print(f"{sum(done)} of {len(TASKS)} tasks complete" + ("" if all(done) else "; rerun the missing ones with: sbatch --array=" + ",".join(str(i) for i, d in enumerate(done) if not d) + " 3_embedding.sh"))
        return
    if args.all:
        tasks = TASKS
    elif args.task is not None:
        tasks = [TASKS[args.task]]
    else:
        assert args.correction and args.run, "give --task, --all, or --correction and --run"
        tasks = [(args.correction, args.run)]
    for t in tasks:
        run_task(t, args.quick_cells if args.quick else None, args.force)


if __name__ == "__main__":
    main()
