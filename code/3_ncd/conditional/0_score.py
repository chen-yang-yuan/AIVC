"""Cytoplasmic activity given the nucleus, step 0: the score and its variance budget
(plans/ncd_conditional_exploration.md, sections 2, 3.2 and 4.1).

Per sample (five carcinoma samples, each on its own):
 1. counts of all tumor cells and all panel genes; y (cytoplasmic value, 2.2) on all tumor cells, checked against
    X of output/3_ncd/expression/<sample>/adata_cytoplasmic_embedded.h5ad; then the cells with a nuclear transcript
 2. gene list H_s and nuclear state (2.3): principal components of the nuclear transform, K = 10, 20, 50, 100
 3. score r = y - yhat (2.4), cross-fitted over 5 folds of 200 um blocks; in-sample fit and same-gene line as checks
 4. variance budget (3.2): halves of the cytoplasmic transcripts (reliability of y and of r), a half of the nuclear
    transcripts (how well the nuclear state is measured)
 5. null (3.9): cytoplasmic counts redrawn from the nuclear prediction, compared with the data per gene
 6. shared directions: principal components of y and program scores, share explained by the nucleus and their
    reliability; components of r; neighbours of a cell under y and under r (is the score more than y?)

Run from this folder (AIVC-env):   python 0_score.py            all five samples
                                   python 0_score.py --quick    15,000 cells per sample -> 0_score_quick/
                                   python 0_score.py --samples Xenium_5K_LC
Output: output/3_ncd/conditional/0_score/ (emptied first)
  tables/   gene_table.csv, sample_table.csv, component_table.csv, score_component_table.csv, program_table.csv
  cells/    cells_<sample>.npz (cell ids, fold, program-level y, yhat and r), nuclear_genes_<sample>.npy
  figures/  budget.png, r2_by_K.png, components.png, programs.png, neighbours.png, maps/maps_<sample>.png
  summary.txt
"""
import argparse
import os
import shutil
import time
import warnings

warnings.filterwarnings("ignore")

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors

import conditional_utils as cu
import stress_utils as st
import subtype_utils as su

N_COMPONENTS = 30        # leading principal components of y and of r that are examined
N_NEIGHBOURS = 30        # neighbours of a cell (as in the embedding)
NEIGHBOUR_CELLS = 20000  # cells per sample on which the neighbours are compared
MAP_PROGRAMS = ["Interferon", "Hypoxia", "Stress response"]


def log(msg, t0):
    print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)


def neighbour_sets(T):
    """Indices of the N_NEIGHBOURS nearest cells of every row of T (the cell itself left out)."""
    nn = NearestNeighbors(n_neighbors=N_NEIGHBOURS + 1).fit(T)
    return nn.kneighbors(T, return_distance=False)[:, 1:]


def neighbour_overlap(a, b):
    """Mean share of the neighbours of a cell that the two neighbour lists have in common."""
    return float(np.mean([len(np.intersect1d(x, y, assume_unique=True)) for x, y in zip(a, b)]) / a.shape[1])


def component_scores(M, pick):
    """Scores of the cells `pick` on the first N_COMPONENTS principal components of M (own components of M)."""
    Mc = M - M.mean(axis=0, dtype=np.float64).astype(np.float32)
    _, V, _ = cu.principal_components(Mc, N_COMPONENTS)
    return Mc[pick] @ V.astype(np.float32)


def run_sample(sample, programs, quick, out, t0):
    s = cu.short(sample)
    rng = np.random.default_rng(cu.SEED + cu.SAMPLES.index(sample))

    # ---- 1. counts, y on all tumor cells, check against the cytoplasmic analysis --------------------------------
    Xc, Xn, cells, genes = cu.load_counts(sample)
    ref = ad.read_h5ad(os.path.join(cu.OUT_NCD, "expression", sample, "adata_cytoplasmic_embedded.h5ad"), backed="r")
    assert (ref.obs["cell_id"].astype(str).values == cells).all(), "cells of the embedded object differ"
    target = np.array(ref.var_names).astype(str)
    tcols = np.array([np.flatnonzero(genes == g)[0] for g in target])
    xy = ref.obs[["global_x", "global_y"]].values.astype(float)
    depth_c, depth_n = cu.depth_of(Xc), cu.depth_of(Xn)
    Y_all, par = cu.transform(Xc[:, tcols].toarray(), depth_c)
    X_ref = np.asarray(ref.X[:])
    max_diff = float(np.abs(Y_all - X_ref).max())
    del X_ref
    ref.file.close()
    assert max_diff < 1e-3, f"y differs from the input of the cytoplasmic analysis (max {max_diff:.2e})"
    log(f"{s}: {len(cells)} tumor cells; y equals the cytoplasmic input (max difference {max_diff:.1e})", t0)

    I = np.flatnonzero(depth_n > 0)
    n_all = len(I)
    if quick and len(I) > cu.QUICK_CELLS:
        I = np.sort(rng.choice(I, cu.QUICK_CELLS, replace=False))
    n = len(I)
    Y = Y_all[I]
    logc, logn = np.log10(depth_c[I] + 1), np.log10(depth_n[I] + 1)
    blocks = pd.factorize(st.spatial_blocks(sample, xy[I, 0], xy[I, 1]))[0]
    folds = st.block_folds(blocks, cu.N_FOLDS, rng)

    # ---- 2. nuclear state -------------------------------------------------------------------------------------
    Xn_I = Xn[I]
    idx, in_top = cu.nuclear_gene_list(Xn_I, genes, target)
    P, pc_share, U = cu.nuclear_state(Xn_I, depth_n[I], idx, max(cu.K_GRID))
    tpos = np.array([np.flatnonzero(genes[idx] == g)[0] for g in target])
    U_target = U[:, tpos].copy()
    target_in_top = in_top[tpos]
    del U
    np.save(out + f"cells/nuclear_genes_{s}.npy", genes[idx])
    log(f"{s}: {n} cells of the analysis; nuclear state on {len(idx)} genes ({int((~in_top).sum())} target genes added)", t0)

    # ---- 3. score ---------------------------------------------------------------------------------------------
    r2 = {}
    for k in cu.K_GRID:
        Z = cu.design(P, k, logn, logc)
        Yhat_k = cu.fit_predict(Z, Y, folds)
        r2[k] = cu.r_squared(Y, cu.residual(Y, Yhat_k))
        if k == cu.K_MAIN:
            Z_main, Yhat = Z, Yhat_k
    R = cu.residual(Y, Yhat)
    r2_insample = cu.r_squared(Y, cu.residual(Y, cu.fit_predict(Z_main, Y)))
    r2_same = np.empty(len(target))
    ones = np.ones(n)
    for j in range(len(target)):
        Zg = np.column_stack([ones, U_target[:, j].astype(np.float64), logc])
        r2_same[j] = cu.r_squared(Y[:, [j]], cu.residual(Y[:, [j]], cu.fit_predict(Zg, Y[:, [j]], folds)))[0]
    del U_target
    cor_depth_c = cu.column_correlation(R, np.repeat(logc[:, None], R.shape[1], axis=1).astype(np.float32))
    cor_depth_n = cu.column_correlation(R, np.repeat(logn[:, None], R.shape[1], axis=1).astype(np.float32))
    log(f"{s}: score built; median R2 {np.median(r2[cu.K_MAIN]):.4f}, max {r2[cu.K_MAIN].max():.3f}", t0)

    # ---- 4. halves --------------------------------------------------------------------------------------------
    XcA, XcB = cu.thin(Xc, rng)
    YA = cu.transform(XcA[:, tcols].toarray(), cu.depth_of(XcA))[0][I]
    YB = cu.transform(XcB[:, tcols].toarray(), cu.depth_of(XcB))[0][I]
    del XcA, XcB
    RA = cu.residual(YA, cu.fit_predict(Z_main, YA, folds))
    RB = cu.residual(YB, cu.fit_predict(Z_main, YB, folds))
    rho_y, rho_r = cu.column_correlation(YA, YB), cu.column_correlation(RA, RB)
    rel_y, rel_r = cu.spearman_brown(rho_y), cu.spearman_brown(rho_r)

    XnA, _ = cu.thin(Xn_I, rng)
    dA = cu.depth_of(XnA)
    PA, _, UA = cu.nuclear_state(XnA, dA, idx, cu.K_MAIN)
    del UA, XnA
    ZA = cu.design(PA, cu.K_MAIN, np.log10(dA + 1), logc)
    r2_half = cu.r_squared(Y, cu.residual(Y, cu.fit_predict(ZA, Y, folds)))
    del PA, ZA
    log(f"{s}: halves done; median reliability of y {np.nanmedian(rel_y):.3f}, of r {np.nanmedian(rel_r):.3f}", t0)

    # ---- 5. null: cytoplasmic counts redrawn from the nuclear prediction ---------------------------------------
    counts = Xc[:, tcols].toarray().astype(np.float32)
    obs = counts[I]
    # expected count = depth x the share of the gene predicted from z (least squares on the share c / C, cross-fitted,
    # negative predictions set to 0), rescaled per gene to the observed total. The share is predicted on its own
    # scale: a prediction of y turned back into a count is biased, because y is a log value.
    share = obs / np.maximum(depth_c[I], 1.0)[:, None].astype(np.float32)
    mu = depth_c[I][:, None] * np.maximum(cu.fit_predict(Z_main, share, folds), 0.0).astype(np.float64)
    del share
    mu *= obs.sum(axis=0, dtype=np.float64) / np.maximum(mu.sum(axis=0), 1e-12)
    cstar = rng.poisson(mu).astype(np.float32)
    del mu
    counts[I] = cstar
    Ynull = cu.transform(counts, depth_c)[0][I]
    del counts
    r2_null = cu.r_squared(Ynull, cu.residual(Ynull, cu.fit_predict(Z_main, Ynull, folds)))
    null_mean, null_det = cstar.mean(axis=0), (cstar > 0).mean(axis=0)
    obs_mean, obs_det = obs.mean(axis=0), (obs > 0).mean(axis=0)
    nuc_I = Xn_I[:, tcols]
    nuc_mean = np.asarray(nuc_I.mean(axis=0)).ravel()
    nuc_det = np.asarray((nuc_I > 0).mean(axis=0)).ravel()
    del cstar, obs, Ynull

    # ---- 6. shared directions -----------------------------------------------------------------------------------
    Yc = Y - Y.mean(axis=0, dtype=np.float64).astype(np.float32)
    _, V, y_share = cu.principal_components(Yc, N_COMPONENTS)
    V32 = V.astype(np.float32)
    Ty, Tr = Yc @ V32, R @ V32
    comp_r2 = 1.0 - Tr.var(axis=0) / Ty.var(axis=0)
    comp_rel = cu.spearman_brown(cu.column_correlation(YA @ V32, YB @ V32))
    _, Vr, r_share = cu.principal_components(R, N_COMPONENTS)
    Vr32 = Vr.astype(np.float32)
    rcomp_rel = cu.spearman_brown(cu.column_correlation(RA @ Vr32, RB @ Vr32))
    cos = np.abs(V.T @ Vr)
    subspace_cos = np.linalg.svd(V[:, :10].T @ Vr[:, :10], compute_uv=False)
    # what a component is: its ten genes with the largest loading (sign: largest loading positive) and the program
    # whose score follows it most closely (program score of y for the components of y, of r for those of r)
    prog_names = list(programs)
    prog_cols = [np.flatnonzero(np.isin(target, programs[p])) for p in prog_names]

    def describe(T, M, W):
        PS = np.column_stack([M[:, c].mean(axis=1) for c in prog_cols])
        Tc, Pc = T - T.mean(axis=0), PS - PS.mean(axis=0)
        C = (Tc.T @ Pc) / np.outer(np.linalg.norm(Tc, axis=0), np.linalg.norm(Pc, axis=0))
        best = np.abs(C).argmax(axis=1)
        return ([", ".join(target[np.argsort(-W[:, j])[:10]]) for j in range(W.shape[1])],
                [prog_names[b] for b in best], C[np.arange(len(best)), best])

    top_y, prog_y, cor_y = describe(Ty, Y, V)
    top_r, prog_r, cor_r = describe(R @ Vr32, R, Vr)
    components = pd.DataFrame({"sample": s, "component": np.arange(1, N_COMPONENTS + 1), "variance_share": y_share,
                               "explained_by_nucleus": comp_r2, "reliability": comp_rel,
                               "explained_share_of_reliable": comp_r2 / comp_rel,
                               "closest_program": prog_y, "cor_with_program": cor_y, "top_genes": top_y})
    score_components = pd.DataFrame({"sample": s, "component": np.arange(1, N_COMPONENTS + 1), "variance_share": r_share,
                                     "reliability": rcomp_rel, "best_cosine_with_y_component": cos.max(axis=0),
                                     "best_y_component": cos.argmax(axis=0) + 1,
                                     "closest_program": prog_r, "cor_with_program": cor_r, "top_genes": top_r})

    pick = np.sort(rng.choice(n, min(NEIGHBOUR_CELLS, n), replace=False))
    nb = {name: neighbour_sets(component_scores(M, pick)) for name, M in
          [("y", Y), ("r", R), ("yA", YA), ("yB", YB), ("rA", RA), ("rB", RB)]}
    overlap = {"y_vs_r": neighbour_overlap(nb["y"], nb["r"]), "yA_vs_yB": neighbour_overlap(nb["yA"], nb["yB"]),
               "rA_vs_rB": neighbour_overlap(nb["rA"], nb["rB"]), "random": N_NEIGHBOURS / (len(pick) - 1)}
    del nb

    rows, prog_cell = [], {}
    for name, pg in programs.items():
        cols = np.flatnonzero(np.isin(target, pg))
        yp, yhp, rp = Y[:, cols].mean(axis=1), Yhat[:, cols].mean(axis=1), R[:, cols].mean(axis=1)
        rel_p = cu.spearman_brown(np.corrcoef(YA[:, cols].mean(axis=1), YB[:, cols].mean(axis=1))[0, 1])
        rel_rp = cu.spearman_brown(np.corrcoef(RA[:, cols].mean(axis=1), RB[:, cols].mean(axis=1))[0, 1])
        e = 1.0 - rp.var() / yp.var()
        # tissue structure: share of the variance of a value that lies between the 200 um blocks
        between = [float(pd.Series(v).groupby(blocks).transform("mean").var() / v.var()) for v in (yp, yhp, rp)]
        rows.append({"sample": s, "program": name, "genes": len(cols), "explained_by_nucleus": e, "reliability": rel_p,
                     "explained_share_of_reliable": e / rel_p, "reliability_of_score": rel_rp,
                     "cor_prediction_score": np.corrcoef(yhp, rp)[0, 1],
                     "between_blocks_y": between[0], "between_blocks_yhat": between[1], "between_blocks_r": between[2]})
        prog_cell[name] = np.column_stack([yp, yhp, rp]).astype(np.float32)
    program_table = pd.DataFrame(rows)
    np.savez_compressed(out + f"cells/cells_{s}.npz", cell_id=cells[I], fold=folds.astype(np.int8), x=xy[I, 0], y=xy[I, 1],
                        programs=np.array(list(programs)), program_values=np.stack(list(prog_cell.values())),
                        columns=np.array(["y", "yhat", "r"]))

    # ---- tables ---------------------------------------------------------------------------------------------------
    k = cu.K_MAIN
    lam = 2.0 - r2[k] / r2_half
    gene_table = pd.DataFrame({
        "sample": s, "gene": target, "in_nuclear_top_list": target_in_top,
        "mean_cyto": obs_mean, "mean_nuc": nuc_mean, "detection_cyto": obs_det, "detection_nuc": nuc_det,
        **{f"R2_K{kk}": r2[kk] for kk in cu.K_GRID}, "R2_in_sample": r2_insample, "R2_same_gene": r2_same,
        "halves_cor_y": rho_y, "rel_y": rel_y, "halves_cor_r": rho_r, "rel_r": rel_r,
        "explained_share_of_reliable": r2[k] / rel_y, "R2_half_nucleus": r2_half, "lambda": lam,
        "leftover": r2[k] * (1 - lam) / lam, "factor": 1 / np.sqrt(1 - r2[k]),
        "cor_r_logC": cor_depth_c, "cor_r_logN": cor_depth_n,
        "null_mean_cyto": null_mean, "null_detection_cyto": null_det, "null_R2": r2_null})
    w = y_share[:10] / y_share[:10].sum()
    q = lambda v, p: float(np.nanquantile(v, p))
    lam_all = 2.0 - r2[k].sum() / r2_half.sum()
    sample_row = {
        "sample": s, "tumor_cells": len(cells), "cells_with_nuclear_transcript": n_all, "cells_used": n,
        "max_abs_difference_y_vs_cytoplasmic_input": max_diff,
        "nuclear_genes": len(idx), "target_genes_added": int((~in_top).sum()),
        **{f"nuclear_variance_in_{kk}_components": float(pc_share[:kk].sum()) for kk in cu.K_GRID},
        **{f"R2_median_K{kk}": q(r2[kk], .5) for kk in cu.K_GRID}, **{f"R2_p99_K{kk}": q(r2[kk], .99) for kk in cu.K_GRID},
        "R2_p90": q(r2[k], .9), "R2_max": float(r2[k].max()), "genes_R2_above_0.1": int((r2[k] > 0.1).sum()),
        "R2_median_in_sample": q(r2_insample, .5), "R2_median_same_gene": q(r2_same, .5), "R2_max_same_gene": float(r2_same.max()),
        "rel_y_median": q(rel_y, .5), "rel_y_p90": q(rel_y, .9), "rel_r_median": q(rel_r, .5), "rel_r_p90": q(rel_r, .9),
        "sum_R2": float(r2[k].sum()), "sum_rel_y": float(np.nansum(rel_y)),
        "explained_share_of_reliable_all_genes": float(r2[k].sum() / np.nansum(rel_y)),
        "lambda_all_genes": float(lam_all), "leftover_share_of_R2": float((1 - lam_all) / lam_all),
        "factor_p99": q(1 / np.sqrt(1 - r2[k]), .99), "factor_max": float(1 / np.sqrt(1 - r2[k].max())),
        "max_abs_cor_r_logC": float(np.abs(cor_depth_c).max()), "max_abs_cor_r_logN": float(np.abs(cor_depth_n).max()),
        "components_1_10_explained_by_nucleus": float((w * comp_r2[:10]).sum()),
        "components_1_10_reliability": float((w * comp_rel[:10]).sum()),
        "components_1_10_explained_share_of_reliable": float((w * comp_r2[:10]).sum() / (w * comp_rel[:10]).sum()),
        "score_components_reliability_above_0.5": int((rcomp_rel > 0.5).sum()),
        "y_components_reliability_above_0.5": int((comp_rel > 0.5).sum()),
        "subspace_cosines_first_10_above_0.9": int((subspace_cos > 0.9).sum()), "subspace_cosine_min_first_10": float(subspace_cos.min()),
        **{f"neighbour_overlap_{a}": b for a, b in overlap.items()},
        "programs_explained_median": float(program_table["explained_by_nucleus"].median()),
        **{f"programs_between_blocks_{v}_median": float(program_table[f"between_blocks_{v}"].median()) for v in ("y", "yhat", "r")},
        "programs_explained_share_of_reliable_median": float(program_table["explained_share_of_reliable"].median()),
        "null_cor_mean_count": float(np.corrcoef(np.log(obs_mean + 1e-6), np.log(null_mean + 1e-6))[0, 1]),
        "null_max_abs_difference_detection": float(np.abs(null_det - obs_det).max()),
        "null_R2_median": q(r2_null, .5), "null_cor_R2": float(np.corrcoef(r2[k], r2_null)[0, 1]),
        "null_sum_R2_over_data": float(r2_null.sum() / r2[k].sum())}

    # ---- tissue maps: y, yhat, r for the three genes with the highest R2 and three programs -----------------------
    top = np.argsort(-r2[k])[:3]
    panels = [(f"{target[j]} (R2 {r2[k][j]:.2f})", Y[:, j], Yhat[:, j], R[:, j]) for j in top]
    for name in MAP_PROGRAMS:
        if name in prog_cell:
            e = program_table.set_index("program").loc[name, "explained_by_nucleus"]
            panels.append((f"{name} program (R2 {e:.2f})", *prog_cell[name].T))
    fig, axes = plt.subplots(len(panels), 3, figsize=(15, 4.6 * len(panels)), squeeze=False)
    pts = max(0.15, min(2.0, 4e4 / n))
    for i, (title, a, b, c) in enumerate(panels):
        for j, (v, what) in enumerate([(a, "cytoplasmic value y"), (b, "predicted from the nucleus"), (c, "score r")]):
            ax = axes[i, j]
            lim = max(np.quantile(np.abs(v), 0.995), 1e-6)
            order = np.argsort(np.abs(v))
            sc_ = ax.scatter(xy[I, 0][order], xy[I, 1][order], c=v[order], s=pts, cmap="RdBu_r", vmin=-lim, vmax=lim,
                             linewidths=0, rasterized=True)
            ax.set_aspect("equal")
            ax.invert_yaxis()
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_title(f"{title}: {what}", fontsize=10)
            fig.colorbar(sc_, ax=ax, fraction=0.03, pad=0.01)
    fig.suptitle(f"{s}: cytoplasmic value, nuclear prediction and score on the tissue (tumor cells)", y=1.0, fontsize=13)
    fig.tight_layout()
    cu.save_figure(fig, out + f"figures/maps/maps_{s}.png")
    log(f"{s}: done", t0)
    return gene_table, sample_row, components, score_components, program_table


# -------------------------------------------------------------------------------------------------------------------
# Figures and summary over the samples
# -------------------------------------------------------------------------------------------------------------------
def figures(gene_table, sample_table, components, score_components, program_table, out):
    names = list(sample_table["sample"])
    k = cu.K_MAIN
    fig, axes = plt.subplots(2, len(names), figsize=(4.2 * len(names), 7), squeeze=False)
    for j, s in enumerate(names):
        g = gene_table[gene_table["sample"] == s].sort_values("rel_y", ascending=False)
        x = np.arange(len(g))
        e = g[f"R2_K{k}"].clip(lower=0).values
        rel = np.maximum(g["rel_y"].fillna(0).values, e)
        for ax, top in [(axes[0, j], len(g)), (axes[1, j], 60)]:
            ax.fill_between(x[:top], 0, e[:top], color="#c0392b", label="explained by the nucleus", step="mid")
            ax.fill_between(x[:top], e[:top], rel[:top], color="#2e86c1", label="reliable, not explained (score)", step="mid")
            ax.fill_between(x[:top], rel[:top], 1, color="#d5d8dc", label="counting noise", step="mid")
            ax.set_xlim(0, top - 1)
            ax.set_ylim(0, 1)
            ax.set_xlabel("genes, by reliability of y" + ("" if top == len(g) else " (first 60)"))
        axes[0, j].set_title(s)
    axes[0, 0].set_ylabel("share of the variance of y")
    axes[1, 0].set_ylabel("share of the variance of y")
    axes[0, 0].legend(fontsize=7, loc="upper right")
    fig.suptitle("Variance budget of the cytoplasmic value per gene", y=1.0)
    fig.tight_layout()
    cu.save_figure(fig, out + "figures/budget.png")

    fig, axes = plt.subplots(1, len(names), figsize=(3.6 * len(names), 3.4), squeeze=False, sharey=True)
    for j, s in enumerate(names):
        g = gene_table[gene_table["sample"] == s]
        for lab, f in [("median", lambda v: np.median(v)), ("90th percentile", lambda v: np.quantile(v, .9)),
                       ("99th percentile", lambda v: np.quantile(v, .99)), ("maximum", np.max)]:
            axes[0, j].plot(cu.K_GRID, [f(g[f"R2_K{kk}"].values) for kk in cu.K_GRID], marker="o", label=lab)
        axes[0, j].set_title(s)
        axes[0, j].set_xlabel("nuclear components K")
        axes[0, j].set_xticks(cu.K_GRID)
    axes[0, 0].set_ylabel("R2 of a gene (out of fold)")
    axes[0, 0].legend(fontsize=7)
    fig.tight_layout()
    cu.save_figure(fig, out + "figures/r2_by_K.png")

    fig, axes = plt.subplots(2, len(names), figsize=(4.2 * len(names), 6.4), squeeze=False)
    for j, s in enumerate(names):
        c = components[components["sample"] == s]
        ax = axes[0, j]
        ax.bar(c["component"], c["reliability"].clip(0, 1), color="#aed6f1", label="reliable (transcript halves)")
        ax.bar(c["component"], c["explained_by_nucleus"].clip(0, 1), color="#c0392b", label="explained by the nucleus")
        ax.set_ylim(0, 1)
        ax.set_title(f"{s}: components of y")
        ax.set_xlabel("principal component of y")
        c = score_components[score_components["sample"] == s]
        ax = axes[1, j]
        ax.bar(c["component"], c["reliability"].clip(0, 1), color="#2e86c1", label="reliable (transcript halves)")
        ax.plot(c["component"], c["best_cosine_with_y_component"], color="k", marker=".", lw=0.8,
                label="largest cosine with a component of y")
        ax.set_ylim(0, 1)
        ax.set_title(f"{s}: components of the score r")
        ax.set_xlabel("principal component of r")
    axes[0, 0].set_ylabel("share of the variance of the component")
    axes[0, 0].legend(fontsize=7)
    axes[1, 0].legend(fontsize=7)
    fig.tight_layout()
    cu.save_figure(fig, out + "figures/components.png")

    fig, axes = plt.subplots(1, 3, figsize=(17, 0.36 * program_table["program"].nunique() + 2.5))
    for ax, col, title, vmax in [(axes[0], "explained_by_nucleus", "Share of the program score explained by the nucleus", None),
                                 (axes[1], "reliability", "Reliability of the program score (transcript halves)", 1),
                                 (axes[2], "reliability_of_score", "Reliability of the program-level score R", 1)]:
        M = program_table.pivot(index="program", columns="sample", values=col).loc[
            list(dict.fromkeys(program_table["program"])), names]
        im = ax.imshow(M.values, aspect="auto", cmap="viridis", vmin=0, vmax=vmax or max(M.values.max(), 0.05))
        ax.set_xticks(range(len(names)), names)
        ax.set_yticks(range(len(M)), M.index, fontsize=8)
        for a in range(M.shape[0]):
            for b in range(M.shape[1]):
                ax.text(b, a, f"{M.values[a, b]:.2f}", ha="center", va="center", fontsize=7, color="w")
        ax.set_title(title, fontsize=10)
        fig.colorbar(im, ax=ax, fraction=0.04)
    fig.tight_layout()
    cu.save_figure(fig, out + "figures/programs.png")

    fig, ax = plt.subplots(figsize=(7.5, 3.6))
    x = np.arange(len(names))
    for i, (col, lab, color) in enumerate([("neighbour_overlap_y_vs_r", "y against r (same transcripts)", "#566573"),
                                           ("neighbour_overlap_yA_vs_yB", "y: half A against half B", "#c0392b"),
                                           ("neighbour_overlap_rA_vs_rB", "r: half A against half B", "#2e86c1")]):
        ax.bar(x + (i - 1) * 0.27, sample_table[col], width=0.27, label=lab, color=color)
    ax.set_xticks(x, names)
    ax.set_ylabel(f"shared neighbours ({N_NEIGHBOURS} nearest cells)")
    ax.set_ylim(0, 1)
    ax.legend(fontsize=8)
    ax.set_title("Neighbours of a cell under the cytoplasmic value y and under the score r")
    fig.tight_layout()
    cu.save_figure(fig, out + "figures/neighbours.png")


def summary(sample_table, program_table, out, quick):
    k = cu.K_MAIN
    t = sample_table.set_index("sample")
    rows = [
        ("cells used", "cells_used", "{:.0f}"),
        ("largest difference of y from the cytoplasmic input", "max_abs_difference_y_vs_cytoplasmic_input", "{:.1e}"),
        ("genes of the nuclear state", "nuclear_genes", "{:.0f}"),
        *[(f"gene R2, median, K = {kk}", f"R2_median_K{kk}", "{:.4f}") for kk in cu.K_GRID],
        *[(f"gene R2, 99th percentile, K = {kk}", f"R2_p99_K{kk}", "{:.3f}") for kk in cu.K_GRID],
        (f"gene R2, maximum (K = {k})", "R2_max", "{:.3f}"),
        ("genes with R2 above 0.1", "genes_R2_above_0.1", "{:.0f}"),
        ("gene R2, median, in sample", "R2_median_in_sample", "{:.4f}"),
        ("gene R2, median, same-gene line", "R2_median_same_gene", "{:.4f}"),
        ("gene R2, maximum, same-gene line", "R2_max_same_gene", "{:.3f}"),
        ("reliability of y, median gene", "rel_y_median", "{:.3f}"),
        ("reliability of r, median gene", "rel_r_median", "{:.3f}"),
        ("all genes: share of the reliable variance of y explained by the nucleus", "explained_share_of_reliable_all_genes", "{:.3f}"),
        ("components 1 to 10 of y: explained by the nucleus", "components_1_10_explained_by_nucleus", "{:.3f}"),
        ("components 1 to 10 of y: reliability", "components_1_10_reliability", "{:.3f}"),
        ("components 1 to 10 of y: explained share of the reliable part", "components_1_10_explained_share_of_reliable", "{:.3f}"),
        ("programs: explained by the nucleus, median", "programs_explained_median", "{:.3f}"),
        ("programs: explained share of the reliable part, median", "programs_explained_share_of_reliable_median", "{:.3f}"),
        ("programs: variance between 200 um blocks, y, median", "programs_between_blocks_y_median", "{:.3f}"),
        ("programs: variance between 200 um blocks, nuclear prediction, median", "programs_between_blocks_yhat_median", "{:.3f}"),
        ("programs: variance between 200 um blocks, score r, median", "programs_between_blocks_r_median", "{:.3f}"),
        ("components of y with reliability above 0.5 (of 30)", "y_components_reliability_above_0.5", "{:.0f}"),
        ("components of r with reliability above 0.5 (of 30)", "score_components_reliability_above_0.5", "{:.0f}"),
        ("first 10 components of y and r: cosines above 0.9", "subspace_cosines_first_10_above_0.9", "{:.0f}"),
        ("first 10 components of y and r: smallest cosine", "subspace_cosine_min_first_10", "{:.3f}"),
        ("shared neighbours, y against r", "neighbour_overlap_y_vs_r", "{:.3f}"),
        ("shared neighbours, y half A against half B", "neighbour_overlap_yA_vs_yB", "{:.3f}"),
        ("shared neighbours, r half A against half B", "neighbour_overlap_rA_vs_rB", "{:.3f}"),
        ("shared neighbours expected at random", "neighbour_overlap_random", "{:.4f}"),
        ("reliability of the nuclear state (lambda, all genes)", "lambda_all_genes", "{:.3f}"),
        ("leftover as a share of R2", "leftover_share_of_R2", "{:.3f}"),
        ("largest |cor| of the score with log cytoplasmic depth", "max_abs_cor_r_logC", "{:.3f}"),
        ("largest |cor| of the score with log nuclear depth", "max_abs_cor_r_logN", "{:.3f}"),
        ("scaling factor not applied, 99th percentile", "factor_p99", "{:.3f}"),
        ("scaling factor not applied, maximum", "factor_max", "{:.3f}"),
        ("null: cor of log mean count with the data", "null_cor_mean_count", "{:.4f}"),
        ("null: largest difference in detection rate", "null_max_abs_difference_detection", "{:.4f}"),
        ("null: sum of R2 over that of the data", "null_sum_R2_over_data", "{:.3f}"),
    ]
    lines = ["Cytoplasmic activity given the nucleus, step 0: the score" + ("  (QUICK RUN, not a result)" if quick else ""),
             f"Score: K = {k} nuclear components, cross-fitted over {cu.N_FOLDS} folds of spatial blocks", "",
             f"{'':72s}" + "".join(f"{s:>10s}" for s in t.index)]
    for label, col, fmt in rows:
        lines.append(f"{label:72s}" + "".join(f"{fmt.format(v):>10s}" for v in t[col]))
    lines += ["", f"Programs: share explained by the nucleus (K = {k})"]
    M = program_table.pivot(index="program", columns="sample", values="explained_by_nucleus").loc[
        list(dict.fromkeys(program_table["program"])), list(t.index)]
    lines.append(f"{'':32s}" + "".join(f"{s:>10s}" for s in t.index))
    lines += [f"{p:32s}" + "".join(f"{v:10.3f}" for v in M.loc[p]) for p in M.index]
    lines += ["", "Programs: reliability of the program-level score R (transcript halves)"]
    M = program_table.pivot(index="program", columns="sample", values="reliability_of_score").loc[M.index, list(t.index)]
    lines += [f"{p:32s}" + "".join(f"{v:10.3f}" for v in M.loc[p]) for p in M.index]
    with open(out + "summary.txt", "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--quick", action="store_true", help=f"development run on {cu.QUICK_CELLS} cells per sample")
    p.add_argument("--samples", nargs="+", default=cu.SAMPLES, choices=cu.SAMPLES)
    args = p.parse_args()
    t0 = time.time()
    out = cu.step_dir("0_score", args.quick)
    shutil.rmtree(out, ignore_errors=True)
    for d in ["tables", "cells", "figures/maps"]:
        os.makedirs(out + d)
    target = np.load(cu.GENE_SET_FILE, allow_pickle=True).astype(str)
    programs, _ = su.build_programs(set(target), su.load_programs_raw(cu.UTILS_PATH))
    parts = [run_sample(s, programs, args.quick, out, t0) for s in args.samples]
    gene_table = pd.concat([x[0] for x in parts], ignore_index=True)
    sample_table = pd.DataFrame([x[1] for x in parts])
    components = pd.concat([x[2] for x in parts], ignore_index=True)
    score_components = pd.concat([x[3] for x in parts], ignore_index=True)
    program_table = pd.concat([x[4] for x in parts], ignore_index=True)
    for name, tab in [("gene_table", gene_table), ("sample_table", sample_table), ("component_table", components),
                      ("score_component_table", score_components), ("program_table", program_table)]:
        tab.to_csv(out + f"tables/{name}.csv", index=False)
    figures(gene_table, sample_table, components, score_components, program_table, out)
    summary(sample_table, program_table, out, args.quick)
    log(f"written to {out}", t0)


if __name__ == "__main__":
    main()
