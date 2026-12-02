"""Pathway-level NCD analysis, step 1b: diagnostic of the relative ratio, the active cells and pooling over
neighbourhoods and tiles (plans/ncd_pathway_exploration.md, sections 4, 6, 7 and 12.3). No stress score is read.

Why: step 1 showed that the ratio q of a program mostly follows the cell-wide lean of the cell, and that the
detection-based cell sets (two-sided, non-empty) hold most cells, so they cannot mark a substate.

Input: the pooled counts of step 1 (1_coverage/<sample>/program_counts.npz, cells.csv.gz). Per sample, on its own.
  rest       Cr, Nr: transcripts of the cell outside the program
  d          relative ratio (C / N) / (Cr / Nr), cap 10; nucleus-only 0, cytoplasm-only 10 (pathway_utils.relative_ratio)
  fd         check: C / (C + N) - Cr / (Cr + Nr)
  activity   share = T / depth; excess = (T - depth pi) / sqrt(depth pi (1 - pi)); active = top quarter
  neighbourhood  the cell and its k nearest tumor cells; K_MAIN = pathway_utils.MAIN_NEIGHBOURS (20) where one size is shown
  tiles      200 um squares with at least 20 cells; D = (sum C / sum N) / (sum Cr / sum Nr) over the cells of a tile
  null       C redrawn as Binomial(C + N, Cr / (Cr + Nr)): the program has the ratio of the rest of its cell
A  lean: Spearman of q, d, fd with the cytoplasmic share of the rest, the nucleus share of the cell area, log depth
   and T; split-half reliability (program and rest both split); correlation of d between the primary programs
   (at most PAIR_CELLS cells).
B  active cells (activity of the cell: share, excess; of the neighbourhood: excess of the cell and its K_MAIN nearest
   tumor cells pooled): reliability of the activity, depth, two-sided share, overlap between programs, share of active
   cells among the K_MAIN nearest tumor cells (hot spots), reliability of d within the active cells; cutoffs 10 / 25 / 50 %.
C  tiles: reliability of D between two random halves of the cells of a tile (mean of N_TILE_SPLITS splits), all
   cells and active cells.
D  neighbourhood (k = 10, 20, 50): relative ratio Dn of the pooled counts; its correlation with the lean; split-half
   reliability (mean of N_NEIGH_SPLITS splits) on all cells and on the active cells (top 10 / 25 / 50 % of the neighbourhood activity, and the check
   with a threshold: activity of at least pathway_utils.ACTIVE_Z); reliability of the neighbourhood activity; Dn
   between the primary programs (k = K_MAIN).

Run from this folder (AIVC-env) after step 1:  python 1b_relative.py [--quick]
  --quick reads the pooled counts of the quick run of step 1 and writes to 1b_relative_quick/
Output: output/1_exploration/ncd/pathway/1b_relative/ (emptied first)
  lean.csv, reliability_cells.csv, activity.csv, active_cutoffs.csv, tiles.csv, samples.csv, review.csv, summary.txt
  neighbourhood.csv, neighbourhood_lean.csv, neighbourhood_sizes.csv, neighbourhood_size.png
  lean_removed.png, reliability.png, active_depth.png, hotspot_enrichment.png
  <sample>/program_correlation_relative.csv and .png, active_overlap.csv and .png, active_maps.png,
  active_maps_neighbourhood.png, tile_maps.png, program_correlation_neighbourhood.csv, neighbourhood_maps_k<k>.png
"""
import argparse
import os
import shutil
import time
import warnings

warnings.filterwarnings("ignore")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Patch
from scipy import sparse

import pathway_utils as pu

STEP = "1b_relative"
N_NULL = 3
N_TILE_SPLITS = 20      # random splits of the cells of a tile into two halves; the reliability is their mean
N_NEIGH_SPLITS = 5      # part D: random splits of the transcripts into two halves; the reliability is their mean
SETS = ["two_sided", "non_empty"]
SCORES = ["q", "d", "fd"]
SCORE_LABEL = {"q": "q (program ratio)", "d": "d (relative ratio)", "fd": "fraction difference"}
SCORE_COLORS = {"q": "#4C72B0", "d": "#DD8452", "fd": "#937860"}
COVARS = ["rest_share", "nucleus_area_share", "log_depth", "T"]
COVAR_LABEL = {"rest_share": "cytoplasmic share\nof the rest of the cell", "nucleus_area_share": "nucleus share\nof the cell area",
               "log_depth": "log depth", "T": "transcripts of\nthe program"}
CUTS = [0.10, 0.25, 0.50]
K_MAIN = pu.MAIN_NEIGHBOURS   # neighbourhood size wherever one size is shown: the size of the main analysis of step 2
PAIR_CELLS = 60000
MAP_PROGRAMS = ["EMT", "Interferon response", "Hypoxia", "Translation", "E2F targets", "Estrogen response"]
ACTIVE_NAME = f"active_{int(pu.ACTIVE_TOP * 100)}"   # name of the active cells at the default cutoff in part D
ACTIVE_Z_NAME = f"active_z{pu.ACTIVE_Z:g}"           # name of the active cells of the threshold check in part D
LOW_RELIABILITY = 0.10      # a program is marked if its reliability on active cells is less than this above the null
ACTIVITIES = ["share", "excess", "neighbourhood"]
ACT_LABEL = {"share": "cell: share T / depth", "excess": "cell: excess over the expected count",
             "neighbourhood": f"neighbourhood: excess, cell and its {K_MAIN} nearest tumor cells pooled"}
ACT_COLORS = {"share": "#8172B3", "excess": "#55A868", "neighbourhood": "#DD8452"}
STREAMS = {"null": 0, "split": 1, "activity": 2, "active": 3, "pairs": 4, "tiles": 5, "neighbourhood": 6,
           "neighbourhood_pairs": 8}   # random streams per sample (7 is the stream of step 1c)


def all_scores(C, N, Cr, Nr):
    return {"q": pu.scores(C, N)["q"], "d": pu.relative_ratio(C, N, Cr, Nr), "fd": pu.fraction_difference(C, N, Cr, Nr)}


def set_masks(C, N, Cr, Nr):
    """Cell sets of step 1, restricted to cells whose rest has transcripts in both compartments."""
    ok = (Cr > 0) & (Nr > 0)
    s = pu.cell_sets(C, N)
    return {k: s[k] & ok for k in SETS}


def lean_table(C, N, Cr, Nr, cells, extra=None):
    """Spearman of q, d and fd with the covariates of the cell, per program; extra: a mask that restricts the cells."""
    S, sets = all_scores(C, N, Cr, Nr), set_masks(C, N, Cr, Nr)
    cov = {"rest_share": Cr / np.maximum(Cr + Nr, 1), "nucleus_area_share": cells["nucleus_area_share"].values,
           "log_depth": cells["log_depth"].values, "T": (C + N).astype(float)}
    out = {}
    for sc in SCORES:
        for st in SETS:
            m = sets[st] if extra is None else sets[st] & extra
            for cv in COVARS:
                out[(sc, st, cv)] = pu.masked_spearman(S[sc], cov[cv], m)
    return out


def split_reliability(C, N, Cr, Nr, rng, extra=None):
    """Split-half reliability of q, d and fd: the transcripts of the program and of the rest go to two halves."""
    C1, N1, R1, M1 = rng.binomial(C, 0.5), rng.binomial(N, 0.5), rng.binomial(Cr, 0.5), rng.binomial(Nr, 0.5)
    a, b = (C1, N1, R1, M1), (C - C1, N - N1, Cr - R1, Nr - M1)
    Sa, Sb, ma, mb = all_scores(*a), all_scores(*b), set_masks(*a), set_masks(*b)
    out = {}
    for st in SETS:
        both = ma[st] & mb[st]
        if extra is not None:
            both = both & extra
        out[("n", st)] = both.sum(axis=0)
        for sc in SCORES:
            out[(sc, st)] = pu.masked_spearman(Sa[sc], Sb[sc], both)
    return out


def tile_ratio(G, C, N, Cr, Nr, min_cells, weight=None):
    """Relative ratio and plain ratio of every tile and program from the sums over its cells (weight: cells x programs
    mask of the cells that count). nan where a sum is 0 or the tile has fewer than min_cells counting cells."""
    if weight is None:
        w = np.ones(C.shape, dtype=np.float64)
    else:
        w = weight.astype(np.float64)
    sC, sN, sR, sM, n = G @ (C * w), G @ (N * w), G @ (Cr * w), G @ (Nr * w), G @ w
    ok = (sC > 0) & (sN > 0) & (sR > 0) & (sM > 0) & (n >= min_cells)
    with np.errstate(invalid="ignore", divide="ignore"):
        D = np.where(ok, (sC * sM) / (sN * sR), np.nan)
        Q = np.where(ok, sC / sN, np.nan)
    return D, Q, n


def tile_reliability(G, half, C, N, Cr, Nr, min_cells, weight=None):
    """Spearman over the tiles between the tile ratios of two random halves of the cells (D relative, Q plain)."""
    w = np.ones(C.shape, dtype=bool) if weight is None else weight
    Da, Qa, _ = tile_ratio(G, C, N, Cr, Nr, min_cells / 2, w & half[:, None])
    Db, Qb, _ = tile_ratio(G, C, N, Cr, Nr, min_cells / 2, w & ~half[:, None])
    both = ~np.isnan(Da) & ~np.isnan(Db)
    return pu.masked_spearman(Da, Db, both), pu.masked_spearman(Qa, Qb, both), both.sum(axis=0)


def neighbourhood_part(s, C, N, Cr, Nr, cells, halves_T, null, label, names, prim, rng, rng_pairs, n_splits, out):
    """Part D: the relative ratio pooled over the cell and its k nearest tumor cells (Dn), for every size k of
    pathway_utils.NEIGHBOUR_SIZES. halves_T: (T1, D1, T2, D2), the two halves of the transcripts of part B. The
    split-half reliability is the mean of n_splits random splits."""
    P = C.shape[1]
    T, depth = C + N, cells["depth"].values
    T1, D1, T2, D2 = halves_T
    c0, n0 = null
    rows, lean_rows, size_rows, fig = [], [], [], {}
    for k in pu.NEIGHBOUR_SIZES:
        W, radius = pu.neighbour_matrix(cells, k)
        pool = lambda X: pu.pool_neighbours(W, X)
        PC, PN, PR, PM = pool(C), pool(N), pool(Cr), pool(Nr)
        Dn, _ = pu.pooled_relative_ratio(PC, PN, PR, PM)
        ok = ~np.isnan(Dn)
        act = pu.activity(pool(T), pool(depth))["excess"]
        rel_act = np.array([pu.spearman(a[:, j], b[:, j]) for a, b in [(pu.activity(pool(T1), np.maximum(pool(D1), 1))["excess"],
                                                                         pu.activity(pool(T2), np.maximum(pool(D2), 1))["excess"])]
                            for j in range(P)])
        # the lean: Dn against the pooled share of the rest and the covariates of the cell
        D0, _ = pu.pooled_relative_ratio(pool(c0), pool(n0), PR, PM)
        cov = {"rest_share": PR / np.maximum(PR + PM, 1), "nucleus_area_share": pool(cells["nucleus_area_share"].values) / (k + 1),
               "log_depth": cells["log_depth"].values, "T": PC + PN}
        for cv, y in cov.items():
            for cond, D_ in (("data", Dn), ("null", D0)):
                rho = pu.masked_spearman(D_, y, ~np.isnan(D_))
                lean_rows += [{"sample": s, "program": names[j], "tier": label["tier"][j], "k": k, "with": cv, "condition": cond,
                               "rho": rho[j]} for j in range(P)]
        # split-half reliability: the transcripts of every cell are split, both halves are pooled
        def halves(C_, N_):
            C1, N1 = rng.binomial(C_, 0.5), rng.binomial(N_, 0.5)
            R1, M1 = rng.binomial(Cr, 0.5), rng.binomial(Nr, 0.5)
            a = pu.pooled_relative_ratio(pool(C1), pool(N1), pool(R1), pool(M1))
            b = pu.pooled_relative_ratio(pool(C_ - C1), pool(N_ - N1), pool(Cr - R1), pool(Nr - M1))
            return a, b
        cell_sets = {"all": np.ones(C.shape, dtype=bool), **{f"active_{int(c * 100)}": pu.active_cells(act, c) for c in CUTS},
                     ACTIVE_Z_NAME: pu.active_cells_z(act)}
        rel = {name: [] for name in cell_sets}
        for _ in range(n_splits):
            (Da, Qa), (Db, Qb) = halves(C, N)
            (Za, Ya), (Zb, Yb) = halves(c0, n0)
            both, both0 = ~np.isnan(Da) & ~np.isnan(Db), ~np.isnan(Za) & ~np.isnan(Zb)
            for name, A in cell_sets.items():
                rel[name].append([pu.masked_spearman(Da, Db, both & A), pu.masked_spearman(Za, Zb, both0 & A),
                                  pu.masked_spearman(Qa, Qb, both & A), pu.masked_spearman(Ya, Yb, both0 & A)])
        for name, A in cell_sets.items():
            rd, r0, rq, rq0 = np.nanmean(np.array(rel[name]), axis=0)
            rows += [{"sample": s, "program": names[j], "tier": label["tier"][j], "k": k, "cells": name,
                      "n_cells": int((ok & A)[:, j].sum()), "share_of_cells": A[:, j].mean(), "share_defined": ok[:, j].mean(),
                      "transcripts_median": float(np.median((PC + PN)[:, j])), "reliability_activity": rel_act[j],
                      "reliability_Dn": rd[j], "reliability_Dn_null": r0[j], "reliability_Qn": rq[j],
                      "reliability_Qn_null": rq0[j]} for j in range(P)]
        size_rows.append({"sample": s, "k": k, "radius_median_um": float(np.median(radius))})
        fig[k] = {"Dn": Dn.astype(np.float32), "A": pu.active_cells(act)}
        if k == K_MAIN:      # correlation of Dn between the primary programs (subsample of the cells)
            pick = np.sort(rng_pairs.choice(len(cells), PAIR_CELLS, replace=False)) if len(cells) > PAIR_CELLS else np.arange(len(cells))
            R = pu.pair_correlation(Dn[pick], ok[pick], prim)
            R0 = pu.pair_correlation(D0[pick], ~np.isnan(D0[pick]), prim)
            iu = np.triu_indices(len(prim), 1)
            pn = np.array(names)[prim]
            pd.DataFrame({"program_a": pn[iu[0]], "program_b": pn[iu[1]], "rho_data": R[iu], "rho_null": R0[iu]}
                         ).to_csv(out + s + "/program_correlation_neighbourhood.csv", index=False)
    return pd.DataFrame(rows), pd.DataFrame(lean_rows), pd.DataFrame(size_rows), fig


def analyse(sample, i_sample, table, quick, out):
    rng = {k: np.random.default_rng([pu.SEED, i_sample, v]) for k, v in STREAMS.items()}   # one stream per purpose
    s = pu.short(sample)
    C, N, cells, names = pu.load_program_counts(sample, quick)
    assert names == list(table["program"])
    n_cells, P = C.shape
    Cr, Nr = pu.rest_counts(C, N, cells)
    T = C + N
    depth = cells["depth"].values
    label = table[["program", "tier", "category"]].reset_index(drop=True)
    os.makedirs(out + s, exist_ok=True)
    S, sets = all_scores(C, N, Cr, Nr), set_masks(C, N, Cr, Nr)
    p_null = Cr / np.maximum(Cr + Nr, 1)
    nulls = [pu.null_draw(C, N, p_null, rng["null"]) for _ in range(1 if quick else N_NULL)]

    def rows_from(d, cond, keys, **fixed):
        r = []
        for key, val in d.items():
            if key[0] == "n":
                continue
            r += [{"sample": s, "program": names[j], "tier": label["tier"][j], **dict(zip(keys, key)), **fixed,
                   "condition": cond, "rho": val[j]} for j in range(P)]
        return r

    def mean_dicts(ds):
        return {k: np.nanmean([d[k] for d in ds], axis=0) for k in ds[0]}

    # A: lean and reliability, all cells
    lean = rows_from(lean_table(C, N, Cr, Nr, cells), "data", ("score", "cell_set", "with"))
    lean += rows_from(mean_dicts([lean_table(c0, n0, Cr, Nr, cells) for c0, n0 in nulls]), "null", ("score", "cell_set", "with"))
    rel_d = split_reliability(C, N, Cr, Nr, rng["split"])
    rel_0 = mean_dicts([split_reliability(c0, n0, Cr, Nr, rng["split"]) for c0, n0 in nulls])
    rel = rows_from(rel_d, "data", ("score", "cell_set"), cells="all") + rows_from(rel_0, "null", ("score", "cell_set"), cells="all")

    # B: activity
    act = pu.activity(T, depth)
    # two halves of the transcripts of the cell: the program's half, and with a half of the rest the depth of the half
    T1 = rng["activity"].binomial(T, 0.5)
    D1 = T1 + rng["activity"].binomial(depth[:, None] - T, 0.5)
    T2, D2 = T - T1, depth[:, None] - D1
    W = pu.neighbour_matrix(cells, K_MAIN, include_self=False)[0]
    # neighbourhood: the cell and its K_MAIN nearest tumor cells pooled, then the excess
    pool = lambda x: x + np.asarray(W @ x.astype(np.float64))
    act["neighbourhood"] = pu.activity(pool(T), pool(depth))["excess"]
    A = {k: pu.active_cells(v) for k, v in act.items()}
    act_rows, cut_rows = [], []
    for kind in ACTIVITIES:
        if kind == "neighbourhood":
            a1 = pu.activity(pool(T1), np.maximum(pool(D1), 1))["excess"]
            a2 = pu.activity(pool(T2), np.maximum(pool(D2), 1))["excess"]
        else:
            a1 = pu.activity(T1, np.maximum(D1, 1))[kind]
            a2 = pu.activity(T2, np.maximum(D2, 1))[kind]
        rel_a = np.array([pu.spearman(a1[:, j], a2[:, j]) for j in range(P)])
        rho_depth = np.array([pu.spearman(act[kind][:, j], cells["log_depth"].values) for j in range(P)])
        for cut in CUTS:
            Ac = pu.active_cells(act[kind], cut)
            nbr = (W @ Ac.astype(np.float32)) / K_MAIN
            share = Ac.mean(axis=0)
            enrich = np.array([nbr[Ac[:, j], j].mean() / share[j] if Ac[:, j].any() else np.nan for j in range(P)])
            two = (Ac & sets["two_sided"]).sum(axis=0)
            rd = split_reliability(C, N, Cr, Nr, rng["active"], extra=Ac)
            r0 = split_reliability(*nulls[0], Cr, Nr, rng["active"], extra=Ac)
            for j in range(P):
                row = {"sample": s, "program": names[j], "tier": label["tier"][j], "activity": kind, "cutoff": cut,
                       "share_active": share[j], "n_active": int(Ac[:, j].sum()), "n_active_two_sided": int(two[j]),
                       "two_sided_of_active": two[j] / max(Ac[:, j].sum(), 1),
                       "depth_ratio_active": np.median(depth[Ac[:, j]]) / np.median(depth) if Ac[:, j].any() else np.nan,
                       "neighbour_enrichment": enrich[j],
                       "reliability_d_two_sided": rd[("d", "two_sided")][j], "reliability_d_two_sided_null": r0[("d", "two_sided")][j],
                       "reliability_d_non_empty": rd[("d", "non_empty")][j], "reliability_q_two_sided": rd[("q", "two_sided")][j]}
                cut_rows.append(row)
                if cut == pu.ACTIVE_TOP:
                    act_rows.append({**row, "reliability_activity": rel_a[j], "rho_activity_log_depth": rho_depth[j]})
            if cut == pu.ACTIVE_TOP:
                rel += rows_from(rd, "data", ("score", "cell_set"), cells="active_" + kind)
                rel += rows_from(r0, "null", ("score", "cell_set"), cells="active_" + kind)
    Aex = A["excess"]
    prim = np.where(label["tier"].values == "primary")[0]
    X = Aex[:, prim].astype(np.float32)
    inter = X.T @ X
    size = X.sum(axis=0)
    J = inter / (size[:, None] + size[None, :] - inter)
    pn = [names[i] for i in prim]
    pd.DataFrame(J, index=pn, columns=pn).round(4).to_csv(out + s + "/active_overlap.csv")
    n_active_per_cell = Aex[:, prim].sum(axis=1)

    # A: correlation of d between the primary programs (subsample of the cells)
    pick = np.sort(rng["pairs"].choice(n_cells, PAIR_CELLS, replace=False)) if n_cells > PAIR_CELLS else np.arange(n_cells)
    R = pu.pair_correlation(S["d"][pick], sets["two_sided"][pick], prim)
    c0, n0 = nulls[0]
    R0 = pu.pair_correlation(pu.relative_ratio(c0, n0, Cr, Nr)[pick], set_masks(c0, n0, Cr, Nr)["two_sided"][pick], prim)
    iu = np.triu_indices(len(prim), 1)
    pd.DataFrame({"program_a": np.array(pn)[iu[0]], "program_b": np.array(pn)[iu[1]], "rho_data": R[iu], "rho_null": R0[iu]}
                 ).to_csv(out + s + "/program_correlation_relative.csv", index=False)

    # C: tiles
    code, n_tiles = pu.tile_codes(cells)
    G = sparse.csr_matrix((np.ones(n_cells), (code, np.arange(n_cells))), shape=(n_tiles, n_cells))
    per_tile = np.asarray(G.sum(axis=1)).ravel()
    used = per_tile >= pu.MIN_TILE_CELLS
    halves = [rng["tiles"].random(n_cells) < 0.5 for _ in range(2 if quick else N_TILE_SPLITS)]
    tile_rows = []
    for name, w in (("all", None), ("active_excess", Aex)):
        mc = pu.MIN_TILE_CELLS if w is None else pu.MIN_TILE_CELLS / 2
        d_rel, q_rel, nt = (np.nanmean(x, axis=0) for x in zip(*[tile_reliability(G, h, C, N, Cr, Nr, mc, w) for h in halves]))
        d0, q0, _ = (np.nanmean(x, axis=0) for x in zip(*[tile_reliability(G, h, c0, n0, Cr, Nr, mc, w) for h in halves]))
        for j in range(P):
            tile_rows.append({"sample": s, "program": names[j], "tier": label["tier"][j], "cells": name, "n_tiles": int(nt[j]),
                              "reliability_D": d_rel[j], "reliability_D_null": d0[j], "reliability_Q": q_rel[j], "reliability_Q_null": q0[j]})
    Dtile, _, _ = tile_ratio(G, C, N, Cr, Nr, pu.MIN_TILE_CELLS)
    tile_xy = np.column_stack([np.asarray(G @ cells["global_x"].values).ravel(), np.asarray(G @ cells["global_y"].values).ravel()]) / np.maximum(per_tile, 1)[:, None]

    # D: neighbourhood ratio, for every neighbourhood size
    neigh, neigh_lean, neigh_size, neigh_fig = neighbourhood_part(s, C, N, Cr, Nr, cells, (T1, D1, T2, D2), nulls[0], label, names,
                                                                  prim, rng["neighbourhood"], rng["neighbourhood_pairs"],
                                                                  2 if quick else N_NEIGH_SPLITS, out)

    info = {"sample": s, "n_cells": n_cells, "n_tiles": n_tiles, "n_tiles_used": int(used.sum()),
            "cells_in_used_tiles": float(per_tile[used].sum() / n_cells), "median_cells_per_used_tile": float(np.median(per_tile[used])),
            "rest_undefined": float(1 - ((Cr > 0) & (Nr > 0)).mean()),
            "median_programs_active_per_cell": float(np.median(n_active_per_cell)),
            "cells_active_for_none": float((n_active_per_cell == 0).mean())}
    return {"lean": pd.DataFrame(lean), "rel": pd.DataFrame(rel), "activity": pd.DataFrame(act_rows), "cuts": pd.DataFrame(cut_rows),
            "tiles": pd.DataFrame(tile_rows), "neigh": neigh, "neigh_lean": neigh_lean, "neigh_size": neigh_size, "info": info,
            "fig": {"neigh": neigh_fig, "cells": cells, "Aex": Aex, "Anb": A["neighbourhood"], "R": R, "R0": R0, "J": J, "prim": prim, "Dtile": Dtile, "tile_xy": tile_xy, "used": used}}


# ---------------------------------------------------------------------------------------------------------------
def box_groups(ax, groups, colors, labels, width=0.75):
    """groups: list of lists of arrays; one cluster per outer element, one coloured box per inner element."""
    pos, data, cols = [], [], []
    k = len(groups[0])
    for a, g in enumerate(groups):
        for b, d in enumerate(g):
            pos.append(a * (k + 1) + b)
            data.append(np.asarray(d)[~np.isnan(np.asarray(d, dtype=float))])
            cols.append(colors[b])
    bp = ax.boxplot(data, positions=pos, widths=width, patch_artist=True, flierprops={"ms": 2})
    for bx, c in zip(bp["boxes"], cols):
        bx.set_facecolor(c)
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xticks([a * (k + 1) + (k - 1) / 2 for a in range(len(groups))])
    ax.set_xticklabels(labels, fontsize=7)
    ax.spines[["top", "right"]].set_visible(False)


def figures(out, table, shorts, T, figs):
    lean, rel, act, tiles = T["lean"], T["rel"], T["activity"], T["tiles"]
    prim = lambda d: d[d["tier"] == "primary"]

    # is the lean removed
    fig, axes = plt.subplots(2, len(shorts), figsize=(5.4 * len(shorts), 8), sharey=True)
    for i, cond in enumerate(("data", "null")):
        for k, s in enumerate(shorts):
            x = prim(lean[(lean["sample"] == s) & (lean["condition"] == cond) & (lean["cell_set"] == "two_sided")])
            groups = [[x[(x["with"] == cv) & (x["score"] == sc)]["rho"].values for sc in SCORES] for cv in COVARS]
            box_groups(axes[i, k], groups, [SCORE_COLORS[sc] for sc in SCORES], [COVAR_LABEL[c] for c in COVARS])
            axes[i, k].set_title(f"{s}, " + ("data" if cond == "data" else "null: program has the ratio of the rest of its cell"), fontsize=9)
        axes[i, 0].set_ylabel("Spearman with the covariate of the cell")
    axes[0, -1].legend(handles=[Patch(color=SCORE_COLORS[sc], label=SCORE_LABEL[sc]) for sc in SCORES], fontsize=7, frameon=False)
    fig.suptitle("Is the cell-wide lean removed? Two-sided cells, 46 primary programs per box", fontsize=10, y=1.0)
    fig.tight_layout()
    pu.save_figure(fig, out + "lean_removed.png")

    # reliability: cells (all, active) and tiles
    fig, axes = plt.subplots(1, len(shorts), figsize=(7.4 * len(shorts), 4.8), sharey=True)
    lab = ["q, cells", "d, cells", "d, active\ncells", "Dn, neigh-\nbourhood\n(all cells)", "Dn, neigh-\nbourhood\n(active cells)",
           "D, tiles\n(all cells)", "D, tiles\n(active cells)"]
    for ax, s in zip(axes, shorts):
        r = prim(rel[(rel["sample"] == s) & (rel["cell_set"] == "two_sided")])
        t = prim(tiles[tiles["sample"] == s])
        nb_ = prim(T["neigh"][(T["neigh"]["sample"] == s) & (T["neigh"]["k"] == K_MAIN)])
        get = lambda sc, cells, cond: r[(r["score"] == sc) & (r["cells"] == cells) & (r["condition"] == cond)]["rho"].values
        groups = [[get("q", "all", "data"), get("q", "all", "null")], [get("d", "all", "data"), get("d", "all", "null")],
                  [get("d", "active_excess", "data"), get("d", "active_excess", "null")],
                  [nb_[nb_["cells"] == "all"]["reliability_Dn"].values, nb_[nb_["cells"] == "all"]["reliability_Dn_null"].values],
                  [nb_[nb_["cells"] == ACTIVE_NAME]["reliability_Dn"].values, nb_[nb_["cells"] == ACTIVE_NAME]["reliability_Dn_null"].values],
                  [t[t["cells"] == "all"]["reliability_D"].values, t[t["cells"] == "all"]["reliability_D_null"].values],
                  [t[t["cells"] == "active_excess"]["reliability_D"].values, t[t["cells"] == "active_excess"]["reliability_D_null"].values]]
        box_groups(ax, groups, ["#DD8452", "#BBBBBB"], lab)
        ax.set_title(s, fontsize=10)
    axes[0].set_ylabel("Spearman between two halves")
    axes[-1].legend(handles=[Patch(color="#DD8452", label="data"), Patch(color="#BBBBBB", label="null: ratio of the rest of the cell")],
                    fontsize=7, frameon=False, loc="upper left")
    fig.suptitle(f"Split-half reliability: single cells and neighbourhoods of {K_MAIN} cells (halves of the transcripts), "
                 "200 um tiles (halves of the cells); 46 primary programs per box", fontsize=10, y=1.02)
    pu.save_figure(fig, out + "reliability.png")

    # depth of the active cells and hot-spot enrichment
    for col, fname, ylabel, title, ref in (
            ("depth_ratio_active", "active_depth.png", "median depth of the active cells / all cells",
             "Depth of the active cells (top quarter of the activity)", 1.0),
            ("neighbour_enrichment", "hotspot_enrichment.png", f"share of active cells among the {K_MAIN} nearest tumor cells\nof an active cell / share expected by chance",
             "Hot spots: do active cells lie next to active cells?", 1.0)):
        fig, axes = plt.subplots(1, len(shorts), figsize=(4.4 * len(shorts), 4.2), sharey=True)
        for ax, s in zip(axes, shorts):
            x = prim(act[act["sample"] == s])
            box_groups(ax, [[x[x["activity"] == k][col].values for k in ACTIVITIES]], [ACT_COLORS[k] for k in ACTIVITIES], [""])
            ax.axhline(ref, color="k", lw=0.6, ls="--")
            ax.set_title(s, fontsize=10)
        axes[0].set_ylabel(ylabel)
        axes[-1].legend(handles=[Patch(color=ACT_COLORS[k], label=ACT_LABEL[k]) for k in ACTIVITIES],
                        fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0))
        fig.suptitle(title + "; 46 primary programs per box", fontsize=10, y=1.02)
        pu.save_figure(fig, out + fname)

    # neighbourhood size
    ng = prim(T["neigh"])
    fig, axes = plt.subplots(1, len(shorts), figsize=(5.6 * len(shorts), 4.6), sharey=True)
    for ax, s in zip(axes, shorts):
        groups = []
        for k in pu.NEIGHBOUR_SIZES:
            x = ng[(ng["sample"] == s) & (ng["k"] == k)]
            a, al = x[x["cells"] == "all"], x[x["cells"] == ACTIVE_NAME]
            groups.append([a["reliability_activity"].values, a["reliability_Dn"].values - a["reliability_Dn_null"].values,
                           al["reliability_Dn"].values - al["reliability_Dn_null"].values])
        radius = T["sizes"][T["sizes"]["sample"] == s].set_index("k")["radius_median_um"]
        box_groups(ax, groups, ["#55A868", "#BBBBBB", "#DD8452"], [f"{k} cells\n({radius[k]:.0f} um)" for k in pu.NEIGHBOUR_SIZES])
        ax.set_title(s, fontsize=10)
        ax.set_xlabel("neighbourhood: nearest tumor cells (median radius)")
    axes[0].set_ylabel("split-half reliability")
    axes[-1].legend(handles=[Patch(color="#55A868", label="activity of the neighbourhood"),
                             Patch(color="#BBBBBB", label="relative ratio Dn, all cells, above the null"),
                             Patch(color="#DD8452", label="relative ratio Dn, active cells, above the null")],
                    fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    fig.suptitle("Size of the neighbourhood; 46 primary programs per box", fontsize=10, y=1.02)
    pu.save_figure(fig, out + "neighbourhood_size.png")

    names = table["program"].values
    cat = table.set_index("program")["category"]
    for s in shorts:
        f = figs[s]
        cells = f["cells"]
        for k, nf in f["neigh"].items():      # relative ratio of the neighbourhood on the tissue, active cells only
            fig, axes = plt.subplots(2, 3, figsize=(20, 13))
            for ax, prog in zip(axes.ravel(), MAP_PROGRAMS):
                j = list(names).index(prog)
                m = nf["A"][:, j] & ~np.isnan(nf["Dn"][:, j])
                v = nf["Dn"][m, j]
                lo, mid, hi = np.percentile(v, [5, 50, 95])
                ax.scatter(cells["global_x"][~m], cells["global_y"][~m], s=0.15, color="#D5D5D5", linewidths=0, rasterized=True)
                sc = ax.scatter(cells["global_x"][m], cells["global_y"][m], s=0.35, c=v, cmap="coolwarm", linewidths=0, rasterized=True,
                                norm=TwoSlopeNorm(vcenter=mid, vmin=lo, vmax=hi))
                ax.set_aspect("equal")
                ax.invert_yaxis()
                ax.set_xticks([])
                ax.set_yticks([])
                ax.set_title(f"{prog}: {m.mean():.0%} of the cells active", fontsize=10)
                fig.colorbar(sc, ax=ax, shrink=0.6, label="relative ratio Dn")
            fig.suptitle(f"{s}: relative ratio of the neighbourhood ({k} nearest tumor cells) on the active cells of six programs; "
                         "colour centred on the median of the active cells; grey = other tumor cells", fontsize=12, y=0.93)
            pu.save_figure(fig, out + s + f"/neighbourhood_maps_k{k}.png")
        pn = names[f["prim"]]
        iu = np.triu_indices(len(pn), 1)
        # correlation of d between programs
        fig, axes = plt.subplots(1, 3, figsize=(27, 9.5))
        for ax, (A, title, cmap, lim) in zip(axes, ((f["R"], f"{s}, data: median {np.nanmedian(f['R'][iu]):+.3f}", "RdBu_r", 0.3),
                                                    (f["R0"], f"{s}, null: median {np.nanmedian(f['R0'][iu]):+.3f}", "RdBu_r", 0.3),
                                                    (f["R"] - f["R0"], f"{s}, data minus null: median {np.nanmedian((f['R'] - f['R0'])[iu]):+.3f}", "PuOr_r", 0.3))):
            A = A.copy()
            np.fill_diagonal(A, np.nan)
            im = ax.imshow(A, cmap=cmap, vmin=-lim, vmax=lim)
            ax.set_xticks(range(len(pn)))
            ax.set_yticks(range(len(pn)))
            ax.set_xticklabels(pn, rotation=90, fontsize=6)
            ax.set_yticklabels(pn, fontsize=6)
            pu.color_program_labels(ax, table)
            ax.set_title(title, fontsize=10)
            fig.colorbar(im, ax=ax, shrink=0.5, label="Spearman of d between two programs")
        fig.suptitle("Correlation of the relative ratio d between the primary programs (cells two-sided for both)", fontsize=11, y=0.93)
        pu.save_figure(fig, out + s + "/program_correlation_relative.png")

        # overlap of the active sets
        fig, ax = plt.subplots(figsize=(11, 9.5))
        A = f["J"].copy()
        np.fill_diagonal(A, np.nan)
        base = pu.ACTIVE_TOP / (2 - pu.ACTIVE_TOP)
        im = ax.imshow(A, cmap="RdBu_r", norm=TwoSlopeNorm(vcenter=base, vmin=0, vmax=max(0.5, np.nanmax(A))))
        ax.set_xticks(range(len(pn)))
        ax.set_yticks(range(len(pn)))
        ax.set_xticklabels(pn, rotation=90, fontsize=6)
        ax.set_yticklabels(pn, fontsize=6)
        pu.color_program_labels(ax, table)
        ax.set_title(f"{s}: overlap of the active cells of two programs (Jaccard; white = expected for independent sets, {base:.2f})", fontsize=10)
        fig.colorbar(im, ax=ax, shrink=0.5, label="Jaccard")
        pu.save_figure(fig, out + s + "/active_overlap.png")

        # tissue maps
        cells = f["cells"]
        for key, kind, fname, what in (("Aex", "excess", "active_maps.png", "excess activity of the cell"),
                                       ("Anb", "neighbourhood", "active_maps_neighbourhood.png", f"excess activity of the neighbourhood (cell and its {K_MAIN} nearest tumor cells)")):
            fig, axes = plt.subplots(2, 3, figsize=(20, 13))
            for ax, prog in zip(axes.ravel(), MAP_PROGRAMS):
                j = list(names).index(prog)
                m = f[key][:, j]
                ax.scatter(cells["global_x"][~m], cells["global_y"][~m], s=0.15, color="#D5D5D5", linewidths=0, rasterized=True)
                ax.scatter(cells["global_x"][m], cells["global_y"][m], s=0.35, color=pu.CATEGORY_COLORS[cat[prog]], linewidths=0, rasterized=True)
                e = act[(act["sample"] == s) & (act["program"] == prog) & (act["activity"] == kind)]["neighbour_enrichment"].iloc[0]
                ax.set_aspect("equal")
                ax.invert_yaxis()
                ax.set_xticks([])
                ax.set_yticks([])
                ax.set_title(f"{prog}: {m.mean():.0%} of the cells active, neighbours {e:.2f} x chance", fontsize=10)
            fig.suptitle(f"{s}: active cells of six programs (top quarter of the {what}; grey = other tumor cells)", fontsize=12, y=0.93)
            pu.save_figure(fig, out + s + "/" + fname)

        fig, axes = plt.subplots(2, 3, figsize=(20, 13))
        size = (pu.TILE_UM / (cells["global_x"].max() - cells["global_x"].min()) * 5.2 * 72) ** 2 * 0.8
        for ax, prog in zip(axes.ravel(), MAP_PROGRAMS):
            j = list(names).index(prog)
            v = f["Dtile"][:, j]
            ok = ~np.isnan(v)
            lo, mid, hi = np.percentile(v[ok], [2, 50, 98])
            sc = ax.scatter(f["tile_xy"][ok, 0], f["tile_xy"][ok, 1], c=v[ok], cmap="coolwarm", marker="s", s=size, linewidths=0,
                            norm=TwoSlopeNorm(vcenter=mid, vmin=lo, vmax=hi))
            ax.set_aspect("equal")
            ax.invert_yaxis()
            ax.set_xticks([])
            ax.set_yticks([])
            t = tiles[(tiles["sample"] == s) & (tiles["program"] == prog) & (tiles["cells"] == "all")].iloc[0]
            ax.set_title(f"{prog}: reliability {t['reliability_D']:.2f} (null {t['reliability_D_null']:.2f}), {int(ok.sum())} tiles", fontsize=10)
            fig.colorbar(sc, ax=ax, shrink=0.6, label="relative ratio D of the tile (centre = median)")
        fig.suptitle(f"{s}: relative ratio pooled over 200 um tiles (tiles with at least {pu.MIN_TILE_CELLS} tumor cells)", fontsize=12, y=0.93)
        pu.save_figure(fig, out + s + "/tile_maps.png")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help="pooled counts of the quick run of step 1")
    args = ap.parse_args()
    t0 = time.time()
    out = pu.step_dir(STEP, args.quick)
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)
    table = pu.load_program_table()
    shorts = [pu.short(s) for s in pu.SAMPLES]
    parts, figs, infos = {}, {}, []
    for i_sample, sample in enumerate(pu.SAMPLES):
        r = analyse(sample, i_sample, table, args.quick, out)
        figs[pu.short(sample)] = r.pop("fig")
        infos.append(r.pop("info"))
        for k, v in r.items():
            parts.setdefault(k, []).append(v)
        print(f"  {pu.short(sample)}: {time.time() - t0:.0f} s", flush=True)
    T = {k: pd.concat(v, ignore_index=True) for k, v in parts.items()}
    for k, f in {"neigh": "neighbourhood.csv", "neigh_lean": "neighbourhood_lean.csv",
                 "lean": "lean.csv", "rel": "reliability_cells.csv", "activity": "activity.csv", "cuts": "active_cutoffs.csv",
                 "tiles": "tiles.csv"}.items():
        T[k].to_csv(out + f, index=False)
    info = pd.DataFrame(infos)
    info.to_csv(out + "samples.csv", index=False)

    # review table
    rel, act, tiles = T["rel"], T["activity"], T["tiles"]
    rev = table[["program", "tier", "category", "panel_genes"]].copy()
    for s in shorts:
        def col(df, value="rho", **cond):
            x = df[df["sample"] == s]
            for k, v in cond.items():
                x = x[x[k] == v]
            return x.set_index("program").loc[rev["program"], value].values
        rev[f"rel_q_{s}"] = col(rel, score="q", cell_set="two_sided", cells="all", condition="data")
        rev[f"rel_d_{s}"] = col(rel, score="d", cell_set="two_sided", cells="all", condition="data")
        rev[f"rel_d_null_{s}"] = col(rel, score="d", cell_set="two_sided", cells="all", condition="null")
        rev[f"rel_d_active_{s}"] = col(rel, score="d", cell_set="two_sided", cells="active_excess", condition="data")
        rev[f"n_active_two_sided_{s}"] = col(act, "n_active_two_sided", activity="excess")
        rev[f"hotspot_{s}"] = col(act, "neighbour_enrichment", activity="excess")
        rev[f"rel_activity_cell_{s}"] = col(act, "reliability_activity", activity="excess")
        rev[f"rel_activity_neighbourhood_{s}"] = col(act, "reliability_activity", activity="neighbourhood")
        rev[f"rel_D_tiles_{s}"] = col(tiles, "reliability_D", cells="all")
        rev[f"rel_D_tiles_null_{s}"] = col(tiles, "reliability_D_null", cells="all")
        rev[f"rel_D_tiles_active_{s}"] = col(tiles, "reliability_D", cells="active_excess")
        for k in pu.NEIGHBOUR_SIZES:
            rev[f"rel_Dn_active_k{k}_{s}"] = col(T["neigh"], "reliability_Dn", k=k, cells=ACTIVE_NAME)
            rev[f"rel_Dn_active_null_k{k}_{s}"] = col(T["neigh"], "reliability_Dn_null", k=k, cells=ACTIVE_NAME)
        k0 = pu.MAIN_NEIGHBOURS      # the mark of step 2 is taken at the size of its main analysis
        rev[f"low_reliability_{s}"] = (rev[f"rel_Dn_active_k{k0}_{s}"] - rev[f"rel_Dn_active_null_k{k0}_{s}"]) < LOW_RELIABILITY
    rev["rel_D_tiles_min"] = rev[[f"rel_D_tiles_{s}" for s in shorts]].min(axis=1)
    rev.to_csv(out + "review.csv", index=False)

    # neighbourhood sizes: one row per sample and size, medians over the primary programs
    ng, nl = T["neigh"][T["neigh"]["tier"] == "primary"], T["neigh_lean"][T["neigh_lean"]["tier"] == "primary"]
    sizes = T["neigh_size"].copy()
    for i, r in sizes.iterrows():
        x = ng[(ng["sample"] == r["sample"]) & (ng["k"] == r["k"])]
        a, al = x[x["cells"] == "all"], x[x["cells"] == ACTIVE_NAME]
        lean = nl[(nl["sample"] == r["sample"]) & (nl["k"] == r["k"]) & (nl["with"] == "rest_share")]
        gain = al["reliability_Dn"].values - al["reliability_Dn_null"].values
        for key, val in (("transcripts_median", a["transcripts_median"].median()), ("share_defined", a["share_defined"].median()),
                         ("reliability_activity", a["reliability_activity"].median()),
                         ("reliability_Dn_all", a["reliability_Dn"].median()), ("reliability_Dn_all_null", a["reliability_Dn_null"].median()),
                         ("reliability_Dn_active", al["reliability_Dn"].median()), ("reliability_Dn_active_null", al["reliability_Dn_null"].median()),
                         ("reliability_Dn_active_max", al["reliability_Dn"].max()), ("gain_active_median", np.median(gain)),
                         ("programs_gain_ge_0.10", int((gain >= LOW_RELIABILITY).sum())),
                         ("reliability_Qn_active", al["reliability_Qn"].median()), ("reliability_Qn_active_null", al["reliability_Qn_null"].median()),
                         ("rho_rest_share", lean[lean["condition"] == "data"]["rho"].median()),
                         ("rho_rest_share_null", lean[lean["condition"] == "null"]["rho"].median())):
            sizes.loc[i, key] = val
    sizes.to_csv(out + "neighbourhood_sizes.csv", index=False)
    T["sizes"] = sizes

    figures(out, table, shorts, T, figs)

    P = lambda d: d[d["tier"] == "primary"]
    med = lambda x: f"{np.nanmedian(x):+.3f}"
    L = [f"Pathway-level NCD analysis, step 1b: relative ratio, active cells, neighbourhoods, tiles ({time.strftime('%Y-%m-%d')})" + (" QUICK RUN" if args.quick else ""),
         "Medians over the 46 primary programs unless stated. Null: the program has the ratio of the rest of its cell.", ""]
    for _, r in info.iterrows():
        L.append(f"  {r['sample']}: {int(r['n_cells']):,} cells; rest of the cell without a ratio in {r['rest_undefined']:.4%} of the cell-program pairs; "
                 f"{int(r['n_tiles_used'])} tiles with at least {pu.MIN_TILE_CELLS} cells ({r['cells_in_used_tiles']:.1%} of the cells, median "
                 f"{r['median_cells_per_used_tile']:.0f} cells per tile)")
    lean = P(T["lean"])
    L += ["", "A. Spearman with the covariates of the cell, two-sided cells (data / null):"]
    for s in shorts:
        for sc in SCORES:
            x = lean[(lean["sample"] == s) & (lean["score"] == sc) & (lean["cell_set"] == "two_sided")]
            L.append(f"  {s} {sc:<3}" + "; ".join(f"{cv} " + " / ".join(med(x[(x['with'] == cv) & (x['condition'] == c)]['rho']) for c in ("data", "null")) for cv in COVARS))
    r = P(rel)
    L += ["", "A. Split-half reliability in single cells (data / null); all cells and active cells (excess, top quarter):"]
    for s in shorts:
        for st in SETS:
            x = r[(r["sample"] == s) & (r["cell_set"] == st)]
            L.append(f"  {s} {st:<10}" + "; ".join(
                f"{sc} all " + " / ".join(med(x[(x['score'] == sc) & (x['cells'] == 'all') & (x['condition'] == c)]['rho']) for c in ("data", "null"))
                + " active " + " / ".join(med(x[(x['score'] == sc) & (x['cells'] == 'active_excess') & (x['condition'] == c)]['rho']) for c in ("data", "null"))
                for sc in SCORES))
    x = r[(r["score"] == "d") & (r["cell_set"] == "two_sided") & (r["cells"] == "all")].pivot_table(index=["sample", "program"], columns="condition", values="rho")
    x = (x["data"] - x["null"]).groupby("program").mean().sort_values(ascending=False)
    L.append("  d, data minus null, largest (mean of the samples): " + "; ".join(f"{p} {v:.3f}" for p, v in x.head(10).items()))
    L.append("  d, smallest: " + "; ".join(f"{p} {v:.3f}" for p, v in x.tail(5).items()))
    L += ["", "A. Correlation of d between primary programs (median over pairs, data / null; largest pairs above the null):"]
    for s in shorts:
        c = pd.read_csv(out + s + "/program_correlation_relative.csv")
        top = c.assign(diff=c["rho_data"] - c["rho_null"]).sort_values("diff", ascending=False).head(5)
        L.append(f"  {s}: {c['rho_data'].median():+.3f} / {c['rho_null'].median():+.3f}; " + "; ".join(f"{a} / {b} {v:+.2f}" for a, b, v in top[["program_a", "program_b", "diff"]].values))
    a = P(act)
    L += ["", "B. Active cells, top quarter (cell share / cell excess / neighbourhood excess): reliability of the activity; Spearman of the activity with log depth; "
              "depth of active cells / all; two-sided share of the active cells; neighbours active / chance"]
    for s in shorts:
        x = a[a["sample"] == s]
        g = lambda c: " / ".join(f"{x[x['activity'] == k][c].median():.2f}" for k in ACTIVITIES)
        L.append(f"  {s}: {g('reliability_activity')}; {g('rho_activity_log_depth')}; {g('depth_ratio_active')}; {g('two_sided_of_active')}; {g('neighbour_enrichment')}")
    L.append("  hot spots, largest neighbour enrichment (cell excess, mean of the samples): " + "; ".join(
        f"{p} {v:.2f}" for p, v in a[a["activity"] == "excess"].groupby("program")["neighbour_enrichment"].mean().sort_values(ascending=False).head(10).items()))
    ra = a[a["activity"] == "neighbourhood"].groupby("program")["reliability_activity"].mean().sort_values(ascending=False)
    L.append("  reliability of the neighbourhood activity, largest (mean of the samples): " + "; ".join(f"{p} {v:.2f}" for p, v in ra.head(10).items()))
    L.append("  smallest: " + "; ".join(f"{p} {v:.2f}" for p, v in ra.tail(6).items()))
    for _, r_ in info.iterrows():
        f = figs[r_["sample"]]
        iu = np.triu_indices(len(f["prim"]), 1)
        L.append(f"  {r_['sample']}: overlap of the active sets of two programs, median Jaccard {np.median(f['J'][iu]):.3f} (independent sets "
                 f"{pu.ACTIVE_TOP / (2 - pu.ACTIVE_TOP):.3f}), max {f['J'][iu].max():.2f}; a cell is active for a median of "
                 f"{r_['median_programs_active_per_cell']:.0f} of 46 programs, {r_['cells_active_for_none']:.1%} of the cells for none")
    c = P(T["cuts"])
    L += ["", "B. Cutoff of the active cells: two-sided active cells; reliability of d (data / null); neighbours / chance"]
    for s, kind in [(s, k) for k in ("excess", "neighbourhood") for s in shorts]:
        c = P(T["cuts"])
        c = c[c["activity"] == kind]
        L.append(f"  {kind:<14}{s}: " + "; ".join(
            f"top {int(cut * 100)} %: {c[(c['sample'] == s) & (c['cutoff'] == cut)]['n_active_two_sided'].median():,.0f} cells, "
            f"{c[(c['sample'] == s) & (c['cutoff'] == cut)]['reliability_d_two_sided'].median():+.3f} / "
            f"{c[(c['sample'] == s) & (c['cutoff'] == cut)]['reliability_d_two_sided_null'].median():+.3f}, "
            f"{c[(c['sample'] == s) & (c['cutoff'] == cut)]['neighbour_enrichment'].median():.2f}" for cut in CUTS))
    t = P(tiles)
    L += ["", "C. Tiles: reliability between two halves of the cells of a tile (data / null), relative ratio D and plain ratio Q; number of tiles"]
    for s in shorts:
        for name in ("all", "active_excess"):
            x = t[(t["sample"] == s) & (t["cells"] == name)]
            L.append(f"  {s} {name:<14} D {x['reliability_D'].median():+.3f} / {x['reliability_D_null'].median():+.3f} "
                     f"[{x['reliability_D'].min():+.2f}, {x['reliability_D'].max():+.2f}]; Q {x['reliability_Q'].median():+.3f} / "
                     f"{x['reliability_Q_null'].median():+.3f}; {x['n_tiles'].median():.0f} tiles")
    x = t[t["cells"] == "all"].assign(g=lambda v: v["reliability_D"] - v["reliability_D_null"]).groupby("program")["g"].mean().sort_values(ascending=False)
    L.append("  D, data minus null, largest (mean of the samples): " + "; ".join(f"{p} {v:.2f}" for p, v in x.head(10).items()))
    L.append("  D, smallest: " + "; ".join(f"{p} {v:.2f}" for p, v in x.tail(5).items()))
    L += ["", f"D. Neighbourhood (the cell and its k nearest tumor cells): relative ratio Dn; active cells = top {int(pu.ACTIVE_TOP * 100)} % of the "
              "neighbourhood activity. Per size: median radius; transcripts of a program per neighbourhood; reliability of the activity; "
              "reliability of Dn on all cells and on active cells (data / null); programs 0.10 or more above the null on active cells; "
              "Spearman of Dn with the lean of the rest (data / null); plain ratio on active cells (data / null)"]
    for _, r in T["sizes"].iterrows():
        L.append(f"  {r['sample']} k={int(r['k']):<3} {r['radius_median_um']:.0f} um; {r['transcripts_median']:.0f}; {r['reliability_activity']:.2f}; "
                 f"all {r['reliability_Dn_all']:+.3f} / {r['reliability_Dn_all_null']:+.3f}, active {r['reliability_Dn_active']:+.3f} / "
                 f"{r['reliability_Dn_active_null']:+.3f} (max {r['reliability_Dn_active_max']:.2f}); {int(r['programs_gain_ge_0.10'])} of 46; "
                 f"{r['rho_rest_share']:+.3f} / {r['rho_rest_share_null']:+.3f}; {r['reliability_Qn_active']:+.3f} / {r['reliability_Qn_active_null']:+.3f}")
    ng = P(T["neigh"])
    for k in pu.NEIGHBOUR_SIZES:
        x = ng[(ng["k"] == k) & (ng["cells"] == ACTIVE_NAME)]
        g = (x["reliability_Dn"] - x["reliability_Dn_null"]).groupby(x["program"]).mean().sort_values(ascending=False)
        L.append(f"  k={k}, active cells, above the null, largest (mean of the samples): " + "; ".join(f"{p} {v:.2f}" for p, v in g.head(10).items()))
        L.append(f"  k={k}, smallest: " + "; ".join(f"{p} {v:.2f}" for p, v in g.tail(5).items()))
    x = ng[ng["k"] == K_MAIN]
    for s in shorts:
        L.append(f"  {s} k={K_MAIN}, cutoff of the active cells (data / null): " + "; ".join(
            f"{nm} {x[(x['sample'] == s) & (x['cells'] == nm)]['reliability_Dn'].median():+.3f} / "
            f"{x[(x['sample'] == s) & (x['cells'] == nm)]['reliability_Dn_null'].median():+.3f}" for nm in ["all"] + [f"active_{int(c * 100)}" for c in CUTS]))
        c = pd.read_csv(out + s + "/program_correlation_neighbourhood.csv")
        L.append(f"  {s} k={K_MAIN}, Spearman of Dn between primary programs (median over pairs, data / null): "
                 f"{c['rho_data'].median():+.3f} / {c['rho_null'].median():+.3f}")
    for k in pu.NEIGHBOUR_SIZES:      # the check of the active cells with a threshold on the activity
        z = ng[(ng["k"] == k) & (ng["cells"] == ACTIVE_Z_NAME)]
        L.append(f"  k={k}, active cells by threshold (activity >= {pu.ACTIVE_Z:g}): share of the cells, median [min, max]; reliability of Dn (data / null): " + "; ".join(
            f"{s} {v['share_of_cells'].median():.3f} [{v['share_of_cells'].min():.3f}, {v['share_of_cells'].max():.3f}], "
            f"{v['reliability_Dn'].median():+.3f} / {v['reliability_Dn_null'].median():+.3f}" for s in shorts for v in [z[z["sample"] == s]]))
    L.append("  low reliability mark (less than 0.10 above the null on active cells, k=" + str(pu.MAIN_NEIGHBOURS) + ", the size of step 2): " + ", ".join(
        f"{s} {int(rev[rev['tier'] == 'primary'][f'low_reliability_{s}'].sum())} of 46" for s in shorts))
    L.append(f"\nRun time {time.time() - t0:.0f} s")
    with open(out + "summary.txt", "w") as f:
        f.write("\n".join(L) + "\n")
    print("\n".join(L), flush=True)


if __name__ == "__main__":
    main()
