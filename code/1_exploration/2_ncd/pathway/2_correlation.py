"""Pathway-level NCD analysis, step 2: correlation of the NCD of the gene programs with the stress sources, within
each sample (plans/ncd_pathway_exploration.md, sections 5, 6, 8 and 12.5).

Input: the pooled counts of step 1, the cached stress table, the marks of step 1b (1b_relative/review.csv) and the
shared genes of step 0 (0_programs/shared_with_signatures.csv). Per sample (BC, OC, CC), on its own.

Rows of every result (51): the cell-wide ratio (cytoplasmic / nuclear transcripts over all genes), the 46 primary
programs, the 4 secondary programs. Columns (36): the 10 composites and the 26 single axes; each is flagged
environmental or expression (pathway_utils.stress_flag).

Sets of correlations (Spearman; one data point per cell unless stated):
  main        NCD of a cell = relative ratio Dn of the counts pooled over the cell and its K nearest tumor cells
              (K = pathway_utils.MAIN_NEIGHBOURS = 20), (C / N) / (C_rest / N_rest); cells = the active cells of the
              program (top quarter of the neighbourhood activity); stress = the score of the cell for the
              environmental sources and its mean over the same neighbourhood for the expression-based sources.
              The cell-wide row uses the ratio pooled over the neighbourhood, on all cells. With intervals: bootstrap
              over 200 um blocks (N_BOOT resamples of the blocks; the ranks are taken once on the cells of the pair).
  all_cells   no selection by activity
  top10, top50   other cutoffs of the active cells
  threshold   active cells = neighbourhood activity of at least pathway_utils.ACTIVE_Z
  k10, k50    neighbourhoods of 10 and 50 cells (NCD, activity and pooled stress)
  stress_other   expression-based scores of the single cell; environmental scores averaged over the neighbourhood
  nonzero     the zero-heavy axes only (pathway_utils.ZERO_HEAVY): cells with a non-zero single-cell score, and that score
  single_cell q = C / N of the cell itself (rules, cap 10) on the two-sided active cells, partial Spearman given the
              cytoplasmic share of the rest of the cell; cell-wide row: the ratio of the cell, not adjusted
  tiles       one data point per 200 um tile with at least 20 tumor cells: relative ratio of the tile against the
              mean stress of its cells
  other cell universes, to see whether the pattern of a sample is closer to that of another sample:
  inactive50  the half of the cells with the lower neighbourhood activity of the program
  interior50  the half of the cells farther from the nearest non-tumor cell (nontumor_dist)
  deep50      the half of the cells with the deeper neighbourhood (pooled transcripts of all genes)
  rich100     neighbourhoods with at least RICH_T transcripts of the program
  null_main, null_all_cells   as main and as all_cells, with C of every program redrawn as Binomial(C + N,
              cytoplasmic share of the rest of the cell): the program has the ratio of the rest, so the rows show
              what the method gives without a program-specific NCD
all_cells is drawn like the main set (intervals too): of the universes it agrees best between the samples.
Agreement of the samples (pattern only; the pairs shared by the samples are step 3): Spearman of rho between two
samples, next to the Spearman of rho between two random halves of the blocks of one sample (sets of HALF_SETS).

Run from this folder (AIVC-env) after steps 0, 1 and 1b:  python 2_correlation.py [--quick]
Output: output/1_exploration/ncd/pathway/2_correlation/ (emptied first)
  rho.csv (every set, row and column), set_agreement.csv, sample_agreement.csv, top_pairs.csv, summary.txt
  sample_agreement.png                                       between two samples and within a sample, per universe
  <sample>/heatmaps/main_*.png, all_cells_*.png              programs x composites and programs x axes
  <sample>/checks/composites.png, axes.png, agreement.png    all sets side by side; each check against the main set
  <sample>/active_cells/overview.png, <nn>_<program>.png     active cells of every program on the tissue (main set)
  <sample>/top_pairs/deciles.png, <rank>_<program>__<source>.png   the strongest environmental pairs of the main set
"""
import argparse
import itertools
import os
import shutil
import textwrap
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
from scipy.stats import rankdata

import pathway_utils as pu

STEP = "2_correlation"
K_MAIN = pu.MAIN_NEIGHBOURS
N_BOOT = 500
RICH_T = 100                            # set rich100: transcripts of the program in the neighbourhood
STREAMS = {"null": 0, "boot": 1, "halves": 2}        # random streams per sample
REF_ROW, SOURCES = pu.REF_ROW, pu.SOURCES
SETS = {"main": f"main: {K_MAIN} neighbours, active cells (top quarter)", "all_cells": "all cells",
        "top10": "active cells: top 10 %", "top50": "active cells: top 50 %",
        "threshold": f"active cells: activity of at least {pu.ACTIVE_Z:g}",
        "k10": "10 neighbours", "k50": "50 neighbours",
        "stress_other": "stress: expression of the single cell,\nenvironment averaged over the neighbourhood",
        "nonzero": "zero-heavy axes: cells with a non-zero score", "single_cell": "single cell: q adjusted for the cell-wide lean",
        "tiles": "200 um tiles", "inactive50": "universe: less active half of the cells",
        "interior50": "universe: half of the cells farther from non-tumor cells",
        "deep50": "universe: half of the cells with the deeper neighbourhood",
        "rich100": f"universe: at least {RICH_T} transcripts of the program in the neighbourhood",
        "null_main": "null of the main set: program has the ratio of the rest",
        "null_all_cells": "null on all cells: program has the ratio of the rest"}
NULLS = {"null_main": "main", "null_all_cells": "all_cells"}      # null -> the set it mirrors
CHECKS = [s for s in SETS if s != "main" and s not in NULLS]
DRAWN = {"main": "active cells of each program", "all_cells": "all cells"}      # sets with intervals and full heat maps
HALF_SETS = ["main", "top50", "all_cells", "inactive50", "interior50", "deep50", "rich100", "null_main", "null_all_cells"]
N_TOP = 6
ACTIVE_COLOR, OTHER_COLOR = "#C0392B", "#D9D9D9"
SIGNATURE_OF = {**{a: a for a in pu.STRESS_EXPR}, **{c: list(m)[0] for c, m in pu.COMPOSITES_EXPR.items()}}


def block_intervals(y, X, blocks, counts):
    """95 % interval of the Spearman of y with every column of X from resampled blocks. counts: resamples x blocks,
    how often a block is drawn. The ranks are taken once, on all rows; a resample recomputes the correlation of the
    ranks from the sums of its blocks."""
    lo, hi = np.full(X.shape[1], np.nan), np.full(X.shape[1], np.nan)
    okX = np.isfinite(X)
    full = okX.all(axis=0)
    for cols, m in [(np.where(full)[0], np.ones(len(y), dtype=bool))] + [(np.array([j]), okX[:, j]) for j in np.where(~full)[0]]:
        if len(cols) == 0 or m.sum() < 4:
            continue
        ry = rankdata(y[m])
        RX = np.column_stack([rankdata(X[m][:, j]) for j in cols])
        ry, RX = ry - ry.mean(), RX - RX.mean(axis=0)
        G = sparse.csr_matrix((np.ones(m.sum()), (blocks[m], np.arange(m.sum()))), shape=(counts.shape[1], m.sum()))
        n, sy, syy = counts @ np.asarray(G.sum(axis=1)).ravel(), counts @ (G @ ry), counts @ (G @ ry ** 2)
        SX, SXX, SXY = counts @ (G @ RX), counts @ (G @ RX ** 2), counts @ (G @ (RX * ry[:, None]))
        with np.errstate(invalid="ignore", divide="ignore"):
            n_ = n[:, None]
            r = (SXY - SX * sy[:, None] / n_) / np.sqrt((SXX - SX ** 2 / n_) * (syy - sy ** 2 / n)[:, None])
        lo[cols], hi[cols] = np.nanpercentile(r, 2.5, axis=0), np.nanpercentile(r, 97.5, axis=0)
    return lo, hi


def correlate(Y, mask, ref, St, Zc=None, boot=None):
    """One set: Spearman of the reference row (ref, on all its rows) and of every program (column of Y, on the rows
    of its mask) with the columns of St. Zc: per program the variable of a partial correlation. boot: (blocks,
    counts) for intervals. Returns rho, n, lo, hi (51 x sources)."""
    P = Y.shape[1]
    rho, n = np.full((P + 1, St.shape[1]), np.nan), np.zeros((P + 1, St.shape[1]), dtype=int)
    lo, hi = rho.copy(), rho.copy()
    if ref is not None:
        rho[0], n[0] = pu.spearman_columns(ref, St)
        if boot is not None:
            ok = np.isfinite(ref)
            lo[0], hi[0] = block_intervals(ref[ok], St[ok], boot[0][ok], boot[1])
    for j in range(P):
        m = mask[:, j] & np.isfinite(Y[:, j])
        if m.sum() < 4:
            continue
        rho[j + 1], n[j + 1] = pu.spearman_columns(Y[m, j], St[m], None if Zc is None else Zc[m, j])
        if boot is not None:
            lo[j + 1], hi[j + 1] = block_intervals(Y[m, j], St[m], boot[0][m], boot[1])
    return rho, n, lo, hi


def analyse(sample, i_sample, stress_table, table, quick, out):
    rng = {k: np.random.default_rng([pu.SEED, i_sample, 20 + v]) for k, v in STREAMS.items()}
    s = pu.short(sample)
    C, N, cells, names = pu.load_program_counts(sample, quick)
    assert names == list(table["program"])
    for sub in ("heatmaps", "checks", "active_cells", "top_pairs"):
        os.makedirs(out + s + "/" + sub)
    n_cells = len(cells)
    Cr, Nr = pu.rest_counts(C, N, cells)
    T, depth = C + N, cells["depth"].values
    cyto, nuc = cells["cyto"].values.astype(float), cells["nuc"].values.astype(float)
    S = pu.load_stress(stress_table, sample, cells)
    axes, z = S[pu.STRESS_AXES], S[[f"z_{a}" for a in pu.Z_MEMBERS]]
    blocks, n_blocks = pu.tile_codes(cells)
    counts = rng["boot"].multinomial(n_blocks, np.full(n_blocks, 1.0 / n_blocks), size=20 if quick else N_BOOT).astype(np.float64)
    c0, n0 = pu.null_draw(C, N, Cr / np.maximum(Cr + Nr, 1), rng["null"])
    half = (rng["halves"].permutation(n_blocks) < n_blocks // 2)[blocks]      # cells of a random half of the blocks
    res, halves, info, fig = {}, {}, {"sample": s, "n_cells": n_cells, "n_blocks": n_blocks}, {}

    def run(name, Y, mask, ref, St, **kw):
        res[name] = correlate(Y, mask, ref, St, **kw)
        if name in HALF_SETS:
            halves[name] = tuple(correlate(Y, mask & h[:, None], None, St)[0] for h in (half, ~half))

    for k in pu.NEIGHBOUR_SIZES:
        W, _ = pu.neighbour_matrix(cells, k)
        pool = lambda X: pu.pool_neighbours(W, X)
        PR, PM = pool(Cr), pool(Nr)
        Dn, _ = pu.pooled_relative_ratio(pool(C), pool(N), PR, PM)
        with np.errstate(invalid="ignore", divide="ignore"):
            ref = np.where(pool(nuc) > 0, pool(cyto) / pool(nuc), np.nan)
        act = pu.activity(pool(T), pool(depth))["excess"]
        A = pu.active_cells(act)
        St = pu.stress_sources(pu.pooled_stress(W, axes), z)[SOURCES].values
        if k != K_MAIN:
            run(f"k{k}", Dn, A, ref, St)
            continue
        everyone = np.ones(C.shape, dtype=bool)
        per_cell = lambda v: np.repeat(np.asarray(v)[:, None], C.shape[1], axis=1)
        top50 = pu.active_cells(act, 0.50)
        run("main", Dn, A, ref, St, boot=(blocks, counts))
        run("all_cells", Dn, everyone, ref, St, boot=(blocks, counts))
        run("top10", Dn, pu.active_cells(act, 0.10), ref, St)
        run("top50", Dn, top50, ref, St)
        run("threshold", Dn, pu.active_cells_z(act), ref, St)
        run("inactive50", Dn, ~top50, ref, St)
        run("interior50", Dn, per_cell(axes["nontumor_dist"].values >= np.nanmedian(axes["nontumor_dist"].values)), ref, St)
        run("deep50", Dn, per_cell(pool(depth) >= np.median(pool(depth))), ref, St)
        run("rich100", Dn, pool(T) >= RICH_T, ref, St)
        # the other form of the stress scores: expression of the single cell, environment averaged over the neighbourhood
        other = axes.copy()
        other[pu.STRESS_ENV] = pu.neighbour_mean(W, axes[pu.STRESS_ENV].values)
        z_nb = pd.DataFrame(pu.neighbour_mean(W, z.values), columns=z.columns)
        run("stress_other", Dn, A, ref, pu.stress_sources(other, z_nb)[SOURCES].values)
        # zero-heavy axes: cells with a non-zero single-cell score, and that score
        nz = np.full((n_cells, len(SOURCES)), np.nan)
        for a in pu.ZERO_HEAVY:
            v = axes[a].values
            nz[:, SOURCES.index(a)] = np.where(v != 0, v, np.nan)
        run("nonzero", Dn, A, ref, nz)
        # single cells: q of the cell given the cytoplasmic share of the rest; cell-wide row not adjusted
        q = pu.scores(C, N)["q"]
        two = pu.cell_sets(C, N)["two_sided"] & (Cr > 0) & (Nr > 0)
        run("single_cell", q, A & two, cyto / nuc, St, Zc=Cr / np.maximum(Cr + Nr, 1))
        # null: the program has the ratio of the rest of its cell
        D0, _ = pu.pooled_relative_ratio(pool(c0), pool(n0), PR, PM)
        run("null_main", D0, A, None, St)
        run("null_all_cells", D0, everyone, None, St)
        info.update({"n_active_median": float(np.median(A.sum(axis=0))), "rich100_share_median": float(np.median((pool(T) >= RICH_T).mean(axis=0)))})
        fig = {"cells": cells, "Dn": Dn.astype(np.float32), "A": A, "St": St.astype(np.float32)}

    # tiles: one data point per tile
    G = sparse.csr_matrix((np.ones(n_cells), (blocks, np.arange(n_cells))), shape=(n_blocks, n_cells))
    per_tile = np.asarray(G.sum(axis=1)).ravel()
    used = per_tile >= pu.MIN_TILE_CELLS
    Dt, _ = pu.pooled_relative_ratio(G @ C, G @ N, G @ Cr, G @ Nr)
    tile_mean = lambda X: np.asarray(G @ np.where(np.isfinite(X), X, 0.0)) / np.maximum(np.asarray(G @ np.isfinite(X).astype(float)), 1)
    St_t = pu.stress_sources(pd.DataFrame(tile_mean(axes.values), columns=axes.columns),
                             pd.DataFrame(tile_mean(pu.standardise(z.values)), columns=z.columns))[SOURCES].values
    with np.errstate(invalid="ignore", divide="ignore"):
        ref_t = np.where(used, (G @ cyto) / (G @ nuc), np.nan)
    run("tiles", Dt, np.repeat(used[:, None], C.shape[1], axis=1), ref_t, St_t)
    info["n_tiles_used"] = int(used.sum())
    return res, halves, info, fig


def long_table(s, res, table, low, shared):
    rows_names = [REF_ROW] + list(table["program"])
    tier = [""] + list(table["tier"])
    cat = [""] + list(table["category"])
    out = []
    for name, (rho, n, lo, hi) in res.items():
        for i, r in enumerate(rows_names):
            for c, src in enumerate(SOURCES):
                if name == "nonzero" and src not in pu.ZERO_HEAVY:
                    continue
                if name in NULLS and i == 0:
                    continue
                out.append({"sample": s, "set": name, "row": r, "tier": tier[i], "category": cat[i], "source": src,
                            "kind": "composite" if src in pu.COMPOSITES else "axis", "flag": pu.stress_flag(src),
                            "rho": rho[i, c], "n": int(n[i, c]), "ci_low": lo[i, c], "ci_high": hi[i, c],
                            "low_reliability": bool(low.get(r, False)), "shared_genes": shared.get((r, SIGNATURE_OF.get(src)), 0)})
    return pd.DataFrame(out)


# ---------------------------------------------------------------------------------------------------------------
# Figures
def heat_figures(out, s, res, table, low, vlim):
    """Full heat maps of the sets of DRAWN, and all sets side by side."""
    order = pu.figure_order(table)
    groups = {"composites": [SOURCES.index(c) for c in pu.COMPOSITES], "axes": [SOURCES.index(a) for a in pu.STRESS_AXES]}
    notes = ("* low program-specific reliability in this sample (step 1b, on the active cells); italic = secondary program (sparse check); "
             "dot = 95 % interval (spatial blocks) excludes 0;\ntop row: cell-wide ratio, all cells, values printed (colour clipped)")
    for name, cols in groups.items():
        what = "composite stress scores" if name == "composites" else "single stress axes"
        for set_, universe in DRAWN.items():
            rho, _, lo, hi = res[set_]
            fig_, ax = plt.subplots(figsize=(3.6 + 0.36 * len(cols), 11.5))
            im = pu.draw_heat(ax, rho, cols, table, order, low, vlim, sig=(lo > 0) | (hi < 0))
            fig_.colorbar(im, ax=ax, shrink=0.35, pad=0.02, label="Spearman of the NCD with the stress source")
            ax.set_title(f"{s}: NCD of the gene programs against the {what}\nneighbourhood of {K_MAIN} cells, {universe}"
                         + ("" if set_ == "main" else " (parallel to the main set)"), fontsize=10, pad=22)
            fig_.legend(handles=pu.legend_handles(), fontsize=6.5, frameon=False, loc="upper left", bbox_to_anchor=(0.02, -0.03 if name == "composites" else -0.01), ncol=2)
            fig_.text(0.02, -0.115 if name == "composites" else -0.095, notes, fontsize=6.5, va="top")
            pu.save_figure(fig_, out + s + f"/heatmaps/{set_}_{name}.png")

        panels = ["main"] + [c for c in CHECKS if not (c == "nonzero" and name == "composites")] + list(NULLS)   # no zero-heavy composite
        nc = 6
        nr = int(np.ceil(len(panels) / nc))
        fig_, axs = plt.subplots(nr, nc, figsize=((2.3 if name == "composites" else 4.4) * nc + 3, 9.5 * nr + 1), squeeze=False)
        for ax, p in zip(axs.ravel(), panels):
            im = pu.draw_heat(ax, res[p][0], cols, table, order, low, vlim, labels=ax in axs[:, 0], fs=5.5, annotate_ref=False)
            ax.set_title(textwrap.fill(SETS[p].replace("\n", " "), 30 if name == "composites" else 50), fontsize=7.5, pad=14)
        for ax in axs.ravel()[len(panels):]:
            ax.axis("off")
        fig_.subplots_adjust(top=0.94, hspace=0.3)
        fig_.colorbar(im, ax=axs, shrink=0.25, pad=0.01, label="Spearman of the NCD with the stress source")
        fig_.suptitle(f"{s}: main set, checks, other cell universes and nulls, {name}; grey = not computed; * low program-specific reliability;\n"
                      "bar and label colour: blue = environmental, orange = expression-based (may be circular)", fontsize=10, y=0.975)
        pu.save_figure(fig_, out + s + f"/checks/{name}.png")

    # rho of each check against rho of the main set (program rows)
    flag = np.array([pu.stress_flag(x) for x in SOURCES])
    fig_, axs = plt.subplots(3, 5, figsize=(19, 12))
    for ax, p in zip(axs.ravel(), CHECKS):
        a, b = res["main"][0][1:], res[p][0][1:]
        for f in ("environmental", "expression"):
            ax.scatter(a[:, flag == f], b[:, flag == f], s=3, color=pu.FLAG_COLORS[f], alpha=0.5, linewidths=0, rasterized=True)
        ok = np.isfinite(a) & np.isfinite(b)
        lim = max(0.05, np.nanmax(np.abs(np.concatenate([a[ok], b[ok]])))) * 1.05
        ax.plot([-lim, lim], [-lim, lim], color="k", lw=0.5)
        ax.axhline(0, color="k", lw=0.3)
        ax.axvline(0, color="k", lw=0.3)
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_title(f"{textwrap.fill(SETS[p].replace(chr(10), ' '), 48)}\nSpearman of the two {pu.spearman(a[ok], b[ok]):.2f} ({int(ok.sum())} pairs)", fontsize=8)
        ax.set_xlabel("rho, main set", fontsize=8)
        ax.set_ylabel("rho, check", fontsize=8)
    for ax in axs.ravel()[len(CHECKS):]:
        ax.axis("off")
    axs.ravel()[len(CHECKS)].legend(handles=pu.legend_handles(False), fontsize=8, frameon=False, loc="center")
    fig_.suptitle(f"{s}: each check and each other cell universe against the main set; one point per program and stress source", fontsize=11, y=1.0)
    fig_.tight_layout()
    pu.save_figure(fig_, out + s + "/checks/agreement.png")


def active_cell_figures(out, s, table, low, fig):
    """Active cells of every program of the main set on the tissue: one figure per program, and an overview."""
    order = pu.figure_order(table)
    x, y, A = fig["cells"]["global_x"].values, fig["cells"]["global_y"].values, fig["A"]
    aspect = (y.max() - y.min()) / (x.max() - x.min())

    def draw(ax, j, size):
        m = A[:, j]
        ax.scatter(x[~m], y[~m], s=size, color=OTHER_COLOR, linewidths=0, rasterized=True)
        ax.scatter(x[m], y[m], s=size, color=ACTIVE_COLOR, linewidths=0, rasterized=True)
        pu.tissue_axis(ax)

    label = lambda j: table["program"].values[j] + (" *" if low.get(table["program"].values[j], False) else "")
    handles = [Patch(color=ACTIVE_COLOR, label=f"active tumor cells (top {int(pu.ACTIVE_TOP * 100)} % of the neighbourhood activity)"),
               Patch(color=OTHER_COLOR, label="other tumor cells")]
    for rank, j in enumerate(order, 1):
        r = table.iloc[j]
        fig_, ax = plt.subplots(figsize=(8, 8 * aspect + 0.9))
        draw(ax, j, 0.5)
        ax.set_title(f"{s}: {label(j)}\n{r['tier']} program, {r['category']}; {int(A[:, j].sum()):,} of {len(x):,} tumor cells active"
                     + ("\n* low program-specific reliability of the NCD in this sample (step 1b)" if low.get(r["program"], False) else ""), fontsize=9)
        ax.legend(handles=handles, fontsize=7.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=2)
        pu.save_figure(fig_, out + s + f"/active_cells/{rank:02d}_{pu.slug(r['program'])}.png")

    nc = 10
    nr = int(np.ceil(len(order) / nc))
    fig_, axs = plt.subplots(nr, nc, figsize=(2.6 * nc, (2.6 * aspect + 0.45) * nr + 0.8), squeeze=False)
    for ax, j in zip(axs.ravel(), order):
        draw(ax, j, 0.1)
        ax.set_title(textwrap.fill(label(j), 26), fontsize=6.5, color=pu.CATEGORY_COLORS[table["category"].values[j]],
                     style="italic" if table["tier"].values[j] == "secondary" else "normal")
    for ax in axs.ravel()[len(order):]:
        ax.axis("off")
    fig_.legend(handles=handles + pu.category_handles(), fontsize=7.5, frameon=False, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.02))
    fig_.suptitle(f"{s}: active cells of every program (main set; order of the heat maps; italic = secondary program; * low reliability of the NCD)", fontsize=11, y=1.0)
    fig_.tight_layout()
    pu.save_figure(fig_, out + s + "/active_cells/overview.png")


def top_pair_figures(out, s, table, fig, top):
    """The strongest environmental pairs of the main set: ratio by tenth of the stress source (one figure), and per
    pair one figure with the relative ratio on the active cells next to the stress source, both on the tissue."""
    names = list(table["program"])
    cells = fig["cells"]
    t = top[top["sample"] == s].reset_index(drop=True)
    if len(t) == 0:
        return
    fig_, axs = plt.subplots(2, 3, figsize=(15, 8.5), squeeze=False)
    for ax, (_, r) in zip(axs.ravel(), t.iterrows()):
        j, c = names.index(r["row"]), SOURCES.index(r["source"])
        m = fig["A"][:, j] & np.isfinite(fig["Dn"][:, j]) & np.isfinite(fig["St"][:, c])
        x, y = fig["St"][m, c], fig["Dn"][m, j]
        g = pd.qcut(pd.Series(x).rank(method="average"), 10, labels=False, duplicates="drop")
        q = pd.DataFrame({"g": g, "y": y}).groupby("g")["y"].quantile([0.25, 0.5, 0.75]).unstack()
        ax.fill_between(q.index, q[0.25], q[0.75], color=pu.FLAG_COLORS[r["flag"]], alpha=0.25, lw=0)
        ax.plot(q.index, q[0.5], color=pu.FLAG_COLORS[r["flag"]], marker="o", ms=3)
        ax.axhline(np.median(y), color="k", lw=0.5, ls="--")
        ax.set_title(f"{r['row']} x {r['source']}\nrho {r['rho']:+.3f} [{r['ci_low']:+.3f}, {r['ci_high']:+.3f}], {int(r['n']):,} active cells", fontsize=8.5)
        ax.set_xlabel(f"{r['source']}: tenth of the active cells (low to high; {len(q)} groups)", fontsize=8)
        ax.set_ylabel("relative ratio Dn (median, quartiles)", fontsize=8)
        ax.spines[["top", "right"]].set_visible(False)
    for ax in axs.ravel()[len(t):]:
        ax.axis("off")
    fig_.suptitle(f"{s}: the strongest pairs with an environmental stress source (main set; primary programs without the mark)", fontsize=11, y=1.0)
    fig_.tight_layout()
    pu.save_figure(fig_, out + s + "/top_pairs/deciles.png")

    gx, gy = cells["global_x"].values, cells["global_y"].values
    aspect = (gy.max() - gy.min()) / (gx.max() - gx.min())
    for rank, r in t.iterrows():
        j, c = names.index(r["row"]), SOURCES.index(r["source"])
        fig_, axs = plt.subplots(1, 2, figsize=(16, 7 * aspect + 1.2))
        m = fig["A"][:, j] & np.isfinite(fig["Dn"][:, j])
        v = fig["Dn"][m, j]
        lo_, mid, hi_ = np.percentile(v, [5, 50, 95])
        axs[0].scatter(gx[~m], gy[~m], s=0.3, color=OTHER_COLOR, linewidths=0, rasterized=True)
        sc = axs[0].scatter(gx[m], gy[m], s=0.6, c=v, cmap="coolwarm", linewidths=0, rasterized=True, norm=TwoSlopeNorm(vcenter=mid, vmin=lo_, vmax=hi_))
        fig_.colorbar(sc, ax=axs[0], shrink=0.6, label="relative ratio Dn (5th to 95th percentile, centre = median)")
        axs[0].set_title(f"NCD: {r['row']}, relative ratio on its {int(m.sum()):,} active cells\n(grey = other tumor cells)", fontsize=9.5)
        x = fig["St"][:, c]
        ok = np.isfinite(x)
        a, b = np.percentile(x[ok], [2, 98])
        sc = axs[1].scatter(gx[ok], gy[ok], s=0.4, c=x[ok], cmap="viridis", vmin=a, vmax=b if b > a else None, linewidths=0, rasterized=True)
        fig_.colorbar(sc, ax=axs[1], shrink=0.6, label=f"{r['source']} (2nd to 98th percentile)")
        axs[1].set_title(f"Stress: {r['source']} ({r['flag']})\nall tumor cells", fontsize=9.5)
        for ax in axs:
            pu.tissue_axis(ax)
        fig_.suptitle(f"{s}, pair {rank + 1}: {r['row']} x {r['source']}; rho {r['rho']:+.3f} [{r['ci_low']:+.3f}, {r['ci_high']:+.3f}] over the active cells", fontsize=11, y=0.99)
        fig_.tight_layout()
        pu.save_figure(fig_, out + s + f"/top_pairs/{rank + 1}_{pu.slug(r['row'])}__{pu.slug(r['source'])}.png")


def sample_agreement(results, halves, table, lows):
    """Agreement of the pattern of rho (primary programs): between two samples, and between two random halves of
    the blocks of one sample. programs: all primary ones, or those without the mark in the sample(s) compared."""
    prim = np.concatenate([[False], table["tier"].values == "primary"])
    names = np.array([REF_ROW] + list(table["program"]))
    marked = {s: np.array([bool(lows[s].get(p, False)) for p in names]) for s in results}
    flag = np.array([pu.stress_flag(x) for x in SOURCES])
    out = []

    def add(kind, a, b, set_, Ra, Rb, keep):
        for f in ("environmental", "expression"):
            for label, rows in (("primary", prim), ("primary, not marked", prim & keep)):
                u, v = Ra[rows][:, flag == f].ravel(), Rb[rows][:, flag == f].ravel()
                ok = np.isfinite(u) & np.isfinite(v)
                out.append({"comparison": kind, "sample_a": a, "sample_b": b, "set": set_, "sources": f, "programs": label,
                            "n_programs": int(rows.sum()), "n_pairs": int(ok.sum()), "spearman": pu.spearman(u[ok], v[ok])})

    for set_ in HALF_SETS:
        for a, b in itertools.combinations(results, 2):
            add("between samples", a, b, set_, results[a][set_][0], results[b][set_][0], ~marked[a] & ~marked[b])
        for a in results:
            add("within sample (two halves of the blocks)", a, a, set_, halves[a][set_][0], halves[a][set_][1], ~marked[a])
    return pd.DataFrame(out)


def agreement_figure(out, sa):
    fig_, axs = plt.subplots(1, 2, figsize=(15, 5.6), sharey=True)
    colors = dict(zip(["BC", "OC", "CC", "BC-OC", "BC-CC", "OC-CC"], ["#4C72B0", "#DD8452", "#55A868", "#8172B3", "#937860", "#C44E52"]))
    for ax, f in zip(axs, ("environmental", "expression")):
        d = sa[(sa["sources"] == f) & (sa["programs"] == "primary")]
        for i, set_ in enumerate(HALF_SETS):
            for _, r in d[d["set"] == set_].iterrows():
                within = r["sample_a"] == r["sample_b"]
                key = r["sample_a"] if within else f"{r['sample_a']}-{r['sample_b']}"
                ax.scatter(i + (-0.18 if within else 0.18), r["spearman"], s=45, marker="o" if within else "D", facecolors="none" if within else colors[key],
                           edgecolors=colors[key], linewidths=1.3, label=("halves of " if within else "") + key)
        ax.axhline(0, color="k", lw=0.5)
        ax.set_xticks(range(len(HALF_SETS)))
        ax.set_xticklabels([textwrap.fill(SETS[x].split("\n")[0].replace("universe: ", ""), 20) for x in HALF_SETS], fontsize=7, rotation=40, ha="right")
        ax.set_title(f"{f} stress sources", fontsize=10, color=pu.FLAG_COLORS[f])
        ax.spines[["top", "right"]].set_visible(False)
    axs[0].set_ylabel("Spearman of rho over the primary programs x stress sources", fontsize=8.5)
    h, l = axs[0].get_legend_handles_labels()
    uniq = dict(zip(l, h))
    fig_.legend(uniq.values(), uniq.keys(), fontsize=8, frameon=False, loc="lower center", ncol=6, bbox_to_anchor=(0.5, -0.07),
                title="circle = two random halves of the 200 um blocks of one sample; diamond = two samples")
    fig_.suptitle("Is the pattern of correlations reproducible? Within a sample and between samples, per cell universe", fontsize=11, y=1.0)
    fig_.tight_layout()
    pu.save_figure(fig_, out + "sample_agreement.png")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help="cells of the quick run of step 1; 20 resamples")
    args = ap.parse_args()
    t0 = time.time()
    out = pu.step_dir(STEP, args.quick)
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)
    table = pu.load_program_table()
    stress_table = pu.read_stress_table(with_z=True)
    review = pd.read_csv(pu.step_dir("1b_relative", args.quick) + "review.csv").set_index("program")
    sh = pd.read_csv(pu.step_dir("0_programs") + "shared_with_signatures.csv")
    shared = {(p, g): int(n) for p, g, n in sh[["program", "signature", "shared"]].values}
    shorts = [pu.short(x) for x in pu.SAMPLES]
    results, halves, figs, infos, lows, parts = {}, {}, {}, [], {}, []
    for i_sample, sample in enumerate(pu.SAMPLES):
        s = pu.short(sample)
        results[s], halves[s], info, figs[s] = analyse(sample, i_sample, stress_table, table, args.quick, out)
        lows[s] = review[f"low_reliability_{s}"].astype(bool).to_dict()
        parts.append(long_table(s, results[s], table, lows[s], shared))
        infos.append(info)
        print(f"  {s}: {time.time() - t0:.0f} s", flush=True)
    rho = pd.concat(parts, ignore_index=True)
    rho.to_csv(out + "rho.csv", index=False)
    sa = sample_agreement(results, halves, table, lows)
    sa.to_csv(out + "sample_agreement.csv", index=False)
    info = pd.DataFrame(infos).set_index("sample")

    rho["excludes_0"] = (rho["ci_low"] > 0) | (rho["ci_high"] < 0)       # sets of DRAWN only; not written
    main_ = rho[rho["set"] == "main"]
    prog = main_[main_["row"] != REF_ROW]
    # the strongest environmental pairs per sample: primary programs without the mark, interval excludes 0
    cand = prog[(prog["tier"] == "primary") & ~prog["low_reliability"] & (prog["flag"] == "environmental") & prog["excludes_0"]]
    top = []
    for s in shorts:
        x = cand[cand["sample"] == s].assign(a=lambda v: v["rho"].abs()).sort_values("a", ascending=False)
        keep, n_row, n_src = [], {}, {}
        for i, r in x.iterrows():
            if n_row.get(r["row"], 0) < 2 and n_src.get(r["source"], 0) < 2:
                keep.append(i)
                n_row[r["row"]], n_src[r["source"]] = n_row.get(r["row"], 0) + 1, n_src.get(r["source"], 0) + 1
            if len(keep) == N_TOP:
                break
        top.append(x.loc[keep])
    top = pd.concat(top, ignore_index=True).drop(columns=["a", "excludes_0", "set"])
    top.to_csv(out + "top_pairs.csv", index=False)

    # agreement of every check with the main set, and of a null with the set it mirrors (program rows)
    agree = []
    piv = lambda name, s: rho[(rho["set"] == name) & (rho["sample"] == s) & (rho["row"] != REF_ROW)].set_index(["row", "source"])
    for s in shorts:
        for name in CHECKS + list(NULLS):
            a = piv(NULLS.get(name, "main"), s)
            b = piv(name, s)["rho"].reindex(a.index)
            for flag in ("all", "environmental", "expression"):
                m = np.isfinite(a["rho"].values) & np.isfinite(b.values) & ((a["flag"].values == flag) | (flag == "all"))
                agree.append({"sample": s, "set": name, "reference": NULLS.get(name, "main"), "sources": flag, "n_pairs": int(m.sum()),
                              "spearman_with_reference": pu.spearman(a["rho"].values[m], b.values[m]),
                              "median_abs_rho": float(np.median(np.abs(b.values[m]))) if m.any() else np.nan,
                              "median_abs_rho_reference": float(np.median(np.abs(a["rho"].values[m]))) if m.any() else np.nan,
                              "same_sign": float((np.sign(a["rho"].values[m]) == np.sign(b.values[m])).mean()) if m.any() else np.nan})
    agree = pd.DataFrame(agree)
    agree.to_csv(out + "set_agreement.csv", index=False)

    vlim = float(np.ceil(np.nanpercentile(prog["rho"].abs(), 99) / 0.05) * 0.05)
    agreement_figure(out, sa)
    for s in shorts:
        heat_figures(out, s, results[s], table, lows[s], vlim)
        active_cell_figures(out, s, table, lows[s], figs[s])
        top_pair_figures(out, s, table, figs[s], top)
        print(f"  figures {s}: {time.time() - t0:.0f} s", flush=True)

    q = lambda x, p: float(np.nanpercentile(np.abs(x), p))
    L = [f"Pathway-level NCD analysis, step 2: correlation with the stress sources ({time.strftime('%Y-%m-%d')})" + (" QUICK RUN" if args.quick else ""),
         f"Main set: relative ratio pooled over the cell and its {K_MAIN} nearest tumor cells; active cells = top {int(pu.ACTIVE_TOP * 100)} % of the neighbourhood "
         f"activity; environmental stress of the cell, expression-based stress pooled; Spearman; intervals from {20 if args.quick else N_BOOT} resamples of 200 um blocks "
         "(main and all_cells).",
         f"Colour scale of the heat maps: +-{vlim:.2f} (99th percentile of |rho| of the program rows, main set, three samples).", ""]
    for s in shorts:
        L.append(f"  {s}: {int(info.loc[s, 'n_cells']):,} cells, {int(info.loc[s, 'n_blocks'])} blocks, {info.loc[s, 'n_active_median']:,.0f} active cells per program, "
                 f"{int(info.loc[s, 'n_tiles_used'])} tiles in the tile set, rich100 holds {info.loc[s, 'rich100_share_median']:.0%} of the cells (median program)")
    L += ["", "Cell-wide ratio (all cells) against the composites:"]
    for s in shorts:
        x = main_[(main_["sample"] == s) & (main_["row"] == REF_ROW) & (main_["kind"] == "composite")]
        L.append(f"  {s}: " + "; ".join(f"{r['source']} {r['rho']:+.2f}" for _, r in x.iterrows()))
    L += ["", "Program rows, |rho|: median / 95th percentile / maximum, in the data and in the null of the same cells (program has the ratio of the rest)"]
    for null_, set_ in NULLS.items():
        for s in shorts:
            for tier in ("primary", "secondary"):
                a, b = [rho[(rho["set"] == n) & (rho["sample"] == s) & (rho["tier"] == tier)]["rho"] for n in (set_, null_)]
                L.append(f"  {set_:<10}{s} {tier:<9} data {q(a, 50):.3f} / {q(a, 95):.3f} / {q(a, 100):.3f}; null {q(b, 50):.3f} / {q(b, 95):.3f} / {q(b, 100):.3f}")
    L += ["", "All cells (parallel set), pairs of a primary program and an environmental source (1104 per sample): interval excludes 0; and |rho| of 0.05 / 0.10 / 0.15 or more"]
    for s in shorts:
        x = rho[(rho["set"] == "all_cells") & (rho["sample"] == s) & (rho["tier"] == "primary") & (rho["flag"] == "environmental")]
        L.append(f"  {s}: {int(x['excludes_0'].sum())} exclude 0; " + " / ".join(str(int((x["excludes_0"] & (x["rho"].abs() >= t)).sum())) for t in (0.05, 0.10, 0.15)))
    L += ["", "Pairs of a primary program and a stress source (46 x 36 = 1656 per sample): interval excludes 0; and |rho| of 0.05 / 0.10 / 0.15 or more; "
              "the same without the marked programs"]
    for s in shorts:
        for flag in ("environmental", "expression"):
            x = prog[(prog["sample"] == s) & (prog["tier"] == "primary") & (prog["flag"] == flag)]
            g = lambda d: " / ".join(str(int((d["excludes_0"] & (d["rho"].abs() >= t)).sum())) for t in (0.05, 0.10, 0.15))
            L.append(f"  {s} {flag:<13} {len(x)} pairs: {int(x['excludes_0'].sum())} exclude 0; {g(x)}; without marked programs ({int((~x['low_reliability']).sum())} pairs): "
                     f"{int((x['excludes_0'] & ~x['low_reliability']).sum())}; {g(x[~x['low_reliability']])}")
    for flag in ("environmental", "expression"):
        L += ["", f"Largest |rho|, {flag} sources, primary programs, interval excludes 0 (* marked program; shared genes with the signature in brackets):"]
        for s in shorts:
            x = prog[(prog["sample"] == s) & (prog["tier"] == "primary") & (prog["flag"] == flag) & prog["excludes_0"]]
            x = x.assign(a=x["rho"].abs()).sort_values("a", ascending=False).head(12)
            L.append(f"  {s}: " + "; ".join(f"{r['row']}{'*' if r['low_reliability'] else ''} x {r['source']} {r['rho']:+.3f}"
                                           + (f" [{int(r['shared_genes'])}]" if flag == "expression" else "") for _, r in x.iterrows()))
    L += ["", "Rows with the most pairs (environmental sources, interval excludes 0, |rho| of 0.10 or more), primary programs:"]
    for s in shorts:
        x = prog[(prog["sample"] == s) & (prog["tier"] == "primary") & (prog["flag"] == "environmental") & prog["excludes_0"] & (prog["rho"].abs() >= 0.10)]
        c = x.groupby("row").size().sort_values(ascending=False)
        L.append(f"  {s}: {len(c)} of 46 programs have at least one; " + "; ".join(f"{p} {v}" for p, v in c.head(10).items()))
    L += ["", "Checks and other universes against the main set, and each null against the set it mirrors (program rows, all sources / environmental only): "
              "Spearman of rho; share of pairs with the same sign; median |rho|"]
    for name in CHECKS + list(NULLS):
        for s in shorts:
            x = agree[(agree["set"] == name) & (agree["sample"] == s)].set_index("sources")
            L.append(f"  {name:<15}{s}: {x.loc['all', 'spearman_with_reference']:+.2f} / {x.loc['environmental', 'spearman_with_reference']:+.2f}; "
                     f"{x.loc['all', 'same_sign']:.2f} / {x.loc['environmental', 'same_sign']:.2f}; {x.loc['all', 'median_abs_rho']:.3f} / "
                     f"{x.loc['environmental', 'median_abs_rho']:.3f} ({int(x.loc['all', 'n_pairs'])} pairs)")
    pairs = list(itertools.combinations(shorts, 2))
    L += ["", "Agreement of the pattern of rho (46 primary programs; pattern only, the shared pairs are step 3). Spearman of rho between two samples ("
              + ", ".join(f"{a}-{b}" for a, b in pairs) + ") | between two random halves of the blocks of one sample (" + ", ".join(shorts) + ")"]
    for f in ("environmental", "expression"):
        for label in ("primary", "primary, not marked"):
            L.append(f"  {f} sources, programs: {label}")
            d = sa[(sa["sources"] == f) & (sa["programs"] == label)].set_index(["set", "sample_a", "sample_b"])
            for set_ in HALF_SETS:
                L.append(f"    {set_:<15}" + " ".join(f"{d.loc[(set_, a, b), 'spearman']:+.2f}" for a, b in pairs) + " | "
                         + " ".join(f"{d.loc[(set_, a, a), 'spearman']:+.2f}" for a in shorts)
                         + ("   programs " + " ".join(str(int(d.loc[(set_, a, b), 'n_programs'])) for a, b in pairs + [(x, x) for x in shorts]) if label != "primary" else ""))
    L.append(f"\nRun time {time.time() - t0:.0f} s")
    with open(out + "summary.txt", "w") as f:
        f.write("\n".join(L) + "\n")
    print("\n".join(L), flush=True)


if __name__ == "__main__":
    main()
