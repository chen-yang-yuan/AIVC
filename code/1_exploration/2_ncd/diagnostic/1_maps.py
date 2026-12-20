"""Diagnostic check of the NCD framework, steps 1 and 2: tissue maps of single genes and of the gene set under
five measures (plans/ncd_diagnosis.md, sections 2.3 to 2.5).

Samples OC and CC, each on its own; cells = tumor cells with at least one nuclear transcript; one point per cell.
Genes: 0_genes/gene_sets.csv (step 0). Per sample and category the gene set is all its genes (eight); the three
genes marked `drawn_singly` are also drawn one by one.

Step 1, a gene in a cell: c / n = cytoplasmic / nuclear transcripts, t = c + n, d = all cytoplasmic transcripts
of the cell (whole panel):
  1 cytoplasmic expression             log(1 + 10,000 * c / d)
  2 raw-ratio NCD                      L = log2(c / n) limited to +-log2(10); cytoplasm only +3.32, nucleus only -3.32
  3 residual, no gene baseline         (c - t * pi_0) / sqrt(t * pi_0 * (1 - pi_0)); pi_0 = cytoplasmic share of all
                                       transcripts of the cells of the sample
  4 residual, gene baseline            the same with pi_g = cytoplasmic share of the gene in the sample
  5 residual, gene and cell baseline   the same with pi_ig = expit(b_g + a_i), b_g = logit(pi_g); a_i = shift of the
                                       cell that makes its residuals sum to zero over all protein-coding genes
Step 2, the gene set in a cell, from the same quantities of its genes (e = c - t * pi, v = t * pi * (1 - pi)):
  1 cytoplasmic expression             log(1 + 10,000 * sum of c / d)
  2 raw-ratio NCD                      mean of L over the genes of the set (a gene without transcripts counts as 0)
  3 to 5, weighted by transcripts      sum of e / sqrt(sum of v)                    (`pooled` score of the module analysis)
  3 to 5, equal weight                 sum of the gene scores over the genes with a transcript in the cell /
                                       sqrt(their number)                           (`equal` score of the module analysis)
Every measure is 0 in a cell without transcripts of the item; these cells are drawn in light grey underneath
(expression map: the cells without a cytoplasmic transcript of the item).

Run from this folder:  python 1_maps.py        (local, about 2 min)
Writes output/1_exploration/ncd/diagnostic/1_maps/ (emptied first): summary.txt, limits.csv, and per sample and
category overview.png, genes/<GENE>/<measure>.png and gene_set/<measure>.png.
"""
import os
import shutil
import sys
import time

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.special import expit

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "module", "shared"))
import residual_utils as ru          # noqa: E402  (sets the matplotlib backend)
import matplotlib.colors as mcolors  # noqa: E402
import matplotlib.pyplot as plt      # noqa: E402

SAMPLES = ["Xenium_5K_OC", "Xenium_5K_CC"]
NCD = os.path.join(ru.ROOT, "output", "1_exploration", "ncd")
GENE_SETS = os.path.join(NCD, "diagnostic", "0_genes", "gene_sets.csv")
OUT = os.path.join(NCD, "diagnostic", "1_maps") + os.sep

CATEGORY_TITLE = {"interferon": "Interferon", "differentiation_stress": "Differentiation / stress"}
MEASURES = [    # single genes: key (file name), title, kind
    ("1_cytoplasmic_expression", "1.1 Cytoplasmic expression", "expression"),
    ("2_raw_ratio", "1.2 Raw-ratio NCD (L)", "ratio"),
    ("3_residual_no_baseline", "1.3 Residual, no gene baseline", "residual"),
    ("4_residual_gene_baseline", "1.4 Residual, gene baseline", "residual"),
    ("5_residual_gene_cell_baseline", "1.5 Residual, gene + cell baseline", "residual"),
]
SET_MEASURES = [    # gene set: key, title, kind, column of the overview, row of the overview (0 or 1)
    ("1_cytoplasmic_expression", "2.1 Cytoplasmic expression (counts summed)", "expression", 0, 0),
    ("2_raw_ratio", "2.2 Raw-ratio NCD (mean of L over the genes)", "ratio", 1, 0),
    ("3_residual_no_baseline_weighted", "2.3 Residual, no gene baseline (weighted by transcripts)", "residual", 2, 0),
    ("4_residual_gene_baseline_weighted", "2.4 Residual, gene baseline (weighted by transcripts)", "residual", 3, 0),
    ("5_residual_gene_cell_baseline_weighted", "2.5 Residual, gene + cell baseline (weighted by transcripts)",
     "residual", 4, 0),
    ("3_residual_no_baseline_equal", "2.3 Residual, no gene baseline (equal weight per gene)", "residual", 2, 1),
    ("4_residual_gene_baseline_equal", "2.4 Residual, gene baseline (equal weight per gene)", "residual", 3, 1),
    ("5_residual_gene_cell_baseline_equal", "2.5 Residual, gene + cell baseline (equal weight per gene)",
     "residual", 4, 1),
]
L_MAX = float(np.log2(ru.CAP))       # 3.32, the limit of L
SHIFT_LIMIT = 12.0                   # limit of the cell shift a_i (a cell with one compartment only has no finite shift)
LIMIT_QUANTILE = 0.99                # colour limit of the expression and residual maps: this quantile of the non-zero values

GREY = "#e3e3e3"                     # cells without transcripts of the item
CMAP_EXPRESSION = mcolors.LinearSegmentedColormap.from_list(
    "expression", ["#fcd9a0", "#f58b4c", "#c9365f", "#7a1a78", "#2a0a4a"])
CMAP_NCD = mcolors.LinearSegmentedColormap.from_list(      # blue = nuclear, red = cytoplasmic; colour-blind safe
    "ncd", ["#1f3f9e", "#6f9be0", "#f3ecb8", "#ee8452", "#a3142a"])


# ---------------------------------------------------------------------------------------------------------------
# Data and scores
# ---------------------------------------------------------------------------------------------------------------
def cytoplasmic_depth(sample, cells):
    """All cytoplasmic transcripts of each cell given (whole panel, the size factor of the cytoplasmic analysis)."""
    processed = os.path.join(ru.DATA, sample, "processed_data")
    ids = np.load(os.path.join(processed, "cell_ids.npy"), allow_pickle=True).astype(str)
    Xc = sparse.load_npz(os.path.join(processed, "cytoplasmic_expression_matrix.npz")).tocsr()
    d = pd.Series(np.asarray(Xc.sum(axis=1)).ravel(), index=ids).reindex(cells)
    assert not d.isna().any()
    return d.values.astype(np.float64)


def cell_shift(Xc, Xn, b):
    """Shift a_i of every cell: the root of  sum_g (c_ig - t_ig * expit(b_g + a_i)) = 0  over the genes, found by
    bisection (the sum falls monotonically in a_i). A cell whose transcripts are all in one compartment has no
    finite root and gets -SHIFT_LIMIT or +SHIFT_LIMIT. Returns a, the largest remaining |sum| among the cells
    with a finite root, and the number of cells without one."""
    T = (Xc + Xn).tocoo()
    row, t, bg = T.row, T.data.astype(np.float64), b[T.col]
    n_cells = Xc.shape[0]
    C = np.asarray(Xc.sum(axis=1)).ravel().astype(np.float64)
    lo, hi = np.full(n_cells, -SHIFT_LIMIT), np.full(n_cells, SHIFT_LIMIT)
    for _ in range(40):
        mid = (lo + hi) / 2
        f = C - np.bincount(row, weights=t * expit(bg + mid[row]), minlength=n_cells)
        up = f > 0                       # expected cytoplasmic count too small: the shift is larger
        lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
    a = (lo + hi) / 2
    f = C - np.bincount(row, weights=t * expit(bg + a[row]), minlength=n_cells)
    Tn = np.asarray(Xn.sum(axis=1)).ravel()
    finite = (C > 0) & (Tn > 0)
    return a, float(np.abs(f[finite]).max()), int((~finite).sum())


def residual_parts(c, t, pi):
    """Residual e = c - t * pi and variance v = t * pi * (1 - pi) (arrays of any equal shape)."""
    return c - t * pi, t * pi * (1 - pi)


def ratio_score(e, v):
    """e / sqrt(v); 0 where the variance is 0 (no transcript, or pi at 0 or 1)."""
    ok = v > 1e-12
    return np.where(ok, e / np.sqrt(np.where(ok, v, 1.0)), 0.0)


def baselines(pi0, pi_g, b_g, a):
    """The three baseline shares (no gene baseline, gene baseline, gene and cell baseline) for the genes given
    (pi_g, b_g: arrays over the genes; a: array over the cells), each broadcastable to cells x genes."""
    return [np.full((1, len(pi_g)), pi0), pi_g[None, :], expit(b_g[None, :] + a[:, None])]


def gene_measures(c, n, d, shares):
    """The five measures of one gene (arrays over the cells), in the order of MEASURES. shares: the three baseline
    shares for this gene, each an array over the cells or a number."""
    t = c + n
    expression = np.log1p(1e4 * c / np.where(d > 0, d, 1.0))
    L, _ = ru.plain_ratio(c, n)
    return [expression, L] + [ratio_score(*residual_parts(c, t, pi)) for pi in shares]


def set_measures(C, N, d, shares):
    """The eight measures of a gene set (arrays over the cells), in the order of SET_MEASURES. C, N: cells x genes
    (dense) cytoplasmic and nuclear counts of the genes of the set; shares: baselines(...)."""
    T = C + N
    expression = np.log1p(1e4 * C.sum(axis=1) / np.where(d > 0, d, 1.0))
    L, _ = ru.plain_ratio(C, N)
    weighted, equal = [], []
    for pi in shares:
        e, v = residual_parts(C, T, pi)
        weighted.append(ratio_score(e.sum(axis=1), v.sum(axis=1)))
        z = ratio_score(e, v)
        m = (v > 1e-12).sum(axis=1)
        equal.append(np.where(m > 0, z.sum(axis=1) / np.sqrt(np.maximum(m, 1)), 0.0))
    return [expression, L.mean(axis=1)] + weighted + equal


# ---------------------------------------------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------------------------------------------
def quantile_limit(values, detected):
    """LIMIT_QUANTILE of the absolute values of the arrays given, on the detected cells."""
    pooled = np.concatenate([np.abs(v[detected]) for v in values])
    pooled = pooled[pooled > 0]
    return float(np.quantile(pooled, LIMIT_QUANTILE)) if len(pooled) else 1.0


def gene_limits(values, detected):
    """Colour limits of the five maps of one gene: expression 0 to the LIMIT_QUANTILE of its non-zero values; L
    +-L_MAX; the three residual scores share one symmetric limit."""
    lim_r = quantile_limit(values[2:], detected)
    return [(0.0, quantile_limit(values[:1], detected)), (-L_MAX, L_MAX)] + [(-lim_r, lim_r)] * 3


def set_limits(values, detected):
    """Colour limits of the eight maps of a gene set: expression as for a gene; the mean of L its own symmetric
    limit (a mean over the genes is smaller than L of one gene); the six residual scores share one limit."""
    lim_l = quantile_limit(values[1:2], detected)
    lim_r = quantile_limit(values[2:], detected)
    return [(0.0, quantile_limit(values[:1], detected)), (-lim_l, lim_l)] + [(-lim_r, lim_r)] * 6


def draw_map(ax, xy, value, detected, kind, limits, size):
    """One tissue map: cells without transcripts in grey first, the detected cells on top, largest |value| last.
    For the expression map the grey cells are those without a cytoplasmic transcript of the item."""
    if kind == "expression":
        detected = value > 0
    ax.scatter(xy[~detected, 0], xy[~detected, 1], s=size[0], c=GREY, linewidths=0, rasterized=True)
    idx = np.flatnonzero(detected)
    idx = idx[np.argsort(np.abs(value[idx]), kind="stable")]
    cmap = CMAP_EXPRESSION if kind == "expression" else CMAP_NCD
    sc = ax.scatter(xy[idx, 0], xy[idx, 1], s=size[1], c=value[idx], cmap=cmap, vmin=limits[0], vmax=limits[1],
                    linewidths=0, rasterized=True)
    ax.set_aspect("equal")
    ax.axis("off")
    return sc


def colourbar_label(kind):
    return {"expression": "log(1 + counts per 10,000)",
            "ratio": "log2 ratio (blue: nuclear, red: cytoplasmic)",
            "residual": "residual score (blue: nuclear, red: cytoplasmic)"}[kind]


def figure_size(xy, width):
    span = xy.max(axis=0) - xy.min(axis=0)
    return width, width * span[1] / span[0]


def save_single(path, xy, value, detected, kind, limits, title, subtitle):
    w, h = figure_size(xy, 9.0)
    fig, ax = plt.subplots(figsize=(w + 1.2, h + 0.8))
    sc = draw_map(ax, xy, value, detected, kind, limits, size=(0.6, 3.0))
    ax.set_title(f"{title}\n{subtitle}", fontsize=13)
    cb = fig.colorbar(sc, ax=ax, fraction=0.035, pad=0.02)
    cb.set_label(colourbar_label(kind), fontsize=11)
    ru.save_figure(fig, path)


def save_overview(path, xy, items, gene_set, heading):
    """Rows = the genes drawn singly, then two rows of the gene set (weighted by transcripts; equal weight per
    gene), columns = the five measures. items: list of (gene, values, detected, limits, note); gene_set: (names,
    values, detected, limits, note) with the values in the order of SET_MEASURES."""
    w, h = figure_size(xy, 4.6)
    n_rows = len(items) + 2
    fig, axes = plt.subplots(n_rows, len(MEASURES), figsize=(len(MEASURES) * (w + 0.7), n_rows * (h + 0.75)),
                             squeeze=False)
    size = (0.15, 1.0)

    def row_label(ax, text):
        ax.text(-0.02, 0.5, text, transform=ax.transAxes, rotation=90, ha="right", va="center", fontsize=13)

    for i, (gene, values, detected, limits, note) in enumerate(items):
        for j, (_, title, kind) in enumerate(MEASURES):
            sc = draw_map(axes[i, j], xy, values[j], detected, kind, limits[j], size)
            axes[i, j].set_title(title if i == 0 else "", fontsize=13)
            fig.colorbar(sc, ax=axes[i, j], fraction=0.035, pad=0.02)
        row_label(axes[i, 0], f"{gene}\n{note}")
    names, values, detected, limits, note = gene_set
    first = len(items)
    for ax in axes[first + 1, :2]:
        ax.axis("off")
    for (_, title, kind, col, row), v, lim in zip(SET_MEASURES, values, limits):
        ax = axes[first + row, col]
        sc = draw_map(ax, xy, v, detected, kind, lim, size)
        short = title.replace(" (weighted by transcripts)", "").replace(" (equal weight per gene)", "")
        ax.set_title(short, fontsize=12)
        fig.colorbar(sc, ax=ax, fraction=0.035, pad=0.02)
    row_label(axes[first, 0], f"Gene set ({len(names)} genes)\n{note}")
    row_label(axes[first, 2], "weighted by transcripts")
    row_label(axes[first + 1, 2], "equal weight per gene")
    fig.suptitle(heading, fontsize=16, y=1.0)
    fig.tight_layout()
    ru.save_figure(fig, path)


# ---------------------------------------------------------------------------------------------------------------
def summary_row(sample, category, item, measure, value, detected, limits, pi_g=np.nan):
    vd = value[detected]
    return {"sample": sample, "category": category, "item": item, "measure": measure,
            "cells_detected": int(detected.sum()), "detection_rate": float(detected.mean()), "pi_g": pi_g,
            "limit_low": limits[0], "limit_high": limits[1], "mean_detected": float(vd.mean()),
            "sd_detected": float(vd.std()), "share_positive_detected": float((vd > 0).mean())}


def main():
    t0 = time.time()
    sets = pd.read_csv(GENE_SETS).sort_values(["sample", "category", "rank_in_sample"])
    if os.path.isdir(OUT):
        shutil.rmtree(OUT)
    os.makedirs(OUT)
    lines = ["Diagnostic check, steps 1 and 2: tissue maps of single genes and of the gene set under five measures "
             "(plans/ncd_diagnosis.md, 2.3 to 2.5)",
             "Grey: cells without transcripts of the item (expression map: without a cytoplasmic transcript). "
             "Blue: nuclear, red: cytoplasmic.",
             f"Colour limits: expression 0 to the {LIMIT_QUANTILE} quantile of the non-zero values; L of a gene "
             f"+-{L_MAX:.2f}; the mean of L of a gene set +- the {LIMIT_QUANTILE} quantile of its absolute values; the "
             f"residual scores of an item (3 for a gene, 6 for a gene set) share the {LIMIT_QUANTILE} quantile of "
             f"their absolute values."]
    rows = []
    for sample in SAMPLES:
        s = ru.short(sample)
        Xc, Xn, cells, genes = ru.load_counts(sample)
        pos = {g: i for i, g in enumerate(genes)}
        xy = ru.cell_table(sample, cells)[["global_x", "global_y"]].values
        d = cytoplasmic_depth(sample, cells)
        base = ru.gene_baseline(Xc, Xn)
        pi0 = float(base["c"].sum() / base["t"].sum())
        b = np.nan_to_num(base["b"].values, nan=0.0)
        a, worst, n_inf = cell_shift(Xc, Xn, b)
        lines += ["", f"== {s}: {len(cells)} cells ==",
                  f"pi_0 (cytoplasmic share of all transcripts) = {pi0:.4f}",
                  f"cell shift a_i: median {np.median(a):+.3f}, 5 % to 95 % {np.quantile(a, 0.05):+.3f} to "
                  f"{np.quantile(a, 0.95):+.3f}; cells without a finite shift (one compartment only): {n_inf}; "
                  f"largest remaining sum of residuals of a cell: {worst:.1e}"]
        for cat in CATEGORY_TITLE:
            pick = sets[(sets["sample"] == s) & (sets["category"] == cat)]
            names = list(pick["gene"])
            cols = [pos[g] for g in names]
            C = np.asarray(Xc[:, cols].todense()).astype(np.float64)
            N = np.asarray(Xn[:, cols].todense()).astype(np.float64)
            shares = baselines(pi0, base["pi"].values[cols], b[cols], a)
            folder = os.path.join(OUT, s, cat) + os.sep

            # step 1: the genes drawn singly
            items = []
            for k, gene in enumerate(names):
                if not bool(pick["drawn_singly"].values[k]):
                    continue
                c, n = C[:, k], N[:, k]
                detected = (c + n) > 0
                values = gene_measures(c, n, d, [np.broadcast_to(p, C.shape)[:, k] for p in shares])
                limits = gene_limits(values, detected)
                items.append((gene, values, detected, limits, f"{100 * detected.mean():.1f} % of the cells"))
                os.makedirs(os.path.join(folder, "genes", gene), exist_ok=True)
                sub = (f"{s}, {CATEGORY_TITLE[cat]}: {gene} "
                       f"(transcripts in {100 * detected.mean():.1f} % of {len(cells):,} tumor cells)")
                for (key, title, kind), v, lim in zip(MEASURES, values, limits):
                    save_single(os.path.join(folder, "genes", gene, key + ".png"), xy, v, detected, kind, lim, title, sub)
                    rows.append(summary_row(s, cat, gene, key, v, detected, lim, float(base["pi"].values[pos[gene]])))

            # step 2: the gene set
            detected = (C + N).sum(axis=1) > 0
            values = set_measures(C, N, d, shares)
            limits = set_limits(values, detected)
            note = f"{100 * detected.mean():.1f} % of the cells"
            os.makedirs(os.path.join(folder, "gene_set"), exist_ok=True)
            sub = (f"{s}, {CATEGORY_TITLE[cat]}: gene set of {len(names)} genes "
                   f"(transcripts in {100 * detected.mean():.1f} % of {len(cells):,} tumor cells)\n" + ", ".join(names))
            for (key, title, kind, _, _), v, lim in zip(SET_MEASURES, values, limits):
                save_single(os.path.join(folder, "gene_set", key + ".png"), xy, v, detected, kind, lim, title, sub)
                rows.append(summary_row(s, cat, "gene_set", key, v, detected, lim))
            n_tx = (C + N).sum(axis=1)[detected]
            lines += [f"{s} {cat}: gene set {', '.join(names)}; transcripts of the set in "
                      f"{100 * detected.mean():.1f} % of the cells; of these cells {100 * (n_tx == 1).mean():.1f} % "
                      f"have one transcript of the set, {100 * (n_tx >= 3).mean():.1f} % three or more"]

            save_overview(folder + "overview.png", xy, items, (names, values, detected, limits, note),
                          f"{s}, {CATEGORY_TITLE[cat]}: three genes and the gene set ({', '.join(names)}) under five "
                          f"measures\n(grey: no transcript of the item; blue: nuclear, red: cytoplasmic)")
            print(f"{s} {cat}: done, {time.time() - t0:.0f} s", flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(OUT + "limits.csv", index=False)
    lines += ["", "Per item and measure, on the cells with a transcript of the item (limits.csv):",
              table.to_string(index=False, float_format=lambda x: f"{x:.3f}")]
    with open(OUT + "summary.txt", "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(x for x in lines[:-1] if not x.startswith("Per item")))
    print(f"total {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
