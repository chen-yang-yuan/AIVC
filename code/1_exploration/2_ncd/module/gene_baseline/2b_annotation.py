"""Gene-baseline task, step 2b, final run: annotation of the tumor substates (plans/ncd_module_gene_baseline.md,
5.2). Per sample (BC, OC, CC) and feature set (pooled, equal, genes), the clustering confirmed by the user (CONFIG)
is read from the parts of step 2a, its substates are labelled by NCD, and tables and figures are written. Nothing is
clustered here; single cells only (the neighbour ratio compares labels, no score is pooled).

Substates are numbered S1, S2, ... by increasing mean lean (S1 the most nucleus-leaning). Label of a substate:
  lean level   mean lean of the substate in SD of the sample, cut at LEAN_CUTS: strongly nucleus-leaning,
               nucleus-leaning, slightly nucleus-leaning, neutral, slightly cytoplasm-leaning, cytoplasm-leaning,
               strongly cytoplasm-leaning. The mean lean is written into the label.
  programs     each pooled program z is fitted on the lean over all cells (straight line); what is left, in SD, is
               the program beyond the lean. shift = its mean in the substate (all transcripts). held-out shift: the
               best match of the substate among the clusters of half 1 (Jaccard), its mean in the scores of half 2,
               and the reverse; mean of the two. A program is confirmed when |shift| >= SHIFT_MIN and the held-out
               shift has the same sign and a size of at least HELD_MIN. At most MAX_PROGRAMS confirmed programs
               enter the label, largest first, with direction.
  single gene  genes only: the substate is set apart by one gene when the leading gene (largest difference of the
               gene-level z, see below) has a difference of at least SINGLE_MIN in size and at least SINGLE_RATIO
               times that of the next gene. The label then names the gene and its direction (and, after it, any
               confirmed program).
  type         single gene; lean and program / program (confirmed programs, lean level not neutral / neutral);
               lean-driven (no confirmed program, and the lean level is not neutral or the substate is a narrow
               band of the lean: interquartile range of the lean inside it under BAND_IQR SD; a whole sample has
               1.35); unmarked (none of these)
  flag         low repeat (Jaccard with the best match in a half under J_REPEAT)
The substates of all three feature sets are described with the same pooled program scores and the same lean. The
halves are redrawn with the random streams of step 2a ([SEED, sample, set]).

Context, not used for the label: transcripts of the cell, cell area, nucleus share of the cell area; expression of
the programs (share of the cell's transcripts, substate mean over sample mean, log2); for genes the leading genes
(among the cells with a transcript of the gene: mean gene-level z in the substate minus that in the other cells;
the leading genes of a direction are those with a difference of that sign; in a large substate the differences
follow its lean).
Spatial: share of the K_SPACE nearest tumor cells with the same substate over the substate's share of the cells.

Audited 2026-12-05 (plans/ncd_module_gene_baseline.md, 13.5): no substates are merged and no label is overridden;
the single-gene substates of genes stay as their own substates (user).

Output: output/1_exploration/ncd/module/gene_baseline/2b_annotation/ (2b_annotation_quick/ with --quick: BC only)
  <sample>/<set>/clustering/        sizes.csv, umap_resolutions.png
  <sample>/<set>/annotation/        substates.csv, program_shifts.csv, cell_substates.csv.gz, umap.png, heatmap_programs.png
  <sample>/<set>/spatial/           neighbours.csv, tissue_map.png, tissue_map_by_substate.png
  <sample>/<set>/characteristics/   characteristics.csv, program_expression.csv, characteristics.png,
                                    program_expression.png; genes: leading_genes.csv, leading_genes.png
  comparison/                       sets.csv, agreement_between_sets.csv, <sample>_sets.png
  summary.txt

Run from this folder: python 2b_annotation.py [--quick]      (local, AIVC-env)
"""
import argparse
import os
import shutil
import sys
import textwrap
import time

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "shared"))

import residual_utils as ru      # first: it sets the non-interactive matplotlib backend

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from scipy import sparse
from scipy.spatial import cKDTree

# Clustering per sample and feature set: key of the setting in the 2a parts (components, neighbours) and resolution.
# 2026-12-05: proposal of 2b_selection.py (all computed components, 30 neighbours; the most substates at which none
# is under 1 % of the cells and every substate repeats between the transcript halves), confirmed by the user.
CONFIG = {
    "BC": {"pooled": ("pc30_nn30", 0.6), "equal": ("pc30_nn30", 0.8), "genes": ("pc50_nn30", 0.4)},
    "OC": {"pooled": ("pc30_nn30", 0.6), "equal": ("pc30_nn30", 0.6), "genes": ("pc50_nn30", 0.8)},
    "CC": {"pooled": ("pc30_nn30", 0.8), "equal": ("pc30_nn30", 0.8), "genes": ("pc50_nn30", 0.3)},
}
# 2026-12-05, audit: the levels "slightly ..." are added (cuts at -0.25 and 0.25), so that the two middle bands of a
# program set (about -0.4 and +0.4 SD) are not both "neutral"; BAND_IQR types a neutral substate with a narrow lean
# as a band of the lean; the single-gene rule replaces the flag "follows expression", which missed all seven
# substates that one gene sets apart (initial run: differences 2.3 to 3.9, 4.1 to 6.6 times the next gene; largest
# other substate 1.99 and 2.1 times).
LEAN_CUTS = [-1.5, -0.5, -0.25, 0.25, 0.5, 1.5]
LEAN_LEVELS = ["Strongly nucleus-leaning", "Nucleus-leaning", "Slightly nucleus-leaning", "Neutral",
               "Slightly cytoplasm-leaning", "Cytoplasm-leaning", "Strongly cytoplasm-leaning"]
BAND_IQR = 1.0          # a neutral substate is a band of the lean when the IQR of the lean inside it is under this (SD)
SINGLE_MIN = 2.0        # single-gene substate: size of the z difference of the leading gene ...
SINGLE_RATIO = 3.0      # ... and its ratio to that of the next gene
SHIFT_MIN = 0.2         # confirmed program: size of the shift beyond the lean on all transcripts (SD)
HELD_MIN = 0.1          # ... and of the held-out shift, same sign (SD)
MAX_PROGRAMS = 2        # programs in a label
J_REPEAT = 0.3          # low repeat below this Jaccard with a half
K_SPACE = 10            # nearest tumor cells of the neighbour ratio
N_UMAP = 100000         # cells drawn in a UMAP panel
N_LEAD = 10             # leading genes per substate and direction (table); N_LEAD_FIG in the figure
N_LEAD_FIG = 5
MIN_DETECT = 50         # a leading gene has a transcript in at least this many cells of the substate
LEAD_LIM = 1.5          # colour limit of the leading-genes heat map


def standardise(X):
    return (X - X.mean(axis=0)) / X.std(axis=0)


def group_matrix(labels):
    """Indicator matrix groups x cells (csr) of integer labels from 0."""
    return sparse.csr_matrix((np.ones(len(labels)), (labels, np.arange(len(labels)))), shape=(labels.max() + 1, len(labels)))


def group_means(X, labels):
    """Mean of every column of X (dense, cells x columns) in every group: groups x columns."""
    G = group_matrix(labels)
    return np.asarray(G @ X) / np.asarray(G.sum(axis=1))


colours = ru.substate_colours      # colours of the substates, shared with step 3


def lean_level(x):
    return LEAN_LEVELS[int(np.searchsorted(LEAN_CUTS, x))]


def annotate(lab, halves_lab, ls, R, R_halves, programs, single=None):
    """Tables of one clustering. lab: substates 0.. by increasing lean (all transcripts); halves_lab: labels of the
    two halves; ls: lean in SD; R, R_halves: programs beyond the lean in SD (all transcripts; the two halves).
    single: genes only, per substate None or the row of its single gene (single_genes). Returns the substate table
    and the long table substate x program."""
    k, n = lab.max() + 1, len(lab)
    size = np.bincount(lab)
    shift = group_means(R, lab)
    held = np.zeros_like(shift)
    J = []
    for h in (0, 1):
        c = ru.contingency(lab, halves_lab[h])
        jac = c / (c.sum(axis=1)[:, None] + c.sum(axis=0)[None, :] - c)
        J.append(jac.max(axis=1))
        held += group_means(R_halves[1 - h], halves_lab[h])[jac.argmax(axis=1)] / 2      # clusters of half h, scores of the other
    confirmed = (np.abs(shift) >= SHIFT_MIN) & (np.sign(held) == np.sign(shift)) & (np.abs(held) >= HELD_MIN)
    lean = group_means(ls[:, None], lab).ravel()
    rows = []
    for c in range(k):
        level = lean_level(lean[c])
        iqr = float(np.subtract(*np.percentile(ls[lab == c], [75, 25])))
        named = [j for j in np.argsort(-np.abs(shift[c])) if confirmed[c, j]][:MAX_PROGRAMS]
        names = [f"{programs[j]} to the {'cytoplasm' if shift[c, j] > 0 else 'nucleus'}" for j in named]
        one = single[c] if single is not None else None
        if one is not None:
            kind = "single gene"
            label = f"S{c + 1} {one['gene']} to the {one['side']} (single gene; lean {lean[c]:+.2f} SD)" \
                + ("; " + ", ".join(names) if names else "")
        else:
            kind = ("lean and program" if level != "Neutral" else "program") if names \
                else ("lean-driven" if level != "Neutral" or iqr < BAND_IQR else "unmarked")
            label = f"S{c + 1} {level} ({lean[c]:+.2f} SD)" + ("; " + ", ".join(names) if names else "")
        top = np.argsort(-np.abs(shift[c]))[:3]
        rows.append({"substate": f"S{c + 1}", "label": label,
                     "type": kind, "lean_level": level, "cells": size[c], "share": size[c] / n, "lean_mean_sd": lean[c],
                     "lean_iqr_sd": iqr,
                     "jaccard_half1": J[0][c], "jaccard_half2": J[1][c], "low_repeat": bool(min(J[0][c], J[1][c]) < J_REPEAT),
                     "confirmed_programs": int(confirmed[c].sum()),
                     "largest_shifts": "; ".join(f"{programs[j]} {shift[c, j]:+.2f} (held out {held[c, j]:+.2f})" for j in top)})
    long = pd.DataFrame({"substate": np.repeat([f"S{c + 1}" for c in range(k)], len(programs)), "program": np.tile(programs, k),
                         "shift": shift.ravel(), "held_out_shift": held.ravel(), "confirmed": confirmed.ravel()})
    return pd.DataFrame(rows), long


def leading_genes(lab, Z, D, gene_names):
    """genes set: per substate and gene, among the cells with a transcript of the gene: mean gene-level z in the
    substate minus that in the other cells (z_diff), and the detection rate in the substate over that in the others
    (detection_fold). Z: gene-level z (csr, cells x genes); D: 1 where the gene has a transcript. Returns the N_LEAD
    leading genes per substate and direction (only genes whose difference has the sign of the direction)."""
    G = group_matrix(lab)
    size = np.asarray(G.sum(axis=1)).ravel()
    sz, cnt = np.asarray((G @ Z).todense()), np.asarray((G @ D).todense())
    tz, tc = sz.sum(axis=0), cnt.sum(axis=0)
    rows = []
    with np.errstate(invalid="ignore", divide="ignore"):
        for c in range(len(size)):
            diff = sz[c] / cnt[c] - (tz - sz[c]) / (tc - cnt[c])
            fold = (cnt[c] / size[c]) / ((tc - cnt[c]) / (size.sum() - size[c]))
            ok = (cnt[c] >= MIN_DETECT) & (tc - cnt[c] >= MIN_DETECT) & np.isfinite(diff)
            for side, sign in (("cytoplasm", 1.0), ("nucleus", -1.0)):
                signed = np.where(ok & (sign * diff > 0), sign * diff, -np.inf)
                for j in np.argsort(-signed)[:N_LEAD]:
                    if np.isfinite(signed[j]):
                        rows.append({"substate": f"S{c + 1}", "side": side, "gene": gene_names[j], "z_diff": diff[j],
                                     "detection_fold": fold[j], "cells_with_gene": int(cnt[c, j]),
                                     "share_with_gene": cnt[c, j] / size[c]})
    return pd.DataFrame(rows)


def single_genes(lead, k):
    """Per substate (0 .. k - 1): None, or the leading-gene row of the one gene that sets the substate apart (size of
    its z difference at least SINGLE_MIN and at least SINGLE_RATIO times that of the next gene of the substate), with
    the ratio added."""
    out = []
    for c in range(k):
        g = lead[lead["substate"] == f"S{c + 1}"]
        g = g.reindex(g["z_diff"].abs().sort_values(ascending=False).index)
        one = None
        if len(g) >= 2:
            a, b = abs(g["z_diff"].iloc[0]), abs(g["z_diff"].iloc[1])
            if a >= SINGLE_MIN and a >= SINGLE_RATIO * b:
                one = dict(g.iloc[0], ratio_to_next=a / b)
        out.append(one)
    return out


# ---------------------------------------------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------------------------------------------
def clean(ax):
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def fig_resolutions(U, L, res, chosen, title, path, pick):
    fig, axs = plt.subplots(3, 3, figsize=(12, 12))
    for ax, j in zip(axs.ravel(), range(len(res))):
        a = L[pick, j]
        ax.scatter(U[pick, 0], U[pick, 1], c=a % 20, cmap="tab20", vmin=0, vmax=19, s=0.4, lw=0, rasterized=True)
        mark = np.isclose(res[j], chosen)
        ax.set_title(f"resolution {res[j]:g}: {L[:, j].max() + 1} cluster{'s' if L[:, j].max() else ''}" + (" (chosen)" if mark else ""),
                     fontsize=10, color="crimson" if mark else "black", fontweight="bold" if mark else "normal")
        clean(ax)
    fig.suptitle(title, fontsize=12)
    fig.tight_layout()
    ru.save_figure(fig, path)


def fig_umap(U, lab, table, ls, depth, cells, title, path, pick):
    col = colours(table)
    fig, axs = plt.subplots(1, 4, figsize=(21, 5.4))
    axs[0].scatter(U[pick, 0], U[pick, 1], c=[col[i] for i in lab[pick]], s=0.4, lw=0, rasterized=True)
    axs[0].legend(handles=[Patch(color=col[i], label=f"{r['label']} ({r['share']:.0%})") for i, r in table.iterrows()],
                  loc="upper center", bbox_to_anchor=(0.5, -0.02), fontsize=7.5, frameon=False)
    axs[0].set_title("substate")
    for ax, v, name, cmap, lim in ((axs[1], ls, "lean (SD)", "coolwarm", (-2.5, 2.5)),
                                   (axs[2], np.log10(depth), "log10 transcripts of the cell", "viridis", None),
                                   (axs[3], cells["nucleus_share"].values, "nucleus share of the cell area", "viridis", (0, 1))):
        lim = lim or tuple(np.percentile(v, [1, 99]))
        sc = ax.scatter(U[pick, 0], U[pick, 1], c=v[pick], cmap=cmap, vmin=lim[0], vmax=lim[1], s=0.4, lw=0, rasterized=True)
        fig.colorbar(sc, ax=ax, shrink=0.7)
        ax.set_title(name)
    for ax in axs:
        clean(ax)
    fig.suptitle(title, fontsize=12)
    fig.tight_layout()
    ru.save_figure(fig, path)


def heat(ax, M, rows, cols, lim, cbar_label, fig, marks=None, fs=6.5):
    im = ax.imshow(M, cmap="coolwarm", vmin=-lim, vmax=lim, aspect="auto")
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, fontsize=8)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(rows, fontsize=fs)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(M[i, j]):
                ax.text(j, i, f"{M[i, j]:.2f}" + ("*" if marks is not None and marks[i, j] else ""), ha="center", va="center",
                        fontsize=5.5, color="white" if abs(M[i, j]) > 0.75 * lim else "black",
                        fontweight="bold" if marks is not None and marks[i, j] else "normal")
    fig.colorbar(im, ax=ax, shrink=0.5, label=cbar_label)


def fig_programs(mean_z, long, table, programs, title, path):
    k = len(table)
    piv = lambda c: long.pivot(index="program", columns="substate", values=c).loc[programs, table["substate"]].values
    fig, axs = plt.subplots(1, 3, figsize=(5.5 + 3.3 * k, 11), gridspec_kw={"width_ratios": [1, 1, 1]})
    heat(axs[0], mean_z.T, programs, table["substate"], 1.5, "mean program z (SD of the sample)", fig)
    axs[0].set_title("program score", fontsize=10)
    heat(axs[1], piv("shift"), programs, table["substate"], 0.5, "shift beyond the lean (SD)", fig, marks=piv("confirmed"))
    axs[1].set_title("beyond the lean, all transcripts\n(* confirmed held out)", fontsize=10)
    heat(axs[2], piv("held_out_shift"), programs, table["substate"], 0.5, "held-out shift (SD)", fig)
    axs[2].set_title("beyond the lean, held out\n(clusters of one half, scores of the other)", fontsize=10)
    for ax in axs[1:]:
        ax.set_yticklabels([])
    fig.suptitle(title + "\n" + "   ".join(table["label"]), fontsize=9)
    fig.tight_layout()
    ru.save_figure(fig, path)


def fig_tissue(cells, lab, table, title, path, path_each):
    col = colours(table)
    x, y = cells["global_x"].values, cells["global_y"].values
    # view: the 0.1 to 99.9 % range of the coordinates plus a margin, so a few far cells do not shrink the tissue
    (x0, x1), (y0, y1) = np.percentile(x, [0.1, 99.9]), np.percentile(y, [0.1, 99.9])
    x0, x1, y0, y1 = x0 - 0.03 * (x1 - x0), x1 + 0.03 * (x1 - x0), y0 - 0.03 * (y1 - y0), y1 + 0.03 * (y1 - y0)
    w, h = x1 - x0, y1 - y0
    size = (9 * w / max(w, h) + 2.5, 9 * h / max(w, h) + 0.6)
    order = np.random.default_rng(ru.SEED).permutation(len(x))
    fig, ax = plt.subplots(figsize=size)
    ax.scatter(x[order], y[order], c=[col[i] for i in lab[order]], s=0.25, lw=0, rasterized=True)
    ax.set_aspect("equal")
    ax.set_xlim(x0, x1)
    ax.set_ylim(y1, y0)
    clean(ax)
    ax.legend(handles=[Patch(color=col[i], label=f"{r['label']} ({r['share']:.0%})") for i, r in table.iterrows()],
              loc="center left", bbox_to_anchor=(1.0, 0.5), fontsize=7.5, frameon=False)
    ax.set_title(title, fontsize=11)
    ru.save_figure(fig, path)
    k = len(table)
    fig, axs = plt.subplots(1, k, figsize=(k * 4.5 * w / max(w, h) + 0.5, 4.5 * h / max(w, h) + 0.8), squeeze=False)
    for i, ax in enumerate(axs[0]):
        m = lab == i
        ax.scatter(x[~m], y[~m], c="0.9", s=0.15, lw=0, rasterized=True)
        big = 0.25 if table["share"][i] >= 0.1 else 0.8          # the cells of a small substate are drawn larger
        ax.scatter(x[m], y[m], c=[col[i]], s=big, lw=0, rasterized=True)
        ax.set_aspect("equal")
        ax.set_xlim(x0, x1)
        ax.set_ylim(y1, y0)
        clean(ax)
        ax.set_title(textwrap.fill(table["label"][i], 40, break_long_words=False)
                     + f"\n{table['share'][i]:.0%} of the cells, neighbour ratio {table['neighbour_ratio'][i]:.2f}", fontsize=7.5)
    fig.tight_layout()
    fig.suptitle(title + " (light grey: the other tumor cells)", fontsize=10, y=1.06)
    ru.save_figure(fig, path_each)


def fig_characteristics(values, lab, table, title, path):
    col = colours(table)
    fig, axs = plt.subplots(1, len(values), figsize=(3.6 * len(values), 3.8))
    for ax, (name, v) in zip(axs, values.items()):
        bp = ax.boxplot([v[lab == i] for i in range(len(table))], showfliers=False, patch_artist=True, widths=0.65,
                        medianprops={"color": "black"})
        for patch, c in zip(bp["boxes"], col):
            patch.set_facecolor(c)
        ax.set_xticklabels(table["substate"])
        ax.set_title(name, fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle(title + "\n" + "   ".join(table["label"]), fontsize=8.5)
    fig.tight_layout()
    ru.save_figure(fig, path)


def fig_matrix(M, rows, cols, lim, cbar_label, title, path, fs=6.5):
    fig, ax = plt.subplots(figsize=(3.0 + 1.0 * len(cols), 1.2 + 0.2 * len(rows)))
    heat(ax, M, rows, cols, lim, cbar_label, fig, fs=fs)
    ax.set_title(title, fontsize=9)
    fig.tight_layout()
    ru.save_figure(fig, path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="development run: BC only")
    args = ap.parse_args()
    t0 = time.time()
    out = ru.step_dir("gene_baseline", "2b_annotation", args.quick)
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out + "comparison")
    parts = os.path.join(ru.step_dir("gene_baseline", "2a_embedding"), "parts")
    step1 = ru.step_dir("gene_baseline", "1_scores")
    samples = ru.SAMPLES[:1] if args.quick else ru.SAMPLES
    summary, set_rows, ari_rows = [], [], []

    for si, sample in enumerate(samples):
        s = ru.short(sample)
        Xc, Xn, cell_ids, genes = ru.load_counts(sample)
        base = ru.gene_baseline(Xc, Xn)
        pi = base["pi"].values
        abundant = np.where(base["per_cell"].values >= ru.MIN_PER_CELL)[0]
        programs, M = ru.load_programs(genes)
        z, lean = ru.program_and_lean(Xc, Xn, pi, M)
        f = np.load(step1 + f"{s}_scores.npz", allow_pickle=True)
        assert np.array_equal(f["cells"].astype(str), cell_ids) and np.abs(f["z"] - z).max() < 1e-4 \
            and np.abs(f["lean_z"] - lean).max() < 1e-3, "scores differ from step 1"
        n = len(cell_ids)
        ls, zs, R = standardise(lean), standardise(z), standardise(ru.beyond_lean(z, lean))
        T = (Xc + Xn).astype(np.float64).tocsr()
        depth = np.asarray(T.sum(axis=1)).ravel()
        prog_share = np.asarray((T @ M).todense()) / depth[:, None]
        cells = ru.cell_table(sample, cell_ids)
        near = cKDTree(cells[["global_x", "global_y"]].values).query(cells[["global_x", "global_y"]].values, k=K_SPACE + 1)[1][:, 1:]
        pick = np.random.default_rng([ru.SEED, si]).permutation(n)[:N_UMAP]
        values = {"lean (SD)": ls, "log10 transcripts of the cell": np.log10(depth), "cell area (um2)": cells["cell_area"].values,
                  "nucleus share of the cell area": cells["nucleus_share"].values}
        labs = {}
        print(f"{s}: {n:,} cells loaded ({time.time() - t0:.0f} s)", flush=True)

        for ki, kind in enumerate(ru.FEATURE_SETS):
            key, res_chosen = CONFIG[s][kind]
            part = os.path.join(parts, s, kind) + os.sep
            assert np.array_equal(pd.read_csv(part + "cells.csv.gz")["cell"].astype(str).values, cell_ids), "cells differ from step 2a"
            d = {x: out + f"{s}/{kind}/{x}/" for x in ("clustering", "annotation", "spatial", "characteristics")}
            for x in d.values():
                os.makedirs(x)
            title = f"{s}, feature set {kind} ({key.replace('pc', '').replace('_nn', ' components, ')} neighbours, resolution {res_chosen:g})"
            L = np.load(part + "labels.npz")
            res = L["resolutions"]
            j = int(np.where(np.isclose(res, res_chosen))[0][0])
            raw = L[key + "_all"][:, j].astype(np.int64)
            halves_lab = [L[f"{key}_half{h}"][:, j].astype(np.int64) for h in (1, 2)]
            order = np.argsort(group_means(ls[:, None], raw).ravel())          # by increasing mean lean
            lab = np.argsort(order)[raw]
            R_halves = []
            for a, b in ru.thin(Xc, Xn, np.random.default_rng([ru.SEED, si, ki])):
                zh, lh = ru.program_and_lean(a, b, pi, M)
                R_halves.append(standardise(ru.beyond_lean(zh, lh)))
            k = int(lab.max()) + 1
            single = None
            if kind == "genes":
                Z, _, Tg = ru.gene_z(Xc, Xn, pi)
                D = Tg[:, abundant].tocsr()
                D.data[:] = 1.0
                lead = leading_genes(lab, Z[:, abundant].tocsr(), D, genes[abundant])
                single = single_genes(lead, k)
            table, long = annotate(lab, halves_lab, ls, R, R_halves, programs, single)
            same = (lab[near] == lab[:, None]).mean(axis=1)
            table["neighbour_ratio"] = group_means(same[:, None], lab).ravel() / table["share"].values
            for name, v in (("transcripts_median", depth), ("cell_area_median", cells["cell_area"].values),
                            ("nucleus_share_median", cells["nucleus_share"].values)):
                table[name] = [np.median(v[lab == c]) for c in range(k)]
            if kind == "genes":
                # the single gene of a substate: its numbers, its baseline and the share of the substate's cells with
                # a transcript of it in the compartment of its direction
                cols = {"single_gene": "gene", "single_gene_side": "side", "single_gene_z_diff": "z_diff",
                        "single_gene_ratio_to_next": "ratio_to_next", "single_gene_share_with_gene": "share_with_gene",
                        "single_gene_detection_fold": "detection_fold"}
                for name, src in cols.items():
                    table[name] = [np.nan if o is None else o[src] for o in single]
                base_pi, side_share = [], []
                for c, o in enumerate(single):
                    if o is None:
                        base_pi.append(np.nan)
                        side_share.append(np.nan)
                        continue
                    g = int(np.where(genes == o["gene"])[0][0])
                    X = Xc if o["side"] == "cytoplasm" else Xn
                    base_pi.append(pi[g])
                    side_share.append(float((np.asarray(X[:, g].todense()).ravel()[lab == c] > 0).mean()))
                top = lead.reindex(lead["z_diff"].abs().sort_values(ascending=False).index).groupby("substate", sort=False).head(3)
                table["leading_genes"] = ["; ".join(f"{r['gene']} {r['z_diff']:+.2f}" for _, r in top[top["substate"] == x].iterrows())
                                          for x in table["substate"]]
                table["single_gene_baseline_share_cytoplasm"] = base_pi
                table["single_gene_share_with_transcript_on_side"] = side_share
                lead.to_csv(d["characteristics"] + "leading_genes.csv", index=False, float_format="%.4g")
                show = lead.groupby(["substate", "side"], sort=False).head(N_LEAD_FIG)
                names = list(dict.fromkeys(show["gene"]))
                # heat map: z difference of the shown genes in every substate (recomputed for all substates)
                G = group_matrix(lab)
                idx = [list(genes[abundant]).index(g) for g in names]
                sz, cnt = np.asarray((G @ Z[:, abundant][:, idx]).todense()), np.asarray((G @ D[:, idx]).todense())
                with np.errstate(invalid="ignore", divide="ignore"):
                    diff = sz / cnt - (sz.sum(axis=0) - sz) / (cnt.sum(axis=0) - cnt)
                fig_matrix(diff.T, names, table["substate"], LEAD_LIM, "gene-level z in the substate minus the other cells\n(cells with a transcript of the gene)",
                           title + f"\nleading genes ({N_LEAD_FIG} per substate and direction)", d["characteristics"] + "leading_genes.png", fs=5.5)
                del Z, Tg, D
            expr = np.log2(group_means(prog_share, lab) / prog_share.mean(axis=0))

            # tables
            sizes = table[["substate", "cells", "share", "jaccard_half1", "jaccard_half2", "low_repeat"]].copy()
            sizes.insert(1, "cluster_2a", order)
            sizes.to_csv(d["clustering"] + "sizes.csv", index=False, float_format="%.4g")
            table.to_csv(d["annotation"] + "substates.csv", index=False, float_format="%.4g")
            long.insert(2, "mean_z_sd", group_means(zs, lab).ravel())
            long.to_csv(d["annotation"] + "program_shifts.csv", index=False, float_format="%.4g")
            pd.DataFrame({"cell": cell_ids, "substate": table["substate"].values[lab], "label": table["label"].values[lab]}) \
                .to_csv(d["annotation"] + "cell_substates.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
            table[["substate", "label", "share", "neighbour_ratio"]].to_csv(d["spatial"] + "neighbours.csv", index=False, float_format="%.4g")
            q = lambda v, p: [np.percentile(v[lab == c], p) for c in range(k)]
            char = table[["substate", "label", "cells"]].copy()
            for name, v in values.items():
                for p in (25, 50, 75):
                    char[f"{name}, p{p}"] = q(v, p)
            char.to_csv(d["characteristics"] + "characteristics.csv", index=False, float_format="%.4g")
            pd.DataFrame(expr.T, index=programs, columns=table["substate"]).rename_axis("program") \
                .to_csv(d["characteristics"] + "program_expression.csv", float_format="%.4g")

            # figures
            U = np.load(part + "umap.npz")[key]
            fig_resolutions(U, L[key + "_all"], res, res_chosen, title, d["clustering"] + "umap_resolutions.png", pick)
            fig_umap(U, lab, table, ls, depth, cells, title, d["annotation"] + "umap.png", pick)
            fig_programs(group_means(zs, lab), long, table, programs, title, d["annotation"] + "heatmap_programs.png")
            fig_tissue(cells, lab, table, title, d["spatial"] + "tissue_map.png", d["spatial"] + "tissue_map_by_substate.png")
            fig_characteristics(values, lab, table, title, d["characteristics"] + "characteristics.png")
            fig_matrix(expr.T, programs, table["substate"], 0.3, "log2 (share of the cell's transcripts, substate / sample)",
                       title + "\nexpression of the programs (context)", d["characteristics"] + "program_expression.png")

            labs[kind] = (lab, table)
            set_rows.append({"sample": s, "set": kind, "setting": key, "resolution": res_chosen, "substates": k,
                             "lean_between_substates": ru.between_share(ls, lab)[0],
                             "ari_halves": ru.adjusted_rand(*halves_lab),
                             "smallest_jaccard": table[["jaccard_half1", "jaccard_half2"]].min().min(),
                             "low_repeat": int(table["low_repeat"].sum()), "confirmed_programs": int(table["confirmed_programs"].sum()),
                             "single_gene_substates": int((table["type"] == "single gene").sum()),
                             "types": "; ".join(f"{a} {b}" for b, a in table["type"].value_counts().items()),
                             "neighbour_ratio_mean": float((table["neighbour_ratio"] * table["share"]).sum())})
            summary.append(f"\n{title}")
            for _, r in table.iterrows():
                one = "" if r["type"] != "single gene" else (
                    f"; single gene {r['single_gene']}: z difference {r['single_gene_z_diff']:+.2f}, {r['single_gene_ratio_to_next']:.1f} times "
                    f"the next gene, baseline share in the cytoplasm {r['single_gene_baseline_share_cytoplasm']:.2f}, cells of the substate "
                    f"with a transcript of it in the {r['single_gene_side']} {r['single_gene_share_with_transcript_on_side']:.1%}, "
                    f"detection fold {r['single_gene_detection_fold']:.2f}")
                summary.append(f"  {r['label']} [{r['type']}{', low repeat' if r['low_repeat'] else ''}]: {r['cells']:,} cells ({r['share']:.1%}), "
                               f"lean {r['lean_mean_sd']:+.2f} SD (IQR {r['lean_iqr_sd']:.2f}), overlap with the halves {r['jaccard_half1']:.2f} / {r['jaccard_half2']:.2f}, "
                               f"neighbour ratio {r['neighbour_ratio']:.2f}, transcripts {r['transcripts_median']:.0f}, nucleus share "
                               f"{r['nucleus_share_median']:.2f}; largest shifts: {r['largest_shifts']}"
                               + (f"; leading genes: {r['leading_genes']}" if "leading_genes" in r else "") + one)
            print(f"  {s}, {kind}: {k} substates ({time.time() - t0:.0f} s)", flush=True)

        # the three feature sets of the sample side by side
        pairs = [(a, b) for i, a in enumerate(ru.FEATURE_SETS) for b in ru.FEATURE_SETS[i + 1:]]
        fig, axs = plt.subplots(1, len(pairs), figsize=(5.2 * len(pairs), 4.2))
        for ax, (a, b) in zip(axs, pairs):
            c = ru.contingency(labs[a][0], labs[b][0])
            ari_rows.append({"sample": s, "set_1": a, "set_2": b, "adjusted_rand": ru.adjusted_rand(labs[a][0], labs[b][0])})
            share = c / c.sum(axis=1, keepdims=True)
            im = ax.imshow(share, cmap="Greys", vmin=0, vmax=1, aspect="auto")
            for i in range(share.shape[0]):
                for j in range(share.shape[1]):
                    ax.text(j, i, f"{share[i, j]:.2f}", ha="center", va="center", fontsize=8, color="white" if share[i, j] > 0.5 else "black")
            ax.set_xticks(range(share.shape[1]))
            ax.set_xticklabels(labs[b][1]["substate"])
            ax.set_yticks(range(share.shape[0]))
            ax.set_yticklabels(labs[a][1]["substate"])
            ax.set_xlabel(b)
            ax.set_ylabel(a)
            ax.set_title(f"share of the cells of each substate of {a} in the substates of {b}\nadjusted Rand index {ari_rows[-1]['adjusted_rand']:.2f}", fontsize=9)
        fig.suptitle(f"{s}: substates of the three feature sets (S1 the most nucleus-leaning)", fontsize=11)
        fig.tight_layout()
        ru.save_figure(fig, out + f"comparison/{s}_sets.png")
        del Xc, Xn, T

    pd.DataFrame(set_rows).to_csv(out + "comparison/sets.csv", index=False, float_format="%.4g")
    pd.DataFrame(ari_rows).to_csv(out + "comparison/agreement_between_sets.csv", index=False, float_format="%.4g")
    head = [f"Gene-baseline task, step 2b: annotation of the substates, FINAL RUN (audited 2026-12-05)"
            f"{' -- QUICK RUN (BC only)' if args.quick else ''} ({time.strftime('%Y-%m-%d %H:%M')})",
            f"Lean levels cut at {LEAN_CUTS} SD; a program is confirmed at a shift of {SHIFT_MIN} SD and a held-out shift of {HELD_MIN} SD "
            f"of the same sign; a neutral substate is a band of the lean under an IQR of {BAND_IQR} SD; single gene: z difference of at least "
            f"{SINGLE_MIN} and {SINGLE_RATIO:g} times the next gene; low repeat under a Jaccard of {J_REPEAT} with a half; neighbour ratio over the {K_SPACE} nearest tumor cells."]
    tail = ["", "Agreement between the feature sets (adjusted Rand index):"] \
        + [f"  {r['sample']}: {r['set_1']} vs {r['set_2']} {r['adjusted_rand']:.2f}" for r in ari_rows] + [f"\nrun time {time.time() - t0:.0f} s"]
    open(out + "summary.txt", "w").write("\n".join(head + summary + tail) + "\n")
    print("\n".join(head + summary + tail), flush=True)


if __name__ == "__main__":
    main()
