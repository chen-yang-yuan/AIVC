"""Pathway-level NCD analysis, step 1: coverage of the programs and checks of the metrics
(plans/ncd_pathway_exploration.md, sections 4.2, 7 and 12.2). No stress score is read.

Per sample (BC, OC, CC, each on its own), cell and program: C and N are the cytoplasmic and nuclear transcripts
summed over the genes of the program (pathway_utils.program_counts; tumor cells with at least one nuclear
transcript, protein-coding panel genes). T = C + N.

Coverage      shares of empty, nucleus-only, cytoplasm-only and two-sided cells per program; T per cell; the same
              shares for single genes (the gain from grouping); two-sided share by depth decile.
Metrics       q = min(C / N, 10) with rules, L = log2 q with the floor 1/10, r = log2((C + 1) / (N + 1)), on
              two-sided cells and on non-empty cells:
              rule share, shape (skewness, distinct values, ties);
              abundance leak: Spearman of the score with T and with log depth, in the data and under two
              count-preserving nulls (N_NULL draws): constant = C redrawn as Binomial(T, pooled cytoplasmic fraction
              of the program), so the true ratio is the same in every cell; cell = C redrawn as Binomial(T,
              cytoplasmic share of the cell over all genes), so only the cell-wide lean is left;
              reliability: every transcript goes at random to one of two halves, Spearman of the score between
              the halves (data, cell null, constant null); for q also given the cytoplasmic share of the cell
              outside the program (partial Spearman), the reliability that is specific to the program.
Relations     Spearman between the q of the primary programs (cells two-sided for both), data and cell null;
              Spearman of q with the cell-wide cytoplasmic share outside the program, the nucleus share of the
              cell area and log depth.

Run from this folder (AIVC-env):  python 1_coverage.py [--quick]
  --quick: 20,000 cells per sample and one null draw, output in 1_coverage_quick/
Output: output/1_exploration/ncd/pathway/1_coverage/ (emptied first)
  coverage.csv, coverage_by_depth.csv, gene_level_reference.csv, metric_rule_share.csv, metric_shape.csv,
  metric_leak.csv, metric_reliability.csv, covariates.csv, review.csv, summary.txt
  coverage_stacked.png, coverage_heatmap.png, transcripts_per_cell.png, gene_vs_program.png,
  score_distributions.png, score_quantiles.png, metric_leak.png, metric_reliability.png, depth_selection.png
  <sample>/program_correlation.csv, program_correlation.png, tissue_maps.png,
  <sample>/program_counts.npz (C, N, cell ids, programs) and cells.csv.gz: the pooled counts, read by the later steps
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
from matplotlib.patches import Patch
from scipy.stats import skew

import pathway_utils as pu

STEP = "1_coverage"
N_NULL = 5                     # draws of each null (1 in a quick run)
SETS = ["two_sided", "non_empty"]
SET_LABEL = {"two_sided": "two-sided cells", "non_empty": "non-empty cells"}
CUTS = (0.5, 0.25)             # flags of the review table: two-sided share below these in a sample
MIN_TWO_SIDED = 5000           # flag: fewer two-sided cells than this in a sample
MAP_PROGRAMS = ["EMT", "Interferon response", "Hypoxia", "Translation"]
TYPE_COLORS = {"empty": "#D9D9D9", "nuc_only": "#4C72B0", "cyto_only": "#DD8452", "two_sided": "#55A868"}
TYPE_LABEL = {"empty": "empty", "nuc_only": "nucleus only", "cyto_only": "cytoplasm only", "two_sided": "two-sided"}
SAMPLE_COLORS = {"BC": "#C44E52", "OC": "#4C72B0", "CC": "#55A868"}
METRIC_COLORS = {"q": "#4C72B0", "L": "#55A868", "r": "#C44E52"}


def leak(C, N, log_depth):
    """Per metric and cell set: Spearman of the score with T and with log depth, one value per program."""
    S, sets, T = pu.scores(C, N), pu.cell_sets(C, N), (C + N).astype(float)
    return {(m, s, v): pu.masked_spearman(S[m], T if v == "T" else log_depth, sets[s])
            for m in pu.METRICS for s in SETS for v in ("T", "log_depth")}


def reliability(C, N, rng, rest):
    """Split-half reliability per metric and cell set: every transcript goes to one of two halves; Spearman of the
    score between the halves over the cells that are in the set in both halves. Also the number of such cells, and
    for q the same correlation given `rest`, the cytoplasmic share of the cell outside the program ("q_given_cell"):
    the part of the reliability that the cell-wide lean does not explain."""
    C1, N1 = rng.binomial(C, 0.5), rng.binomial(N, 0.5)
    C2, N2 = C - C1, N - N1
    S1, S2, a, b = pu.scores(C1, N1), pu.scores(C2, N2), pu.cell_sets(C1, N1), pu.cell_sets(C2, N2)
    out = {}
    for s in SETS:
        both = a[s] & b[s]
        out[("n", s)] = both.sum(axis=0)
        for m in pu.METRICS:
            out[(m, s)] = pu.masked_spearman(S1[m], S2[m], both)
        out[("q_given_cell", s)] = np.array([pu.partial_spearman(S1["q"][both[:, j], j], S2["q"][both[:, j], j], rest[both[:, j], j])
                                             for j in range(C.shape[1])])
    return out


def analyse(sample, table, quick, rng, out):
    """All tables of one sample. Returns a dict of data frames and the objects needed by the figures."""
    s = pu.short(sample)
    C, N, cells, names, (Xc, Xn, M) = pu.program_counts(sample, pu.QUICK_CELLS if quick else None, rng, True)
    assert names == list(table["program"])
    n_cells, P = C.shape
    T = C + N
    sets, S = pu.cell_sets(C, N), pu.scores(C, N)
    label = table[["program", "tier", "category"]].reset_index(drop=True)
    two = sets["two_sided"]
    os.makedirs(out + s, exist_ok=True)
    np.savez_compressed(out + s + "/program_counts.npz", C=C, N=N, cell_id=cells["cell_id"].values.astype(str),
                        programs=np.array(names))
    cells.to_csv(out + s + "/cells.csv.gz", index=False)

    # coverage
    cov = label.copy()
    cov.insert(0, "sample", s)
    cov["n_cells"] = n_cells
    for k in ("empty", "nuc_only", "cyto_only", "two_sided"):
        cov["share_" + k] = sets[k].mean(axis=0)
    cov["n_two_sided"] = two.sum(axis=0)
    cov["share_two_sided_of_non_empty"] = two.sum(axis=0) / np.maximum(sets["non_empty"].sum(axis=0), 1)
    cov["T_mean"] = T.mean(axis=0)
    for name, qv in (("T_q25", 25), ("T_median", 50), ("T_q75", 75)):
        cov[name] = np.percentile(T, qv, axis=0)
    cov["share_T_ge2"], cov["share_T_ge5"] = (T >= 2).mean(axis=0), (T >= 5).mean(axis=0)
    frac = C.sum(axis=0) / np.maximum(T.sum(axis=0), 1)
    cov["cyto_fraction_pooled"] = frac
    cov["share_of_cell_transcripts"] = T.sum(axis=0) / cells["depth"].sum()
    depth = cells["depth"].values
    cov["depth_median_all"] = np.median(depth)
    cov["depth_median_two_sided"] = [np.median(depth[two[:, j]]) if two[:, j].any() else np.nan for j in range(P)]
    cov["depth_median_non_empty"] = [np.median(depth[sets["non_empty"][:, j]]) if sets["non_empty"][:, j].any() else np.nan for j in range(P)]
    cov["q_median_two_sided"] = [np.median(S["q"][two[:, j], j]) if two[:, j].any() else np.nan for j in range(P)]

    # by depth decile
    dec = pd.qcut(pd.Series(depth).rank(method="first"), 10, labels=False).values
    rows = []
    for d in range(10):
        m = dec == d
        for j in range(P):
            rows.append({"sample": s, "program": names[j], "tier": label["tier"][j], "depth_decile": d + 1,
                         "depth_median": float(np.median(depth[m])), "share_two_sided": two[m, j].mean(),
                         "share_non_empty": sets["non_empty"][m, j].mean()})
    by_depth = pd.DataFrame(rows)

    # single genes of the program
    gc, gn = (Xc > 0).astype(np.int32), (Xn > 0).astype(np.int32)
    g_two = np.asarray(gc.multiply(gn).sum(axis=0)).ravel()
    g_c, g_n = np.asarray(gc.sum(axis=0)).ravel() - g_two, np.asarray(gn.sum(axis=0)).ravel() - g_two
    g_non = g_two + g_c + g_n
    Md = np.asarray(M.todense()).astype(bool)
    rows = []
    for j in range(P):
        g = Md[:, j]
        non = g_non[g].sum()
        rows.append({"sample": s, "program": names[j], "tier": label["tier"][j], "category": label["category"][j],
                     "genes": int(g.sum()),
                     "gene_share_non_empty": non / (n_cells * g.sum()), "gene_share_two_sided": g_two[g].sum() / (n_cells * g.sum()),
                     "gene_two_sided_of_non_empty": g_two[g].sum() / max(non, 1),
                     "gene_median_share_two_sided": float(np.median(g_two[g] / n_cells)),
                     "program_share_non_empty": sets["non_empty"][:, j].mean(), "program_share_two_sided": two[:, j].mean(),
                     "program_two_sided_of_non_empty": cov["share_two_sided_of_non_empty"][j]})
    gene_ref = pd.DataFrame(rows)

    # rule share and shape of the metrics
    ratio = np.where(N > 0, C / np.maximum(N, 1), np.nan)
    rule = label.copy()
    rule.insert(0, "sample", s)
    rule["rule_share_all_cells"] = 1 - two.mean(axis=0)
    rule["rule_share_non_empty"] = 1 - cov["share_two_sided_of_non_empty"].values
    rule["two_sided_above_cap"] = [np.mean(ratio[two[:, j], j] > pu.CAP) if two[:, j].any() else np.nan for j in range(P)]
    rule["two_sided_below_floor"] = [np.mean(ratio[two[:, j], j] < 1 / pu.CAP) if two[:, j].any() else np.nan for j in range(P)]
    rule["two_sided_C_equals_N"] = [np.mean(C[two[:, j], j] == N[two[:, j], j]) if two[:, j].any() else np.nan for j in range(P)]
    rows = []
    for m in pu.METRICS:
        for st in SETS:
            for j in range(P):
                v = S[m][sets[st][:, j], j]
                if len(v) < 3:
                    continue
                vals, cnt = np.unique(v, return_counts=True)
                rows.append({"sample": s, "program": names[j], "tier": label["tier"][j], "metric": m, "cell_set": st,
                             "n": len(v), "mean": v.mean(), "median": np.median(v), "skewness": skew(v),
                             "distinct_values": len(vals), "top_value": vals[cnt.argmax()], "top_value_share": cnt.max() / len(v)})
    shape = pd.DataFrame(rows)

    # nulls: abundance leak and reliability
    tc, tn = cells["cyto"].values[:, None], cells["nuc"].values[:, None]
    rest = (tc - C) / np.maximum((tc - C) + (tn - N), 1)       # cytoplasmic share of the cell outside the program
    p_cell = cells["cyto_share"].values[:, None]
    n_null = 1 if quick else N_NULL
    res = {"data": [leak(C, N, cells["log_depth"].values)], "null_constant": [], "null_cell": []}
    rel = {"data": [reliability(C, N, rng, rest)], "null_constant": [], "null_cell": []}
    null_cell_first = None
    for _ in range(n_null):
        for kind, p in (("null_constant", frac[None, :]), ("null_cell", p_cell)):
            C0, N0 = pu.null_draw(C, N, p, rng)
            res[kind].append(leak(C0, N0, cells["log_depth"].values))
            rel[kind].append(reliability(C0, N0, rng, rest))
            if kind == "null_cell" and null_cell_first is None:
                null_cell_first = (C0, N0)
    rows = []
    for kind, draws in res.items():
        for key in draws[0]:
            val = np.nanmean([d[key] for d in draws], axis=0)
            m, st, v = key
            rows += [{"sample": s, "program": names[j], "tier": label["tier"][j], "metric": m, "cell_set": st,
                      "with": v, "condition": kind, "rho": val[j]} for j in range(P)]
    leak_t = pd.DataFrame(rows)
    rows = []
    for kind, draws in rel.items():
        for st in SETS:
            n_both = np.mean([d[("n", st)] for d in draws], axis=0)
            for m in pu.METRICS + ["q_given_cell"]:
                val = np.nanmean([d[(m, st)] for d in draws], axis=0)
                rows += [{"sample": s, "program": names[j], "tier": label["tier"][j], "metric": m, "cell_set": st,
                          "condition": kind, "n_cells_both_halves": n_both[j], "rho": val[j]} for j in range(P)]
    rel_t = pd.DataFrame(rows)

    # covariates: q of the two-sided cells against the cell
    cv = label.copy()
    cv.insert(0, "sample", s)
    cv["rho_q_cell_share_outside"] = pu.masked_spearman(S["q"], rest, two)
    cv["rho_q_nucleus_area_share"] = pu.masked_spearman(S["q"], cells["nucleus_area_share"].values, two)
    cv["rho_q_log_depth"] = pu.masked_spearman(S["q"], cells["log_depth"].values, two)
    cv["rho_q_T"] = pu.masked_spearman(S["q"], T.astype(float), two)

    # correlation between the primary programs
    prim = np.where(label["tier"].values == "primary")[0]
    R = pu.pair_correlation(S["q"], two, prim)
    S0, two0 = pu.scores(*null_cell_first)["q"], pu.cell_sets(*null_cell_first)["two_sided"]
    R0 = pu.pair_correlation(S0, two0, prim)
    pn = [names[i] for i in prim]
    iu = np.triu_indices(len(prim), 1)
    pd.DataFrame({"program_a": np.array(pn)[iu[0]], "program_b": np.array(pn)[iu[1]], "rho_data": R[iu],
                  "rho_null_cell": R0[iu]}).to_csv(out + s + "/program_correlation.csv", index=False)

    return {"coverage": cov, "by_depth": by_depth, "gene_ref": gene_ref, "rule": rule, "shape": shape, "leak": leak_t,
            "reliability": rel_t, "covariates": cv,
            "fig": {"C": C, "N": N, "S": S, "two": two, "cells": cells, "R": R, "R0": R0, "prim": prim}}


# ---------------------------------------------------------------------------------------------------------------
def plot_program_correlation(out, s, R, R0, pn, table):
    """Correlation of q between the primary programs of one sample: data, cell null, and their difference."""
    iu = np.triu_indices(len(pn), 1)
    fig, axes = plt.subplots(1, 3, figsize=(27, 9.5))
    panels = ((R, f"{s}, data: median {np.nanmedian(R[iu]):.3f}", "RdBu_r", 0.8, "Spearman of q between two programs"),
              (R0, f"{s}, null with the cell-wide lean only: median {np.nanmedian(R0[iu]):.3f}", "RdBu_r", 0.8,
               "Spearman of q between two programs"),
              (R - R0, f"{s}, data minus null: median {np.nanmedian((R - R0)[iu]):+.3f}", "PuOr_r", 0.15, "difference"))
    for ax, (A, title, cmap, lim, lab) in zip(axes, panels):
        A = A.copy()
        np.fill_diagonal(A, np.nan)
        im = ax.imshow(A, cmap=cmap, vmin=-lim, vmax=lim)
        ax.set_xticks(range(len(pn)))
        ax.set_yticks(range(len(pn)))
        ax.set_xticklabels(pn, rotation=90, fontsize=6)
        ax.set_yticklabels(pn, fontsize=6)
        pu.color_program_labels(ax, table)
        ax.set_title(title, fontsize=10)
        fig.colorbar(im, ax=ax, shrink=0.5, label=lab)
    fig.suptitle("Correlation of the pathway ratio between the primary programs (cells two-sided for both programs)", fontsize=11, y=0.93)
    pu.save_figure(fig, out + s + "/program_correlation.png")


def figures(out, table, order, shorts, T, figs):
    cov, gene_ref, leak_t, rel_t, by_depth, shape = (T[k] for k in ("coverage", "gene_ref", "leak", "reliability", "by_depth", "shape"))
    P = len(order)
    names = table["program"].values
    y = np.arange(P)
    note = "label colour = functional category; italic, below the dotted line = secondary programs (sparse checks)"

    # stacked coverage
    fig, axes = plt.subplots(1, len(shorts), figsize=(5.2 * len(shorts) + 2, 11), sharey=True)
    for ax, s in zip(axes, shorts):
        c = cov[cov["sample"] == s].set_index("program").loc[names[order]]
        left = np.zeros(P)
        for k in ("two_sided", "cyto_only", "nuc_only", "empty"):
            ax.barh(y, c["share_" + k], left=left, color=TYPE_COLORS[k], label=TYPE_LABEL[k])
            left += c["share_" + k].values
        ax.set_xlim(0, 1)
        ax.set_ylim(P - 0.5, -0.5)
        ax.set_xlabel("share of tumor cells")
        ax.set_title(f"{s} ({int(c['n_cells'].iloc[0]):,} cells)", fontsize=10)
        pu.style_program_axis(ax, table, order)
    axes[-1].legend(fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    fig.suptitle("Cells by the pooled counts of each program\n" + note, fontsize=10, y=0.94)
    pu.save_figure(fig, out + "coverage_stacked.png")

    # heat map of the two-sided share
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 11), sharey=True)
    for ax, col, title in ((axes[0], "share_two_sided", "two-sided share of all cells"),
                           (axes[1], "share_two_sided_of_non_empty", "two-sided share of the non-empty cells")):
        A = np.array([cov[cov["sample"] == s].set_index("program").loc[names[order], col].values for s in shorts]).T
        im = ax.imshow(A, cmap="viridis", vmin=0, vmax=1, aspect="auto")
        for i in range(P):
            for j in range(len(shorts)):
                ax.text(j, i, f"{A[i, j]:.2f}", ha="center", va="center", fontsize=6, color="w" if A[i, j] < 0.6 else "k")
        ax.set_xticks(range(len(shorts)))
        ax.set_xticklabels(shorts)
        ax.set_title(title, fontsize=9)
        pu.style_program_axis(ax, table, order)
    fig.colorbar(im, ax=axes, shrink=0.4, label="share")
    fig.suptitle("Two-sided cells (C > 0 and N > 0) per program and sample", fontsize=10, y=0.92)
    pu.save_figure(fig, out + "coverage_heatmap.png")

    # transcripts per cell
    fig, axes = plt.subplots(1, 2, figsize=(13, 11), gridspec_kw={"width_ratios": [1.1, 1]})
    ax = axes[0]
    for k, s in enumerate(shorts):
        c = cov[cov["sample"] == s].set_index("program").loc[names[order]]
        off = (k - 1) * 0.25
        ax.hlines(y + off, c["T_q25"], c["T_q75"], color=SAMPLE_COLORS[s], lw=1.2)
        ax.plot(c["T_median"], y + off, "o", ms=3, color=SAMPLE_COLORS[s], label=s)
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xticks([0, 1, 2, 5, 10, 20, 50])
    ax.set_xticklabels(["0", "1", "2", "5", "10", "20", "50"])
    ax.set_ylim(P - 0.5, -0.5)
    ax.set_xlabel("transcripts of the program per cell, T = C + N (median and quartiles)")
    ax.legend(fontsize=8, frameon=False, loc="lower right")
    pu.style_program_axis(ax, table, order)
    ax = axes[1]
    for s in shorts:
        c = cov[cov["sample"] == s]
        sec = c["tier"].values == "secondary"
        ax.scatter(c["T_mean"][~sec], c["share_two_sided"][~sec], s=14, color=SAMPLE_COLORS[s], label=s)
        ax.scatter(c["T_mean"][sec], c["share_two_sided"][sec], s=22, facecolors="none", edgecolors=SAMPLE_COLORS[s])
    lam = np.logspace(-2, 1.8, 200)
    ax.plot(lam, (1 - np.exp(-lam / 2)) ** 2, "k--", lw=0.8, label="expected: Poisson counts, even split")
    ax.set_xscale("log")
    ax.set_xlabel("mean transcripts of the program per cell")
    ax.set_ylabel("two-sided share of all cells")
    ax.legend(fontsize=8, frameon=False)
    ax.set_title("open circles: secondary programs", fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Transcripts per program and cell", fontsize=10, y=0.91)
    pu.save_figure(fig, out + "transcripts_per_cell.png")

    # single genes against programs
    fig, axes = plt.subplots(1, len(shorts), figsize=(4.6 * len(shorts), 4.3), sharey=True)
    for ax, s in zip(axes, shorts):
        g = gene_ref[(gene_ref["sample"] == s) & (gene_ref["tier"] == "primary")]
        data = [g["gene_two_sided_of_non_empty"], g["program_two_sided_of_non_empty"], g["gene_share_two_sided"], g["program_share_two_sided"]]
        bp = ax.boxplot(data, positions=[0, 1, 2.5, 3.5], widths=0.7, patch_artist=True, showfliers=False)
        for b, col in zip(bp["boxes"], ["#BBBBBB", "#55A868", "#BBBBBB", "#55A868"]):
            b.set_facecolor(col)
        for pos, d in zip([0, 1, 2.5, 3.5], data):
            ax.text(pos, 1.02, f"{np.median(d):.2f}", ha="center", fontsize=7)
        ax.set_xticks([0.5, 3])
        ax.set_xticklabels(["of the non-empty\ncells or pairs", "of all\ncells or pairs"], fontsize=8)
        ax.set_ylim(0, 1.08)
        ax.set_title(s, fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("share with a real ratio (two-sided)")
    axes[-1].legend(handles=[Patch(color="#BBBBBB", label="single genes of the program"), Patch(color="#55A868", label="program (pooled counts)")],
                    fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    fig.suptitle("Gain from grouping: share of values that are a real ratio, 46 primary programs (number = median)", fontsize=10, y=1.02)
    pu.save_figure(fig, out + "gene_vs_program.png")

    # distributions of the scores for four programs
    prim_cov = cov[cov["tier"] == "primary"].groupby("program")["share_two_sided"].mean().sort_values()
    picks = [prim_cov.index[-1], prim_cov.index[len(prim_cov) // 2], prim_cov.index[0], "Translation (compact)"]
    fig, axes = plt.subplots(len(picks), 3, figsize=(13, 2.7 * len(picks)))
    bins = {"q": np.linspace(0, 10, 41), "L": np.linspace(-3.4, 3.4, 41), "r": np.linspace(-4, 4, 41)}
    for i, prog in enumerate(picks):
        j = list(names).index(prog)
        for k, m in enumerate(pu.METRICS):
            ax = axes[i, k]
            for s in shorts:
                f = figs[s]
                v = f["S"][m][f["two"][:, j], j]
                ax.hist(v, bins=bins[m], histtype="step", density=True, color=SAMPLE_COLORS[s], lw=1.1,
                        label=f"{s}: {f['two'][:, j].mean():.0%} two-sided, skewness {skew(v):.1f}")
            ax.set_title(f"{prog}: {m}", fontsize=8)
            ax.legend(fontsize=6, frameon=False)
            ax.spines[["top", "right"]].set_visible(False)
            if i == len(picks) - 1:
                ax.set_xlabel({"q": "q = C / N (cap 10)", "L": "L = log2 q", "r": "r = log2((C + 1) / (N + 1))"}[m])
    fig.suptitle("Distribution of the three metrics on the two-sided cells (programs with the largest, median and smallest "
                 "coverage, and one secondary program)", fontsize=10, y=1.0)
    fig.tight_layout()
    pu.save_figure(fig, out + "score_distributions.png")

    # quartiles of q
    fig, axes = plt.subplots(1, len(shorts), figsize=(4.6 * len(shorts) + 2, 11), sharey=True)
    for ax, s in zip(axes, shorts):
        f = figs[s]
        qs = np.array([np.percentile(f["S"]["q"][f["two"][:, j], j], [25, 50, 75]) if f["two"][:, j].sum() > 2 else [np.nan] * 3
                       for j in order])
        ax.hlines(y, qs[:, 0], qs[:, 2], color=SAMPLE_COLORS[s], lw=1.5)
        ax.plot(qs[:, 1], y, "o", ms=3.5, color="k")
        ax.axvline(1, color="0.5", lw=0.6, ls="--")
        ax.set_xscale("log")
        ax.set_xticks([0.25, 0.5, 1, 2, 4])
        ax.set_xticklabels(["0.25", "0.5", "1", "2", "4"])
        ax.set_ylim(P - 0.5, -0.5)
        ax.set_xlabel("q = C / N on the two-sided cells\n(median and quartiles, log axis for display)")
        ax.set_title(s, fontsize=10)
        pu.style_program_axis(ax, table, order)
    fig.suptitle("Level of the pathway ratio per program and sample", fontsize=10, y=0.91)
    pu.save_figure(fig, out + "score_quantiles.png")

    # abundance leak
    conds = ["data", "null_constant", "null_cell"]
    cond_label = {"data": "data", "null_constant": "null: same ratio in every cell", "null_cell": "null: cell-wide lean only"}
    fig, axes = plt.subplots(len(SETS), len(shorts), figsize=(4.8 * len(shorts), 7.5), sharey=True)
    for i, st in enumerate(SETS):
        for k, s in enumerate(shorts):
            ax = axes[i, k]
            pos, data, cols = [], [], []
            for a, cond in enumerate(conds):
                for b, m in enumerate(pu.METRICS):
                    d = leak_t[(leak_t["sample"] == s) & (leak_t["cell_set"] == st) & (leak_t["with"] == "T") &
                               (leak_t["condition"] == cond) & (leak_t["metric"] == m) & (leak_t["tier"] == "primary")]["rho"].dropna()
                    pos.append(a * 4 + b)
                    data.append(d.values)
                    cols.append(METRIC_COLORS[m])
            bp = ax.boxplot(data, positions=pos, widths=0.75, patch_artist=True, showfliers=True, flierprops={"ms": 2})
            for bx, col in zip(bp["boxes"], cols):
                bx.set_facecolor(col)
            ax.axhline(0, color="k", lw=0.6)
            ax.set_xticks([1, 5, 9])
            ax.set_xticklabels([cond_label[c].replace(": ", ":\n") for c in conds], fontsize=7)
            ax.set_title(f"{s}, {SET_LABEL[st]}", fontsize=9)
            ax.spines[["top", "right"]].set_visible(False)
        axes[i, 0].set_ylabel("Spearman of the score with T = C + N")
    axes[0, -1].legend(handles=[Patch(color=METRIC_COLORS[m], label=m) for m in pu.METRICS], fontsize=8, frameon=False)
    fig.suptitle("Abundance leak: correlation of each metric with the transcripts of the program (46 primary programs per box)", fontsize=10, y=1.0)
    fig.tight_layout()
    pu.save_figure(fig, out + "metric_leak.png")

    # reliability
    fig, axes = plt.subplots(len(SETS), len(shorts), figsize=(4.8 * len(shorts), 7.5), sharey=True)
    for i, st in enumerate(SETS):
        for k, s in enumerate(shorts):
            ax = axes[i, k]
            pos, data, cols = [], [], []
            for a, cond in enumerate(conds):
                for b, m in enumerate(pu.METRICS):
                    d = rel_t[(rel_t["sample"] == s) & (rel_t["cell_set"] == st) & (rel_t["condition"] == cond) &
                              (rel_t["metric"] == m) & (rel_t["tier"] == "primary")]["rho"].dropna()
                    pos.append(a * 5 + b)
                    data.append(d.values)
                    cols.append(METRIC_COLORS[m])
                d = rel_t[(rel_t["sample"] == s) & (rel_t["cell_set"] == st) & (rel_t["condition"] == cond) &
                          (rel_t["metric"] == "q_given_cell") & (rel_t["tier"] == "primary")]["rho"].dropna()
                pos.append(a * 5 + 3)
                data.append(d.values)
                cols.append("#BBBBBB")
            bp = ax.boxplot(data, positions=pos, widths=0.75, patch_artist=True, showfliers=True, flierprops={"ms": 2})
            for bx, col in zip(bp["boxes"], cols):
                bx.set_facecolor(col)
            ax.axhline(0, color="k", lw=0.6)
            ax.set_xticks([1.5, 6.5, 11.5])
            ax.set_xticklabels([cond_label[c].replace(": ", ":\n") for c in conds], fontsize=7)
            ax.set_title(f"{s}, {SET_LABEL[st]}", fontsize=9)
            ax.spines[["top", "right"]].set_visible(False)
        axes[i, 0].set_ylabel("Spearman between two halves of the transcripts")
    axes[0, -1].legend(handles=[Patch(color=METRIC_COLORS[m], label=m) for m in pu.METRICS]
                       + [Patch(color="#BBBBBB", label="q given the cell-wide lean")], fontsize=7, frameon=False)
    fig.suptitle("Split-half reliability of each metric (46 primary programs per box)", fontsize=10, y=1.0)
    fig.tight_layout()
    pu.save_figure(fig, out + "metric_reliability.png")

    # selection by depth
    fig, axes = plt.subplots(1, len(shorts), figsize=(4.8 * len(shorts), 4.2), sharey=True)
    for ax, s in zip(axes, shorts):
        d = by_depth[(by_depth["sample"] == s) & (by_depth["tier"] == "primary")]
        w = d.pivot(index="depth_decile", columns="program", values="share_two_sided")
        cat = table.set_index("program")["category"]
        for prog in w.columns:
            ax.plot(w.index, w[prog], color=pu.CATEGORY_COLORS[cat[prog]], lw=0.6, alpha=0.6)
        ax.plot(w.index, w.median(axis=1), "k-", lw=2, label="median of the primary programs")
        med = d.groupby("depth_decile")["depth_median"].first()
        ax.set_xticks(range(1, 11))
        ax.set_xticklabels([f"{int(v)}" for v in med], fontsize=7, rotation=45)
        ax.set_xlabel("depth decile (median transcripts per cell)")
        ax.set_title(s, fontsize=10)
        ax.set_ylim(0, 1)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("two-sided share")
    axes[0].legend(fontsize=7, frameon=False)
    axes[-1].legend(handles=pu.category_handles(), fontsize=6, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    fig.suptitle("Selection by depth: share of two-sided cells by depth decile (one line per primary program)", fontsize=10, y=1.02)
    pu.save_figure(fig, out + "depth_selection.png")

    # per sample: correlation between programs, tissue maps
    for s in shorts:
        f = figs[s]
        plot_program_correlation(out, s, f["R"], f["R0"], names[f["prim"]], table)

        cells = f["cells"]
        fig, axes = plt.subplots(2, 2, figsize=(14, 13))
        for ax, prog in zip(axes.ravel(), MAP_PROGRAMS):
            j = list(names).index(prog)
            m = f["two"][:, j]
            frac = f["C"][m, j] / (f["C"][m, j] + f["N"][m, j])
            ax.scatter(cells["global_x"][~m], cells["global_y"][~m], s=0.15, color="#DDDDDD", linewidths=0, rasterized=True)
            lo, hi = np.percentile(frac, [5, 95])
            sc = ax.scatter(cells["global_x"][m], cells["global_y"][m], s=0.3, c=frac, cmap="coolwarm", vmin=lo, vmax=hi,
                            linewidths=0, rasterized=True)
            ax.set_aspect("equal")
            ax.invert_yaxis()
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_title(f"{prog}: {m.mean():.0%} of the cells two-sided", fontsize=10)
            fig.colorbar(sc, ax=ax, shrink=0.6, label="cytoplasmic fraction C / (C + N)")
        fig.suptitle(f"{s}: pathway ratio on the tissue, shown as the cytoplasmic fraction (same ranks as q); grey = not two-sided", fontsize=11, y=0.93)
        pu.save_figure(fig, out + s + "/tissue_maps.png")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help="20,000 cells per sample, one null draw")
    args = ap.parse_args()
    t0 = time.time()
    out = pu.step_dir(STEP, args.quick)
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)
    rng = np.random.default_rng(pu.SEED)
    table = pu.load_program_table()
    order = pu.figure_order(table)
    shorts = [pu.short(s) for s in pu.SAMPLES]

    parts, figs = {}, {}
    for sample in pu.SAMPLES:
        r = analyse(sample, table, args.quick, rng, out)
        figs[pu.short(sample)] = r.pop("fig")
        for k, v in r.items():
            parts.setdefault(k, []).append(v)
        print(f"  {pu.short(sample)}: {len(figs[pu.short(sample)]['cells']):,} cells, {time.time() - t0:.0f} s", flush=True)
    T = {k: pd.concat(v, ignore_index=True) for k, v in parts.items()}
    files = {"coverage": "coverage.csv", "by_depth": "coverage_by_depth.csv", "gene_ref": "gene_level_reference.csv",
             "rule": "metric_rule_share.csv", "shape": "metric_shape.csv", "leak": "metric_leak.csv",
             "reliability": "metric_reliability.csv", "covariates": "covariates.csv"}
    for k, f in files.items():
        T[k].to_csv(out + f, index=False)

    # review table
    cov, rel = T["coverage"], T["reliability"]
    rev = table[["program", "tier", "primary_program", "category", "panel_genes"]].copy()
    for s in shorts:
        c = cov[cov["sample"] == s].set_index("program").loc[rev["program"]]
        rev[f"two_sided_{s}"], rev[f"n_two_sided_{s}"] = c["share_two_sided"].values, c["n_two_sided"].values
        rev[f"one_sided_{s}"] = (c["share_nuc_only"] + c["share_cyto_only"]).values
        rev[f"empty_{s}"], rev[f"T_mean_{s}"] = c["share_empty"].values, c["T_mean"].values
        for st in SETS:
            x = rel[(rel["sample"] == s) & (rel["metric"] == "q") & (rel["cell_set"] == st)]
            d = x[x["condition"] == "data"].set_index("program").loc[rev["program"], "rho"].values
            n0 = x[x["condition"] == "null_cell"].set_index("program").loc[rev["program"], "rho"].values
            rev[f"reliability_q_{st}_{s}"], rev[f"reliability_q_{st}_null_cell_{s}"] = d, n0
            x = rel[(rel["sample"] == s) & (rel["metric"] == "q_given_cell") & (rel["cell_set"] == st) & (rel["condition"] == "data")]
            rev[f"reliability_q_given_cell_{st}_{s}"] = x.set_index("program").loc[rev["program"], "rho"].values
    two = rev[[f"two_sided_{s}" for s in shorts]].values
    rev["two_sided_min"] = two.min(axis=1)
    for cut in CUTS:
        rev[f"samples_below_{cut}"] = (two < cut).sum(axis=1)
    rev["samples_below_min_cells"] = (rev[[f"n_two_sided_{s}" for s in shorts]].values < (MIN_TWO_SIDED if not args.quick else 0)).sum(axis=1)
    rev.to_csv(out + "review.csv", index=False)

    figures(out, table, order, shorts, T, figs)

    # summary
    prim = cov[cov["tier"] == "primary"]
    L = [f"Pathway-level NCD analysis, step 1: coverage and metric checks ({time.strftime('%Y-%m-%d')})"
         + (" QUICK RUN" if args.quick else ""),
         "Cells: " + ", ".join(f"{s} {int(cov[cov['sample'] == s]['n_cells'].iloc[0]):,}" for s in shorts), "",
         "Coverage of the 46 primary programs (median over programs [min, max]):"]
    for s in shorts:
        c, g = prim[prim["sample"] == s], T["gene_ref"][(T["gene_ref"]["sample"] == s) & (T["gene_ref"]["tier"] == "primary")]
        one = c["share_nuc_only"] + c["share_cyto_only"]
        L.append(f"  {s}: two-sided {c['share_two_sided'].median():.2f} [{c['share_two_sided'].min():.2f}, {c['share_two_sided'].max():.2f}], "
                 f"one-sided {one.median():.2f} [{one.min():.2f}, {one.max():.2f}], empty {c['share_empty'].median():.2f} "
                 f"[{c['share_empty'].min():.2f}, {c['share_empty'].max():.2f}]; mean T {c['T_mean'].median():.1f}; "
                 f"two-sided of non-empty {c['share_two_sided_of_non_empty'].median():.2f} "
                 f"(single genes of the programs: {g['gene_two_sided_of_non_empty'].median():.2f}); "
                 f"two-sided of all cells against single genes {c['share_two_sided'].median():.2f} / {g['gene_share_two_sided'].median():.3f}; "
                 f"depth of two-sided cells / all cells {(c['depth_median_two_sided'] / c['depth_median_all']).median():.2f}")
    L += ["", "Primary programs with a two-sided share below 0.5 in at least one sample (BC / OC / CC):"]
    rp = rev[rev["tier"] == "primary"].sort_values("two_sided_min")
    for _, r in rp[rp["samples_below_0.5"] > 0].iterrows():
        L.append(f"  {r['program']:<34}" + " / ".join(f"{r[f'two_sided_{s}']:.2f}" for s in shorts)
                 + ("   below 0.25 in " + str(int(r["samples_below_0.25"])) if r["samples_below_0.25"] else ""))
    L += [f"  ({int((rp['samples_below_0.5'] > 0).sum())} of 46; below 0.25 in at least one sample: {int((rp['samples_below_0.25'] > 0).sum())})",
          "", "Secondary programs, two-sided share (BC / OC / CC):"]
    for _, r in rev[rev["tier"] == "secondary"].iterrows():
        L.append(f"  {r['program']:<42}" + " / ".join(f"{r[f'two_sided_{s}']:.2f}" for s in shorts))
    rule = T["rule"][T["rule"]["tier"] == "primary"]
    L += ["", "Two-sided cells of the primary programs: share above the cap 10 / below 1/10 / with C = N (median over programs):"]
    for s in shorts:
        x = rule[rule["sample"] == s]
        L.append(f"  {s}: {x['two_sided_above_cap'].median():.4f} / {x['two_sided_below_floor'].median():.4f} / {x['two_sided_C_equals_N'].median():.3f}")
    sh = T["shape"][T["shape"]["tier"] == "primary"]
    L += ["", "Shape on the primary programs (median over programs and samples): skewness, distinct values, share of the most frequent value"]
    for st in SETS:
        for m in pu.METRICS:
            x = sh[(sh["cell_set"] == st) & (sh["metric"] == m)]
            L.append(f"  {SET_LABEL[st]:<16}{m}: {x['skewness'].median():6.2f}  {x['distinct_values'].median():6.0f}  {x['top_value_share'].median():.3f}")
    lk = T["leak"][(T["leak"]["tier"] == "primary") & (T["leak"]["with"] == "T")]
    L += ["", "Abundance leak: Spearman of the score with T (median over the primary programs; data / null same ratio / null cell-wide lean):"]
    for st in SETS:
        for s in shorts:
            L.append(f"  {SET_LABEL[st]:<16}{s}: " + "; ".join(
                f"{m} " + " / ".join(f"{lk[(lk['cell_set'] == st) & (lk['sample'] == s) & (lk['metric'] == m) & (lk['condition'] == c)]['rho'].median():+.3f}"
                                     for c in ("data", "null_constant", "null_cell")) for m in pu.METRICS))
    rl = rel[rel["tier"] == "primary"]
    L += ["", "Split-half reliability (median over the primary programs; data / null same ratio / null cell-wide lean):"]
    for st in SETS:
        for s in shorts:
            L.append(f"  {SET_LABEL[st]:<16}{s}: " + "; ".join(
                f"{m} " + " / ".join(f"{rl[(rl['cell_set'] == st) & (rl['sample'] == s) & (rl['metric'] == m) & (rl['condition'] == c)]['rho'].median():+.3f}"
                                     for c in ("data", "null_constant", "null_cell")) for m in pu.METRICS))
    L += ["", "Split-half reliability of q given the cell-wide lean (partial Spearman given the cytoplasmic share of the cell outside "
              "the program; median over the primary programs [min, max]; data / null cell-wide lean):"]
    for st in SETS:
        for s in shorts:
            x = rl[(rl["cell_set"] == st) & (rl["sample"] == s) & (rl["metric"] == "q_given_cell")]
            d, n0 = x[x["condition"] == "data"]["rho"], x[x["condition"] == "null_cell"]["rho"]
            L.append(f"  {SET_LABEL[st]:<16}{s}: {d.median():+.3f} [{d.min():+.3f}, {d.max():+.3f}] / {n0.median():+.3f}")
        top = rl[(rl["cell_set"] == st) & (rl["metric"] == "q_given_cell") & (rl["condition"] == "data")].groupby("program")["rho"].mean().sort_values(ascending=False)
        L.append(f"  {SET_LABEL[st]}, largest (mean of the samples): " + "; ".join(f"{p} {v:.3f}" for p, v in top.head(8).items()))
    cv = T["covariates"][T["covariates"]["tier"] == "primary"]
    L += ["", "q of the two-sided cells against the cell (median Spearman over the primary programs): cytoplasmic share outside the "
              "program / nucleus share of the cell area / log depth"]
    for s in shorts:
        x = cv[cv["sample"] == s]
        L.append(f"  {s}: {x['rho_q_cell_share_outside'].median():+.3f} / {x['rho_q_nucleus_area_share'].median():+.3f} / {x['rho_q_log_depth'].median():+.3f}")
    L += ["", "Correlation of q between primary programs (median over pairs; data / null cell-wide lean):"]
    for s in shorts:
        iu = np.triu_indices(len(figs[s]["prim"]), 1)
        L.append(f"  {s}: {np.nanmedian(figs[s]['R'][iu]):+.3f} / {np.nanmedian(figs[s]['R0'][iu]):+.3f}")
    L.append(f"\nRun time {time.time() - t0:.0f} s")
    with open(out + "summary.txt", "w") as f:
        f.write("\n".join(L) + "\n")
    print("\n".join(L), flush=True)


if __name__ == "__main__":
    main()
