"""Gene-baseline task, step 1: NCD scores of the curated programs and of single genes in every tumor cell, and their
comparison with the plain NCD ratio (plans/ncd_module_gene_baseline.md, 5.1). Single cells only: no pooling over
neighbouring cells. No stress score is read.

Per sample (BC, OC, CC), all tumor cells, gene baselines from all cells:
  features   the 46 primary curated programs (counts and residuals summed over the genes of a program; primary
             analysis), the abundant single genes (at least 0.03 transcripts per cell; check), the lean (all genes)
  scores     residual-based z and delta; the plain ratio C / N with the rules of the raw-ratio analysis, as log2
  class      of every cell for a feature: empty, nucleus only, cytoplasm only, two-sided
  per feature: shares of the classes; share of rule values of the ratio (empty or one-sided); agreement between two
             halves of the transcripts (Spearman over the cells) of z and of the log2 ratio; programs also: Spearman
             of z with the lean and with the transcripts of the program in the cell

Output: output/1_exploration/ncd/module/gene_baseline/1_scores/ (1_scores_quick/ with --quick)
  <sample>_scores.npz   cells, programs, z and delta (cells x programs), lean_z, lean_delta, depth
  program_table.csv, gene_table.csv, level_summary.csv, summary.txt
  classes.png, ratio_vs_residual.png, agreement.png, program_scores.png

Run from this folder: python 1_scores.py [--quick]      (local, AIVC-env; 5 min, 1 min with --quick)
"""
import argparse
import os
import shutil
import sys
import time

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "shared"))

import residual_utils as ru      # first: it sets the non-interactive matplotlib backend

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata

GENE_BLOCK = 150                              # single genes handled at a time (dense cells x genes arrays)
WEAK = 0.1                                    # a program is marked weak below this agreement of z between the halves
BINS_L = np.linspace(-3.4, 3.4, 69)           # histogram of the log2 ratio (rule values at -3.32, 0, +3.32)
BINS_Z = np.linspace(-6, 6, 121)              # histogram of z (values beyond are drawn at the limit)
CLASS_COLORS = ["#BBBBBB", "#4C72B0", "#C44E52", "#55A868"]     # empty, nucleus only, cytoplasm only, two-sided


def spearman_columns(A, B):
    """Spearman correlation of every column of A with the same column of B (nan for a constant column)."""
    Ra = rankdata(A, axis=0).astype(np.float64)
    Rb = rankdata(B, axis=0).astype(np.float64)
    Ra -= Ra.mean(axis=0)
    Rb -= Rb.mean(axis=0)
    den = np.sqrt((Ra ** 2).sum(axis=0) * (Rb ** 2).sum(axis=0))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, (Ra * Rb).sum(axis=0) / den, np.nan)


def feature_sums(Xc, Xn, pi, M):
    """Dense sums over the genes of every feature (M: genes x features): C, N, sum of e, sum of v (cells x features)."""
    E, V = ru.residuals(Xc, Xn, pi)
    dense = lambda X: np.asarray((X @ M).todense())
    return dense(Xc.astype(np.float64)), dense(Xn.astype(np.float64)), dense(E), dense(V)


def class_histograms(L, z, cls):
    """Counts of the log2 ratio and of z in their bins, per class (4 x bins each)."""
    hl = np.array([np.histogram(L[cls == k], BINS_L)[0] for k in range(4)])
    hz = np.array([np.histogram(np.clip(z[cls == k], BINS_Z[0], BINS_Z[-1]), BINS_Z)[0] for k in range(4)])
    return hl, hz


def describe(C, N, se, sv, halves):
    """Rows of the feature table from dense arrays (cells x features): class shares, median transcripts, agreement
    between the halves of z and of the log2 ratio; and the histograms by class. halves: the same four arrays for
    each half."""
    L, cls = ru.plain_ratio(C, N)
    z = ru.scores(se, sv)[0]
    out = {f"share_{name.replace(' ', '_')}": (cls == k).mean(axis=0) for k, name in enumerate(ru.CLASSES)}
    out["share_rule_value"] = (cls != 3).mean(axis=0)
    out["median_transcripts"] = np.median(C + N, axis=0)
    (C1, N1, se1, sv1), (C2, N2, se2, sv2) = halves
    out["agree_z"] = spearman_columns(ru.scores(se1, sv1)[0], ru.scores(se2, sv2)[0])
    out["agree_ratio"] = spearman_columns(ru.plain_ratio(C1, N1)[0], ru.plain_ratio(C2, N2)[0])
    return out, z, class_histograms(L, z, cls)


def analyse(i_sample, quick, out):
    sample = ru.SAMPLES[i_sample]
    s = ru.short(sample)
    rng = np.random.default_rng([ru.SEED, i_sample])
    Xc, Xn, cells, genes = ru.load_counts(sample, ru.QUICK_CELLS if quick else None, rng)
    base = ru.gene_baseline(Xc, Xn)
    pi = base["pi"].values
    (H1c, H1n), (H2c, H2n) = ru.thin(Xc, Xn, rng)
    depth = np.asarray((Xc + Xn).sum(axis=1)).ravel()

    # programs (primary analysis) and the lean
    names, M = ru.load_programs(genes)
    P = feature_sums(Xc, Xn, pi, M)
    rows, zP, histP = describe(*P, [feature_sums(H1c, H1n, pi, M), feature_sums(H2c, H2n, pi, M)])
    deltaP = ru.scores(P[2], P[3])[1]
    ones = sparse.csr_matrix(np.ones((len(genes), 1)))
    A = feature_sums(Xc, Xn, pi, ones)
    lean_z, lean_delta = (x.ravel() for x in ru.scores(A[2], A[3]))
    lean_agree = spearman_columns(ru.scores(*feature_sums(H1c, H1n, pi, ones)[2:])[0],
                                  ru.scores(*feature_sums(H2c, H2n, pi, ones)[2:])[0])[0]
    T = P[0] + P[1]
    prog = pd.DataFrame({"sample": s, "program": names, "genes": np.asarray(M.sum(axis=0)).ravel().astype(int), **rows,
                         "rho_lean": spearman_columns(zP, np.repeat(lean_z[:, None], len(names), axis=1)),
                         "rho_transcripts": spearman_columns(zP, T)})
    prog["weak"] = prog["agree_z"] < WEAK
    np.savez_compressed(out + f"{s}_scores.npz", cells=cells, programs=np.array(names), z=zP.astype(np.float32),
                        delta=deltaP.astype(np.float32), lean_z=lean_z.astype(np.float32),
                        lean_delta=lean_delta.astype(np.float32), depth=depth.astype(np.int32))

    # single genes (check), in blocks
    cols = np.where(base["per_cell"].values >= ru.MIN_PER_CELL)[0]
    parts, histG = [], None
    for start in range(0, len(cols), GENE_BLOCK):
        idx = cols[start:start + GENE_BLOCK]

        def sums(Yc, Yn):
            Yc, Yn = Yc[:, idx], Yn[:, idx]
            E, V = ru.residuals(Yc, Yn, pi[idx])
            return tuple(np.asarray(X.todense(), dtype=np.float64) for X in (Yc, Yn, E, V))

        r, _, h = describe(*sums(Xc, Xn), [sums(H1c, H1n), sums(H2c, H2n)])
        parts.append(pd.DataFrame({"sample": s, "gene": genes[idx], "per_cell": base["per_cell"].values[idx], **r}))
        histG = h if histG is None else (histG[0] + h[0], histG[1] + h[1])
    gene = pd.concat(parts, ignore_index=True)
    info = {"sample": s, "cells": len(cells), "programs": len(names), "genes": len(cols), "lean_agree_z": lean_agree}
    return prog, gene, info, {"programs": histP, "single genes": histG}


def figures(prog, gene, hists, names, out):
    clean = lambda ax: ax.spines[["top", "right"]].set_visible(False)
    share_cols = [f"share_{c.replace(' ', '_')}" for c in ru.CLASSES]

    # 1  classes: programs (sorted by the two-sided share) and the typical single gene
    fig, axs = plt.subplots(1, len(names), figsize=(7.2 * len(names), 9.5), gridspec_kw={"wspace": 0.75})
    for ax, s in zip(axs, names):
        p = prog[prog["sample"] == s].sort_values("share_two-sided")
        g = gene[gene["sample"] == s][share_cols].mean()
        labels = list(p["program"]) + ["", f"single genes (mean of {(gene['sample'] == s).sum():,})"]
        vals = np.vstack([p[share_cols].values, np.full(4, np.nan), g.values])
        left = np.zeros(len(vals))
        for k, c in enumerate(ru.CLASSES):
            ax.barh(np.arange(len(vals)), vals[:, k], left=left, color=CLASS_COLORS[k], label=c)
            left += np.nan_to_num(vals[:, k])
        ax.set_yticks(np.arange(len(vals)))
        ax.set_yticklabels(labels, fontsize=6.5)
        ax.set_xlim(0, 1)
        ax.set_xlabel("share of the tumor cells")
        ax.set_title(s, fontsize=10)
        clean(ax)
    handles, labels = axs[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, fontsize=9, loc="lower center", ncol=4, bbox_to_anchor=(0.5, 0.03))
    fig.suptitle("Class of a tumor cell for a feature: where the plain ratio has a real value (two-sided) and where it is "
                 "set by a rule (empty, one-sided)", fontsize=11, y=0.93)
    ru.save_figure(fig, out + "classes.png")

    # 2  distribution of the plain ratio and of z by class, programs and single genes
    fig, axs = plt.subplots(4, len(names), figsize=(5.2 * len(names), 12.5))
    for j, s in enumerate(names):
        for r, (level, which, bins, xlabel) in enumerate((
                ("programs", 0, BINS_L, "log2 of the plain ratio C / N"),
                ("programs", 1, BINS_Z, "residual-based score z"),
                ("single genes", 0, BINS_L, "log2 of the plain ratio c / n"),
                ("single genes", 1, BINS_Z, "residual-based score z"))):
            ax = axs[r, j]
            h = hists[s][level][which].astype(float)
            h /= h.sum()
            bottom = np.zeros(h.shape[1])
            for k, c in enumerate(ru.CLASSES):
                ax.bar(bins[:-1], h[k], width=np.diff(bins), align="edge", bottom=bottom, color=CLASS_COLORS[k],
                       label=f"{c}: {h[k].sum():.0%}")
                bottom += h[k]
            ax.set_yscale("log")
            ax.set_xlabel(xlabel, fontsize=8)
            ax.set_ylabel("share of the cell-feature pairs")
            ax.set_title(f"{s}, {level}", fontsize=10)
            ax.legend(frameon=False, fontsize=7, loc="upper right", bbox_to_anchor=(1.0, 1.0), handlelength=1.2)
            ax.set_ylim(1e-5, 30)
            clean(ax)
    fig.suptitle("Plain ratio against residual-based score: distribution over all pairs of a cell and a feature, by class "
                 "of the cell (log scale; stacked).\nRule values of the log2 ratio: -3.32 nucleus only, 0 empty, "
                 "+3.32 cytoplasm only; z beyond 6 in size is drawn at the limit", fontsize=11, y=1.0)
    fig.tight_layout()
    ru.save_figure(fig, out + "ratio_vs_residual.png")

    # 3  agreement between halves: z against the plain ratio, programs and single genes
    fig, axs = plt.subplots(1, len(names), figsize=(4.8 * len(names), 4.6))
    for ax, s in zip(axs, names):
        p, g = prog[prog["sample"] == s], gene[gene["sample"] == s]
        ax.scatter(g["agree_ratio"], g["agree_z"], s=4, color="#999999", alpha=0.35, lw=0, rasterized=True,
                   label=f"single genes ({len(g):,})")
        ax.scatter(p["agree_ratio"], p["agree_z"], s=26, color="#C44E52", lw=0, label=f"programs ({len(p)})")
        lim = [-0.05, max(0.6, float(p[["agree_z", "agree_ratio"]].max().max()) + 0.05)]
        ax.plot(lim, lim, color="k", lw=0.8, ls=":")
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        ax.set_xlabel("agreement between halves, log2 plain ratio")
        ax.set_ylabel("agreement between halves, residual-based z")
        ax.set_title(s, fontsize=10)
        ax.legend(frameon=False, fontsize=8, loc="upper left")
        clean(ax)
    fig.suptitle("Agreement of a score between two halves of the transcripts (Spearman over the tumor cells); "
                 "above the dotted line the residual-based score agrees better", fontsize=10.5)
    ru.save_figure(fig, out + "agreement.png")

    # 4  programs: agreement of z, relation to the lean and to the transcripts of the program
    order = prog.groupby("program")["agree_z"].mean().sort_values().index
    fig, axs = plt.subplots(1, 3, figsize=(13, 9.5), sharey=True)
    colors = {"BC": "#C44E52", "OC": "#4C72B0", "CC": "#55A868"}
    for ax, (col, title) in zip(axs, (("agree_z", "agreement of z between halves"), ("rho_lean", "Spearman of z with the lean"),
                                      ("rho_transcripts", "Spearman of z with the transcripts of the program"))):
        for s in names:
            p = prog[prog["sample"] == s].set_index("program").reindex(order)
            ax.scatter(p[col], np.arange(len(order)), s=22, color=colors[s], label=s, lw=0)
        ax.axvline(0, color="k", lw=0.6)
        if col == "agree_z":
            ax.axvline(WEAK, color="k", lw=0.8, ls="--")
        ax.set_title(title, fontsize=10)
        ax.grid(axis="y", lw=0.3, alpha=0.5)
        clean(ax)
    axs[0].set_yticks(np.arange(len(order)))
    axs[0].set_yticklabels(order, fontsize=7)
    axs[0].legend(frameon=False, fontsize=8, loc="lower right")
    fig.suptitle(f"Residual-based score z of the curated programs in single tumor cells (dashed: {WEAK:g}, below it a program is marked weak)",
                 fontsize=11, y=0.93)
    ru.save_figure(fig, out + "program_scores.png")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="development run on a subsample of the cells")
    args = ap.parse_args()
    t0 = time.time()
    out = ru.step_dir("gene_baseline", "1_scores", args.quick)
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)

    progs, genes, infos, hists = [], [], [], {}
    for i in range(len(ru.SAMPLES)):
        p, g, info, h = analyse(i, args.quick, out)
        progs.append(p)
        genes.append(g)
        infos.append(info)
        hists[info["sample"]] = h
        print(f"{info['sample']}: {info['cells']:,} cells, {info['programs']} programs, {info['genes']} single genes; "
              f"{time.time() - t0:.0f} s", flush=True)
    prog, gene, info = pd.concat(progs, ignore_index=True), pd.concat(genes, ignore_index=True), pd.DataFrame(infos)
    names = list(info["sample"])
    prog.to_csv(out + "program_table.csv", index=False)
    gene.to_csv(out + "gene_table.csv", index=False)

    cols = ["share_empty", "share_nucleus_only", "share_cytoplasm_only", "share_two-sided", "share_rule_value",
            "median_transcripts", "agree_z", "agree_ratio"]
    level = pd.DataFrame([{"sample": s, "level": name, "features": int((x["sample"] == s).sum()),
                           **x.loc[x["sample"] == s, cols].median()}
                          for s in names for name, x in (("programs", prog), ("single genes", gene))])
    level.to_csv(out + "level_summary.csv", index=False)
    figures(prog, gene, hists, names, out)

    tri = lambda f: " / ".join(f(s) for s in names)
    med = lambda lv, c: tri(lambda s: f"{level[(level['sample'] == s) & (level['level'] == lv)][c].iloc[0]:.3f}")
    L = [f"Gene-baseline task, step 1: scores ({time.strftime('%Y-%m-%d')}){' -- QUICK RUN' if args.quick else ''}",
         "Single tumor cells, no pooling over neighbours. Values in the order " + " / ".join(names) + ".",
         "  cells: " + tri(lambda s: f"{info.set_index('sample').loc[s, 'cells']:,}") + f"; programs: {info['programs'].iloc[0]}; single genes: "
         + tri(lambda s: f"{info.set_index('sample').loc[s, 'genes']:,}"),
         "  lean (all genes), agreement of z between halves: " + tri(lambda s: f"{info.set_index('sample').loc[s, 'lean_agree_z']:.3f}"),
         "", "Median over the features, programs | single genes:"]
    for c, label in (("share_empty", "share of cells empty"), ("share_nucleus_only", "share nucleus only"),
                     ("share_cytoplasm_only", "share cytoplasm only"), ("share_two-sided", "share two-sided"),
                     ("share_rule_value", "share where the plain ratio is a rule value"),
                     ("median_transcripts", "median transcripts per cell"),
                     ("agree_z", "agreement between halves, residual-based z"),
                     ("agree_ratio", "agreement between halves, log2 plain ratio")):
        L.append(f"  {label}: {med('programs', c)} | {med('single genes', c)}")
    better = lambda x: tri(lambda s: f"{int((x[x['sample'] == s]['agree_z'] > x[x['sample'] == s]['agree_ratio']).sum())} of {(x['sample'] == s).sum()}")
    L += ["", "Features where z agrees better between the halves than the plain ratio: programs " + better(prog)
          + "; single genes " + better(gene),
          f"Programs marked weak (agreement of z below {WEAK:g}): " + tri(lambda s: str(int(prog[prog['sample'] == s]['weak'].sum()))),
          "Programs, range over the programs: agreement of z " + tri(lambda s: "{:.2f} to {:.2f}".format(*prog[prog['sample'] == s]['agree_z'].agg(['min', 'max'])))
          + "; Spearman of z with the lean " + tri(lambda s: "{:.2f} to {:.2f}".format(*prog[prog['sample'] == s]['rho_lean'].agg(['min', 'max'])))
          + "; with the transcripts of the program " + tri(lambda s: "{:+.2f} to {:+.2f}".format(*prog[prog['sample'] == s]['rho_transcripts'].agg(['min', 'max']))),
          f"\nRun time {time.time() - t0:.0f} s"]
    open(out + "summary.txt", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
