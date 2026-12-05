"""Gene-baseline task, step 0: baseline split of every gene per sample (plans/ncd_module_gene_baseline.md, 5.0).

Per sample (BC, OC, CC, each on its own), over all tumor cells with at least one nuclear transcript:
  1  per gene: cytoplasmic (c), nuclear (n) and total (t) transcripts, transcripts per cell, the baseline
     b = log(c / n) and the baseline share pi = c / t; flag "abundant" for at least 0.03 transcripts per cell
  2  agreement of b between two samples: Spearman and mean difference over the genes with at least 200
     transcripts in both
  3  figures: distribution of pi; the 25 most nuclear and most cytoplasmic genes; b of one sample against another
No residual, no score, no stress.

Output: output/1_exploration/ncd/module/gene_baseline/0_baseline/ (0_baseline_quick/ with --quick)
  gene_table.csv, baseline_agreement.csv, samples.csv, summary.txt,
  baseline_distribution.png, baseline_extremes.png, baseline_agreement.png

Run from this folder: python 0_baseline.py [--quick]      (local, AIVC-env; under a minute)
"""
import argparse
import itertools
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
from scipy.stats import spearmanr

MIN_T_AGREE = 200       # genes of the agreement between samples: at least this many transcripts in both
MIN_T_EXTREME = 2000    # genes of the figure of extremes: at least this many transcripts in the sample
N_EXTREME = 25
COLORS = {"BC": "#C44E52", "OC": "#4C72B0", "CC": "#55A868"}


def clean(ax):
    ax.spines[["top", "right"]].set_visible(False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="development run on a subsample of the cells")
    args = ap.parse_args()
    t0 = time.time()
    out = ru.step_dir("gene_baseline", "0_baseline", args.quick)
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)

    # 1  baselines
    tables, rows = [], []
    for i, sample in enumerate(ru.SAMPLES):
        rng = np.random.default_rng([ru.SEED, i])
        Xc, Xn, cells, genes = ru.load_counts(sample, ru.QUICK_CELLS if args.quick else None, rng)
        g = ru.gene_baseline(Xc, Xn)
        g.insert(0, "gene", genes)
        g.insert(0, "sample", ru.short(sample))
        g["abundant"] = g["per_cell"] >= ru.MIN_PER_CELL
        tables.append(g)
        rows.append({"sample": ru.short(sample), "cells": len(cells), "genes": len(genes),
                     "transcripts": int(g["t"].sum()), "cyto_share_all": g["c"].sum() / g["t"].sum(),
                     "genes_abundant": int(g["abundant"].sum()),
                     "sd_b_genes_200": g.loc[g["t"] >= MIN_T_AGREE, "b"].std(), "quick": args.quick})
        print(f"{ru.short(sample)}: {len(cells):,} cells, {int(g['t'].sum()):,} transcripts, "
              f"{int(g['abundant'].sum())} genes at {ru.MIN_PER_CELL:g} per cell", flush=True)
    gt = pd.concat(tables, ignore_index=True)
    gt.to_csv(out + "gene_table.csv", index=False)
    si = pd.DataFrame(rows)
    names = list(si["sample"])
    in_all = gt[gt["abundant"]].groupby("gene").size()
    si["genes_abundant_in_all_samples"] = int((in_all == len(names)).sum())
    si.to_csv(out + "samples.csv", index=False)

    # 2  agreement between samples
    B = gt.pivot(index="gene", columns="sample", values="b")
    T = gt.pivot(index="gene", columns="sample", values="t")
    agree = []
    for a, b in itertools.combinations(names, 2):
        keep = (T[a] >= MIN_T_AGREE) & (T[b] >= MIN_T_AGREE)
        x, y = B.loc[keep, a], B.loc[keep, b]
        agree.append({"sample_a": a, "sample_b": b, "n_genes": int(keep.sum()), "spearman": spearmanr(x, y)[0],
                      "mean_difference_b_minus_a": (y - x).mean()})
    agree = pd.DataFrame(agree)
    agree.to_csv(out + "baseline_agreement.csv", index=False)

    # 3  figures
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.2), gridspec_kw={"wspace": 0.25})
    bins = np.linspace(0, 1, 41)
    for s in names:
        x = gt[(gt["sample"] == s) & (gt["t"] >= MIN_T_AGREE)]
        axs[0].hist(x["pi"], bins=bins, histtype="step", lw=1.6, color=COLORS[s], label=f"{s}: {len(x):,} genes")
        x = x[x["abundant"]]
        axs[1].hist(x["pi"], bins=bins, histtype="step", lw=1.6, color=COLORS[s], label=f"{s}: {len(x):,} genes")
    axs[0].set_title(f"genes with at least {MIN_T_AGREE} transcripts", fontsize=10)
    axs[1].set_title(f"genes with at least {ru.MIN_PER_CELL:g} transcripts per cell", fontsize=10)
    for ax in axs:
        ax.set_xlabel("baseline share pi of a gene (cytoplasmic / all transcripts)")
        ax.set_ylabel("genes")
        ax.legend(frameon=False, fontsize=8)
        clean(ax)
    fig.suptitle("Gene baselines: distribution of the cytoplasmic share over the genes, per sample", fontsize=11)
    ru.save_figure(fig, out + "baseline_distribution.png")

    fig, axs = plt.subplots(1, len(names), figsize=(4.6 * len(names), 9))
    for ax, s in zip(axs, names):
        x = gt[(gt["sample"] == s) & (gt["t"] >= MIN_T_EXTREME)].sort_values("pi")
        x = pd.concat([x.head(N_EXTREME), x.tail(N_EXTREME)])
        y = np.arange(len(x))
        ax.barh(y, x["pi"], color=np.where(y < N_EXTREME, "#4C72B0", "#C44E52"))
        ax.set_yticks(y)
        ax.set_yticklabels(x["gene"], fontsize=6.5)
        ax.axvline(si.loc[si["sample"] == s, "cyto_share_all"].iloc[0], color="k", lw=0.8, ls=":")
        ax.set_xlim(0, 1)
        ax.set_xlabel("baseline share pi")
        ax.set_title(f"{s}", fontsize=10)
        clean(ax)
    fig.suptitle(f"The {N_EXTREME} most nuclear (blue) and most cytoplasmic (red) genes among genes with at least "
                 f"{MIN_T_EXTREME} transcripts (dotted: share over all transcripts of the sample)", fontsize=10, y=0.92)
    ru.save_figure(fig, out + "baseline_extremes.png")

    pairs = list(itertools.combinations(names, 2))
    fig, axs = plt.subplots(1, len(pairs), figsize=(4.6 * len(pairs), 4.4))
    for ax, (a, b) in zip(np.atleast_1d(axs), pairs):
        keep = (T[a] >= MIN_T_AGREE) & (T[b] >= MIN_T_AGREE)
        ax.scatter(B.loc[keep, a], B.loc[keep, b], s=3, alpha=0.35, color="#555555", lw=0, rasterized=True)
        lim = [-3.6, 1.6]
        ax.plot(lim, lim, color="k", lw=0.8, ls=":")
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        r = agree[(agree["sample_a"] == a) & (agree["sample_b"] == b)].iloc[0]
        ax.set_title(f"{a} against {b}: Spearman {r['spearman']:.2f}, {r['n_genes']:,} genes", fontsize=10)
        ax.set_xlabel(f"baseline b = log(c / n), {a}")
        ax.set_ylabel(f"baseline b, {b}")
        clean(ax)
    fig.suptitle(f"Agreement of the gene baselines between samples (genes with at least {MIN_T_AGREE} transcripts in both)",
                 fontsize=11)
    ru.save_figure(fig, out + "baseline_agreement.png")

    # summary
    tri = lambda col, fmt: " / ".join(fmt.format(v) for v in si[col])
    L = [f"Gene-baseline task, step 0: gene baselines ({time.strftime('%Y-%m-%d')}){' -- QUICK RUN' if args.quick else ''}",
         "Values in the order " + " / ".join(names) + ".",
         "  tumor cells: " + tri("cells", "{:,}"),
         "  protein-coding genes: " + tri("genes", "{:,}"),
         "  transcripts: " + tri("transcripts", "{:,}"),
         "  cytoplasmic share of all transcripts: " + tri("cyto_share_all", "{:.3f}"),
         f"  genes with at least {ru.MIN_PER_CELL:g} transcripts per cell: " + tri("genes_abundant", "{:,}")
         + f"; in all samples: {si['genes_abundant_in_all_samples'].iloc[0]:,}",
         f"  SD of b over the genes with at least {MIN_T_AGREE} transcripts: " + tri("sd_b_genes_200", "{:.2f}"),
         "", f"Agreement of b between samples, genes with at least {MIN_T_AGREE} transcripts in both (Spearman; genes; mean difference b - a):"]
    for _, r in agree.iterrows():
        L.append(f"  {r['sample_a']}-{r['sample_b']}: {r['spearman']:.3f}; {r['n_genes']:,}; "
                 f"{r['mean_difference_b_minus_a']:+.2f}")
    L.append(f"\nRun time {time.time() - t0:.0f} s")
    open(out + "summary.txt", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
