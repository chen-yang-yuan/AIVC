"""Module-level NCD analysis, step 0: gene baselines and gene-level residuals at rung 0
(plans/ncd_module_exploration.md, sections 3, 4, 8 and 13.1). No stress score is read and no module is found.

Per sample, on its own (BC, OC, CC); cells: tumor cells with at least one nuclear transcript; genes: the 4972
protein-coding panel genes. c = cytoplasmic count, n = nuclear count, t = c + n of a gene in a cell.

A  Baseline of every gene: pi_g = c / t over the cells of the sample, b_g = log(c / n). Agreement of b_g between
   the samples.
B  Gene-level NCD at rung 0 (expected fraction pi_g): residual e = c - t pi_g, variance v = t pi_g (1 - pi_g),
   summed over a unit; delta = sum e / sum v (log odds ratio, one step), z = sum e / sqrt(sum v). Units: the single
   cell (0 neighbours) and the cell with its 10, 20 and 50 nearest tumor cells. The statistics are evaluated on
   the units of N_ANCHOR random anchor cells per sample; a unit is built from all cells, and the baselines, the cell
   shifts, the nulls and the tissue maps use all cells. The anchors limit memory and time only. Per gene and unit
   size:
     excess variance   mean of z^2 over the units with transcripts (1 = counting noise)
     reliability       Spearman between two halves of the transcripts. rel_delta, rel_z: of delta and of z over the
                       units in which both halves have transcripts of the gene (share_both_halves; this set of
                       units changes with the unit size). rel_z_all: of z over all units, with z = 0 for a half
                       without transcripts of the gene; this is the matrix a module search reads, and it is
                       comparable between unit sizes
     lean              Spearman of delta with the all-gene component of the unit, the gene itself left out
   for three data sets:
     data        the observed counts
     null_gene   null (i), no NCD: c redrawn from Binomial(t, pi_g)
     null_lean   null (ii), lean only: c redrawn from Binomial(t, expit(b_g + a_i)), a_i = one shift per cell
                 (maximum likelihood, module_utils.fit_cell_shift). What the all-gene component alone gives.
   Every data set is scored with its own gene baselines; the halves of a data set use the baselines of that data
   set. One split into halves and one draw of each null (random stream: SEED, index of the sample, STREAM).
C  Gene cut-off: genes above each candidate cut-off (mean transcripts per cell), in the sample and in all three
   samples, and their median reliability against the nulls. The module search of step 1 uses the genes with at
   least 0.03 transcripts per cell in the sample (decided by the user on these tables; checks 0.02 and 0.05).
D  All-gene component: delta over all genes of a unit; reliability, Spearman with the nucleus share of the cell
   area, the depth and the cytoplasmic share of the cell's transcripts.

Run from this folder (AIVC-env):  python 0_baseline.py [--quick]
Output: output/1_exploration/ncd/module/0_baseline/ (emptied first; --quick: 0_baseline_quick/)
  gene_table.csv, gene_units.csv, baseline_agreement.csv, reliability_summary.csv, cutoff_curve.csv,
  allgene.csv, samples.csv, summary.txt
  baseline_distribution.png, baseline_extremes.png, baseline_agreement.png, excess_variance.png,
  reliability_by_unit.png, reliability_vs_abundance.png, cutoff_curve.png, allgene_component.png
  <sample>/tissue_maps.png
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
from matplotlib.lines import Line2D

import module_utils as mu

pu = mu.pu
STEP = "0_baseline"
N_ANCHOR = 40000          # anchor cells per sample for the unit statistics (quick run: 5000)
BLOCK = 250               # genes per block
MIN_UNITS = 50            # a Spearman value needs at least this many units
K = mu.MAIN_NEIGHBOURS
DATASETS = ["data", "null_gene", "null_lean"]
DATA_LABEL = {"data": "data", "null_gene": "null (i): no NCD", "null_lean": "null (ii): lean only"}
DATA_COLOR = {"data": "#C44E52", "null_gene": "#8C8C8C", "null_lean": "#4C72B0"}
CLASS_EDGES = [0, 0.01, 0.03, 0.1, 0.3, np.inf]      # mean transcripts of the gene per cell
CLASS_NAMES = ["< 0.01", "0.01 to 0.03", "0.03 to 0.1", "0.1 to 0.3", ">= 0.3"]
CLASS_COLORS = ["#BBBBBB", "#A6CEE3", "#66A9C9", "#1F78B4", "#08306B"]
CUTOFFS = [0, 0.005, 0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5]
MIN_T_AGREE = 200         # baseline agreement and extremes: genes with at least this many transcripts in the sample
N_MAP_GENES = 6
MAP_MIN_MEAN = 0.1        # tissue maps: genes with at least this many transcripts per cell
STREAM = 0


def abundance_class(mean_per_cell):
    return np.array(CLASS_NAMES)[np.clip(np.digitize(mean_per_cell, CLASS_EDGES) - 1, 0, len(CLASS_NAMES) - 1)]


def unit_stats(Ws, sets):
    """Per gene and unit size the statistics of part B for one data set. Ws: {k: units x cells}; sets: the residual
    and variance matrices of the full counts and of the two halves. Returns a DataFrame (gene index, neighbours)
    and, per unit size, delta and z of the all-gene component and delta of its two halves."""
    (E, V), (E1, V1), (E2, V2) = sets
    n_genes = E.shape[1]
    rows, allgene = [], {}
    tot = [np.asarray(M.sum(axis=1)) for M in (E, V, E1, V1, E2, V2)]     # per cell, all genes
    for k, W in Ws.items():
        EA, VA, EA1, VA1, EA2, VA2 = (np.asarray(W @ x).ravel() for x in tot)
        dA, zA = mu.unit_ncd(EA, VA)
        allgene[k] = {"delta": dA, "z": zA, "half1": mu.unit_ncd(EA1, VA1)[0], "half2": mu.unit_ncd(EA2, VA2)[0]}
        for start in range(0, n_genes, BLOCK):
            cols = np.arange(start, min(start + BLOCK, n_genes))
            SE, SV = mu.unit_sums(W, E, cols), mu.unit_sums(W, V, cols)
            D, Z = mu.unit_ncd(SE, SV)
            D1, Z1 = mu.unit_ncd(mu.unit_sums(W, E1, cols), mu.unit_sums(W, V1, cols))
            D2, Z2 = mu.unit_ncd(mu.unit_sums(W, E2, cols), mu.unit_sums(W, V2, cols))
            rest_d, _ = mu.unit_ncd(EA[:, None] - SE, VA[:, None] - SV)        # all other genes of the unit
            for j, g in enumerate(cols):
                r = {"g": g, "neighbours": k, "exvar": np.nan, "share_units": 0.0, "rel_delta": np.nan,
                     "rel_z": np.nan, "rel_z_all": np.nan, "share_both_halves": 0.0, "lean_rho": np.nan}
                ok = np.isfinite(D[:, j])
                r["share_units"] = float(ok.mean())
                if ok.sum() >= MIN_UNITS:
                    r["exvar"] = float((SE[ok, j] ** 2 / SV[ok, j]).mean())
                    rest = ok & np.isfinite(rest_d[:, j])
                    if rest.sum() >= MIN_UNITS:
                        r["lean_rho"] = pu.spearman(D[rest, j], rest_d[rest, j])
                h1, h2 = np.isfinite(Z1[:, j]), np.isfinite(Z2[:, j])
                both = h1 & h2
                r["share_both_halves"] = float(both.mean())
                if min(h1.sum(), h2.sum()) >= MIN_UNITS:
                    r["rel_z_all"] = pu.spearman(np.where(h1, Z1[:, j], 0.0), np.where(h2, Z2[:, j], 0.0))
                if both.sum() >= MIN_UNITS:
                    r["rel_delta"] = pu.spearman(D1[both, j], D2[both, j])
                    r["rel_z"] = pu.spearman(Z1[both, j], Z2[both, j])
                rows.append(r)
    return pd.DataFrame(rows), allgene


def tissue_values(cells, genes, base, E, V, tab):
    """Values of the tissue maps on all cells, units of K neighbours, from the residuals of the data: the all-gene
    component, and delta of the N_MAP_GENES genes with the most reliable NCD (rel_z_all) among the genes with at
    least MAP_MIN_MEAN transcripts per cell."""
    W, _ = mu.unit_matrix(cells, K)
    ea, va = np.asarray(W @ np.asarray(E.sum(axis=1))).ravel(), np.asarray(W @ np.asarray(V.sum(axis=1))).ravel()
    x = tab[tab["neighbours"] == K]
    top = x[base["mean_per_cell"].values[x["g"].values] >= MAP_MIN_MEAN].nlargest(N_MAP_GENES, "rel_z_all")
    gi = top["g"].tolist()
    d_gene, _ = mu.unit_ncd(mu.unit_sums(W, E, gi), mu.unit_sums(W, V, gi))
    return {"allgene": ea / va, "genes": list(genes[gi]), "rel": list(top["rel_z_all"]), "d_gene": d_gene}


def analyse(sample, i_sample, quick, out):
    rng = np.random.default_rng([mu.SEED, i_sample, STREAM])
    s = mu.short(sample)
    t0 = time.time()
    Xc, Xn, cells, genes = mu.load_sample(sample, mu.QUICK_CELLS if quick else None, rng)
    n_cells = len(cells)
    os.makedirs(out + s, exist_ok=True)

    # A: baseline
    base = mu.gene_baseline(Xc, Xn)
    base.insert(0, "gene", genes)
    base.insert(0, "sample", s)
    base["mean_per_cell"] = base["t"] / n_cells
    base["abundance_class"] = abundance_class(base["mean_per_cell"].values)
    pi_sample = base["c"].sum() / base["t"].sum()

    # units on anchor cells
    anchors = np.sort(rng.choice(n_cells, min(n_cells, 5000 if quick else N_ANCHOR), replace=False))
    Ws, radius = {}, {}
    for k in mu.UNIT_SIZES:
        Ws[k], radius[k] = mu.unit_matrix(cells, k, anchors)

    # the three data sets, each with its halves and its own baselines
    a_cell, b_joint = mu.fit_cell_shift(Xc, Xn)
    counts = {"data": (Xc, Xn),
              "null_gene": mu.null_counts(Xc, Xn, base["b"].values, rng),
              "null_lean": mu.null_counts(Xc, Xn, b_joint, rng, a_cell)}
    parts, allg, fig = [], [], {}
    for name, (Yc, Yn) in counts.items():
        b = mu.gene_baseline(Yc, Yn)["b"].values
        (H1c, H1n), (H2c, H2n) = mu.thin(Yc, Yn, rng)
        sets = (mu.residuals(Yc, Yn, b), mu.residuals(H1c, H1n, b), mu.residuals(H2c, H2n, b))
        tab, ag = unit_stats(Ws, sets)
        ca = cells.iloc[anchors]
        for k, d in ag.items():
            fin = np.isfinite(d["delta"])
            both = np.isfinite(d["half1"]) & np.isfinite(d["half2"])
            allg.append({"sample": s, "dataset": name, "neighbours": k, "radius_um": radius[k],
                         "sd_delta": float(np.nanstd(d["delta"])), "exvar": float(np.nanmean(d["z"] ** 2)),
                         "reliability": pu.spearman(d["half1"][both], d["half2"][both]),
                         "rho_nucleus_area_share": pu.spearman(d["delta"][fin], ca["nucleus_area_share"].values[fin]),
                         "rho_log_depth": pu.spearman(d["delta"][fin], ca["log_depth"].values[fin]),
                         "rho_cyto_share": pu.spearman(d["delta"][fin], ca["cyto_share"].values[fin])})
        if name == "data":
            fig = {"cells": cells, "anchors": anchors, "allgene_cell": ag[0]["delta"],
                   **tissue_values(cells, genes, base, *sets[0], tab)}
        tab.insert(0, "dataset", name)
        parts.append(tab)
        print(f"    {s} {name}: {time.time() - t0:.0f} s", flush=True)
        del sets
    units = pd.concat(parts, ignore_index=True)
    units.insert(0, "gene", genes[units.pop("g").values])
    units.insert(0, "sample", s)
    units = units.merge(base[["gene", "t", "mean_per_cell", "abundance_class"]], on="gene")

    info = {"sample": s, "cells": n_cells, "anchors": len(anchors), "transcripts": int(base["t"].sum()),
            "genes_with_transcripts": int((base["t"] > 0).sum()), "pi_sample": float(pi_sample),
            "b_sample": float(np.log(pi_sample / (1 - pi_sample))),
            "sd_b_genes": float(base.loc[base["t"] >= MIN_T_AGREE, "b"].std()),
            "rho_pi_abundance": pu.spearman(base.loc[base["t"] >= MIN_T_AGREE, "pi"].values, base.loc[base["t"] >= MIN_T_AGREE, "t"].values),
            "sd_cell_shift": float(np.std(a_cell[np.abs(a_cell) < mu.A_LIMIT])),
            **{f"radius_k{k}": radius[k] for k in mu.UNIT_SIZES if k}}
    return base, units, pd.DataFrame(allg), info, fig


def running_median(x, y, n_bins=25):
    ok = np.isfinite(x) & np.isfinite(y) & (x > 0)
    if ok.sum() < n_bins * 4:
        return np.array([]), np.array([])
    edges = np.quantile(np.log10(x[ok]), np.linspace(0, 1, n_bins + 1))
    idx = np.clip(np.digitize(np.log10(x[ok]), edges[1:-1]), 0, n_bins - 1)
    return (10 ** np.array([np.log10(x[ok])[idx == i].mean() for i in range(n_bins)]),
            np.array([np.median(y[ok][idx == i]) for i in range(n_bins)]))


def figures(out, shorts, genes_tab, wide, units, agree, summary, cut, allg, figs):
    ns = len(shorts)
    clean = lambda ax: ax.spines[["top", "right"]].set_visible(False)

    # baseline distribution
    fig, axs = plt.subplots(2, ns, figsize=(4.6 * ns, 7.6))
    for j, s in enumerate(shorts):
        x = genes_tab[(genes_tab["sample"] == s) & (genes_tab["t"] > 0)]
        bins = np.linspace(0, 1, 41)
        ax = axs[0, j]
        ax.hist(x["pi"], bins=bins, color="#BBBBBB", label="genes", density=True)
        ax.hist(x["pi"], bins=bins, weights=x["t"], histtype="step", color="#C44E52", lw=1.6, density=True, label="weighted by transcripts")
        ax.axvline(x["c"].sum() / x["t"].sum(), color="k", ls="--", lw=0.8)
        ax.set_title(f"{s}: baseline cytoplasmic fraction of {len(x):,} genes", fontsize=10)
        ax.set_xlabel("pi_g = cytoplasmic share of the gene's transcripts")
        ax.set_ylabel("density")
        clean(ax)
        ax = axs[1, j]
        ax.scatter(x["mean_per_cell"], x["pi"], s=3, c="#4C72B0", alpha=0.35, linewidths=0, rasterized=True)
        ax.set_xscale("log")
        ax.axhline(x["c"].sum() / x["t"].sum(), color="k", ls="--", lw=0.8)
        ax.set_xlabel("mean transcripts of the gene per cell")
        ax.set_ylabel("pi_g")
        ax.set_ylim(0, 1)
        clean(ax)
    axs[0, -1].legend(fontsize=8, frameon=False)
    fig.suptitle("Gene baselines per sample (dashed: split of all transcripts of the sample)", fontsize=11, y=1.0)
    fig.tight_layout()
    pu.save_figure(fig, out + "baseline_distribution.png")

    # extremes
    fig, axs = plt.subplots(1, ns, figsize=(4.4 * ns, 9.5))
    for ax, s in zip(axs, shorts):
        x = genes_tab[(genes_tab["sample"] == s) & (genes_tab["t"] >= 2000)].sort_values("pi")
        x = pd.concat([x.head(25), x.tail(25)])
        pos = np.arange(len(x))
        ax.barh(pos, x["pi"], color=np.where(pos < 25, "#4C72B0", "#C44E52"))
        ax.set_yticks(pos)
        ax.set_yticklabels(x["gene"], fontsize=6.5)
        ax.axhline(24.5, color="k", lw=0.6, ls=":")
        ax.axvline(genes_tab.loc[genes_tab["sample"] == s, "c"].sum() / genes_tab.loc[genes_tab["sample"] == s, "t"].sum(), color="k", ls="--", lw=0.8)
        ax.set_xlim(0, 1)
        ax.invert_yaxis()
        ax.set_xlabel("pi_g")
        ax.set_title(s, fontsize=10)
        clean(ax)
    fig.suptitle("The 25 most nuclear (blue) and most cytoplasmic (red) genes among genes with at least 2000 transcripts\n(dashed: split of all transcripts of the sample)", fontsize=10, y=0.995)
    fig.tight_layout()
    pu.save_figure(fig, out + "baseline_extremes.png")

    # agreement between samples
    pairs = [(a, b) for i, a in enumerate(shorts) for b in shorts[i + 1:]]
    wide_b, wide_t, wide_m = wide["b"], wide["t"], wide["mean_per_cell"]
    fig, axs = plt.subplots(1, len(pairs), figsize=(5.2 * len(pairs), 4.9))
    for ax, (a, b) in zip(np.atleast_1d(axs), pairs):
        ok = (wide_t[a] >= MIN_T_AGREE) & (wide_t[b] >= MIN_T_AGREE)
        col = np.log10(np.minimum(wide_m[a], wide_m[b])[ok])
        sc = ax.scatter(wide_b[a][ok], wide_b[b][ok], s=4, c=col, cmap="viridis", linewidths=0, alpha=0.6, rasterized=True)
        lim = [-4, 4]
        ax.plot(lim, lim, color="k", lw=0.6, ls="--")
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        r = agree[(agree["sample_a"] == a) & (agree["sample_b"] == b) & (agree["abundance_class"] == "all")].iloc[0]
        ax.set_title(f"{a} against {b}: Spearman {r['spearman']:.2f}, {int(r['n_genes']):,} genes", fontsize=10)
        ax.set_xlabel(f"b_g in {a} (log ratio cytoplasm / nucleus)")
        ax.set_ylabel(f"b_g in {b}")
        fig.colorbar(sc, ax=ax, shrink=0.7, label="log10 mean transcripts per cell (smaller of the two)")
        clean(ax)
    fig.suptitle(f"Gene baselines of two samples (genes with at least {MIN_T_AGREE} transcripts in both)", fontsize=11, y=1.0)
    fig.tight_layout()
    pu.save_figure(fig, out + "baseline_agreement.png")

    # excess variance and reliability against abundance, k = K
    for col, fname, ylab, title, ylog in (
            ("exvar", "excess_variance.png", "mean z^2 over the units (1 = counting noise)",
             f"Variance of the gene-level NCD against counting noise; units of a cell and its {K} nearest tumor cells", True),
            ("rel_z_all", "reliability_vs_abundance.png", "split-half reliability of z over all units (Spearman)",
             f"Reliability of the gene-level NCD (two halves of the transcripts); units of a cell and its {K} nearest tumor cells", False)):
        fig, axs = plt.subplots(1, ns, figsize=(4.8 * ns, 4.4), sharey=True)
        for ax, s in zip(axs, shorts):
            x = units[(units["sample"] == s) & (units["neighbours"] == K)]
            for d in DATASETS[::-1]:
                y = x[x["dataset"] == d]
                ax.scatter(y["mean_per_cell"], y[col], s=2.5, color=DATA_COLOR[d], alpha=0.25, linewidths=0, rasterized=True)
            for d in DATASETS:
                y = x[x["dataset"] == d]
                mx, my = running_median(y["mean_per_cell"].values, y[col].values)
                ax.plot(mx, my, color=DATA_COLOR[d], lw=2, label=DATA_LABEL[d])
            ax.set_xscale("log")
            if ylog:
                ax.set_yscale("log")
                ax.axhline(1, color="k", lw=0.6, ls="--")
            else:
                ax.axhline(0, color="k", lw=0.6, ls="--")
            ax.set_xlabel("mean transcripts of the gene per cell")
            ax.set_title(s, fontsize=10)
            clean(ax)
        axs[0].set_ylabel(ylab)
        axs[-1].legend(fontsize=8, frameon=False, title="line: running median", title_fontsize=8)
        fig.suptitle(title, fontsize=10.5, y=1.0)
        fig.tight_layout()
        pu.save_figure(fig, out + fname)

    # reliability by unit size and abundance class
    fig, axs = plt.subplots(2, ns, figsize=(4.8 * ns, 7.6), sharey="row")
    xs = np.arange(len(mu.UNIT_SIZES))
    for i, col in enumerate(("rel_z_all", "rel_delta")):
        for j, s in enumerate(shorts):
            ax = axs[i, j]
            x = summary[summary["sample"] == s]
            for cname, cc in zip(CLASS_NAMES, CLASS_COLORS):
                for d, ls in (("data", "-"), ("null_lean", "--"), ("null_gene", ":")):
                    y = x[(x["abundance_class"] == cname) & (x["dataset"] == d)].set_index("neighbours").reindex(mu.UNIT_SIZES)
                    ax.plot(xs, y[f"median_{col}"], color=cc, ls=ls, marker="o" if d == "data" else None, ms=3.5, lw=1.5)
            ax.axhline(0, color="k", lw=0.5)
            ax.set_xticks(xs)
            ax.set_xticklabels(["single cell"] + [f"+ {k}" for k in mu.UNIT_SIZES[1:]])
            ax.set_xlabel("unit: the cell and its nearest tumor cells")
            ax.set_title(f"{s}: " + ("delta, units in which both halves have the gene" if col == "rel_delta" else "z, all units"), fontsize=10)
            clean(ax)
        axs[i, 0].set_ylabel("median split-half reliability over the genes")
    h = [Line2D([], [], color=c, lw=2, label=n) for n, c in zip(CLASS_NAMES, CLASS_COLORS)]
    h += [Line2D([], [], color="k", ls=ls, label=DATA_LABEL[d]) for d, ls in (("data", "-"), ("null_lean", "--"), ("null_gene", ":"))]
    fig.legend(handles=h, fontsize=8, frameon=False, loc="lower center", ncol=8, title="colour: mean transcripts of the gene per cell; line: data set", title_fontsize=8)
    fig.suptitle("Reliability of the gene-level NCD by unit size (top: z over all units, comparable between sizes; bottom: delta over the units with the gene in both halves)", fontsize=11, y=0.995)
    fig.tight_layout(rect=(0, 0.06, 1, 0.98))
    pu.save_figure(fig, out + "reliability_by_unit.png")

    # cut-off curve
    fig, axs = plt.subplots(1, ns, figsize=(4.9 * ns, 4.3))
    for ax, s in zip(axs, shorts):
        x = cut[cut["sample"] == s]
        pos = np.arange(len(x))
        ax.bar(pos, x["n_genes"], color="#DDDDDD")
        for p, v in zip(pos, x["n_genes"]):
            ax.text(p, v, f"{int(v)}", ha="center", va="bottom", fontsize=6.5)
        ax.set_xticks(pos)
        ax.set_xticklabels([f"{c:g}" for c in x["cutoff_mean_per_cell"]], fontsize=8)
        ax.set_xlabel("cut-off: mean transcripts of the gene per cell, at least")
        ax.set_ylabel("genes kept (bars)")
        ax2 = ax.twinx()
        for d in DATASETS:
            ax2.plot(pos, x[f"median_rel_z_all_{d}"], color=DATA_COLOR[d], marker="o", ms=3.5, lw=1.6, label=DATA_LABEL[d])
        ax2.axhline(0, color="k", lw=0.5)
        ax2.set_ylabel(f"median reliability of z over all units, {K} neighbours (lines)")
        ax.set_title(s, fontsize=10)
        if ax is axs[-1]:
            ax2.legend(fontsize=7.5, frameon=False, loc="upper center")
    fig.suptitle("Gene cut-off for the module search: genes kept and their reliability", fontsize=11, y=1.0)
    fig.tight_layout()
    pu.save_figure(fig, out + "cutoff_curve.png")

    # all-gene component
    fig, axs = plt.subplots(2, ns, figsize=(4.8 * ns, 8.2))
    for j, s in enumerate(shorts):
        f = figs[s]
        ca = f["cells"].iloc[f["anchors"]]
        d = f["allgene_cell"]
        ok = np.isfinite(d)
        ax = axs[0, j]
        lo, hi = np.percentile(d[ok], [0.5, 99.5])
        hb = ax.hexbin(ca["nucleus_area_share"].values[ok], np.clip(d[ok], lo, hi), gridsize=45, cmap="magma_r", mincnt=1, bins="log")
        r = allg[(allg["sample"] == s) & (allg["dataset"] == "data") & (allg["neighbours"] == 0)].iloc[0]
        ax.set_title(f"{s}: single cells, Spearman {r['rho_nucleus_area_share']:+.2f}", fontsize=10)
        ax.set_xlabel("nucleus share of the cell area")
        ax.set_ylabel("all-gene component (delta over all genes)")
        fig.colorbar(hb, ax=ax, shrink=0.7, label="cells (log)")
        ax = axs[1, j]
        x = allg[allg["sample"] == s]
        w = 0.26
        for i, dset in enumerate(DATASETS):
            y = x[x["dataset"] == dset].set_index("neighbours").reindex(mu.UNIT_SIZES)
            ax.bar(xs + (i - 1) * w, y["reliability"], w, color=DATA_COLOR[dset], label=DATA_LABEL[dset])
        ax.set_xticks(xs)
        ax.set_xticklabels(["single cell"] + [f"+ {k}" for k in mu.UNIT_SIZES[1:]])
        ax.set_ylim(0, 1)
        ax.set_ylabel("split-half reliability of the all-gene component")
        ax.set_xlabel("unit: the cell and its nearest tumor cells")
        clean(ax)
    fig.legend(*axs[1, 0].get_legend_handles_labels(), fontsize=8, frameon=False, loc="lower center", ncol=3)
    fig.suptitle("The all-gene component at rung 0: follows the nucleus share of the cell area (top; values beyond the 0.5th and 99.5th percentile drawn at the limit) and is reliable (bottom)", fontsize=10.5, y=1.0)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    pu.save_figure(fig, out + "allgene_component.png")

    # tissue maps
    for s in shorts:
        f = figs[s]
        cells = f["cells"]
        panels = [("all-gene component", f["allgene"], "RdBu_r", True),
                  ("nucleus share of the cell area (single cell)", cells["nucleus_area_share"].values, "viridis", False)]
        panels += [(f"{g} (reliability {r:.2f})", f["d_gene"][:, i], "RdBu_r", True) for i, (g, r) in enumerate(zip(f["genes"], f["rel"]))]
        shape = np.ptp(cells["global_y"].values) / np.ptp(cells["global_x"].values)      # height / width of the tissue
        fig, axs = plt.subplots(2, 4, figsize=(26, 2 * min(max(5.6 * shape, 3.0), 8.0) + 1.6))
        for ax, (title, v, cmap, sym) in zip(axs.ravel(), panels):
            ok = np.isfinite(v)
            if sym:
                hi = np.percentile(np.abs(v[ok]), 98)
                lo = -hi
            else:
                lo, hi = np.percentile(v[ok], [2, 98])
            ax.scatter(cells["global_x"][~ok], cells["global_y"][~ok], s=0.2, color="#DDDDDD", linewidths=0, rasterized=True)
            sc = ax.scatter(cells["global_x"][ok], cells["global_y"][ok], s=0.2, c=v[ok], cmap=cmap, vmin=lo, vmax=hi, linewidths=0, rasterized=True)
            pu.tissue_axis(ax)
            ax.set_title(title, fontsize=11)
            fig.colorbar(sc, ax=ax, shrink=0.6)
        fig.suptitle(f"{s}: NCD at rung 0 (delta: red = more cytoplasmic than the gene baseline, blue = more nuclear) over a cell and its {K} nearest tumor cells;\n"
                     f"the all-gene component, the nucleus share of the cell area and the {N_MAP_GENES} genes with the most reliable gene-level NCD among genes with at least {MAP_MIN_MEAN:g} transcripts per cell (grey: no transcript of the gene in the unit)", fontsize=12, y=0.96)
        pu.save_figure(fig, out + s + "/tissue_maps.png")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help=f"{mu.QUICK_CELLS} cells per sample, 5000 anchor cells")
    args = ap.parse_args()
    t0 = time.time()
    out = mu.step_dir(STEP, args.quick)
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)
    shorts = [mu.short(s) for s in mu.SAMPLES]
    bases, unit_parts, allg_parts, infos, figs = [], [], [], [], {}
    for i_sample, sample in enumerate(mu.SAMPLES):
        base, units, allg, info, figs[mu.short(sample)] = analyse(sample, i_sample, args.quick, out)
        bases.append(base)
        unit_parts.append(units)
        allg_parts.append(allg)
        infos.append(info)
        print(f"  {mu.short(sample)}: {time.time() - t0:.0f} s", flush=True)
    genes_tab, units, allg, samples = pd.concat(bases, ignore_index=True), pd.concat(unit_parts, ignore_index=True), pd.concat(allg_parts, ignore_index=True), pd.DataFrame(infos)

    # agreement of the baselines between samples
    wide = {c: genes_tab.pivot(index="gene", columns="sample", values=c) for c in ("b", "t", "mean_per_cell")}
    wide_b, wide_t, wide_m = wide["b"], wide["t"], wide["mean_per_cell"]
    rows = []
    for i, a in enumerate(shorts):
        for b in shorts[i + 1:]:
            ok = (wide_t[a] >= MIN_T_AGREE) & (wide_t[b] >= MIN_T_AGREE)
            cls = pd.Series(abundance_class(np.minimum(wide_m[a], wide_m[b]).values), index=wide_m.index)
            for cname in ["all"] + CLASS_NAMES:
                m = ok if cname == "all" else ok & (cls == cname)
                if m.sum() < 10:
                    continue
                x, y = wide_b[a][m].values, wide_b[b][m].values
                rows.append({"sample_a": a, "sample_b": b, "abundance_class": cname, "n_genes": int(m.sum()),
                             "spearman": pu.spearman(x, y), "pearson": float(np.corrcoef(x, y)[0, 1]),
                             "mean_difference_b_minus_a": float((y - x).mean()), "sd_difference": float((y - x).std())})
    agree = pd.DataFrame(rows)

    # summaries
    stat_cols = ["exvar", "rel_delta", "rel_z", "rel_z_all", "share_units", "share_both_halves", "lean_rho"]
    grouped = units[units["t"] > 0].groupby(["sample", "dataset", "neighbours", "abundance_class"])    # genes with a transcript
    summary = grouped[stat_cols].median().add_prefix("median_").join(grouped.size().rename("n_genes")).reset_index()
    rows = []
    uk = units[units["neighbours"] == K]
    for s in shorts:
        for c in CUTOFFS:
            x = uk[(uk["sample"] == s) & (uk["mean_per_cell"] >= c) & (uk["t"] > 0)]
            r = {"sample": s, "cutoff_mean_per_cell": c, "cutoff_transcripts": int(np.ceil(c * samples.set_index("sample").loc[s, "cells"])),
                 "n_genes": int(x["gene"].nunique()),
                 "n_genes_all_samples": int(((wide_m[shorts] >= c) & (wide_t[shorts] > 0)).all(axis=1).sum())}
            for d in DATASETS:
                y = x[x["dataset"] == d]
                r[f"median_rel_delta_{d}"] = y["rel_delta"].median()
                r[f"median_rel_z_all_{d}"] = y["rel_z_all"].median()
                r[f"median_exvar_{d}"] = y["exvar"].median()
            r["median_lean_rho_data"] = x[x["dataset"] == "data"]["lean_rho"].median()
            d0 = x[x["dataset"] == "data"].set_index("gene")["rel_z_all"]
            d2 = x[x["dataset"] == "null_lean"].set_index("gene")["rel_z_all"].reindex(d0.index)
            r["genes_rel_0.05_above_null_lean"] = int(((d0 - d2) >= 0.05).sum())
            r["genes_rel_0.10_above_null_lean"] = int(((d0 - d2) >= 0.10).sum())
            rows.append(r)
    cut = pd.DataFrame(rows)

    genes_tab.to_csv(out + "gene_table.csv", index=False)
    units.round({c: 5 for c in stat_cols}).to_csv(out + "gene_units.csv", index=False)
    agree.to_csv(out + "baseline_agreement.csv", index=False)
    summary.to_csv(out + "reliability_summary.csv", index=False)
    cut.to_csv(out + "cutoff_curve.csv", index=False)
    allg.to_csv(out + "allgene.csv", index=False)
    samples.to_csv(out + "samples.csv", index=False)
    figures(out, shorts, genes_tab, wide, units, agree, summary, cut, allg, figs)

    # summary
    si = samples.set_index("sample")
    tri = lambda f: " / ".join(f(s) for s in shorts)
    L = [f"Module-level NCD analysis, step 0: gene baselines and gene-level residuals at rung 0 ({time.strftime('%Y-%m-%d')})" + (" QUICK RUN" if args.quick else ""),
         "No stress score is read and no module is found. Values in the order " + " / ".join(shorts) + ".",
         "Cells: " + tri(lambda s: f"{si.loc[s, 'cells']:,}") + "; anchor cells of the unit statistics: " + tri(lambda s: f"{si.loc[s, 'anchors']:,}")
         + "; transcripts: " + tri(lambda s: f"{si.loc[s, 'transcripts'] / 1e6:.1f} M") + "; genes with a transcript: " + tri(lambda s: f"{si.loc[s, 'genes_with_transcripts']}") + ".",
         "Median radius of a unit (um): " + "; ".join(f"{k} neighbours " + tri(lambda s: f"{si.loc[s, f'radius_k{k}']:.0f}") for k in mu.UNIT_SIZES if k) + ".", "",
         "A. Baselines",
         "  cytoplasmic share of all transcripts of the sample: " + tri(lambda s: f"{si.loc[s, 'pi_sample']:.3f}"),
         f"  genes with at least {MIN_T_AGREE} transcripts: Spearman of pi_g with the abundance of the gene " + tri(lambda s: f"{si.loc[s, 'rho_pi_abundance']:+.2f}")
         + "; median pi_g of the genes below 0.01 / of the genes with at least 0.1 transcripts per cell: " + tri(lambda s: "{:.2f} / {:.2f}".format(
             genes_tab[(genes_tab["sample"] == s) & (genes_tab["mean_per_cell"] < 0.01)]["pi"].median(),
             genes_tab[(genes_tab["sample"] == s) & (genes_tab["mean_per_cell"] >= 0.1)]["pi"].median())),
         f"  SD of b_g over the genes with at least {MIN_T_AGREE} transcripts: " + tri(lambda s: f"{si.loc[s, 'sd_b_genes']:.2f}")
         + "; SD of the cell shift a_i (fit of the lean-only null): " + tri(lambda s: f"{si.loc[s, 'sd_cell_shift']:.2f}"),
         "  genes per abundance class (mean transcripts per cell): " + "; ".join(
             f"{c} " + tri(lambda s: f"{int(((genes_tab['sample'] == s) & (genes_tab['abundance_class'] == c) & (genes_tab['t'] > 0)).sum())}") for c in CLASS_NAMES),
         "  agreement of b_g between two samples (Spearman, Pearson, genes; mean and SD of the difference):"]
    for _, r in agree[agree["abundance_class"] == "all"].iterrows():
        L.append(f"    {r['sample_a']}-{r['sample_b']}: {r['spearman']:.3f}, {r['pearson']:.3f}, {int(r['n_genes'])}; {r['mean_difference_b_minus_a']:+.2f}, {r['sd_difference']:.2f}")
    L.append("    by abundance class (Spearman): " + "; ".join(
        f"{c} " + " / ".join(f"{v:.2f}" for v in agree[agree["abundance_class"] == c]["spearman"]) for c in CLASS_NAMES if (agree["abundance_class"] == c).any()))
    L += ["", f"B. Gene-level NCD at rung 0, medians over the genes of an abundance class; unit = the cell and its {K} nearest tumor cells",
          "  class: excess variance data / null (i) / null (ii); reliability of z over all units data / null (i) / null (ii); reliability of delta over the units with the gene in both halves data / null (ii); Spearman with the all-gene component data / null (ii)"]
    for s in shorts:
        L.append(f"  {s}")
        for c in CLASS_NAMES:
            g = lambda d, col: summary[(summary["sample"] == s) & (summary["dataset"] == d) & (summary["neighbours"] == K) & (summary["abundance_class"] == c)][f"median_{col}"]
            if len(g("data", "exvar")) == 0:
                continue
            v = lambda d, col: f"{g(d, col).iloc[0]:.3f}"
            L.append(f"    {c:<13} {v('data', 'exvar')} / {v('null_gene', 'exvar')} / {v('null_lean', 'exvar')}; {v('data', 'rel_z_all')} / {v('null_gene', 'rel_z_all')} / {v('null_lean', 'rel_z_all')}; "
                     f"{v('data', 'rel_delta')} / {v('null_lean', 'rel_delta')}; {v('data', 'lean_rho')} / {v('null_lean', 'lean_rho')}")
    L += ["", "  by unit size, genes with at least 0.03 transcripts per cell: reliability of z over all units data / null (ii); excess variance data / null (ii); reliability of delta data / null (ii) over the units with the gene in both halves; share of such units (medians)"]
    big = units[units["mean_per_cell"] >= 0.03]
    for k in mu.UNIT_SIZES:
        f = lambda s, d, col: big[(big["sample"] == s) & (big["dataset"] == d) & (big["neighbours"] == k)][col].median()
        L.append(f"    {k:>2} neighbours: " + "; ".join(tri(lambda s: f"{f(s, 'data', c):.3f} / {f(s, 'null_lean', c):.3f}") for c in ("rel_z_all", "exvar", "rel_delta"))
                 + "; " + tri(lambda s: f"{f(s, 'data', 'share_both_halves'):.2f}"))
    L += ["", f"C. Gene cut-off (mean transcripts per cell, at least): genes kept; median reliability of z over all units data / null (ii) at {K} neighbours; genes 0.05 / 0.10 or more above null (ii)"]
    for c in CUTOFFS:
        x = cut[cut["cutoff_mean_per_cell"] == c].set_index("sample")
        L.append(f"    {c:<6g} " + tri(lambda s: f"{int(x.loc[s, 'n_genes'])}") + "; " + tri(lambda s: f"{x.loc[s, 'median_rel_z_all_data']:.3f} / {x.loc[s, 'median_rel_z_all_null_lean']:.3f}")
                 + "; " + tri(lambda s: f"{int(x.loc[s, 'genes_rel_0.05_above_null_lean'])} / {int(x.loc[s, 'genes_rel_0.10_above_null_lean'])}"))
    L.append("  genes above the cut-off in all three samples: " + "; ".join(
        f"{c:g} {int(cut[cut['cutoff_mean_per_cell'] == c]['n_genes_all_samples'].iloc[0])}" for c in CUTOFFS))
    L += ["", "D. All-gene component (delta over all genes): reliability data / null (i) / null (ii); Spearman with the nucleus share of the cell area, log depth, cytoplasmic share of the transcripts (data)"]
    for k in mu.UNIT_SIZES:
        g = lambda s, d, col: allg[(allg["sample"] == s) & (allg["dataset"] == d) & (allg["neighbours"] == k)][col].iloc[0]
        L.append(f"    {k:>2} neighbours: " + tri(lambda s: f"{g(s, 'data', 'reliability'):.2f} / {g(s, 'null_gene', 'reliability'):.2f} / {g(s, 'null_lean', 'reliability'):.2f}") + "; "
                 + tri(lambda s: f"{g(s, 'data', 'rho_nucleus_area_share'):+.2f}") + ", " + tri(lambda s: f"{g(s, 'data', 'rho_log_depth'):+.2f}") + ", " + tri(lambda s: f"{g(s, 'data', 'rho_cyto_share'):+.2f}"))
    L.append(f"  most reliable genes (z over all units, data, {K} neighbours, at least {MAP_MIN_MEAN:g} transcripts per cell): " + "; ".join(f"{s} " + ", ".join(f"{g} {r:.2f}" for g, r in zip(figs[s]["genes"], figs[s]["rel"])) for s in shorts))
    L.append(f"\nRun time {time.time() - t0:.0f} s")
    with open(out + "summary.txt", "w") as f:
        f.write("\n".join(L) + "\n")
    print("\n".join(L), flush=True)


if __name__ == "__main__":
    main()
