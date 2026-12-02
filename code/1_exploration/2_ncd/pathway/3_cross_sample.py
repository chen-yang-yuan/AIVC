"""Pathway-level NCD analysis, step 3: pairs of a gene program and a stress source that are shared by the three
samples (plans/ncd_pathway_exploration.md, sections 6, 8 and 12.6).

Input: 2_correlation/rho.csv (Spearman of the NCD of every program with every stress source, per sample), and
for the figures of the shared pairs the pooled counts of step 1 and the cached stress table.

Shared pair (user, 2026-11-28): the same sign in BC, OC and CC, an interval (spatial blocks) that excludes 0 in
each sample, and |rho| of at least T_MAIN = 0.05 in each sample; the stricter T_STRICT = 0.10 is reported next
to it. Applied to the two sets of step 2 that have intervals: main (active cells of each program) and all_cells
(the parallel set). Statements rest on the primary programs and the environmental sources.

Parts:
  A  the shared pairs, the pairs shared by two samples, and for every shared pair the number of other sets of
     step 2 (SUPPORT_SETS) in which it keeps its sign with |rho| of at least T_MAIN in the three samples
  B  chance: the number of shared pairs when the program rows are shuffled within every sample (N_PERM times;
     the sources and their correlation stay), and the rule without intervals on the nulls of step 2
  C  findings: the shared pairs of a program grouped by source family (a composite and its member axes), because
     the axes of a family measure the same thing
  D  per program and per source: number of shared pairs, and agreement of the row (column) of rho between samples

Run from this folder (AIVC-env) after step 2:  python 3_cross_sample.py [--quick]
Output: output/1_exploration/ncd/pathway/3_cross_sample/ (emptied first)
  shared_pairs.csv, pair_counts.csv, chance.csv, shared_findings.csv, by_program.csv, by_source.csv, summary.txt
  heatmaps/<set>_composites.png, <set>_axes.png      the three samples side by side, shared pairs outlined
  shared_pairs_dots_<set>.png                        rho of every shared pair in the three samples
  sample_scatter.png, chance.png, sign_consistency.png
  shared_pairs/<set>/<nn>_<program>__<source>.png    one figure per finding: per sample the ratio by tenth of the
                                                     stress source, the NCD map and the stress map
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
from matplotlib.colors import BoundaryNorm, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

import pathway_utils as pu

STEP = "3_cross_sample"
T_MAIN, T_STRICT = 0.05, 0.10
N_PERM = 2000
N_PAIR_FIGURES = 12                      # findings drawn per set
K_MAIN = pu.MAIN_NEIGHBOURS
SETS = {"main": "main set: active cells of each program", "all_cells": "parallel set: all cells"}
NULL_OF = {"main": "null_main", "all_cells": "null_all_cells"}
SUPPORT_SETS = ["main", "all_cells", "top10", "top50", "threshold", "k10", "k50", "stress_other", "tiles",
                "inactive50", "interior50", "deep50", "rich100"]
REF_ROW, SOURCES = pu.REF_ROW, pu.SOURCES
FLAGS = ("environmental", "expression")
OTHER_COLOR = "#D9D9D9"

# family of a source: its composite; the member sign turns an axis into the direction of the composite
FAMILY, ALIGN = {}, {}
for _name, _members in {**pu.COMPOSITES_ENV, **pu.COMPOSITES_EXPR}.items():
    FAMILY[_name], ALIGN[_name] = _name, 1
    for _a, _sign in _members.items():
        FAMILY[_a], ALIGN[_a] = _name, _sign
for _a in SOURCES:
    FAMILY.setdefault(_a, _a)
    ALIGN.setdefault(_a, 1)


def cube(rho, set_, rows, shorts, col):
    """samples x rows x sources array of one column of rho.csv for one set (nan where the set has no value)."""
    d = rho[rho["set"] == set_]
    out = np.full((len(shorts), len(rows), len(SOURCES)), np.nan)
    for i, s in enumerate(shorts):
        p = d[d["sample"] == s].pivot(index="row", columns="source", values=col)
        out[i] = p.reindex(index=rows, columns=SOURCES).values
    return out


def same_sign(R, t):
    """Rows x sources: all samples have the same sign and |rho| of at least t; and that sign."""
    sign = np.sign(R[0])
    ok = np.all(np.sign(R) == sign[None], axis=0) & (sign != 0) & np.all(np.abs(R) >= t, axis=0)
    return ok, sign


def shared_mask(R, EX, t):
    return same_sign(R, t)[0] & EX.all(axis=0)


def permutation_counts(R, EX, rows, cols, t, rng, n_perm):
    """Number of shared pairs among rows x cols when the rows are shuffled within every sample but the first."""
    R, EX = R[:, rows][:, :, cols], EX[:, rows][:, :, cols]
    out = np.zeros(n_perm, dtype=int)
    for b in range(n_perm):
        perm = [np.arange(R.shape[1])] + [rng.permutation(R.shape[1]) for _ in range(R.shape[0] - 1)]
        Rp = np.stack([R[i][p] for i, p in enumerate(perm)])
        Ep = np.stack([EX[i][p] for i, p in enumerate(perm)])
        out[b] = int(shared_mask(Rp, Ep, t).sum())
    return out


# ---------------------------------------------------------------------------------------------------------------
# Figures
def outline(ax, mask, idx, cols, **kw):
    """Rectangles around the cells of mask (rows x sources of the table) in a heat map drawn with rows idx, columns cols."""
    for i, r in enumerate(idx):
        for j, c in enumerate(cols):
            if mask[r, c]:
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, **kw))


def heat_figures(out, shorts, data, table, low_any, vlim):
    order = pu.figure_order(table)
    idx = np.concatenate([[0], 1 + order])
    groups = {"composites": [SOURCES.index(c) for c in pu.COMPOSITES], "axes": [SOURCES.index(a) for a in pu.STRESS_AXES]}
    for set_, d in data.items():
        for name, cols in groups.items():
            fig, axs = plt.subplots(1, len(shorts), figsize=(3.4 + (0.36 * len(cols) + 0.3) * len(shorts), 11.5), squeeze=False)
            for ax, i in zip(axs[0], range(len(shorts))):
                im = pu.draw_heat(ax, d["R"][i], cols, table, order, low_any, vlim, labels=i == 0, sig=d["EX"][i], annotate_ref=name == "composites")
                outline(ax, d["shared"][T_MAIN], idx, cols, edgecolor="k", lw=0.9)
                outline(ax, d["shared"][T_STRICT], idx, cols, edgecolor="#FFD400", lw=2.0)
                ax.set_title(shorts[i], fontsize=11, pad=20)
            fig.colorbar(im, ax=axs, shrink=0.35, pad=0.015, label="Spearman of the NCD with the stress source")
            fig.suptitle(f"The three samples side by side, {SETS[set_]}; {'composite stress scores' if name == 'composites' else 'single stress axes'}",
                         fontsize=11, y=0.955)
            handles = pu.legend_handles() + [Rectangle((0, 0), 1, 1, fill=False, edgecolor="k", lw=0.9, label=f"shared pair (|rho| of {T_MAIN:g} or more in each sample)"),
                                             Rectangle((0, 0), 1, 1, fill=False, edgecolor="#FFD400", lw=2.0, label=f"shared pair at {T_STRICT:g}")]
            fig.legend(handles=handles, fontsize=6.5, frameon=False, loc="upper left", bbox_to_anchor=(0.03, -0.03 if name == "composites" else -0.01), ncol=4)
            fig.text(0.03, -0.085 if name == "composites" else -0.065, "* low program-specific reliability in at least one sample (step 1b); italic = secondary program; "
                     "dot = 95 % interval (spatial blocks) excludes 0; top row: cell-wide ratio", fontsize=6.5, va="top")
            pu.save_figure(fig, out + f"heatmaps/{set_}_{name}.png")


def dots_figure(out, shorts, pairs, set_, table):
    d = pairs[(pairs["set"] == set_) & (pairs["threshold"] == T_MAIN)]
    rank = {p: i for i, p in enumerate(table["program"].values[pu.figure_order(table)])}
    cat = table.set_index("program")["category"]
    parts = [d[d["flag"] == f].assign(o=lambda v: v["program"].map(rank), c=lambda v: v["source"].map(SOURCES.index)).sort_values(["o", "c"]) for f in FLAGS]
    n = max(1, max(len(p) for p in parts))
    fig, axs = plt.subplots(1, 2, figsize=(13, 1.6 + 0.26 * n), squeeze=False)
    norm = TwoSlopeNorm(vcenter=0, vmin=-0.35, vmax=0.35)
    for ax, f, p in zip(axs[0], FLAGS, parts):
        for y, (_, r) in enumerate(p.iterrows()):
            for x, s in enumerate(shorts):
                v = r[f"rho_{s}"]
                ax.scatter(x, y, s=40 + 900 * abs(v), c=[v], cmap="RdBu_r", norm=norm, edgecolors="k", linewidths=1.2 if r["shared_strict"] else 0.3)
                ax.text(x + 0.33, y, f"{v:+.2f}", fontsize=6.5, va="center")
        ax.set_yticks(range(len(p)))
        ax.set_yticklabels([f"{r['program']}{' *' if r['marked_any'] else ''}  x  {r['source']}" for _, r in p.iterrows()], fontsize=7)
        for t, (_, r) in zip(ax.get_yticklabels(), p.iterrows()):
            t.set_color(pu.CATEGORY_COLORS[cat[r["program"]]])
            t.set_style("italic" if r["tier"] == "secondary" else "normal")
        ax.set_xticks(range(len(shorts)))
        ax.set_xticklabels(shorts, fontsize=9)
        ax.set_xlim(-0.6, len(shorts) - 0.2)
        ax.set_ylim(n - 0.4, -0.6)
        ax.set_title(f"{f} stress sources: {len(p)} shared pairs, {int((p['tier'] == 'primary').sum())} with a primary program"
                     + (" (may be circular)" if f == "expression" else ""), fontsize=9.5, color=pu.FLAG_COLORS[f])
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle(f"Pairs shared by the three samples, {SETS[set_]}: same sign, interval excludes 0 and |rho| of {T_MAIN:g} or more in each sample\n"
                 f"size = |rho|, colour = sign (red positive, blue negative), thick edge = shared at {T_STRICT:g}; * program marked in at least one sample; "
                 "italic = secondary program", fontsize=9.5, y=1.0)
    fig.tight_layout()
    pu.save_figure(fig, out + f"shared_pairs_dots_{set_}.png")


def scatter_figure(out, shorts, data, prim):
    flag = np.array([pu.stress_flag(x) for x in SOURCES])
    pairs_ = list(itertools.combinations(range(len(shorts)), 2))
    fig, axs = plt.subplots(len(data), len(pairs_), figsize=(5.2 * len(pairs_), 5.2 * len(data)), squeeze=False)
    for row, (set_, d) in zip(axs, data.items()):
        for ax, (a, b) in zip(row, pairs_):
            for f in FLAGS:
                ax.scatter(d["R"][a][prim][:, flag == f], d["R"][b][prim][:, flag == f], s=4, color=pu.FLAG_COLORS[f], alpha=0.45, linewidths=0, rasterized=True)
            m = d["shared"][T_MAIN] & prim[:, None]
            ax.scatter(d["R"][a][m], d["R"][b][m], s=22, facecolors="none", edgecolors="k", linewidths=0.9)
            lim = 0.42
            for v in (-T_MAIN, T_MAIN):
                ax.axhline(v, color="k", lw=0.3, ls=":")
                ax.axvline(v, color="k", lw=0.3, ls=":")
            ax.axhline(0, color="k", lw=0.4)
            ax.axvline(0, color="k", lw=0.4)
            ax.set_xlim(-lim, lim)
            ax.set_ylim(-lim, lim)
            ax.set_aspect("equal")
            ok = np.isfinite(d["R"][a][prim]) & np.isfinite(d["R"][b][prim])
            ax.set_title(f"{SETS[set_]}\n{shorts[a]} against {shorts[b]}: Spearman {pu.spearman(d['R'][a][prim][ok], d['R'][b][prim][ok]):+.2f}", fontsize=8.5)
            ax.set_xlabel(f"rho in {shorts[a]}", fontsize=8)
            ax.set_ylabel(f"rho in {shorts[b]}", fontsize=8)
    handles = [Line2D([], [], marker="o", ls="", color=pu.FLAG_COLORS[f], ms=4, label=f"{f} source") for f in FLAGS]
    handles.append(Line2D([], [], marker="o", ls="", markerfacecolor="none", markeredgecolor="k", ms=6, label="shared by the three samples"))
    fig.legend(handles=handles, fontsize=8, frameon=False, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.03))
    fig.suptitle("rho of one sample against rho of another; one point per primary program and stress source (36 sources)", fontsize=11, y=1.0)
    fig.tight_layout()
    pu.save_figure(fig, out + "sample_scatter.png")


def chance_figure(out, perms, chance):
    fig, axs = plt.subplots(len(SETS), len(FLAGS), figsize=(11, 3.6 * len(SETS)), squeeze=False)
    for row, set_ in zip(axs, SETS):
        for ax, f in zip(row, FLAGS):
            x = perms[(set_, f, T_MAIN)]
            r = chance[(chance["set"] == set_) & (chance["sources"] == f) & (chance["threshold"] == T_MAIN)].iloc[0]
            ax.hist(x, bins=np.arange(-0.5, max(x.max(), r["observed"]) + 1.5), color="#BBBBBB")
            ax.axvline(r["observed"], color=pu.FLAG_COLORS[f], lw=2, label=f"observed: {int(r['observed'])}")
            ax.axvline(r["permutation_mean"], color="k", lw=1, ls="--", label=f"shuffled programs: mean {r['permutation_mean']:.1f}, 95th percentile {r['permutation_p95']:.0f}")
            ax.set_title(f"{SETS[set_]}; {f} sources (p = {r['p_value']:.3f})", fontsize=9)
            ax.set_xlabel(f"shared pairs (primary programs, |rho| of {T_MAIN:g} or more)", fontsize=8)
            ax.set_ylabel("permutations", fontsize=8)
            ax.legend(fontsize=7.5, frameon=False)
            ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Is the number of shared pairs more than chance? Program rows shuffled within each sample", fontsize=11, y=1.0)
    fig.tight_layout()
    pu.save_figure(fig, out + "chance.png")


def consistency_figure(out, data, table, low_any):
    """Programs x sources: number of samples with a positive pair minus the number with a negative pair (interval
    excludes 0 and |rho| of T_MAIN or more)."""
    order = pu.figure_order(table)
    cols = list(range(len(SOURCES)))
    fig, axs = plt.subplots(1, len(data), figsize=(4 + 9.5 * len(data), 11.5), squeeze=False)
    cmap = plt.get_cmap("RdBu_r", 7)
    for ax, (set_, d) in zip(axs[0], data.items()):
        hit = d["EX"] & (np.abs(d["R"]) >= T_MAIN)
        M = (hit & (d["R"] > 0)).sum(axis=0).astype(float) - (hit & (d["R"] < 0)).sum(axis=0)
        pu.draw_heat(ax, M, cols, table, order, low_any, 3.5, labels=ax is axs[0, 0], annotate_ref=False)
        ax.images[0].set_cmap(cmap)
        ax.images[0].set_norm(BoundaryNorm(np.arange(-3.5, 4.5, 1), cmap.N))
        ax.axvline(len(pu.COMPOSITES) - 0.5, color="k", lw=0.5, ls=":")
        ax.set_title(SETS[set_], fontsize=10, pad=20)
    cb = fig.colorbar(axs[0, -1].images[0], ax=axs, shrink=0.3, pad=0.015, ticks=range(-3, 4))
    cb.set_label("samples with a positive pair minus samples with a negative pair")
    fig.suptitle(f"In how many samples does a pair hold? Pair = interval excludes 0 and |rho| of {T_MAIN:g} or more; +3 or -3 = shared by the three samples",
                 fontsize=11, y=0.955)
    fig.legend(handles=pu.legend_handles(), fontsize=6.5, frameon=False, loc="upper left", bbox_to_anchor=(0.03, -0.0), ncol=4)
    pu.save_figure(fig, out + "sign_consistency.png")


def cell_data(sample, stress_table, quick, programs, sources):
    """Per sample what the figures of the shared pairs need: positions, the relative ratio over the neighbourhood and
    the active cells of the programs, the stress sources in the form of step 2."""
    C, N, cells, names = pu.load_program_counts(sample, quick)
    j = [names.index(p) for p in programs]
    Cr, Nr = pu.rest_counts(C, N, cells)
    W, _ = pu.neighbour_matrix(cells, K_MAIN)
    pool = lambda X: pu.pool_neighbours(W, X)
    Dn, _ = pu.pooled_relative_ratio(pool(C[:, j]), pool(N[:, j]), pool(Cr[:, j]), pool(Nr[:, j]))
    act = pu.activity(pool((C + N)[:, j]), pool(cells["depth"].values))["excess"]
    S = pu.load_stress(stress_table, sample, cells)
    St = pu.stress_sources(pu.pooled_stress(W, S[pu.STRESS_AXES]), S[[f"z_{a}" for a in pu.Z_MEMBERS]])[sources]
    return {"x": cells["global_x"].values, "y": cells["global_y"].values, "Dn": pd.DataFrame(Dn, columns=programs),
            "A": pd.DataFrame(pu.active_cells(act), columns=programs), "St": St}


def pair_figures(out, shorts, chosen, cdata):
    for set_, t in chosen.items():
        for rank, (_, r) in enumerate(t.iterrows(), 1):
            p, src = r["program"], r["source"]
            aspects = [(cdata[s]["y"].max() - cdata[s]["y"].min()) / (cdata[s]["x"].max() - cdata[s]["x"].min()) for s in shorts]
            w_map = 6.2
            fig = plt.figure(figsize=(4.6 + 2 * w_map + 1.2, 0.8 * w_map * sum(aspects) + 0.6 * len(shorts) + 0.9))
            gs = fig.add_gridspec(len(shorts), 3, width_ratios=[4.6, w_map + 0.6, w_map + 0.6], height_ratios=aspects, hspace=0.1, wspace=0.12,
                                  top=1 - 0.75 / fig.get_figheight(), bottom=0.01, left=0.05, right=0.99)
            for i, s in enumerate(shorts):
                d = cdata[s]
                dn, x = d["Dn"][p].values, d["St"][src].values
                use = (d["A"][p].values if set_ == "main" else np.ones(len(dn), dtype=bool)) & np.isfinite(dn)
                ax = fig.add_subplot(gs[i, 0])
                m = use & np.isfinite(x)
                g = pd.qcut(pd.Series(x[m]).rank(method="average"), 10, labels=False, duplicates="drop")
                q = pd.DataFrame({"g": g, "y": dn[m]}).groupby("g")["y"].quantile([0.25, 0.5, 0.75]).unstack()
                ax.fill_between(q.index, q[0.25], q[0.75], color=pu.FLAG_COLORS[r["flag"]], alpha=0.25, lw=0)
                ax.plot(q.index, q[0.5], color=pu.FLAG_COLORS[r["flag"]], marker="o", ms=3)
                ax.axhline(np.median(dn[m]), color="k", lw=0.5, ls="--")
                ax.set_title(f"{s}: rho {r[f'rho_{s}']:+.3f} [{r[f'ci_low_{s}']:+.3f}, {r[f'ci_high_{s}']:+.3f}], {int(m.sum()):,} cells", fontsize=9)
                ax.set_xlabel(f"{src}: tenth of the cells, low to high", fontsize=8)
                ax.set_ylabel("relative ratio Dn (median, quartiles)", fontsize=8)
                ax.spines[["top", "right"]].set_visible(False)
                ax.set_box_aspect(0.8)
                ax = fig.add_subplot(gs[i, 1])
                lo, mid, hi = np.percentile(dn[use], [5, 50, 95])
                ax.scatter(d["x"][~use], d["y"][~use], s=0.3, color=OTHER_COLOR, linewidths=0, rasterized=True)
                sc = ax.scatter(d["x"][use], d["y"][use], s=0.5, c=dn[use], cmap="coolwarm", linewidths=0, rasterized=True, norm=TwoSlopeNorm(vcenter=mid, vmin=lo, vmax=hi))
                fig.colorbar(sc, ax=ax, shrink=0.6, pad=0.01, label="relative ratio Dn")
                ax.set_title(f"{s}, NCD: {p}" + (" on its active cells (grey = other tumor cells)" if set_ == "main" else " on all tumor cells"), fontsize=9)
                pu.tissue_axis(ax)
                ax = fig.add_subplot(gs[i, 2])
                ok = np.isfinite(x)
                a, b = np.percentile(x[ok], [2, 98])
                sc = ax.scatter(d["x"][ok], d["y"][ok], s=0.4, c=x[ok], cmap="viridis", vmin=a, vmax=b if b > a else None, linewidths=0, rasterized=True)
                fig.colorbar(sc, ax=ax, shrink=0.6, pad=0.01, label=src)
                ax.set_title(f"{s}, stress: {src} ({r['flag']}), all tumor cells", fontsize=9)
                pu.tissue_axis(ax)
            fig.suptitle(f"Shared pair {rank}, {SETS[set_]}: {p} x {src}\nsources of this family that are shared: {r['family_sources']}", fontsize=11, y=1 - 0.1 / fig.get_figheight(), va="top")
            pu.save_figure(fig, out + f"shared_pairs/{set_}/{rank:02d}_{pu.slug(p)}__{pu.slug(src)}.png")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help="tables of the quick run of step 2; 200 permutations")
    args = ap.parse_args()
    t0 = time.time()
    out = pu.step_dir(STEP, args.quick)
    shutil.rmtree(out, ignore_errors=True)
    for sub in ["heatmaps"] + [f"shared_pairs/{s}" for s in SETS]:
        os.makedirs(out + sub)
    table = pu.load_program_table()
    shorts = [pu.short(x) for x in pu.SAMPLES]
    rho = pd.read_csv(pu.step_dir("2_correlation", args.quick) + "rho.csv")
    assert rho["set"].notna().all()
    rows = [REF_ROW] + list(table["program"])
    tier = np.array([""] + list(table["tier"]))
    prim = tier == "primary"
    flag = np.array([pu.stress_flag(x) for x in SOURCES])
    kind = np.array(["composite" if x in pu.COMPOSITES else "axis" for x in SOURCES])
    low = rho[rho["set"] == "main"].drop_duplicates(["sample", "row"]).pivot(index="row", columns="sample", values="low_reliability").reindex(rows)[shorts].fillna(False).astype(bool)
    low_any = low.any(axis=1).to_dict()
    genes = rho[rho["set"] == "main"].drop_duplicates(["row", "source"]).set_index(["row", "source"])["shared_genes"]
    rng = np.random.default_rng([pu.SEED, 30])
    n_perm = 200 if args.quick else N_PERM

    data, R_all = {}, {s: cube(rho, s, rows, shorts, "rho") for s in SUPPORT_SETS + list(NULL_OF.values())}
    for set_ in SETS:
        R, LO, HI = (cube(rho, set_, rows, shorts, c) for c in ("rho", "ci_low", "ci_high"))
        EX = (LO > 0) | (HI < 0)
        data[set_] = {"R": R, "LO": LO, "HI": HI, "EX": EX, "shared": {t: shared_mask(R, EX, t) for t in (T_MAIN, T_STRICT)}}

    # ---- A: shared pairs
    pairs, counts = [], []
    for set_, d in data.items():
        others = [s for s in SUPPORT_SETS if s != set_]
        sign0 = np.sign(d["R"][0])
        support = sum((same_sign(R_all[s], T_MAIN)[0] & (np.sign(R_all[s][0]) == sign0)).astype(int) for s in others)
        for i, j in zip(*np.where(d["shared"][T_MAIN])):
            if i == 0:
                continue
            row = {"set": set_, "threshold": T_MAIN, "program": rows[i], "tier": tier[i], "category": table["category"].values[i - 1], "source": SOURCES[j],
                   "kind": kind[j], "flag": flag[j], "family": FAMILY[SOURCES[j]], "sign": int(sign0[i, j]), "min_abs_rho": float(np.abs(d["R"][:, i, j]).min()),
                   "shared_strict": bool(d["shared"][T_STRICT][i, j])}
            for k, s in enumerate(shorts):
                row.update({f"rho_{s}": d["R"][k, i, j], f"ci_low_{s}": d["LO"][k, i, j], f"ci_high_{s}": d["HI"][k, i, j], f"marked_{s}": bool(low.loc[rows[i], s])})
            row.update({"marked_any": bool(low_any[rows[i]]), "shared_genes": int(genes.get((rows[i], SOURCES[j]), 0)),
                        "n_sets_support": int(support[i, j]), "n_sets_tested": len(others)})
            pairs.append(row)
        for t in (T_MAIN, T_STRICT):
            hit = d["EX"] & (np.abs(d["R"]) >= t)
            for f in FLAGS:
                m = prim[:, None] & (flag == f)[None, :]
                c = {"set": set_, "threshold": t, "sources": f, "n_pairs": int(m.sum())}
                for k, s in enumerate(shorts):
                    c[f"in_{s}"] = int((hit[k] & m).sum())
                for a, b in itertools.combinations(range(len(shorts)), 2):
                    c[f"in_{shorts[a]}_and_{shorts[b]}"] = int((shared_mask(d["R"][[a, b]], d["EX"][[a, b]], t) & m).sum())
                c["in_all_three"] = int((d["shared"][t] & m).sum())
                c["programs_with_a_shared_pair"] = int((d["shared"][t] & m).any(axis=1).sum())
                c["in_all_three_not_marked"] = int((d["shared"][t] & m & ~low.any(axis=1).values[:, None]).sum())
                c["composites_in_all_three"] = int((d["shared"][t] & m & (kind == "composite")[None, :]).sum())
                counts.append(c)
    cols_ = ["set", "threshold", "program", "tier", "category", "source", "kind", "flag", "family", "sign", "min_abs_rho", "shared_strict"]
    pairs = pd.DataFrame(pairs, columns=cols_ + [f"{c}_{s}" for s in shorts for c in ("rho", "ci_low", "ci_high", "marked")]
                         + ["marked_any", "shared_genes", "n_sets_support", "n_sets_tested"])
    pairs = pairs.sort_values(["set", "flag", "min_abs_rho"], ascending=[False, True, False]).reset_index(drop=True)
    pairs.to_csv(out + "shared_pairs.csv", index=False)
    counts = pd.DataFrame(counts)
    counts.to_csv(out + "pair_counts.csv", index=False)

    # ---- B: chance
    chance, perms = [], {}
    for set_, d in data.items():
        R0 = R_all[NULL_OF[set_]]
        for f in FLAGS:
            for t in (T_MAIN, T_STRICT):
                m = prim[:, None] & (flag == f)[None, :]
                x = permutation_counts(d["R"], d["EX"], np.where(prim)[0], np.where(flag == f)[0], t, rng, n_perm)
                perms[(set_, f, t)] = x
                obs = int((d["shared"][t] & m).sum())
                chance.append({"set": set_, "sources": f, "threshold": t, "observed": obs, "permutation_mean": float(x.mean()),
                               "permutation_p95": float(np.percentile(x, 95)), "p_value": float((1 + (x >= obs).sum()) / (1 + n_perm)),
                               "observed_sign_and_size_only": int((same_sign(d["R"], t)[0] & m).sum()),
                               "null_sign_and_size_only": int((same_sign(R0, t)[0] & m).sum())})
    chance = pd.DataFrame(chance)
    chance.to_csv(out + "chance.csv", index=False)

    # ---- C: findings = shared pairs of a program grouped by source family
    fam_size = pd.Series(FAMILY).value_counts()
    find = []
    for (set_, p, fam), g in pairs.groupby(["set", "program", "family"], sort=False):
        aligned = g["sign"] * g["source"].map(ALIGN)
        best = g.sort_values(["kind", "min_abs_rho"], ascending=[False, False]).iloc[0]       # the composite if it is shared
        find.append({"set": set_, "program": p, "tier": g["tier"].iloc[0], "family": fam, "flag": g["flag"].iloc[0], "n_shared_sources": len(g),
                     "n_sources_in_family": int(fam_size[fam]), "sources": ", ".join(g["source"]),
                     "direction": "+" if (aligned > 0).all() else "-" if (aligned < 0).all() else "mixed",
                     "composite_shared": bool((g["kind"] == "composite").any()), "any_strict": bool(g["shared_strict"].any()),
                     "best_min_abs_rho": float(g["min_abs_rho"].max()), "representative": best["source"], "marked_any": bool(g["marked_any"].iloc[0]),
                     "max_shared_genes": int(g["shared_genes"].max()), "min_sets_support": int(g["n_sets_support"].min())})
    find = pd.DataFrame(find).sort_values(["set", "flag", "best_min_abs_rho"], ascending=[False, True, False]).reset_index(drop=True)
    find.to_csv(out + "shared_findings.csv", index=False)

    # ---- D: per program and per source
    by_p, by_s = [], []
    for set_, d in data.items():
        env = flag == "environmental"
        for i in range(1, len(rows)):
            r = {"set": set_, "program": rows[i], "tier": tier[i], "marked_any": bool(low_any[rows[i]])}
            for f in FLAGS:
                r[f"shared_{f}"] = int(d["shared"][T_MAIN][i, flag == f].sum())
                r[f"shared_{f}_strict"] = int(d["shared"][T_STRICT][i, flag == f].sum())
            for a, b in itertools.combinations(range(len(shorts)), 2):
                r[f"row_spearman_{shorts[a]}_{shorts[b]}"] = pu.spearman(d["R"][a, i, env], d["R"][b, i, env])
            by_p.append(r)
        for j, src in enumerate(SOURCES):
            r = {"set": set_, "source": src, "kind": kind[j], "flag": flag[j], "shared_primary": int(d["shared"][T_MAIN][prim, j].sum()),
                 "shared_primary_strict": int(d["shared"][T_STRICT][prim, j].sum())}
            for a, b in itertools.combinations(range(len(shorts)), 2):
                r[f"column_spearman_{shorts[a]}_{shorts[b]}"] = pu.spearman(d["R"][a, prim, j], d["R"][b, prim, j])
            by_s.append(r)
    by_p, by_s = pd.DataFrame(by_p), pd.DataFrame(by_s)
    by_p.to_csv(out + "by_program.csv", index=False)
    by_s.to_csv(out + "by_source.csv", index=False)

    # ---- figures
    main_rho = rho[(rho["set"] == "main") & (rho["row"] != REF_ROW)]["rho"]
    vlim = float(np.ceil(np.nanpercentile(main_rho.abs(), 99) / 0.05) * 0.05)       # the scale of step 2
    heat_figures(out, shorts, data, table, low_any, vlim)
    for set_ in SETS:
        dots_figure(out, shorts, pairs, set_, table)
    scatter_figure(out, shorts, data, prim)
    chance_figure(out, perms, chance)
    consistency_figure(out, data, table, low_any)
    # one figure per finding with an environmental source and a primary program
    chosen = {}
    for set_ in SETS:
        f = find[(find["set"] == set_) & (find["flag"] == "environmental") & (find["tier"] == "primary")].head(N_PAIR_FIGURES)
        key = pairs[pairs["set"] == set_].set_index(["program", "source"])
        t = key.loc[list(zip(f["program"], f["representative"]))].reset_index()
        t["family_sources"] = f["sources"].values
        chosen[set_] = t
    need_p = sorted({p for t in chosen.values() for p in t["program"]})
    need_s = sorted({x for t in chosen.values() for x in t["source"]}, key=SOURCES.index)
    if need_p:
        stress_table = pu.read_stress_table(with_z=True)
        cdata = {pu.short(sample): cell_data(sample, stress_table, args.quick, need_p, need_s) for sample in pu.SAMPLES}
        pair_figures(out, shorts, chosen, cdata)

    # ---- summary
    L = [f"Pathway-level NCD analysis, step 3: pairs shared by the three samples ({time.strftime('%Y-%m-%d')})" + (" QUICK RUN" if args.quick else ""),
         f"Shared pair: same sign in {', '.join(shorts)}, interval (spatial blocks) excludes 0 in each, |rho| of {T_MAIN:g} or more in each; strict rule: {T_STRICT:g}.",
         f"Sets: {'; '.join(f'{k} = {v}' for k, v in SETS.items())}. Primary programs (46) unless stated; {n_perm} permutations.", ""]
    L.append("Pairs that pass the size and interval rule in one sample / in two samples (same sign) / in the three samples; programs with a shared pair; "
             "shared pairs without the marked programs; shared pairs with a composite")
    for _, c in counts.iterrows():
        L.append(f"  {c['set']:<10}{c['threshold']:<5g}{c['sources']:<14}({c['n_pairs']} pairs) " + " ".join(f"{s} {c[f'in_{s}']}" for s in shorts) + " / "
                 + " ".join(f"{shorts[a]}-{shorts[b]} {c[f'in_{shorts[a]}_and_{shorts[b]}']}" for a, b in itertools.combinations(range(len(shorts)), 2))
                 + f" / {c['in_all_three']}; {c['programs_with_a_shared_pair']} programs; not marked {c['in_all_three_not_marked']}; composites {c['composites_in_all_three']}")
    L += ["", "Chance: observed shared pairs | program rows shuffled within each sample: mean, 95th percentile, p | rule without intervals: data, null of step 2"]
    for _, c in chance.iterrows():
        L.append(f"  {c['set']:<10}{c['threshold']:<5g}{c['sources']:<14}{c['observed']} | {c['permutation_mean']:.1f}, {c['permutation_p95']:.0f}, p = {c['p_value']:.4f} | "
                 f"{c['observed_sign_and_size_only']}, {c['null_sign_and_size_only']}")
    for set_ in SETS:
        for f in FLAGS:
            x = find[(find["set"] == set_) & (find["flag"] == f)]
            L += ["", f"Findings (program x source family), {set_}, {f} sources: {len(x)} from {int(x['n_shared_sources'].sum()) if len(x) else 0} shared pairs, primary and secondary programs "
                      "(* marked in a sample; i = secondary; direction in the sense of the composite; smallest |rho| of the best source; shared sources of the family; "
                      f"sets of step 2 that support the weakest source, of {len(SUPPORT_SETS) - 1}" + ("; shared genes with the signature" if f == "expression" else "") + ")"]
            for _, r in x.iterrows():
                L.append(f"  {r['program']}{'*' if r['marked_any'] else ''}{' (i)' if r['tier'] == 'secondary' else ''} x {r['family']}: {r['direction']}, "
                         f"{r['best_min_abs_rho']:.3f}{' (strict)' if r['any_strict'] else ''}, {r['n_shared_sources']} of {r['n_sources_in_family']} [{r['sources']}], "
                         f"support {r['min_sets_support']}" + (f", genes {r['max_shared_genes']}" if f == "expression" else ""))
    L += ["", "Shared pairs in both sets (main and all_cells), environmental sources, primary programs:"]
    both = pairs[(pairs["flag"] == "environmental") & (pairs["tier"] == "primary")].groupby(["program", "source"])["set"].nunique()
    L.append("  " + ("; ".join(f"{p} x {s}" for (p, s), n in both.items() if n == 2) or "none"))
    L += ["", "Cell-wide ratio (reference row): sources with the same sign, interval excluding 0 and |rho| of 0.05 or more in the three samples (main set)"]
    d = data["main"]
    L.append("  " + ("; ".join(f"{SOURCES[j]} " + " / ".join(f"{d['R'][k, 0, j]:+.2f}" for k in range(len(shorts))) for j in np.where(d["shared"][T_MAIN][0])[0]) or "none"))
    L.append(f"\nRun time {time.time() - t0:.0f} s")
    with open(out + "summary.txt", "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L), flush=True)


if __name__ == "__main__":
    main()
