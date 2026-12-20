"""Gene-baseline task, step 3: the NCD substates against tumor stress (plans/ncd_module_gene_baseline.md, 5.3). Per
sample (BC, OC, CC) and feature set (pooled, equal, genes), the substates of step 2b are compared with the pre-defined
stress of the tumor cells. Single cells only: no score is pooled over neighbouring cells. Nothing is clustered here.
The substates found earlier from cytoplasmic expression are not used anywhere in this analysis (user).

Stress (cached tables of the stress analysis, read only; residual_utils.load_stress):
  sources    36 scores per cell: 10 composites (6 environmental, 4 expression-based) and 26 axes (18 environmental, 8
             expression-based), each standardised within the sample. Environmental = positions, labels and expression
             of the cells around the tumor cell (the main interest); expression-based = the tumor cell's own
             transcripts. Cell area and nucleus share are cell geometry, not stress.
  subtypes   the two pre-defined stress subtypes of a cell (stress_env, stress_expr): its leading composite, or
             Unstressed. Taken as cached (they were defined on scores standardised over five samples).

Per sample and feature set:
  substates x sources    mean of the source in every substate (SD of the sample); difference = mean in the substate
             minus mean of the other cells (the quantity of the heat maps and of the links); effect size of the
             partition = share of the variation of the source that lies between the substates. Difference and share
             also after cell geometry is taken out of the source (least-squares fit on the nucleus share of the cell
             area and the log cell area; the lean follows the nucleus share).
  substates x subtypes   contingency with each stress subtype: log2 of observed over expected (0.5 added to both),
             Cramer's V of the table.
  intervals  95 % percentile intervals over B_BOOT resamples of the 200 um tissue blocks of the sample (blocks drawn
             with replacement; neighbouring cells are not independent).
  links      a substate differs in a source when |difference| >= DIFF_MIN and the interval excludes 0; a substate is
             enriched in or depleted of a stress subtype when |log2| >= ENR_MIN and the interval excludes 0
             (thresholds confirmed by the user, 2026-12-05).
  The two granule axes are counted from cytoplasmic transcripts of the cell and follow the lean by construction; they
  stay among the sources (user, 2026-12-05) and their links are not read as stress.
Per sample (reference for the three sets): Spearman correlation over all cells of the lean and of the 46 program
scores (pooled z) with every source, and of the programs with the lean taken out (partial correlation on ranks);
block intervals for the lean.

Output: output/1_exploration/ncd/module/gene_baseline/3_stress/ (3_stress_quick/ with --quick: BC only)
  <sample>/<set>/scores/      profile.csv, effect_sizes.csv, profile_heatmap.png, boxplots.png, forest.png
  <sample>/<set>/subtypes/    enrichment_env.csv, enrichment_expr.csv, summary.csv, enrichment.png, composition.png, flow.png
  <sample>/<set>/spatial/     tissue_substates_vs_stress.png, tissue_top_sources.png (the environmental and the
                              expression-based source with the largest share between the substates)
  <sample>/scores_vs_stress/  lean.csv, programs.csv, programs_heatmap.png
  comparison/                 effect_sizes.csv, links.csv, subtype_summary.csv, <sample>_effect_sizes.png, <set>_profiles.png
  summary.txt

Run from this folder: python 3_stress.py [--quick]      (local, AIVC-env)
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
from scipy.stats import rankdata

B_BOOT = 200            # resamples of the tissue blocks
DIFF_MIN = 0.2          # link of a substate with a source: size of the difference (SD) ...
ENR_MIN = 0.5           # ... with a stress subtype: size of log2 observed / expected; both need an interval without 0
N_FOREST = 16           # substate differences in the forest figure
HEAT_LIM = 0.6          # colour limit of the profile heat maps (SD)
ENR_LIM = 1.0           # ... of the enrichment heat maps (log2)
RHO_LIM = 0.4           # ... of the correlation heat maps
ENV_COLOURS = {"Vascular deprivation": "#4477aa", "Crowding": "#aa3377", "Core isolation": "#ccbb44", "Immune attack": "#ee6677",
               "Myeloid contact": "#228833", "Stromal contact": "#66ccee", "Unstressed": "#bbbbbb"}
EXPR_COLOURS = {"Hypoxia (expr)": "#882255", "Heat shock": "#ee7733", "Inflammatory (TNFA/NFKB)": "#999933",
                "Interferon (IFNG)": "#009988", "Unstressed": "#bbbbbb"}      # hues different from the environmental subtypes
SUBTYPES = {"env": ("stress_env", "environmental stress subtype", ENV_COLOURS),
            "expr": ("stress_expr", "expression stress subtype", EXPR_COLOURS)}
FLAG_COLOURS = {"environmental": "#3b7ea1", "expression": "#e08a3c"}


# ---------------------------------------------------------------------------------------------------------------
# Statistics on tissue blocks: every quantity is computed from sums per block, so a resample is a set of block weights
# ---------------------------------------------------------------------------------------------------------------
def block_weights(n_blocks, rng):
    """(1 + B_BOOT) x blocks: row 0 all ones (the data), then the number of times a block is drawn in a resample."""
    return np.vstack([np.ones(n_blocks), rng.multinomial(n_blocks, np.full(n_blocks, 1 / n_blocks), size=B_BOOT)]).astype(np.float64)


def partition_numbers(block, n_blocks, lab, k, X, W):
    """Substates against scores. block, lab: codes per cell; X: cells x sources (missing allowed); W: block weights.
    Returns arrays over the rows of W: mean (rows x k x sources), diff (mean in the substate minus mean of the other
    cells) and share (rows x sources: share of the variation between the substates)."""
    ok = np.isfinite(X)
    X0 = np.where(ok, X, 0.0)
    n = len(lab)
    G = sparse.csr_matrix((np.ones(n), (block * k + lab, np.arange(n))), shape=(n_blocks * k, n))
    Gb = sparse.csr_matrix((np.ones(n), (block, np.arange(n))), shape=(n_blocks, n))
    cnt = np.asarray(G @ ok.astype(np.float64)).reshape(n_blocks, k, -1)
    sm = np.asarray(G @ X0).reshape(n_blocks, k, -1)
    sq = np.asarray(Gb @ X0 ** 2)
    N, S, Q = np.tensordot(W, cnt, axes=1), np.tensordot(W, sm, axes=1), W @ sq          # rows x k x sources; rows x sources
    Nt, St = N.sum(axis=1), S.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean, m = S / N, St / Nt
        diff = mean - (St[:, None, :] - S) / (Nt[:, None, :] - N)
        share = np.nansum(N * (mean - m[:, None, :]) ** 2, axis=1) / (Q - Nt * m ** 2)
    return mean, diff, share


def table_numbers(block, n_blocks, lab, k, cat, m, W):
    """Substates against a labelling (cat: codes 0 .. m - 1). Returns over the rows of W: counts (rows x k x m),
    log2 of observed over expected with 0.5 added to both, and Cramer's V of the table."""
    counts = np.bincount((block * k + lab) * m + cat, minlength=n_blocks * k * m).reshape(n_blocks, k, m).astype(np.float64)
    T = np.tensordot(W, counts, axes=1)
    N = T.sum(axis=(1, 2), keepdims=True)
    E = T.sum(axis=2, keepdims=True) * T.sum(axis=1, keepdims=True) / N
    with np.errstate(invalid="ignore", divide="ignore"):
        chi2 = np.where(E > 0, (T - E) ** 2 / E, 0.0).sum(axis=(1, 2))
    filled = ((T.sum(axis=2) > 0).sum(axis=1), (T.sum(axis=1) > 0).sum(axis=1))       # non-empty rows and columns of a resample
    v = np.sqrt(chi2 / (N.ravel() * np.maximum(np.minimum(*filled) - 1, 1)))
    return T, np.log2((T + 0.5) / (E + 0.5)), v


def interval(a):
    """2.5 and 97.5 percentiles over the resamples (rows 1.. of an array whose row 0 is the data)."""
    return np.nanpercentile(a[1:], 2.5, axis=0), np.nanpercentile(a[1:], 97.5, axis=0)


def without_geometry(X, cells):
    """Every column of X with the least-squares fit on the nucleus share of the cell area and the log cell area taken
    out (fitted on the cells with a value; the scale of the column is kept)."""
    D = np.column_stack([np.ones(len(cells)), cells["nucleus_share"].values, np.log(cells["cell_area"].values)])
    out = np.full_like(X, np.nan)
    for j in range(X.shape[1]):
        ok = np.isfinite(X[:, j])
        out[ok, j] = X[ok, j] - D[ok] @ np.linalg.lstsq(D[ok], X[ok, j], rcond=None)[0]
    return out


def ranks(X):
    """Ranks of every column, standardised (mean 0, SD 1)."""
    R = rankdata(X, axis=0)
    return (R - R.mean(axis=0)) / R.std(axis=0)


def lean_correlation(lean, S, block, n_blocks, W):
    """Spearman correlation of the lean with every source (cells with a value), over the rows of W (the ranks are
    those of the data). Returns rows x sources."""
    out = np.zeros((len(W), S.shape[1]))
    for j in range(S.shape[1]):
        ok = np.isfinite(S[:, j])
        a, b = ranks(lean[ok]), ranks(S[ok, j])
        st = np.column_stack([np.bincount(block[ok], weights=v, minlength=n_blocks) for v in (np.ones(ok.sum()), a, b, a * b, a * a, b * b)])
        n, sa, sb, sab, saa, sbb = (W @ st).T
        out[:, j] = (sab - sa * sb / n) / np.sqrt((saa - sa ** 2 / n) * (sbb - sb ** 2 / n))
    return out


def program_correlation(z, lean, S):
    """Spearman correlation of every program score with every source, plain and with the lean taken out (partial
    correlation on ranks); cells with a value of the source. Returns two arrays programs x sources."""
    plain, partial = np.zeros((z.shape[1], S.shape[1])), np.zeros((z.shape[1], S.shape[1]))
    full = np.isfinite(S).all(axis=0)
    Rz, Rl = ranks(z), ranks(lean)
    r_zl = Rz.T @ Rl / len(lean)
    for j in range(S.shape[1]):
        if full[j]:
            rs, rz, rl, r_pl = ranks(S[:, j]), Rz, Rl, r_zl
        else:
            ok = np.isfinite(S[:, j])
            rs, rz, rl = ranks(S[ok, j]), ranks(z[ok]), ranks(lean[ok])
            r_pl = rz.T @ rl / ok.sum()
        r_ps, r_sl = rz.T @ rs / len(rs), float(rl @ rs / len(rs))
        plain[:, j] = r_ps
        partial[:, j] = (r_ps - r_pl * r_sl) / np.sqrt((1 - r_pl ** 2) * (1 - r_sl ** 2))
    return plain, partial


# ---------------------------------------------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------------------------------------------
def label_lines(labels, width):
    """The substate labels on as few lines as fit the width (characters); a label is never broken."""
    lines, line = [], ""
    for x in labels:
        if line and len(line) + 3 + len(x) > width:
            lines.append(line)
            line = x
        else:
            line = x if not line else line + "   " + x
    return "\n".join(lines + [line])


def pct(x):
    return "<1%" if 0 < x < 0.005 else f"{x:.0%}"


def clean(ax):
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def heat(ax, M, lim, marks=None, fs=5.5, fmt="{:.2f}", cmap="coolwarm", text=None):
    im = ax.imshow(M, cmap=cmap, vmin=-lim, vmax=lim, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(M[i, j]):
                mark = marks is not None and marks[i, j]
                t = (text[i][j] if text is not None else fmt.format(M[i, j])).split("\n")
                ax.text(j, i, "\n".join([t[0] + ("*" if mark else "")] + t[1:]), ha="center", va="center",
                        fontsize=fs, color="white" if abs(M[i, j]) > 0.75 * lim else "black", fontweight="bold" if mark else "normal")
    return im


def flag_ticks(ax, sources, flag, breaks, fs=7):
    """Row labels of the sources, coloured by their kind, with lines between the groups of sources."""
    ax.set_yticks(range(len(sources)))
    ax.set_yticklabels(sources, fontsize=fs)
    for t, s in zip(ax.get_yticklabels(), sources):
        t.set_color(FLAG_COLOURS[flag[s]])
    for b in breaks:
        ax.axhline(b - 0.5, color="black", lw=0.8)


def flag_legend(fig, y=0.0):
    fig.legend(handles=[Patch(color=c, label=f"{k} source") for k, c in FLAG_COLOURS.items()], loc="lower left",
               bbox_to_anchor=(0.01, y), fontsize=7, frameon=False, ncol=2)


def fig_profile(prof, eff, table, sources, flag, breaks, title, path):
    k = len(table)
    piv = lambda c: prof.pivot(index="source", columns="substate", values=c).loc[sources, table["substate"]].values
    fig, axs = plt.subplots(1, 3, figsize=(7.5 + 1.9 * k, 9.5), gridspec_kw={"width_ratios": [k, k, 2.6]})
    for ax, col, mark, name in ((axs[0], "difference", "link", "mean of the source in the substate minus the\nother cells (SD); * the substate differs"),
                                (axs[1], "difference_without_geometry", "link_without_geometry", "the same, cell geometry taken out\nof the source")):
        im = heat(ax, piv(col), HEAT_LIM, marks=piv(mark).astype(bool))
        ax.set_xticks(range(k))
        ax.set_xticklabels(table["substate"], fontsize=8)
        ax.set_title(name, fontsize=9)
    flag_ticks(axs[0], sources, flag, breaks)
    axs[1].set_yticks([])
    for b in breaks:
        axs[1].axhline(b - 0.5, color="black", lw=0.8)
    e = eff.set_index("source").loc[sources]
    y = np.arange(len(sources))
    axs[2].barh(y, e["between_share"], color=[FLAG_COLOURS[flag[s]] for s in sources], height=0.7)
    axs[2].errorbar(e["between_share"], y, xerr=[e["between_share"] - e["ci_low"], e["ci_high"] - e["between_share"]], fmt="none", ecolor="black", lw=0.8)
    axs[2].plot(e["between_share_without_geometry"], y, "o", ms=3.5, mfc="white", mec="black", mew=0.8, label="cell geometry taken out")
    axs[2].set_ylim(len(sources) - 0.5, -0.5)
    axs[2].set_yticks([])
    axs[2].set_title("share of the variation of the\nsource between the substates", fontsize=9)
    axs[2].spines[["top", "right"]].set_visible(False)
    axs[2].set_xlabel("bar: share, 95 % block interval\ncircle: cell geometry taken out", fontsize=7)
    fig.colorbar(im, ax=list(axs), shrink=0.3, location="bottom", pad=0.07, label="SD of the sample")
    fig.suptitle(title + "\n" + label_lines(table["label"], 150), fontsize=9)
    flag_legend(fig, 0.1)
    ru.save_figure(fig, path)


def fig_boxplots(S, composites, lab, table, col, flag, title, path):
    fig, axs = plt.subplots(2, 5, figsize=(16, 6.4))
    for ax, name in zip(axs.ravel(), composites):
        v = S[name].values
        bp = ax.boxplot([v[(lab == i) & np.isfinite(v)] for i in range(len(table))], showfliers=False, patch_artist=True, widths=0.65,
                        medianprops={"color": "black"})
        for patch, c in zip(bp["boxes"], col):
            patch.set_facecolor(c)
        ax.axhline(0, color="0.6", lw=0.6, zorder=0)
        ax.set_xticklabels(table["substate"])
        ax.set_title(name, fontsize=10, color=FLAG_COLOURS[flag[name]])
        ax.spines[["top", "right"]].set_visible(False)
    for ax in axs[:, 0]:
        ax.set_ylabel("composite score (SD of the sample)", fontsize=8)
    fig.suptitle(title + "\n" + label_lines(table["label"], 190), fontsize=9)
    fig.tight_layout()
    flag_legend(fig, -0.03)
    ru.save_figure(fig, path)


def fig_forest(prof, flag, title, path):
    top = prof.reindex(prof["difference"].abs().sort_values(ascending=False).index).head(N_FOREST).iloc[::-1]
    fig, ax = plt.subplots(figsize=(8.5, 0.36 * len(top) + 1.6))
    y = np.arange(len(top))
    ax.errorbar(top["difference"], y, xerr=[top["difference"] - top["ci_low"], top["ci_high"] - top["difference"]], fmt="o", ms=4.5,
                color="black", ecolor="black", lw=1, label="difference, 95 % block interval")
    ax.plot(top["difference_without_geometry"], y, "o", ms=4.5, mfc="white", mec="crimson", mew=1, label="cell geometry taken out")
    ax.axvline(0, color="0.5", lw=0.7)
    for x in (-DIFF_MIN, DIFF_MIN):
        ax.axvline(x, color="0.7", lw=0.6, ls=":")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{s}  |  {r}" for s, r in zip(top["substate"], top["source"])], fontsize=7.5)
    for t, s in zip(ax.get_yticklabels(), top["source"]):
        t.set_color(FLAG_COLOURS[flag[s]])
    ax.set_xlabel("mean of the source in the substate minus the other cells (SD)")
    ax.legend(fontsize=7, frameon=False, loc="lower right")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(title + f"\nthe {len(top)} largest differences (dotted: {DIFF_MIN} SD)", fontsize=9)
    fig.tight_layout()
    flag_legend(fig, -0.04)
    ru.save_figure(fig, path)


def fig_enrichment(enr, table, title, path):
    fig, axs = plt.subplots(1, 2, figsize=(15, 1.4 + 0.62 * len(table)), gridspec_kw={"width_ratios": [7, 5]})
    for ax, (key, (_, name, colours)) in zip(axs, SUBTYPES.items()):
        e, names = enr[key], list(colours)
        piv = lambda c: e.pivot(index="substate", columns="stress_subtype", values=c).loc[table["substate"], names].values
        text = [[f"{a:+.2f}\n{int(b):,}" for a, b in zip(ra, rb)] for ra, rb in zip(piv("log2_enrichment"), piv("cells"))]
        im = heat(ax, piv("log2_enrichment"), ENR_LIM, marks=piv("link").astype(bool), fs=6.5, text=text)
        ax.set_xticks(range(len(names)))
        ax.set_xticklabels([textwrap.fill(n, 14) for n in names], fontsize=7.5)
        ax.set_yticks(range(len(table)))
        ax.set_yticklabels(table["substate"], fontsize=8)
        ax.set_title(name, fontsize=10)
        fig.colorbar(im, ax=ax, shrink=0.8, label="log2 observed / expected")
    fig.suptitle(title + "\nlog2 enrichment and cells; * enriched or depleted\n" + label_lines(table["label"], 170), fontsize=9)
    fig.tight_layout()
    ru.save_figure(fig, path)


def fig_composition(enr, table, col, title, path):
    fig, axs = plt.subplots(2, 2, figsize=(15, 8.5))
    for j, (key, (_, name, colours)) in enumerate(SUBTYPES.items()):
        e, names = enr[key], list(colours)
        C = e.pivot(index="substate", columns="stress_subtype", values="cells").loc[table["substate"], names].values
        ax = axs[0, j]                                   # stress subtypes within each substate, and within all cells
        rows = np.vstack([C / C.sum(axis=1, keepdims=True), C.sum(axis=0) / C.sum()])
        left = np.zeros(len(rows))
        for m, n in enumerate(names):
            ax.barh(range(len(rows)), rows[:, m], left=left, color=colours[n], label=n, height=0.75)
            left += rows[:, m]
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels(list(table["substate"]) + ["all cells"], fontsize=8)
        ax.invert_yaxis()
        ax.set_xlim(0, 1)
        ax.set_title(f"{name}: composition of each substate", fontsize=10)
        ax.legend(fontsize=7, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5))
        ax = axs[1, j]                                   # substates within each stress subtype, and within all cells
        rows = np.vstack([(C / C.sum(axis=0, keepdims=True)).T, C.sum(axis=1) / C.sum()])
        left = np.zeros(len(rows))
        for i in range(len(table)):
            ax.barh(range(len(rows)), rows[:, i], left=left, color=col[i], label=table["substate"][i], height=0.75)
            left += rows[:, i]
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels(names + ["all cells"], fontsize=8)
        ax.invert_yaxis()
        ax.set_xlim(0, 1)
        ax.set_title(f"{name}: substates within each stress subtype", fontsize=10)
        ax.legend(fontsize=7, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5))
    for ax in axs.ravel():
        ax.set_xlabel("share of the cells")
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle(title + "\n" + label_lines(table["label"], 170), fontsize=9)
    fig.tight_layout()
    ru.save_figure(fig, path)


def fig_flow(codes, names, colours, labels, title, path):
    """Three columns of stacked blocks (environmental subtype, substate, expression subtype) with bands between
    neighbouring columns; the width of a band is the number of cells shared. codes, names, colours: per column."""
    fig, ax = plt.subplots(figsize=(11, 7.5))
    n, gap, width = len(codes[0]), 0.012, 0.07
    xs, pos = [0.0, 1.0, 2.0], []
    for c, nm in zip(codes, names):
        size = np.bincount(c, minlength=len(nm)) / n
        start = np.concatenate([[0], np.cumsum(size + gap)[:-1]])
        pos.append((start, size))
    for a in (0, 1):                                    # bands
        ka, kb = len(names[a]), len(names[a + 1])
        T = np.bincount(codes[a] * kb + codes[a + 1], minlength=ka * kb).reshape(ka, kb) / n
        off_a, off_b = pos[a][0].copy(), pos[a + 1][0].copy()
        t = np.linspace(0, 1, 40)
        s = 3 * t ** 2 - 2 * t ** 3
        for i in range(ka):
            for j in range(kb):
                if T[i, j] <= 0:
                    continue
                y0, y1 = off_a[i], off_b[j]
                lo = y0 + (y1 - y0) * s
                ax.fill_between(xs[a] + width / 2 + (xs[a + 1] - xs[a] - width) * t, lo, lo + T[i, j],
                                color=colours[1][i if a == 1 else j], alpha=0.45, lw=0)
                off_a[i] += T[i, j]
                off_b[j] += T[i, j]
    for x, (start, size), nm, colr, side in zip(xs, pos, names, colours, ("right", "center", "left")):
        for i in range(len(nm)):
            ax.add_patch(plt.Rectangle((x - width / 2, start[i]), width, size[i], color=colr[i], lw=0))
            if size[i] > 0 and side == "center":
                ax.text(x, start[i] + size[i] / 2, f"{nm[i]} {pct(size[i])}", ha="center", va="center", fontsize=6.5, fontweight="bold")
            elif size[i] > 0:
                ax.text(x + (-width / 2 - 0.03 if side == "right" else width / 2 + 0.03), start[i] + size[i] / 2,
                        f"{nm[i]} ({pct(size[i])})", ha=side, va="center", fontsize=7.5)
    ax.set_xlim(-0.75, 2.75)
    ax.set_ylim(max(p[0][-1] + p[1][-1] for p in pos) + 0.01, -0.06)
    for x, t in zip(xs, ("environmental stress subtype", "NCD substate", "expression stress subtype")):
        ax.text(x, -0.03, t, ha="center", va="center", fontsize=9.5)
    clean(ax)
    ax.set_title(title + "; bands are coloured by the substate\n" + label_lines(labels, 110), fontsize=9)
    ru.save_figure(fig, path)


def tissue_view(cells):
    """Limits of a tissue map (the 0.1 to 99.9 % range of the coordinates plus a margin) and the figure size of a panel."""
    x, y = cells["global_x"].values, cells["global_y"].values
    (x0, x1), (y0, y1) = np.percentile(x, [0.1, 99.9]), np.percentile(y, [0.1, 99.9])
    x0, x1, y0, y1 = x0 - 0.03 * (x1 - x0), x1 + 0.03 * (x1 - x0), y0 - 0.03 * (y1 - y0), y1 + 0.03 * (y1 - y0)
    w, h = x1 - x0, y1 - y0
    return x, y, (x0, x1, y0, y1), (6.0 * w / max(w, h), 6.0 * h / max(w, h))


def tissue_panel(ax, x, y, lim, order, title, colour=None, values=None, legend=None, fig=None):
    if values is None:
        ax.scatter(x[order], y[order], c=[colour[i] for i in order], s=0.25, lw=0, rasterized=True)
        ax.legend(handles=legend, loc="upper center", bbox_to_anchor=(0.5, 0.0), fontsize=7, frameon=False, ncol=1)
    else:
        sc = ax.scatter(x[order], y[order], c=values[order], cmap="coolwarm", vmin=-2, vmax=2, s=0.25, lw=0, rasterized=True)
        fig.colorbar(sc, ax=ax, shrink=0.5, location="bottom", pad=0.02, label="SD of the sample")
    ax.set_aspect("equal")
    ax.set_anchor("N")
    ax.set_xlim(lim[0], lim[1])
    ax.set_ylim(lim[3], lim[2])
    clean(ax)
    ax.set_title(title, fontsize=10)


def fig_tissue(cells, lab, table, col, extra, S, top, flag, title, path_labels, path_sources):
    x, y, lim, (pw, ph) = tissue_view(cells)
    order = np.random.default_rng(ru.SEED).permutation(len(x))
    sub_col = np.array(col, dtype=object)[lab]
    sub_leg = [Patch(color=col[i], label=f"{r['label']} ({r['share']:.0%})") for i, r in table.iterrows()]
    fig, axs = plt.subplots(1, 3, figsize=(3 * pw + 0.6, ph + 2.6))
    tissue_panel(axs[0], x, y, lim, order, "NCD substate", colour=sub_col, legend=sub_leg)
    for ax, (key, (column, name, colours)) in zip(axs[1:], SUBTYPES.items()):
        v = extra[column].values
        share = pd.Series(v).value_counts(normalize=True)
        tissue_panel(ax, x, y, lim, order, name, colour=np.array([colours[a] for a in v], dtype=object),
                     legend=[Patch(color=c, label=f"{n} ({pct(share.get(n, 0))})") for n, c in colours.items()])
    fig.suptitle(title, fontsize=11)
    fig.tight_layout()
    ru.save_figure(fig, path_labels)
    fig, axs = plt.subplots(1, 1 + len(top), figsize=((1 + len(top)) * pw + 0.6, ph + 2.6))
    tissue_panel(axs[0], x, y, lim, order, "NCD substate", colour=sub_col, legend=sub_leg)
    for ax, (name, share) in zip(axs[1:], top):
        v = np.nan_to_num(S[name].values)
        tissue_panel(ax, x, y, lim, order, f"{name} ({flag[name]})\n{share:.1%} of its variation between the substates", values=v, fig=fig)
    fig.suptitle(title + "\nthe environmental and the expression-based source with the largest share between the substates", fontsize=11)
    fig.tight_layout()
    ru.save_figure(fig, path_sources)


def fig_programs(lean_rho, plain, partial, programs, sources, flag, breaks, title, path):
    fig, axs = plt.subplots(1, 2, figsize=(21, 11.5))
    for ax, M, rows, name in ((axs[0], np.vstack([lean_rho[None, :], plain]), ["Lean (all genes)"] + list(programs), "Spearman correlation with the source"),
                              (axs[1], np.vstack([np.full((1, partial.shape[1]), np.nan), partial]), [""] + list(programs),
                               "programs with the lean taken out (partial correlation on ranks)")):
        im = ax.imshow(M, cmap="coolwarm", vmin=-RHO_LIM, vmax=RHO_LIM, aspect="auto")
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels(rows, fontsize=6.5)
        ax.set_xticks(range(len(sources)))
        ax.set_xticklabels(sources, fontsize=6.5, rotation=90)
        for t, s in zip(ax.get_xticklabels(), sources):
            t.set_color(FLAG_COLOURS[flag[s]])
        for b in breaks:
            ax.axvline(b - 0.5, color="black", lw=0.8)
        ax.set_title(name, fontsize=10)
        fig.colorbar(im, ax=ax, shrink=0.5, label="Spearman correlation")
    for ax in axs:
        ax.axhline(0.5, color="black", lw=0.8)
    fig.suptitle(title, fontsize=11)
    fig.tight_layout()
    flag_legend(fig, -0.02)
    ru.save_figure(fig, path)


def fig_effect_sizes(eff, sample, sources, flag, breaks, path):
    e = eff[eff["sample"] == sample]
    sets = [k for k in ru.FEATURE_SETS if k in set(e["set"])]
    M = np.column_stack([e[e["set"] == k].set_index("source").loc[sources, c].values for c in ("between_share", "between_share_without_geometry") for k in sets])
    fig, ax = plt.subplots(figsize=(2.6 + 1.05 * M.shape[1], 9.5))
    M = 100 * M
    im = ax.imshow(M, cmap="Reds", vmin=0, vmax=max(5, np.nanmax(M)), aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            ax.text(j, i, f"{M[i, j]:.1f}", ha="center", va="center", fontsize=6.5, color="white" if M[i, j] > 0.6 * im.get_clim()[1] else "black")
    ax.set_xticks(range(M.shape[1]))
    ax.set_xticklabels(sets + [f"{k}\nwithout\ngeometry" for k in sets], fontsize=7.5)
    ax.axvline(len(sets) - 0.5, color="black", lw=0.8)
    flag_ticks(ax, sources, flag, breaks)
    fig.colorbar(im, ax=ax, shrink=0.4, label="share of the variation between the substates (%)")
    ax.set_title(f"{sample}: share of the variation of each source between the substates (%)\nof the three feature sets", fontsize=9)
    fig.tight_layout()
    flag_legend(fig, -0.02)
    ru.save_figure(fig, path)


def fig_set_profiles(profiles, tables, kind, sources, flag, breaks, path):
    """One feature set, the three samples side by side: sources x substates, difference of the substate."""
    names = [s for s in profiles if kind in profiles[s]]
    ks = [len(tables[s][kind]) for s in names]
    fig, axs = plt.subplots(1, len(names), figsize=(3.2 + 1.25 * sum(ks), 9.8), gridspec_kw={"width_ratios": ks}, squeeze=False)
    for ax, s in zip(axs[0], names):
        p, t = profiles[s][kind], tables[s][kind]
        piv = lambda c: p.pivot(index="source", columns="substate", values=c).loc[sources, t["substate"]].values
        im = heat(ax, piv("difference"), HEAT_LIM, marks=piv("link").astype(bool))
        ax.set_xticks(range(len(t)))
        ax.set_xticklabels([textwrap.fill(x.split(" ", 1)[1].split(" (")[0], 14) + f"\n{x.split(' ', 1)[0]}" for x in t["label"]], fontsize=6, rotation=0)
        ax.set_title(s, fontsize=10)
        ax.set_yticks([])
        for b in breaks:
            ax.axhline(b - 0.5, color="black", lw=0.8)
    flag_ticks(axs[0, 0], sources, flag, breaks)
    fig.colorbar(im, ax=axs[0], shrink=0.35, location="bottom", pad=0.09, label="mean of the source in the substate minus the other cells (SD)")
    fig.suptitle(f"Feature set {kind}: the substates of the three samples against the stress sources (* substate differs)", fontsize=10)
    flag_legend(fig, 0.02)
    ru.save_figure(fig, path)


# ---------------------------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="development run: BC only")
    args = ap.parse_args()
    t0 = time.time()
    out = ru.step_dir("gene_baseline", "3_stress", args.quick)
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out + "comparison")
    ann = ru.step_dir("gene_baseline", "2b_annotation")
    step1 = ru.step_dir("gene_baseline", "1_scores")
    samples = ru.SAMPLES[:1] if args.quick else ru.SAMPLES
    env_axes, expr_axes, comp_env, comp_expr = ru.stress_definitions()
    composites = list(comp_env) + list(comp_expr)
    breaks = [len(comp_env), len(composites), len(composites) + len(env_axes)]         # groups of sources in every figure
    summary, eff_all, link_rows, v_rows = [], [], [], []
    profiles, tables = {}, {}

    for si, sample in enumerate(samples):
        s = ru.short(sample)
        Xc, Xn, cell_ids, genes = ru.load_counts(sample)
        pi = ru.gene_baseline(Xc, Xn)["pi"].values
        programs, M = ru.load_programs(genes)
        z, lean = ru.program_and_lean(Xc, Xn, pi, M)
        f = np.load(step1 + f"{s}_scores.npz", allow_pickle=True)
        assert np.array_equal(f["cells"].astype(str), cell_ids) and np.abs(f["z"] - z).max() < 1e-4 \
            and np.abs(f["lean_z"] - lean).max() < 1e-3, "scores differ from step 1"
        del Xc, Xn
        cells = ru.cell_table(sample, cell_ids)
        Sdf, flag, extra = ru.load_stress(sample, cell_ids)
        sources = list(Sdf.columns)
        assert sources[:len(composites)] == composites and len(sources) == 36
        S = Sdf.values
        Sg = without_geometry(S, cells)
        block_names, block = np.unique(extra["block"].values, return_inverse=True)
        nb = len(block_names)
        W = block_weights(nb, np.random.default_rng([ru.SEED, si]))
        n = len(cell_ids)
        print(f"{s}: {n:,} cells, {nb:,} tissue blocks ({time.time() - t0:.0f} s)", flush=True)
        summary.append(f"\n===== {s}: {n:,} cells, {nb:,} tissue blocks of 200 um")
        for key, (column, name, colours) in SUBTYPES.items():
            share = extra[column].value_counts(normalize=True)
            assert set(share.index) <= set(colours), f"unknown {column}"
            summary.append(f"  {name}: " + ", ".join(f"{a} {share.get(a, 0):.1%}" for a in colours))

        # lean and programs against the sources (reference for the three sets)
        d = out + f"{s}/scores_vs_stress/"
        os.makedirs(d)
        lr = lean_correlation(lean, S, block, nb, W)
        lo, hi = interval(lr)
        lean_tab = pd.DataFrame({"source": sources, "kind": [flag[x] for x in sources], "spearman": lr[0], "ci_low": lo, "ci_high": hi})
        lean_tab.to_csv(d + "lean.csv", index=False, float_format="%.4g")
        plain, partial = program_correlation(z, lean, S)
        pd.DataFrame({"program": np.repeat(programs, len(sources)), "source": np.tile(sources, len(programs)),
                      "kind": np.tile([flag[x] for x in sources], len(programs)), "spearman": plain.ravel(),
                      "spearman_without_lean": partial.ravel()}).to_csv(d + "programs.csv", index=False, float_format="%.4g")
        fig_programs(lr[0], plain, partial, programs, sources, flag, breaks,
                     f"{s}: NCD scores of single cells against the stress sources (all {n:,} tumor cells)", d + "programs_heatmap.png")
        top = lean_tab.reindex(lean_tab["spearman"].abs().sort_values(ascending=False).index).head(5)
        summary.append("  lean against the sources, largest Spearman correlations: "
                       + "; ".join(f"{r['source']} {r['spearman']:+.2f} [{r['ci_low']:+.2f}, {r['ci_high']:+.2f}]" for _, r in top.iterrows()))
        i, j = np.unravel_index(np.abs(partial).argmax(), partial.shape)
        summary.append(f"  programs with the lean taken out: largest |correlation| {partial[i, j]:+.3f} ({programs[i]} with {sources[j]}); "
                       f"{int((np.abs(partial) >= 0.05).sum())} of {partial.size} pairs at 0.05 or more, {int((np.abs(partial) >= 0.1).sum())} at 0.1 or more")

        profiles[s], tables[s] = {}, {}
        for kind in ru.FEATURE_SETS:
            table = pd.read_csv(ann + f"{s}/{kind}/annotation/substates.csv")
            if "single_gene" not in table:
                table["single_gene"] = np.nan
            cs = pd.read_csv(ann + f"{s}/{kind}/annotation/cell_substates.csv.gz")
            assert np.array_equal(cs["cell"].astype(str).values, cell_ids), "cells differ from step 2b"
            lab = cs["substate"].str[1:].astype(int).values - 1
            k = len(table)
            assert np.array_equal(np.bincount(lab, minlength=k), table["cells"].values), "substates differ from step 2b"
            col = ru.substate_colours(table)
            d = {x: out + f"{s}/{kind}/{x}/" for x in ("scores", "subtypes", "spatial")}
            for x in d.values():
                os.makedirs(x)
            title = f"{s}, feature set {kind}: NCD substates against tumor stress"

            # substates against the sources
            mean, diff, share = partition_numbers(block, nb, lab, k, S, W)
            _, diff_g, share_g = partition_numbers(block, nb, lab, k, Sg, W)
            (dl, dh), (gl, gh) = interval(diff), interval(diff_g)
            link = (np.abs(diff[0]) >= DIFF_MIN) & (dl * dh > 0)
            link_g = (np.abs(diff_g[0]) >= DIFF_MIN) & (gl * gh > 0)
            prof = pd.DataFrame({"source": np.tile(sources, k), "kind": np.tile([flag[x] for x in sources], k),
                                 "substate": np.repeat(table["substate"].values, len(sources)), "label": np.repeat(table["label"].values, len(sources)),
                                 "mean": mean[0].ravel(), "difference": diff[0].ravel(), "ci_low": dl.ravel(), "ci_high": dh.ravel(), "link": link.ravel(),
                                 "difference_without_geometry": diff_g[0].ravel(),
                                 "ci_low_without_geometry": gl.ravel(), "ci_high_without_geometry": gh.ravel(), "link_without_geometry": link_g.ravel()})
            el, eh = interval(share)
            eff = pd.DataFrame({"source": sources, "kind": [flag[x] for x in sources], "between_share": share[0], "ci_low": el, "ci_high": eh,
                                "between_share_without_geometry": share_g[0]})
            prof.to_csv(d["scores"] + "profile.csv", index=False, float_format="%.4g")
            eff.to_csv(d["scores"] + "effect_sizes.csv", index=False, float_format="%.4g")
            fig_profile(prof, eff, table, sources, flag, breaks, title, d["scores"] + "profile_heatmap.png")
            fig_boxplots(Sdf, composites, lab, table, col, flag, title, d["scores"] + "boxplots.png")
            fig_forest(prof, flag, title, d["scores"] + "forest.png")

            # substates against the stress subtypes
            enr, v_text = {}, []
            for key, (column, name, colours) in SUBTYPES.items():
                names = list(colours)
                cat = pd.Categorical(extra[column].values, categories=names).codes.astype(np.int64)
                T, L, V = table_numbers(block, nb, lab, k, cat, len(names), W)
                (ll, lh), (vl, vh) = interval(L), interval(V)
                e = pd.DataFrame({"substate": np.repeat(table["substate"].values, len(names)), "label": np.repeat(table["label"].values, len(names)),
                                  "stress_subtype": np.tile(names, k), "cells": T[0].ravel().astype(int),
                                  "share_of_substate": (T[0] / T[0].sum(axis=1, keepdims=True)).ravel(),
                                  "share_of_subtype": (T[0] / np.maximum(T[0].sum(axis=0, keepdims=True), 1)).ravel(),
                                  "log2_enrichment": L[0].ravel(), "ci_low": ll.ravel(), "ci_high": lh.ravel()})
                e["link"] = (e["log2_enrichment"].abs() >= ENR_MIN) & (e["ci_low"] * e["ci_high"] > 0)
                e.to_csv(d["subtypes"] + f"enrichment_{key}.csv", index=False, float_format="%.4g")
                enr[key] = e
                v_rows.append({"sample": s, "set": kind, "labelling": column, "cramers_v": V[0], "ci_low": float(vl), "ci_high": float(vh),
                               "links": int(e["link"].sum())})
                v_text.append(f"{name}: Cramer's V {V[0]:.3f} [{float(vl):.3f}, {float(vh):.3f}], {int(e['link'].sum())} substate-subtype pairs enriched or depleted")
                for _, r in e[e["link"]].iterrows():
                    link_rows.append({"sample": s, "set": kind, "substate": r["substate"], "label": r["label"], "against": column,
                                      "source": r["stress_subtype"], "kind": "environmental" if key == "env" else "expression",
                                      "value": r["log2_enrichment"], "ci_low": r["ci_low"], "ci_high": r["ci_high"], "value_without_geometry": np.nan,
                                      "link_without_geometry": np.nan})
            pd.DataFrame([r for r in v_rows if r["sample"] == s and r["set"] == kind]).drop(columns=["sample", "set"]) \
                .to_csv(d["subtypes"] + "summary.csv", index=False, float_format="%.4g")
            fig_enrichment(enr, table, title, d["subtypes"] + "enrichment.png")
            fig_composition(enr, table, col, title, d["subtypes"] + "composition.png")
            codes = [pd.Categorical(extra["stress_env"].values, categories=list(ENV_COLOURS)).codes, lab,
                     pd.Categorical(extra["stress_expr"].values, categories=list(EXPR_COLOURS)).codes]
            fig_flow(codes, [list(ENV_COLOURS), list(table["substate"]), list(EXPR_COLOURS)],
                     [list(ENV_COLOURS.values()), col, list(EXPR_COLOURS.values())], table["label"], title, d["subtypes"] + "flow.png")

            # tissue: beside the substates, the environmental and the expression-based source with the largest share
            top = pd.concat([eff[eff["kind"] == fl].sort_values("between_share", ascending=False).head(1) for fl in ru.FLAGS])
            fig_tissue(cells, lab, table, col, extra, Sdf, list(zip(top["source"], top["between_share"])), flag, title,
                       d["spatial"] + "tissue_substates_vs_stress.png", d["spatial"] + "tissue_top_sources.png")

            for _, r in prof[prof["link"]].iterrows():
                link_rows.append({"sample": s, "set": kind, "substate": r["substate"], "label": r["label"], "against": "source", "source": r["source"],
                                  "kind": r["kind"], "value": r["difference"], "ci_low": r["ci_low"], "ci_high": r["ci_high"],
                                  "value_without_geometry": r["difference_without_geometry"], "link_without_geometry": r["link_without_geometry"]})
            e2 = eff.copy()
            e2.insert(0, "set", kind)
            e2.insert(0, "sample", s)
            eff_all.append(e2)
            profiles[s][kind], tables[s][kind] = prof, table
            lk = prof[prof["link"]]
            summary.append(f"\n{s}, feature set {kind} ({k} substates: " + "; ".join(table["label"]) + ")")
            for fl in ru.FLAGS:
                e3 = eff[eff["kind"] == fl].sort_values("between_share", ascending=False).head(4)
                summary.append(f"  {fl} sources with the largest share between the substates: "
                               + "; ".join(f"{r['source']} {r['between_share']:.1%} [{r['ci_low']:.1%}, {r['ci_high']:.1%}], without geometry "
                                           f"{r['between_share_without_geometry']:.1%}" for _, r in e3.iterrows()))
                l3 = lk[lk["kind"] == fl]
                summary.append(f"  {fl}: {len(l3)} substate-source differences of {DIFF_MIN} SD or more ({int(l3['link_without_geometry'].sum())} "
                               f"also with cell geometry taken out)"
                               + ("" if l3.empty else ": " + "; ".join(
                                   f"{r['substate']} {r['source']} {r['difference']:+.2f} [{r['ci_low']:+.2f}, {r['ci_high']:+.2f}] (without geometry "
                                   f"{r['difference_without_geometry']:+.2f})"
                                   for _, r in l3.reindex(l3["difference"].abs().sort_values(ascending=False).index).head(6).iterrows())))
            for key, text in zip(SUBTYPES, v_text):
                e = enr[key][enr[key]["link"]]
                summary.append("  " + text + ("" if e.empty else ": " + "; ".join(
                    f"{r['substate']} {r['stress_subtype']} {r['log2_enrichment']:+.2f} [{r['ci_low']:+.2f}, {r['ci_high']:+.2f}]"
                    for _, r in e.reindex(e["log2_enrichment"].abs().sort_values(ascending=False).index).head(6).iterrows())))
            print(f"  {s}, {kind}: done ({time.time() - t0:.0f} s)", flush=True)

    # comparison of the sets and samples
    eff_all = pd.concat(eff_all, ignore_index=True)
    eff_all.to_csv(out + "comparison/effect_sizes.csv", index=False, float_format="%.4g")
    pd.DataFrame(v_rows).to_csv(out + "comparison/subtype_summary.csv", index=False, float_format="%.4g")
    links = pd.DataFrame(link_rows, columns=["sample", "set", "substate", "label", "against", "source", "kind", "value", "ci_low", "ci_high",
                                             "value_without_geometry", "link_without_geometry"])
    # a link is shared when the matching substate has it with the same sign in every sample. Substates are matched by
    # their kind: the single gene, or among the other substates the most nucleus-leaning one, the most
    # cytoplasm-leaning one, and in between the lean level
    group = {}
    for s in tables:
        for kind in tables[s]:
            t = tables[s][kind]
            rest = t[t["type"] != "single gene"]
            for _, r in t.iterrows():
                group[(s, kind, r["substate"])] = r["single_gene"] if r["type"] == "single gene" else \
                    "most nucleus-leaning" if r["substate"] == rest["substate"].iloc[0] else \
                    "most cytoplasm-leaning" if r["substate"] == rest["substate"].iloc[-1] else r["lean_level"].lower()
    links.insert(4, "substate_kind", [group[(r["sample"], r["set"], r["substate"])] for _, r in links.iterrows()])
    sign = np.sign(links["value"])
    count = links.assign(sign=sign).groupby(["set", "substate_kind", "against", "source", "sign"])["sample"].transform("nunique")
    links["in_all_samples"] = (count == len(samples)) & (len(samples) > 1)
    links.to_csv(out + "comparison/links.csv", index=False, float_format="%.4g")
    for sample in samples:
        fig_effect_sizes(eff_all, ru.short(sample), sources, flag, breaks, out + f"comparison/{ru.short(sample)}_effect_sizes.png")
    for kind in ru.FEATURE_SETS:
        fig_set_profiles(profiles, tables, kind, sources, flag, breaks, out + f"comparison/{kind}_profiles.png")

    head = [f"Gene-baseline task, step 3: NCD substates against tumor stress{' -- QUICK RUN (BC only)' if args.quick else ''} "
            f"({time.strftime('%Y-%m-%d %H:%M')})",
            f"36 stress sources standardised within the sample (10 composites, 26 axes; environmental or expression-based); intervals: 95 %, "
            f"{B_BOOT} resamples of 200 um tissue blocks. A substate differs in a source at a difference of {DIFF_MIN} SD (mean in the substate minus "
            f"the other cells) with an interval without 0; it is enriched in or depleted of a stress subtype at |log2 observed / expected| of "
            f"{ENR_MIN} with an interval without 0. 'Without geometry': the fit of the source on the nucleus share of the cell area and the log "
            f"cell area taken out."]
    tail = ["", "Links over the samples (matching substates: the same single gene, or the most nucleus-leaning, the most cytoplasm-leaning or the "
            "same lean level among the others; same sign):"]
    for kind in ru.FEATURE_SETS:
        lk = links[links["set"] == kind]
        sh = lk[lk["in_all_samples"]].drop_duplicates(["substate_kind", "against", "source"])
        tail.append(f"  {kind}: {len(lk)} links (" + ", ".join(f"{ru.short(x)} {int((lk['sample'] == ru.short(x)).sum())}" for x in samples)
                    + f"); in all samples: {len(sh)}" + ("" if sh.empty else ": " + "; ".join(
                        f"{r['substate_kind']} / {r['source']} ({'+' if r['value'] > 0 else '-'})" for _, r in sh.iterrows())))
    tail.append(f"\nrun time {time.time() - t0:.0f} s")
    open(out + "summary.txt", "w").write("\n".join(head + summary + tail) + "\n")
    print("\n".join(head + summary + tail), flush=True)


if __name__ == "__main__":
    main()
