"""Pathway-level NCD analysis, step 1c: check of the stress scores before they are used
(plans/ncd_pathway_exploration.md, sections 5, 7 and 12.4). No NCD score is correlated with a stress score, and the
cached stress table is read and not changed.

Why: the NCD of step 2 is pooled over a cell and its 20 nearest tumor cells. A stress score that is noisy in one
cell would weaken every correlation with it, so the 26 single axes are checked on their own.

Input: the cached stress table (output/1_exploration/stress/stress_axes/stress_scores.csv) and the pooled counts of
step 1 (cells, coordinates; counts of the programs that match an expression signature). Per sample, on its own.
  flag        environmental (18 axes) or expression (8 axes) (pathway_utils.STRESS_ENV, STRESS_EXPR)
  neighbourhood  the cell and its K nearest tumor cells of the analysis, K = pathway_utils.MAIN_NEIGHBOURS (20)
  pooled      mean of the scores over the neighbourhood: the form of the expression axes in step 2 (user)
A  every axis: share of zeros, largest tie, distinct values; agreement of a cell with its neighbours (Spearman of the
   score of the cell with the mean of its K nearest tumor cells, the cell left out); Spearman of the score of the cell
   with the pooled score.
B  expression axes: Spearman of the single-cell score with the pooled score. Reliability by a proxy: the expression
   of the matching gene program (its share of the transcripts) in two halves of the transcripts, in one cell and
   pooled over the neighbourhood; and how closely the program follows the axis.
C  the stress table of step 2 (environmental: the cell; expression: pooled): Spearman between the axes, pairs with
   an absolute value of REDUNDANT or more.
D  active cells (top quarter of the neighbourhood activity of a program): spread of each stress score among them
   against all cells (SD of the within-sample ranks, ratio), to see whether the selection truncates a stress source.

Run from this folder (AIVC-env) after step 1:  python 1c_stress_check.py [--quick]
Output: output/1_exploration/ncd/pathway/1c_stress/ (emptied first)
  axes.csv, expression_pooling.csv, redundant_pairs.csv, active_spread.csv, summary.txt
  stress_axes.png, expression_pooling.png, active_spread.png
  <sample>/axis_correlation.csv and .png, expression_maps.png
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
from scipy.stats import rankdata

import pathway_utils as pu

STEP = "1c_stress"
K = pu.MAIN_NEIGHBOURS
REDUNDANT = 0.8
# expression signature -> the gene program with the same genes (0_programs/shared_with_signatures.csv)
PROXY = {"hypoxia": "Hypoxia", "tnfa_nfkb": "TNFA signalling via NFKB", "ifng": "Interferon response",
         "sg_markers": "Stress-granule markers", "heat_shock": "Heat shock (compact)"}
MAP_AXES = ["hypoxia", "tnfa_nfkb", "ifng"]
STREAM = 7      # random stream of this step (step 1b uses 0 to 6 and 8)


def rank_corr(X):
    """Spearman between the columns of X."""
    return np.corrcoef(np.column_stack([rankdata(X[:, j]) for j in range(X.shape[1])]), rowvar=False)


def analyse(sample, i_sample, stress_table, table, quick, out):
    rng = np.random.default_rng([pu.SEED, i_sample, STREAM])
    s = pu.short(sample)
    C, N, cells, names = pu.load_program_counts(sample, quick)
    os.makedirs(out + s, exist_ok=True)
    n = len(cells)
    S = pu.load_stress(stress_table, sample, cells)
    W, radius = pu.neighbour_matrix(cells, K)                       # with the cell
    W0, _ = pu.neighbour_matrix(cells, K, include_self=False)       # the neighbours only
    X = S.values
    nb_mean = pu.neighbour_mean(W0, X)
    pooled = pu.neighbour_mean(W, X)
    S2 = pu.pooled_stress(W, S)                                     # the table of step 2
    assert np.allclose(S2[pu.STRESS_EXPR].values, pooled[:, [pu.STRESS_AXES.index(a) for a in pu.STRESS_EXPR]])
    fin = np.isfinite(X)
    sp = lambda a, b: pu.spearman(a[np.isfinite(a) & np.isfinite(b)], b[np.isfinite(a) & np.isfinite(b)])

    # A: every axis
    rows = []
    for j, a in enumerate(pu.STRESS_AXES):
        v, counts = np.unique(X[fin[:, j], j], return_counts=True)
        rows.append({"sample": s, "axis": a, "flag": pu.stress_flag(a), "n_cells": n, "n_missing": int((~fin[:, j]).sum()),
                     "share_zero": float((X[:, j] == 0).mean()),
                     "largest_tie": float(counts.max() / n), "n_distinct": len(v),
                     "neighbour_agreement": sp(X[:, j], nb_mean[:, j]),
                     "share_zero_pooled": float((pooled[:, j] == 0).mean()),
                     "rho_cell_pooled": sp(X[:, j], pooled[:, j]),
                     "step2": "cell" if a in pu.STRESS_ENV else f"mean over the neighbourhood ({K} cells)"})
    axes = pd.DataFrame(rows)

    # B: reliability of the expression signatures by the matching program, in one cell and pooled
    T, depth = C + N, cells["depth"].values
    T1 = rng.binomial(T, 0.5)
    D1 = T1 + rng.binomial(depth[:, None] - T, 0.5)       # depth of the half: the program's half and a half of the rest
    T2, D2 = T - T1, depth[:, None] - D1
    pool = lambda M: pu.pool_neighbours(W, M)
    prox = []
    for a, prog in PROXY.items():
        j, ja = names.index(prog), pu.STRESS_AXES.index(a)
        share = T[:, j] / depth
        prox.append({"sample": s, "axis": a, "program": prog, "panel_genes": int(table.set_index("program").loc[prog, "panel_genes"]),
                     "rho_axis_program": pu.spearman(X[:, ja], share),
                     "reliability_cell": pu.spearman(T1[:, j] / np.maximum(D1[:, j], 1), T2[:, j] / np.maximum(D2[:, j], 1)),
                     "reliability_pooled": pu.spearman(pool(T1[:, j]) / np.maximum(pool(D1[:, j]), 1), pool(T2[:, j]) / np.maximum(pool(D2[:, j]), 1)),
                     "rho_cell_pooled": pu.spearman(X[:, ja], pooled[:, ja])})
    prox = pd.DataFrame(prox)

    # C: correlation between the axes in the form of step 2
    full = fin.all(axis=1)      # parts C and D: the cells with a value in every axis
    Z = S2[pu.STRESS_AXES].values[full]
    R = rank_corr(Z)
    pd.DataFrame(R, index=pu.STRESS_AXES, columns=pu.STRESS_AXES).round(4).to_csv(out + s + "/axis_correlation.csv")
    iu = np.triu_indices(len(pu.STRESS_AXES), 1)
    pairs = pd.DataFrame({"sample": s, "axis_a": np.array(pu.STRESS_AXES)[iu[0]], "axis_b": np.array(pu.STRESS_AXES)[iu[1]], "rho": R[iu]})
    pairs = pairs[pairs["rho"].abs() >= REDUNDANT]

    # D: spread of the stress scores among the active cells of every program
    act = pu.activity(pool(T), pool(depth))["excess"]
    A = pu.active_cells(act)[full]
    rk = np.column_stack([rankdata(Z[:, i]) for i in range(Z.shape[1])]) / len(Z)
    sd_all = rk.std(axis=0)
    spread = []
    for j, prog in enumerate(names):
        ratio = rk[A[:, j]].std(axis=0) / sd_all
        nonzero = (Z[A[:, j]] != 0).mean(axis=0)
        spread += [{"sample": s, "program": prog, "tier": table["tier"].values[j], "axis": a, "flag": pu.stress_flag(a),
                    "n_active": int(A[:, j].sum()), "rank_sd_ratio": ratio[i], "share_nonzero_active": nonzero[i]}
                   for i, a in enumerate(pu.STRESS_AXES)]
    fig = {"cells": cells, "R": R, "single": {a: X[:, pu.STRESS_AXES.index(a)] for a in MAP_AXES},
           "pooled": {a: pooled[:, pu.STRESS_AXES.index(a)] for a in MAP_AXES}}
    return axes, prox, pairs, pd.DataFrame(spread), float(np.median(radius)), fig


def flag_bar(ax, axes_names, axis="y"):
    """Coloured tick labels and a legend entry per flag: every figure with stress sources carries the flag."""
    labels = ax.get_yticklabels() if axis == "y" else ax.get_xticklabels()
    for t, a in zip(labels, axes_names):
        t.set_color(pu.FLAG_COLORS[pu.stress_flag(a)])


def flag_handles():
    return [Patch(color=pu.FLAG_COLORS["environmental"], label="environmental"),
            Patch(color=pu.FLAG_COLORS["expression"], label="expression-based (may be circular)")]


def figures(out, shorts, axes, prox, spread, figs):
    ax_names = pu.STRESS_AXES
    n_env = len(pu.STRESS_ENV)
    # zeros and neighbour agreement, axes x samples
    piv = lambda col: axes.pivot(index="axis", columns="sample", values=col).loc[ax_names, shorts].values
    panels = [("share_zero", "share of cells with a score of 0\n(single cell)", "Greys", 0, 1),
              ("neighbour_agreement", f"agreement with the {K} nearest tumor cells\n(single cell)", "viridis", 0, 1),
              ("rho_cell_pooled", "Spearman of the single-cell score\nwith the pooled score", "viridis", 0, 1)]
    fig, axs = plt.subplots(1, 3, figsize=(11.5, 7.5))
    for ax, (col, title, cmap, lo, hi) in zip(axs, panels):
        M = piv(col)
        im = ax.imshow(M, cmap=cmap, vmin=lo, vmax=hi, aspect="auto")
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=6.5,
                        color="w" if (M[i, j] > 0.5) == (cmap == "Greys") else "k")
        ax.set_xticks(range(len(shorts)))
        ax.set_xticklabels(shorts)
        ax.set_yticks(range(len(ax_names)))
        ax.set_yticklabels(ax_names if ax is axs[0] else [], fontsize=7.5)
        ax.axhline(n_env - 0.5, color="k", lw=1)
        ax.set_title(title, fontsize=9)
        fig.colorbar(im, ax=ax, shrink=0.5)
    flag_bar(axs[0], ax_names)
    fig.legend(handles=flag_handles(), fontsize=8, frameon=False, loc="lower center", ncol=2, title="label colour: type of the stress source")
    fig.suptitle("Stress axes on the tumor cells of the analysis; step 2 uses the single-cell score for the environmental axes\n"
                 "and the pooled score for the expression-based axes", fontsize=10, y=0.99)
    fig.subplots_adjust(bottom=0.1, wspace=0.25)
    pu.save_figure(fig, out + "stress_axes.png")

    # expression axes: reliability proxy, single cell against pooled
    fig, axs = plt.subplots(1, len(shorts), figsize=(4.6 * len(shorts), 4.2), sharey=True)
    for ax, s in zip(axs, shorts):
        x = prox[prox["sample"] == s].set_index("axis").loc[list(PROXY)]
        pos = np.arange(len(x))
        ax.bar(pos - 0.2, x["reliability_cell"], 0.4, color="#BBBBBB", label="one cell")
        ax.bar(pos + 0.2, x["reliability_pooled"], 0.4, color=pu.FLAG_COLORS["expression"], label=f"pooled over the cell and its {K} nearest tumor cells")
        ax.set_xticks(pos)
        ax.set_xticklabels([f"{a}\n({int(g)} genes)" for a, g in zip(x.index, x["panel_genes"])], fontsize=7, rotation=30, ha="right")
        ax.set_title(s, fontsize=10)
        ax.set_ylim(0, 1)
        ax.spines[["top", "right"]].set_visible(False)
    axs[0].set_ylabel("split-half reliability of the expression\nof the matching gene program (proxy)")
    axs[-1].legend(fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    fig.suptitle("Expression-based stress signatures (may be circular): reliability in one cell and pooled over the neighbourhood", fontsize=10, y=1.02)
    pu.save_figure(fig, out + "expression_pooling.png")

    # spread of the stress scores among the active cells
    fig, axs = plt.subplots(1, len(shorts), figsize=(4.8 * len(shorts), 6.2), sharey=True)
    for ax, s in zip(axs, shorts):
        x = spread[(spread["sample"] == s) & (spread["tier"] == "primary")]
        data = [x[x["axis"] == a]["rank_sd_ratio"].values for a in ax_names]
        bp = ax.boxplot(data, vert=False, positions=np.arange(len(ax_names)), widths=0.7, patch_artist=True, flierprops={"ms": 2})
        for bx, a in zip(bp["boxes"], ax_names):
            bx.set_facecolor(pu.FLAG_COLORS[pu.stress_flag(a)])
        ax.axvline(1, color="k", lw=0.6, ls="--")
        ax.set_yticks(range(len(ax_names)))
        ax.set_yticklabels(ax_names, fontsize=7.5)
        ax.invert_yaxis()
        ax.set_title(s, fontsize=10)
        ax.set_xlabel("spread among the active cells / all cells\n(SD of the ranks)")
        ax.spines[["top", "right"]].set_visible(False)
    flag_bar(axs[0], ax_names)
    axs[-1].legend(handles=flag_handles(), fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    fig.suptitle("Does the selection of active cells truncate a stress source? 46 primary programs per box", fontsize=10, y=1.0)
    pu.save_figure(fig, out + "active_spread.png")

    for s in shorts:
        f = figs[s]
        fig, ax = plt.subplots(figsize=(9.5, 8.5))
        A = f["R"].copy()
        np.fill_diagonal(A, np.nan)
        im = ax.imshow(A, cmap="RdBu_r", vmin=-1, vmax=1)
        ax.set_xticks(range(len(ax_names)))
        ax.set_yticks(range(len(ax_names)))
        ax.set_xticklabels(ax_names, rotation=90, fontsize=7.5)
        ax.set_yticklabels(ax_names, fontsize=7.5)
        flag_bar(ax, ax_names, "y")
        flag_bar(ax, ax_names, "x")
        ax.axhline(n_env - 0.5, color="k", lw=1)
        ax.axvline(n_env - 0.5, color="k", lw=1)
        for i, j in zip(*np.where(np.abs(np.nan_to_num(A)) >= REDUNDANT)):
            ax.text(j, i, "x", ha="center", va="center", fontsize=6, color="w")
        fig.colorbar(im, ax=ax, shrink=0.6, label="Spearman between two stress axes")
        ax.legend(handles=flag_handles(), fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.12, 1.0), title="label colour")
        ax.set_title(f"{s}: stress axes in the form of step 2 (x: absolute value of {REDUNDANT} or more)", fontsize=10)
        pu.save_figure(fig, out + s + "/axis_correlation.png")

        cells = f["cells"]
        fig, axs = plt.subplots(2, len(MAP_AXES), figsize=(6.6 * len(MAP_AXES), 12.5))
        for j, a in enumerate(MAP_AXES):
            for i, (kind, v) in enumerate((("single cell", f["single"][a]), (f"pooled over the cell and its {K} nearest tumor cells", f["pooled"][a]))):
                lo, hi = np.percentile(v, [2, 98])
                sc = axs[i, j].scatter(cells["global_x"], cells["global_y"], s=0.2, c=v, cmap="magma", vmin=lo, vmax=hi, linewidths=0, rasterized=True)
                axs[i, j].set_aspect("equal")
                axs[i, j].invert_yaxis()
                axs[i, j].set_xticks([])
                axs[i, j].set_yticks([])
                axs[i, j].set_title(f"{a}, {kind}", fontsize=10)
                fig.colorbar(sc, ax=axs[i, j], shrink=0.6)
        fig.suptitle(f"{s}: three expression-based stress signatures (may be circular) on the tumor cells, single cell and pooled", fontsize=12, y=0.93)
        pu.save_figure(fig, out + s + "/expression_maps.png")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help="cells of the quick run of step 1")
    args = ap.parse_args()
    t0 = time.time()
    out = pu.step_dir(STEP, args.quick)
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)
    table = pu.load_program_table()
    stress_table = pu.read_stress_table()
    shorts = [pu.short(s) for s in pu.SAMPLES]
    parts, figs, radius = [], {}, {}
    for i_sample, sample in enumerate(pu.SAMPLES):
        *tabs, radius[pu.short(sample)], figs[pu.short(sample)] = analyse(sample, i_sample, stress_table, table, args.quick, out)
        parts.append(tabs)
        print(f"  {pu.short(sample)}: {time.time() - t0:.0f} s", flush=True)
    axes, prox, pairs, spread = (pd.concat(x, ignore_index=True) for x in zip(*parts))
    axes.to_csv(out + "axes.csv", index=False)
    prox.to_csv(out + "expression_pooling.csv", index=False)
    pairs.to_csv(out + "redundant_pairs.csv", index=False)
    spread.to_csv(out + "active_spread.csv", index=False)
    figures(out, shorts, axes, prox, spread, figs)

    tri = lambda col, a: " / ".join(f"{axes[(axes['sample'] == s) & (axes['axis'] == a)][col].iloc[0]:.2f}" for s in shorts)
    L = [f"Pathway-level NCD analysis, step 1c: check of the stress scores ({time.strftime('%Y-%m-%d')})" + (" QUICK RUN" if args.quick else ""),
         "No NCD score is correlated with a stress score. Values in the order " + " / ".join(shorts) + ".",
         f"Neighbourhood: the cell and its {K} nearest tumor cells; median radius " + " / ".join(f"{radius[s]:.0f}" for s in shorts) + " um.",
         f"Cells: " + ", ".join(f"{s} {int(axes[axes['sample'] == s]['n_cells'].iloc[0]):,}" for s in shorts) + "; cells without a value (tumor_frac only: no labelled cell within 50 um), left out for that axis: "
         + ", ".join(f"{s} {int(axes[axes['sample'] == s]['n_missing'].sum())}" for s in shorts) + ".", "",
         "A. Every axis: share of zeros; largest tie; agreement of the single-cell score with the neighbours; Spearman of the single-cell score with the pooled score"]
    for flag, names in (("environmental", pu.STRESS_ENV), ("expression", pu.STRESS_EXPR)):
        L.append(f"  {flag} ({len(names)} axes; step 2 uses " + ("the score of the cell" if flag == "environmental" else "the pooled score") + "):")
        for a in names:
            L.append(f"    {a:<24} {tri('share_zero', a)}; {tri('largest_tie', a)}; {tri('neighbour_agreement', a)}; {tri('rho_cell_pooled', a)}")
    for flag in ("environmental", "expression"):
        x = axes[axes["flag"] == flag]
        L.append(f"  {flag}, neighbour agreement of the single-cell score, median [min, max]: " + "; ".join(
            f"{s} {v.median():.2f} [{v.min():.2f}, {v.max():.2f}]" for s in shorts for v in [x[x['sample'] == s]['neighbour_agreement']]))
    L += ["", "B. Expression signatures: Spearman of the axis with the expression of the matching program; split-half reliability of that "
              "expression in one cell -> pooled (proxy); Spearman of the single-cell score with the pooled score"]
    for a, prog in PROXY.items():
        x = prox[prox["axis"] == a].set_index("sample").loc[shorts]
        L.append(f"  {a:<12} ({prog}, {int(x['panel_genes'].iloc[0])} genes): " + " / ".join(f"{v:.2f}" for v in x["rho_axis_program"]) + "; "
                 + " / ".join(f"{c:.2f} -> {p:.2f}" for c, p in zip(x["reliability_cell"], x["reliability_pooled"])) + "; "
                 + " / ".join(f"{v:.2f}" for v in x["rho_cell_pooled"]))
    for a in [e for e in pu.STRESS_EXPR if e not in PROXY]:
        L.append(f"  {a:<24} no matching program; Spearman of the single-cell score with the pooled score {tri('rho_cell_pooled', a)}; "
                 f"zeros single cell {tri('share_zero', a)}, pooled {tri('share_zero_pooled', a)}")
    L += ["", f"C. Pairs of axes with an absolute Spearman of {REDUNDANT} or more (axes in the form of step 2): " + ", ".join(
        f"{s} {int((pairs['sample'] == s).sum())}" for s in shorts)]
    both = pairs.assign(pair=pairs["axis_a"] + " / " + pairs["axis_b"]).groupby("pair")
    for p, g in sorted(both, key=lambda t: -len(t[1])):
        L.append(f"  {p}: " + ", ".join(f"{s} {r:+.2f}" for s, r in zip(g["sample"], g["rho"])))
    L += ["", "D. Spread of a stress score among the active cells of a program / all cells (SD of the ranks; primary programs): "
              "median [min, max] over programs and axes"]
    sp = spread[spread["tier"] == "primary"]
    for flag in ("environmental", "expression"):
        L.append(f"  {flag}: " + "; ".join(f"{s} {v.median():.2f} [{v.min():.2f}, {v.max():.2f}]" for s in shorts
                                           for v in [sp[(sp['sample'] == s) & (sp['flag'] == flag)]['rank_sd_ratio']]))
    low = sp.sort_values("rank_sd_ratio").head(8)
    L.append("  smallest: " + "; ".join(f"{r['sample']} {r['program']} x {r['axis']} {r['rank_sd_ratio']:.2f}" for _, r in low.iterrows()))
    L.append(f"\nRun time {time.time() - t0:.0f} s")
    with open(out + "summary.txt", "w") as f:
        f.write("\n".join(L) + "\n")
    print("\n".join(L), flush=True)


if __name__ == "__main__":
    main()
