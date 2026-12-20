"""Gene-baseline task, step 4: summary (plans/ncd_module_gene_baseline.md, 5.4). Nothing is computed here: the script
reads the outputs of step 2b (substates) and step 3 (stress) and puts them side by side, per sample (BC, OC, CC) and
feature set (pooled = the main set, equal, genes). The substates found earlier from cytoplasmic expression are not
used (user).

One figure per sample and feature set (<sample>_<set>.png), six panels:
  A  tissue map of the substates
  B  UMAP of the chosen setting of step 2a, by substate
  C  what a substate is: share of the cells, mean lean, nucleus share of the cell area, neighbour ratio
  D  substates x programs: mean program score (SD of the sample); * a program confirmed beyond the lean
  E  substates x the 10 stress composites: mean in the substate minus the other cells (SD); * link; and the same
     with cell geometry taken out of the composite
  F  the two stress subtypes within each substate and within all cells
overview.png: per sample and feature set, the share of the lean between the substates, the neighbour ratio of the
two end substates, the largest share of an environmental source between the substates (with and without cell
geometry) and Cramer's V with the two stress subtypes.

Output: output/1_exploration/ncd/module/gene_baseline/4_summary/ (4_summary_quick/ with --quick: BC only)
  <sample>_<set>.png, overview.png, substates.csv, key_numbers.csv, summary.txt

Run from this folder: python 4_summary.py [--quick]      (local, AIVC-env)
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
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter

N_UMAP = 100000         # cells drawn in the UMAP panel
N_COMPOSITES = 10       # the composites are the first sources of the step 3 tables
PROGRAM_LIM = 1.5       # colour limits: program scores (SD), stress differences (SD)
STRESS_LIM = 0.6
ENV_COLOURS = {"Vascular deprivation": "#4477aa", "Crowding": "#aa3377", "Core isolation": "#ccbb44", "Immune attack": "#ee6677",
               "Myeloid contact": "#228833", "Stromal contact": "#66ccee", "Unstressed": "#bbbbbb"}        # as in step 3
EXPR_COLOURS = {"Hypoxia (expr)": "#882255", "Heat shock": "#ee7733", "Inflammatory (TNFA/NFKB)": "#999933",
                "Interferon (IFNG)": "#009988", "Unstressed": "#bbbbbb"}
SUBTYPES = {"env": ("stress_env", "environmental stress subtype", ENV_COLOURS), "expr": ("stress_expr", "expression stress subtype", EXPR_COLOURS)}
SET_COLOURS = {"pooled": "#33658a", "equal": "#86bbd8", "genes": "#f6ae2d"}


def clean(ax):
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def heat(ax, M, lim, marks, fs):
    im = ax.imshow(M, cmap="coolwarm", vmin=-lim, vmax=lim, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            ax.text(j, i, f"{M[i, j]:.2f}" + ("*" if marks[i, j] else ""), ha="center", va="center", fontsize=fs,
                    color="white" if abs(M[i, j]) > 0.75 * lim else "black", fontweight="bold" if marks[i, j] else "normal")
    return im


def end_substates(table):
    """The most nucleus-leaning and the most cytoplasm-leaning substate among those that are not single-gene substates."""
    rest = table[table["type"] != "single gene"]
    return rest["substate"].iloc[0], rest["substate"].iloc[-1]


def read_set(ann, stress, parts, s, kind, setting):
    """Everything of one sample and feature set that the figure and the tables need."""
    a, t = ann + f"{s}/{kind}/", stress + f"{s}/{kind}/"
    d = {"table": pd.read_csv(a + "annotation/substates.csv"), "cells": pd.read_csv(a + "annotation/cell_substates.csv.gz"),
         "programs": pd.read_csv(a + "annotation/program_shifts.csv"), "profile": pd.read_csv(t + "scores/profile.csv"),
         "effects": pd.read_csv(t + "scores/effect_sizes.csv"), "v": pd.read_csv(t + "subtypes/summary.csv").set_index("labelling"),
         "enr": {k: pd.read_csv(t + f"subtypes/enrichment_{k}.csv") for k in SUBTYPES},
         "umap": np.load(os.path.join(parts, s, kind, "umap.npz"))[setting]}
    if "single_gene" not in d["table"]:
        d["table"]["single_gene"] = np.nan
    return d


def figure(d, xy, s, kind, row, pick, path):
    table = d["table"]
    k = len(table)
    lab = d["cells"]["substate"].str[1:].astype(int).values - 1
    col = ru.substate_colours(table)
    names = list(table["substate"])
    env = d["effects"][d["effects"]["kind"] == "environmental"]
    top = env.loc[env["between_share"].idxmax()]
    fig = plt.figure(figsize=(24, 13.5))
    gs = GridSpec(2, 4, figure=fig, width_ratios=[1.3, 1.15, 1.15, 1.6], height_ratios=[1.15, 1], wspace=0.3, hspace=0.22)

    ax = fig.add_subplot(gs[0, 1:3])                     # A tissue
    x, y = xy
    (x0, x1), (y0, y1) = np.percentile(x, [0.1, 99.9]), np.percentile(y, [0.1, 99.9])
    order = np.random.default_rng(ru.SEED).permutation(len(x))
    ax.scatter(x[order], y[order], c=[col[i] for i in lab[order]], s=0.25, lw=0, rasterized=True)
    ax.set_aspect("equal")
    ax.set_xlim(x0 - 0.03 * (x1 - x0), x1 + 0.03 * (x1 - x0))
    ax.set_ylim(y1 + 0.03 * (y1 - y0), y0 - 0.03 * (y1 - y0))
    clean(ax)
    ax.set_title("A  substates on the tissue", fontsize=12, loc="left")

    ax = fig.add_subplot(gs[0, 3])                       # B UMAP
    U = d["umap"]
    ax.scatter(U[pick, 0], U[pick, 1], c=[col[i] for i in lab[pick]], s=0.4, lw=0, rasterized=True)
    clean(ax)
    ax.set_title("B  UMAP of the NCD scores", fontsize=12, loc="left")

    ax = fig.add_subplot(gs[1, 1])                       # C table of the substates
    clean(ax)
    ax.set_xlim(0, 1)
    ax.set_ylim(k + 1.2, -0.6)
    cols = [(0.64, "cells"), (0.79, "nucleus\nshare"), (0.95, "neighbour\nratio")]
    for xc, name in cols:
        ax.text(xc, -0.1, name, ha="center", va="center", fontsize=8, fontweight="bold")
    for i, r in table.iterrows():                       # the label holds the mean lean of the substate
        ax.add_patch(plt.Rectangle((0.0, i + 0.62), 0.035, 0.76, color=col[i], lw=0))
        ax.text(0.05, i + 1, textwrap.fill(r["label"], 23), ha="left", va="center", fontsize=8.5)
        for (xc, _), v in zip(cols, (f"{r['share']:.0%}", f"{r['nucleus_share_median']:.2f}", f"{r['neighbour_ratio']:.2f}")):
            ax.text(xc, i + 1, v, ha="center", va="center", fontsize=10)
    ax.text(0.0, k + 0.95, "in brackets: mean cell-wide lean of the substate (SD of the sample)\nnucleus share: median share of the nucleus in the cell area\nneighbour ratio: share of the 10 nearest tumor cells in the same\n"
            "substate over the share expected (1 = no spatial grouping)", fontsize=7, va="top", color="0.3")
    ax.set_title("C  the substates", fontsize=12, loc="left")

    ax = fig.add_subplot(gs[:, 0])                       # D programs
    p = d["programs"]
    programs = list(dict.fromkeys(p["program"]))
    piv = lambda c: p.pivot(index="program", columns="substate", values=c).loc[programs, names].values
    im = heat(ax, piv("mean_z_sd"), PROGRAM_LIM, piv("confirmed").astype(bool), 6)
    ax.set_xticks(range(k))
    ax.set_xticklabels(names, fontsize=10)
    ax.set_yticks(range(len(programs)))
    ax.set_yticklabels(programs, fontsize=7.5)
    fig.colorbar(im, ax=ax, shrink=0.35, location="bottom", pad=0.03, label="mean program score in the substate (SD of the sample)")
    ax.set_title("D  substates x gene programs\n(* program confirmed beyond the lean)", fontsize=12, loc="left")

    sub = gs[1, 2].subgridspec(1, 2, wspace=0.08)        # E stress composites
    q = d["profile"]
    comps = list(dict.fromkeys(q["source"]))[:N_COMPOSITES]
    kinds = q.drop_duplicates("source").set_index("source")["kind"]
    piv = lambda c: q.pivot(index="source", columns="substate", values=c).loc[comps, names].values
    for j, (c, m, name) in enumerate((("difference", "link", "E  stress composites"), ("difference_without_geometry", "link_without_geometry", "geometry taken out"))):
        ax = fig.add_subplot(sub[0, j])
        im = heat(ax, piv(c), STRESS_LIM, piv(m).astype(bool), 7.5)
        ax.set_xticks(range(k))
        ax.set_xticklabels(names, fontsize=9)
        ax.set_yticks(range(len(comps)) if j == 0 else [])
        if j == 0:
            ax.set_yticklabels([textwrap.fill(x, 16) for x in comps], fontsize=8)
            for tick, x in zip(ax.get_yticklabels(), comps):
                tick.set_color("#3b7ea1" if kinds[x] == "environmental" else "#e08a3c")
            ax.axhline(sum(kinds[x] == "environmental" for x in comps) - 0.5, color="black", lw=0.8)
        ax.set_title(name, fontsize=12 if j == 0 else 10, loc="left")
    ax.text(1.0, -0.13, "substate minus the other cells (SD); * differs by 0.2 SD or more\nblue: environmental, orange: expression-based", transform=ax.transAxes,
            ha="right", va="top", fontsize=7.5, color="0.3")

    sub = gs[1, 3].subgridspec(1, 2, wspace=0.45)        # F stress subtypes
    for j, (key, (_, name, colours)) in enumerate(SUBTYPES.items()):
        ax = fig.add_subplot(sub[0, j])
        e, cats = d["enr"][key], list(colours)
        C = e.pivot(index="substate", columns="stress_subtype", values="cells").loc[names, cats].values
        rows = np.vstack([C / C.sum(axis=1, keepdims=True), C.sum(axis=0) / C.sum()])
        left = np.zeros(len(rows))
        for m, c in enumerate(cats):
            ax.barh(range(len(rows)), rows[:, m], left=left, color=colours[c], label=c, height=0.75)
            left += rows[:, m]
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels(names + ["all cells"], fontsize=9)
        ax.invert_yaxis()
        ax.set_xlim(0, 1)
        ax.set_xlabel("share of the cells")
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(fontsize=7.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=1)
        ax.set_title(("F  " if j == 0 else "") + f"{name}\n(Cramer's V {d['v'].loc[SUBTYPES[key][0], 'cramers_v']:.2f})", fontsize=11 if j == 0 else 10, loc="left")

    fig.suptitle(f"{s}: NCD substates of the tumor cells (gene baseline, feature set {kind}; {len(lab):,} cells)", fontsize=15, x=0.125, ha="left", y=0.975)
    fig.text(0.125, 0.94, f"{row['lean_between_substates']:.0%} of the variation of the cell-wide lean lies between the {k} substates; "
             f"{int(row['confirmed_programs'])} programs confirmed beyond the lean;\nlargest share of an environmental stress source between the substates: "
             f"{top['between_share']:.1%} ({top['source']}), {top['between_share_without_geometry']:.1%} with cell geometry taken out",
             fontsize=10.5, ha="left", va="top")
    ru.save_figure(fig, path)


def overview(key, samples, path):
    panels = [("lean_between_substates", "share of the variation of the lean\nbetween the substates", None),
              ("neighbour_ratio_ends", "neighbour ratio of the two end substates\n(1 = no spatial grouping)", 1.0),
              ("env_share_max", "largest share of an environmental stress source between\nthe substates, % (hatched: cell geometry taken out)", None),
              ("cramers_v_env", "Cramer's V with the stress subtypes\n(plain: environmental, hatched: expression)", None)]
    fig, axs = plt.subplots(1, 4, figsize=(21, 4.6))
    sets = [k for k in ru.FEATURE_SETS if k in set(key["set"])]
    w = 0.8 / len(sets)
    for ax, (column, title, base) in zip(axs, panels):
        for j, kind in enumerate(sets):
            r = key[key["set"] == kind].set_index("sample").reindex(samples)
            x = np.arange(len(samples)) + (j - (len(sets) - 1) / 2) * w
            second = {"env_share_max": "env_share_max_without_geometry", "cramers_v_env": "cramers_v_expr"}.get(column)
            if second:
                ax.bar(x - w / 4, r[column], w / 2, color=SET_COLOURS[kind])
                ax.bar(x + w / 4, r[second], w / 2, color=SET_COLOURS[kind], hatch="///", edgecolor="white", lw=0)
                for xx, v in zip(np.r_[x - w / 4, x + w / 4], np.r_[r[column].values, r[second].values]):
                    ax.annotate(f"{100 * v:.1f}" if column == "env_share_max" else f"{v:.2f}", (xx, v), xytext=(0, 2), textcoords="offset points",
                                ha="center", va="bottom", fontsize=6.5, rotation=90)
            else:
                ax.bar(x, r[column], w * 0.92, color=SET_COLOURS[kind])
                for xx, v in zip(x, r[column].values):
                    ax.annotate(f"{v:.0%}" if column == "lean_between_substates" else f"{v:.2f}", (xx, v), xytext=(0, 2), textcoords="offset points",
                                ha="center", va="bottom", fontsize=7.5)
        if base is not None:
            ax.axhline(base, color="0.4", lw=0.8, ls=":")
            ax.set_ylim(0.9, None)
        if column in ("lean_between_substates", "env_share_max"):
            ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
        ax.set_xticks(range(len(samples)))
        ax.set_xticklabels(samples, fontsize=11)
        ax.set_title(title, fontsize=10)
        ax.margins(y=0.18)
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("NCD substates of the tumor cells, gene baseline: the three samples and feature sets", fontsize=13)
    fig.tight_layout()
    fig.legend(handles=[Patch(color=SET_COLOURS[k], label=f"feature set {k}") for k in sets], loc="lower center", bbox_to_anchor=(0.5, -0.07),
               ncol=len(sets), fontsize=9, frameon=False)
    ru.save_figure(fig, path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="development run: BC only")
    args = ap.parse_args()
    t0 = time.time()
    out = ru.step_dir("gene_baseline", "4_summary", args.quick)
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)
    ann, stress = ru.step_dir("gene_baseline", "2b_annotation"), ru.step_dir("gene_baseline", "3_stress")
    parts = os.path.join(ru.step_dir("gene_baseline", "2a_embedding"), "parts")
    samples = ru.SAMPLES[:1] if args.quick else ru.SAMPLES
    sets = pd.read_csv(ann + "comparison/sets.csv").set_index(["sample", "set"])
    between = pd.read_csv(ann + "comparison/agreement_between_sets.csv")
    links = pd.read_csv(stress + "comparison/links.csv")
    sub_rows, key_rows = [], []

    for si, sample in enumerate(samples):
        s = ru.short(sample)
        data = {kind: read_set(ann, stress, parts, s, kind, sets.loc[(s, kind), "setting"]) for kind in ru.FEATURE_SETS}
        cell_ids = data["pooled"]["cells"]["cell"].astype(str).values
        cells = ru.cell_table(sample, cell_ids)
        xy = (cells["global_x"].values, cells["global_y"].values)
        pick = np.random.default_rng([ru.SEED, si]).permutation(len(cell_ids))[:N_UMAP]
        for kind in ru.FEATURE_SETS:
            d, row = data[kind], sets.loc[(s, kind)]
            table = d["table"]
            assert np.array_equal(d["cells"]["cell"].astype(str).values, cell_ids) and len(d["umap"]) == len(cell_ids), "cells differ between the steps"
            figure(d, xy, s, kind, row, pick, out + f"{s}_{kind}.png")
            prof = d["profile"]
            crowd = prof[prof["source"] == "crowding"].set_index("substate")
            lk = prof[prof["link"]].groupby(["substate", "kind"]).size()
            for _, r in table.iterrows():
                sub_rows.append({"sample": s, "set": kind, "substate": r["substate"], "label": r["label"], "type": r["type"], "cells": r["cells"],
                                 "share": r["share"], "lean_mean_sd": r["lean_mean_sd"], "nucleus_share_median": r["nucleus_share_median"],
                                 "neighbour_ratio": r["neighbour_ratio"], "jaccard_half1": r["jaccard_half1"], "jaccard_half2": r["jaccard_half2"],
                                 "single_gene": r["single_gene"], "crowding_difference": crowd.loc[r["substate"], "difference"],
                                 "crowding_difference_without_geometry": crowd.loc[r["substate"], "difference_without_geometry"],
                                 "links_environmental": int(lk.get((r["substate"], "environmental"), 0)),
                                 "links_expression": int(lk.get((r["substate"], "expression"), 0))})
            env = d["effects"][d["effects"]["kind"] == "environmental"]
            top = env.loc[env["between_share"].idxmax()]
            ends = table.set_index("substate").loc[list(end_substates(table)), "neighbour_ratio"]
            mine = links[(links["sample"] == s) & (links["set"] == kind)]
            src = mine[mine["against"] == "source"]
            key_rows.append({"sample": s, "set": kind, "cells": len(cell_ids), "substates": len(table), "lean_between_substates": row["lean_between_substates"],
                             "ari_halves": row["ari_halves"], "smallest_jaccard": row["smallest_jaccard"], "confirmed_programs": int(row["confirmed_programs"]),
                             "single_gene_substates": int(row["single_gene_substates"]), "neighbour_ratio_ends": ends.mean(),
                             "neighbour_ratio_nucleus_end": ends.iloc[0], "neighbour_ratio_cytoplasm_end": ends.iloc[1],
                             "env_source_max": top["source"], "env_share_max": top["between_share"],
                             "env_share_max_without_geometry": env["between_share_without_geometry"].max(),
                             "links_environmental": int((src["kind"] == "environmental").sum()),
                             "links_environmental_without_geometry": int(((src["kind"] == "environmental") & (src["link_without_geometry"] == True)).sum()),
                             "links_expression": int((src["kind"] == "expression").sum()),
                             "cramers_v_env": d["v"].loc["stress_env", "cramers_v"], "cramers_v_expr": d["v"].loc["stress_expr", "cramers_v"],
                             "subtype_links": int((mine["against"] != "source").sum()), "links_in_all_samples": int(mine["in_all_samples"].sum())})
            print(f"{s}, {kind}: figure written ({time.time() - t0:.0f} s)", flush=True)

    subs, key = pd.DataFrame(sub_rows), pd.DataFrame(key_rows)
    subs.to_csv(out + "substates.csv", index=False, float_format="%.4g")
    key.to_csv(out + "key_numbers.csv", index=False, float_format="%.4g")
    names = [ru.short(x) for x in samples]
    overview(key, names, out + "overview.png")

    # text: the three questions of the plan document
    rng = lambda v, f="{:.2f}": " / ".join(f.format(x) for x in v)
    L = [f"Gene-baseline task, step 4: summary{' -- QUICK RUN (BC only)' if args.quick else ''} ({time.strftime('%Y-%m-%d %H:%M')})",
         "Numbers from key_numbers.csv and substates.csv (read from steps 2b and 3); order " + " / ".join(names) + ".", ""]
    for kind in ru.FEATURE_SETS:
        r = key[key["set"] == kind].set_index("sample").reindex(names)
        t = subs[subs["set"] == kind]
        L += [f"Feature set {kind}" + (" (main set)" if kind == "pooled" else ""),
              f"  1. Substates by NCD: {rng(r['substates'], '{:.0f}')} substates; {rng(r['lean_between_substates'], '{:.0%}')} of the variation of the "
              f"cell-wide lean lies between them; programs confirmed beyond the lean: {rng(r['confirmed_programs'], '{:.0f}')}; single-gene substates: "
              f"{rng(r['single_gene_substates'], '{:.0f}')}; agreement of the partition between two halves of the transcripts (adjusted Rand index) "
              f"{rng(r['ari_halves'])}; smallest overlap of a substate with a half {rng(r['smallest_jaccard'])}.",
              f"  2. Spatial pattern: neighbour ratio of the most nucleus-leaning substate {rng(r['neighbour_ratio_nucleus_end'])}, of the most "
              f"cytoplasm-leaning {rng(r['neighbour_ratio_cytoplasm_end'])}; all substates between "
              f"{t['neighbour_ratio'].min():.2f} and {t['neighbour_ratio'].max():.2f} (1 = no spatial grouping).",
              f"  3. Stress: largest share of an environmental source between the substates {rng(r['env_share_max'], '{:.1%}')} "
              f"({' / '.join(r['env_source_max'])}), with cell geometry taken out {rng(r['env_share_max_without_geometry'], '{:.1%}')}; substate-source "
              f"differences of 0.2 SD or more: environmental {rng(r['links_environmental'], '{:.0f}')} (with cell geometry taken out "
              f"{rng(r['links_environmental_without_geometry'], '{:.0f}')}), expression-based {rng(r['links_expression'], '{:.0f}')}; Cramer's V with the "
              f"environmental stress subtype {rng(r['cramers_v_env'])}, with the expression stress subtype {rng(r['cramers_v_expr'])}.", ""]
    if len(names) > 1:
        L.append("Shared by the three samples (links of step 3 that the matching substate has with the same sign in every sample):")
        for kind in ru.FEATURE_SETS:
            sh = links[(links["set"] == kind) & links["in_all_samples"]].drop_duplicates(["substate_kind", "against", "source"])
            L.append(f"  {kind}: " + ("none" if sh.empty else "; ".join(f"{a} substate, {b} {'higher' if v > 0 else 'lower'}"
                                                                           for a, b, v in zip(sh["substate_kind"], sh["source"], sh["value"]))))
        L += ["", "Agreement between the feature sets (adjusted Rand index of their substates):"]
        for a, b in (("pooled", "equal"), ("pooled", "genes"), ("equal", "genes")):
            v = between[(between["set_1"] == a) & (between["set_2"] == b)].set_index("sample").reindex(names)["adjusted_rand"]
            L.append(f"  {a} vs {b}: {rng(v)}")
    L.append(f"\nrun time {time.time() - t0:.0f} s")
    open(out + "summary.txt", "w").write("\n".join(L) + "\n")
    print("\n".join(L), flush=True)


if __name__ == "__main__":
    main()
