"""Gene-baseline task, step 2b, run 1: selection of the clustering (plans/ncd_module_gene_baseline.md, 5.2). Reads the
parts of step 2a (labels of a grid of settings on all transcripts and on two halves of the transcripts) and
describes every clustering of the grid, per sample (BC, OC, CC) and feature set (pooled, equal, genes). Nothing is
clustered here and no cell is pooled with its neighbours.

Per setting (components used, neighbours) and resolution:
  substates            number on all transcripts and on each half; smallest share; substates under MIN_SHARE of the cells
  ari_halves           adjusted Rand index of the half-1 and half-2 labels
  jaccard              of every substate on all transcripts with its best match in each half; a substate repeats
                       when both are at least J_REPEAT (table substates.csv); min_jaccard, repeatable and all_repeat
                       are taken over the substates of at least MIN_SHARE of the cells
  lean_all             share of the variation of the lean that lies between the substates (all transcripts)
  lean_own, lean_held  the same for the clusters of one half and the lean of the same half / of the other half
                       (mean of the two directions)
  prog_*               the same for the program scores after the lean is taken out (straight-line fit within the
                       half): median and largest over the 46 programs, own half and held out
The held-out quantities use the pooled program z and the lean of the halves for all three feature sets. The halves
are redrawn with the random streams of step 2a ([SEED, sample, set]); the script checks that they are the same halves
(the clusters of a half fit the lean of their own half better than that of the other half).

Beside the grid, per sample and feature set (its halves): the correlation over the cells of the scores of half 1
with those of half 2, for the lean, for the program z and for the program z beyond the lean (median, smallest and
largest program). It shows how much of a score of one cell repeats (halves_correlation.csv).

Proposal (proposal.csv; the choice is confirmed by the user and written into the CONFIG of 2b_annotation.py):
  setting      fixed (SETTING): all components computed in step 2a and 30 neighbours, the same for the three
               samples. Among the settings with 5 or more components, what repeats shows no order by the number
               of components or neighbours (settings.csv: per setting, the largest number of substates that all
               repeat); this one has such a clustering in every sample and feature set and needs no choice of
               the number of components.
  resolution   within the setting, the largest number of substates at which no substate is under MIN_SHARE of
               the cells and every substate repeats; ties to the higher min_jaccard

Output: output/1_exploration/ncd/module/gene_baseline/2b_selection/ (2b_selection_quick/ with --quick: BC only)
  grid.csv, substates.csv, settings.csv, proposal.csv, halves_correlation.csv, summary.txt
  substates.png, agreement.png, repeatable.png, lean.png, programs.png (panels sample x set; one line per setting;
  the proposal is marked)

Run from this folder: python 2b_selection.py [--quick]      (local, AIVC-env; 2 min)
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
from matplotlib.lines import Line2D

SETTING = {"pooled": (30, 30), "equal": (30, 30), "genes": (50, 30)}     # proposed (components, neighbours)
J_REPEAT = 0.3          # a substate repeats: Jaccard with its best match in both halves at least this
MIN_SHARE = 0.01        # a substate under this share of the cells is small
SAME_HALVES = 1.03      # check of the halves: lean_own / lean_held summed over the grid must exceed this
KEYS = ["sample", "set", "components", "neighbours"]


def grid_of(part, halves, lean_all):
    """Rows of grid.csv and substates.csv for one sample and feature set. part: folder of the 2a part; halves:
    [(lean, programs beyond the lean)] of half 1 and half 2; lean_all: lean on all transcripts."""
    L = np.load(part + "labels.npz")
    res = L["resolutions"]
    settings = sorted({tuple(int(x[2:]) for x in k.split("_")[:2]) for k in L.files if k != "resolutions"})
    n = len(lean_all)
    rows, subs = [], []
    for pc, nn in settings:
        A, H = L[f"pc{pc}_nn{nn}_all"], [L[f"pc{pc}_nn{nn}_half{h}"] for h in (1, 2)]
        for j, r in enumerate(res):
            a, h = A[:, j], [H[0][:, j], H[1][:, j]]
            size = np.bincount(a)
            J = [ru.best_jaccard(a, h[0]), ru.best_jaccard(a, h[1])]
            large = size >= MIN_SHARE * n
            jmin = np.minimum(*J)[large]
            own = [ru.between_share(halves[i][1], h[i]) for i in (0, 1)]          # programs, per direction
            held = [ru.between_share(halves[1 - i][1], h[i]) for i in (0, 1)]
            own, held = (own[0] + own[1]) / 2, (held[0] + held[1]) / 2
            rows.append({"components": pc, "neighbours": nn, "resolution": r, "substates": len(size),
                         "substates_half1": int(h[0].max()) + 1, "substates_half2": int(h[1].max()) + 1,
                         "smallest_share": size.min() / n, "small_substates": int((~large).sum()),
                         "ari_halves": ru.adjusted_rand(h[0], h[1]), "min_jaccard": jmin.min() if len(jmin) else np.nan,
                         "repeatable": int((jmin >= J_REPEAT).sum()),
                         "all_repeat": bool(len(jmin) and (jmin >= J_REPEAT).all()),      # False when every substate is small
                         "lean_all": ru.between_share(lean_all, a)[0],
                         "lean_own": np.mean([ru.between_share(halves[i][0], h[i])[0] for i in (0, 1)]),
                         "lean_held": np.mean([ru.between_share(halves[1 - i][0], h[i])[0] for i in (0, 1)]),
                         "prog_own_median": np.median(own), "prog_held_median": np.median(held),
                         "prog_own_max": own.max(), "prog_held_max": held.max(), "prog_held_max_index": int(held.argmax())})
            subs.append(pd.DataFrame({"components": pc, "neighbours": nn, "resolution": r, "cluster": np.arange(len(size)),
                                      "cells": size, "share": size / n, "jaccard_half1": J[0], "jaccard_half2": J[1]}))
    return pd.DataFrame(rows), pd.concat(subs, ignore_index=True)


def columns_correlation(A, B):
    """Pearson correlation of every column of A with the same column of B (cells x columns)."""
    A, B = A - A.mean(axis=0), B - B.mean(axis=0)
    return (A * B).sum(axis=0) / np.sqrt((A ** 2).sum(axis=0) * (B ** 2).sum(axis=0))


def propose(g):
    """The clustering the rule gives within one setting (g: its rows of grid.csv): the most substates at which none
    is small and all repeat. Returns the row, or None when no resolution qualifies."""
    good = g[(g["substates"] >= 2) & (g["small_substates"] == 0) & g["all_repeat"]]
    return good.sort_values(["substates", "min_jaccard"], ascending=False).iloc[0] if len(good) else None


def figures(grid, prop, names, out):
    """One figure per quantity: panels sample x set, one line per setting, the proposal marked."""
    sets = [k for k in ru.FEATURE_SETS if k in set(grid["set"])]
    comps = sorted(grid["components"].unique())
    color = {c: plt.cm.viridis(i / max(1, len(comps) - 1) * 0.9) for i, c in enumerate(comps)}
    style = {15: "--", 30: "-"}
    spec = [("substates", "substates.png", "number of substates (all transcripts)", True, None),
            ("ari_halves", "agreement.png", "agreement between the halves (adjusted Rand index)", False, None),
            ("repeatable", "repeatable.png", f"substates that repeat (Jaccard >= {J_REPEAT} with both halves)", False, None),
            ("lean_held", "lean.png", "share of the lean between the clusters, held out", False, None),
            ("prog_held_median", "programs.png", "share of a program beyond the lean between the clusters (median program):\n"
             "held out (line) and on the clusters' own half (dotted)", False, "prog_own_median")]
    for col, name, title, log, second in spec:
        fig, axs = plt.subplots(len(names), len(sets), figsize=(4.2 * len(sets), 3.1 * len(names)), squeeze=False, sharex=True)
        for i, s in enumerate(names):
            for j, k in enumerate(sets):
                ax, g = axs[i, j], grid[(grid["sample"] == s) & (grid["set"] == k)]
                for (pc, nn), d in g.groupby(["components", "neighbours"]):
                    ax.plot(d["resolution"], d[col], style[nn], color=color[pc], lw=2.4 if (pc, nn) == SETTING[k] else 1.0, marker="o", ms=2.5)
                    if second:
                        ax.plot(d["resolution"], d[second], ":", color=color[pc], lw=0.8)
                p = prop[(prop["sample"] == s) & (prop["set"] == k)].iloc[0]
                ax.plot(p["resolution"], p[col], marker="*", ms=13, mfc="none", mec="crimson", mew=1.3, ls="none", zorder=5)
                ax.set_title(f"{s}, {k}", fontsize=10)
                ax.set_xscale("log")
                ax.set_xticks([0.1, 0.2, 0.4, 1.0, 2.0])
                ax.set_xticklabels(["0.1", "0.2", "0.4", "1", "2"])
                ax.minorticks_off()
                if log:
                    ax.set_yscale("log")
                if col == "repeatable":
                    ax.set_ylim(-0.3, grid["repeatable"].max() + 0.5)
                ax.spines[["top", "right"]].set_visible(False)
                if i == len(names) - 1:
                    ax.set_xlabel("resolution")
        handles = [Line2D([], [], color=color[c], lw=1.5, label=f"{c} components") for c in comps] \
            + [Line2D([], [], color="0.3", ls=style[n], lw=1.2, label=f"{n} neighbours") for n in (15, 30)] \
            + [Line2D([], [], color="0.3", lw=2.4, label="proposed setting"),
               Line2D([], [], marker="*", ms=11, mfc="none", mec="crimson", ls="none", label="proposed resolution")]
        fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=8, frameon=False, bbox_to_anchor=(0.5, -0.02 - 0.02 * (3 - len(names))))
        fig.suptitle(title, fontsize=11, y=1.0)
        fig.tight_layout(rect=(0, 0.04, 1, 0.99))
        ru.save_figure(fig, out + name)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="development run: BC only")
    args = ap.parse_args()
    t0 = time.time()
    out = ru.step_dir("gene_baseline", "2b_selection", args.quick)
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)
    parts = os.path.join(ru.step_dir("gene_baseline", "2a_embedding"), "parts")
    step1 = ru.step_dir("gene_baseline", "1_scores")
    samples = ru.SAMPLES[:1] if args.quick else ru.SAMPLES

    grids, subs, checks, corr = [], [], [], []
    for si, sample in enumerate(samples):
        s = ru.short(sample)
        Xc, Xn, cells, genes = ru.load_counts(sample)
        pi = ru.gene_baseline(Xc, Xn)["pi"].values
        programs, M = ru.load_programs(genes)
        z, lean_all = ru.program_and_lean(Xc, Xn, pi, M)
        f = np.load(step1 + f"{s}_scores.npz", allow_pickle=True)
        assert np.array_equal(f["cells"].astype(str), cells) and np.abs(f["z"] - z).max() < 1e-4 \
            and np.abs(f["lean_z"] - lean_all).max() < 1e-3, "scores differ from step 1"
        del z
        for ki, kind in enumerate(ru.FEATURE_SETS):
            part = os.path.join(parts, s, kind) + os.sep
            assert os.path.exists(part + "done.txt"), f"part {s}/{kind} of step 2a is missing"
            assert np.array_equal(pd.read_csv(part + "cells.csv.gz")["cell"].astype(str).values, cells), "cells differ from step 2a"
            halves, zs = [], []
            for a, b in ru.thin(Xc, Xn, np.random.default_rng([ru.SEED, si, ki])):
                zh, lh = ru.program_and_lean(a, b, pi, M)
                halves.append((lh, ru.beyond_lean(zh, lh)))
                zs.append(zh)
            cz, cb = columns_correlation(zs[0], zs[1]), columns_correlation(halves[0][1], halves[1][1])
            corr.append({"sample": s, "set": kind, "lean": float(np.corrcoef(halves[0][0], halves[1][0])[0, 1]),
                         "program_z_median": np.median(cz), "program_z_min": cz.min(), "program_z_max": cz.max(),
                         "beyond_lean_median": np.median(cb), "beyond_lean_min": cb.min(), "beyond_lean_max": cb.max(),
                         "beyond_lean_max_name": programs[int(cb.argmax())]})
            del zs
            g, sub = grid_of(part, halves, lean_all)
            g["prog_held_max_name"] = [programs[i] for i in g.pop("prog_held_max_index")]
            ratio = g["lean_own"].sum() / g["lean_held"].sum()
            checks.append(f"  {s}, {kind}: lean_own / lean_held over the grid {ratio:.3f}")
            assert ratio > SAME_HALVES, f"{s}, {kind}: the halves are not those of step 2a (ratio {ratio:.3f})"
            for d, store in ((g, grids), (sub, subs)):
                d.insert(0, "set", kind)
                d.insert(0, "sample", s)
                store.append(d)
            print(f"{s}, {kind}: {len(g)} clusterings ({time.time() - t0:.0f} s)", flush=True)
        del Xc, Xn

    grid, subs = pd.concat(grids, ignore_index=True), pd.concat(subs, ignore_index=True)
    rows, sett = [], []
    for (s, k, pc, nn), g in grid.groupby(KEYS, sort=False):
        row = propose(g)
        sett.append({"sample": s, "set": k, "components": pc, "neighbours": nn, "proposed": (pc, nn) == SETTING[k],
                     "substates": 0 if row is None else row["substates"], "resolution": np.nan if row is None else row["resolution"],
                     "min_jaccard": np.nan if row is None else row["min_jaccard"],
                     "ari_halves": np.nan if row is None else row["ari_halves"]})
        if (pc, nn) == SETTING[k]:
            assert row is not None, f"{s}, {k}: no resolution of the proposed setting at which every substate repeats"
            rows.append(row.to_dict())
    prop, sett = pd.DataFrame(rows), pd.DataFrame(sett)
    grid.to_csv(out + "grid.csv", index=False, float_format="%.5g")
    subs.to_csv(out + "substates.csv", index=False, float_format="%.5g")
    sett.to_csv(out + "settings.csv", index=False, float_format="%.5g")
    prop.to_csv(out + "proposal.csv", index=False, float_format="%.5g")
    corr = pd.DataFrame(corr)
    corr.to_csv(out + "halves_correlation.csv", index=False, float_format="%.4g")
    names = [ru.short(x) for x in samples]
    figures(grid, prop, names, out)

    L = [f"Gene-baseline task, step 2b, run 1: selection of the clustering{' -- QUICK RUN (BC only)' if args.quick else ''} "
         f"({time.strftime('%Y-%m-%d %H:%M')})",
         f"Rule: setting fixed (programs {SETTING['pooled'][0]} components, genes {SETTING['genes'][0]}, 30 neighbours); resolution = "
         f"the most substates at which none is under {MIN_SHARE:.0%} of the cells and every substate repeats (Jaccard >= "
         f"{J_REPEAT} with both halves).", "",
         "Proposal per sample and feature set:"]
    for _, p in prop.iterrows():
        L.append(f"  {p['sample']}, {p['set']}: {p['components']} components, {p['neighbours']} neighbours, resolution {p['resolution']}: "
                 f"{p['substates']} substates, smallest share {p['smallest_share']:.1%}, smallest overlap {p['min_jaccard']:.2f}, "
                 f"agreement between halves {p['ari_halves']:.2f}; lean between substates {p['lean_all']:.2f} (held out "
                 f"{p['lean_held']:.2f}); programs beyond the lean, held out: median {p['prog_held_median']:.4f}, largest "
                 f"{p['prog_held_max']:.4f} ({p['prog_held_max_name']}); own half: median {p['prog_own_median']:.4f}")
    L += ["", "Settings: the largest number of substates that all repeat (none small), BC / OC / CC (0: no such resolution):"]
    for k in ru.FEATURE_SETS:
        for (pc, nn), d in sett[sett["set"] == k].groupby(["components", "neighbours"]):
            d = d.set_index("sample").reindex(names)
            L.append(f"  {k}, {pc} components, {nn} neighbours: " + " / ".join(f"{int(x)}" for x in d["substates"])
                     + "; smallest overlap " + " / ".join("-" if np.isnan(x) else f"{x:.2f}" for x in d["min_jaccard"])
                     + ("   <- proposed" if (pc, nn) == SETTING[k] else ""))
    L += ["", "Over the whole grid (clusterings with at least 2 substates in both halves):"]
    two = grid[(grid["substates_half1"] >= 2) & (grid["substates_half2"] >= 2)]
    for (s, k), g in two.groupby(["sample", "set"], sort=False):
        L.append(f"  {s}, {k}: programs beyond the lean between the clusters, median program: own half up to "
                 f"{g['prog_own_median'].max():.3f}, held out up to {g['prog_held_median'].max():.4f}; largest program held out "
                 f"up to {g['prog_held_max'].max():.4f}; lean held out up to {g['lean_held'].max():.2f}")
    L += ["", "Correlation of the scores of the two halves over the cells (each feature set has its own halves):"]
    for _, r in corr.iterrows():
        L.append(f"  {r['sample']}, {r['set']}: lean {r['lean']:.2f}; program z, median program {r['program_z_median']:.2f} "
                 f"({r['program_z_min']:.2f} to {r['program_z_max']:.2f}); beyond the lean, median program {r['beyond_lean_median']:.3f} "
                 f"({r['beyond_lean_min']:.3f} to {r['beyond_lean_max']:.3f}, largest {r['beyond_lean_max_name']})")
    L += ["", "Check of the halves (they are those of step 2a when the ratio is above " + f"{SAME_HALVES}):"] + checks
    L.append(f"\nrun time {time.time() - t0:.0f} s")
    open(out + "summary.txt", "w").write("\n".join(L) + "\n")
    print("\n".join(L), flush=True)


if __name__ == "__main__":
    main()
