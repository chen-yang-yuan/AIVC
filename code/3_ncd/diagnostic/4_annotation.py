"""NCD diagnostic check, last step: resolution, annotation and figures of the clusters of 3_embedding.py (raw ratio
grouped by the 46 primary programs, single cells, five samples pooled), under BOTH per-sample corrections (zscore,
depth), and the two annotations side by side (plans/ncd_diagnosis.md, section 3). Mirror of
../raw_ratio/5_annotation.py with programs as features in place of genes. Nothing is compared with earlier labels
(raw-ratio labels, cytoplasmic substates) and nothing is linked to tumor stress (user, 2026-12-20).

Local (about 2 min): reads the task folders of 3_embedding.py (3_embedding/<correction>/<run>/) and recomputes the
program scores per cell from the local counts (set_utils.py, the code of the HGCC step). No re-clustering: the
clusters at the five stored resolutions are used.

Workflow, as in the raw-ratio analysis:
  initial run   CONFIG[correction] = {"res": None, "manual_labels": {}}: resolution suggested by the sweep, automatic
                labels
  audit         Claude reads the tables and figures of the initial run and writes the resolution and the labels per
                cluster into CONFIG, with a dated comment per decision
  final run     the same script with the reviewed CONFIG

Measures of a cluster (or of a label; cluster_table)
  general lean     median over the 46 programs of the cluster's mean corrected score
  specific shift   mean corrected score of a program minus the general lean
  U                uniform shift share, lean^2 / mean over the programs of mean^2 (the measure of the step 4R
                   review); from U_MIN the cluster is a lean band
  beyond the lean  the cell lean score is the mean of a cell's corrected scores over the programs; every program has
                   a slope on it over all cells (regression through the origin; both have mean 0 in every sample).
                   Beyond the lean = mean corrected score minus slope x mean lean score of the cluster. A program
                   with many transcripts follows the lean more closely than the median program, so in a lean band
                   it has a specific shift without any program-specific signal; this measure removes that part.
                   lean_explained = 1 - sum of squares beyond the lean / sum of squares of the means.
  amount           log2 of the mean transcripts of a program in the cluster over all cells; amount_rho = Spearman
                   over the programs of the specific shift with it (does the profile follow how much is expressed?)
  overlaps         best Jaccard with a cluster of half A, half B and the null, over all five resolutions of that
                   run, each with its value by chance: the largest Jaccard expected with any cluster of that run
                   if the run were independent of the data clusters.
                   repeat = smaller of the two halves. repeatable: repeat >= max(J_REPEAT, OVER_CHANCE x chance);
                   also in the null: Jaccard >= max(J_NULL, OVER_CHANCE x chance).
  samples          over-representation per sample; samples with at least half their expected share
  spatial          same-cluster share among the 10 nearest tumor cells of the sample, over chance
  type             lean band (U >= U_MIN); else program-marked (a specific shift of at least SPEC_MIN); else unmarked
  solid            repeatable, not in the null, at least MIN_SAMPLES_SOLID samples

Steps per correction
  1 checks           the 8 tasks are complete and hold the same cells in the same order as the local counts; the
                     cluster means recomputed here equal those written on HGCC (all resolutions)
  2 embedding        variance explained by the PCs in data, null and halves; PCs against the cell covariates; sample
                     effect
  3 resolution sweep per resolution: clusters by type, repeatable clusters, clusters also in the null, solid
                     clusters, ARI of the two halves, Cramer's V with sample, spatial ratio, share of the variance of
                     the nuclear share between the clusters. Suggested: the smallest resolution with the most solid
                     clusters.
  4 annotation       automatic: a lean band is named by its rank among the lean bands and its lean; a
                     program-marked cluster by its two largest specific shifts and their direction; otherwise
                     "Unmarked". manual_labels override. Clusters with the same label merge.
  5 labels           the measures above for the merged labels; program table (score, shifts, amount)
  6 figures          UMAP by cluster, label, sample and covariates; UMAP of the null; heat maps label x program;
                     compositions; tissue maps; box plots of the covariates
  7 comparison       the two corrections: summary side by side, ARI and cross-table of the labels

Output, output/3_ncd/diagnostic/4_annotation/:
  <correction>/clustering/       embedding.csv/.png, resolution_sweep.csv/.png, clusters_by_resolution.csv,
                                 umap_clusters.png, umap_labels.png, umap_sample.png, umap_covariates.png,
                                 umap_null_clusters.png, umap_null_covariates.png, label_composition.png,
                                 label_sample_composition.png, cluster_sample_composition.png
  <correction>/annotation/       cluster_annotation.csv, label_table.csv, program_scores_by_label.csv,
                                 heatmap_program_scores.png, heatmap_specific_shift.png, heatmap_beyond_lean.png,
                                 heatmap_transcripts.png, cell_substates.csv.gz
  <correction>/spatial/          tissue_labels.png, tissue_<label>.png
  <correction>/characteristics/  label_characteristics.csv, boxplot_characteristics.png
  comparison/                    comparison.csv, labels_both.csv, label_correspondence.csv/.png
  summary.txt

Usage (from this folder):  python3 4_annotation.py
--correction zscore|depth runs one correction only; comparison/ and summary.txt are written when both run.
"""
import argparse
import os
import shutil
import time
import warnings

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import spearmanr
from sklearn.metrics import adjusted_rand_score

import set_utils as su

nr = su.nr                      # ncd_ratio_utils with the raw-ratio score active (set by set_utils)
import annotation_utils as au   # figures of the raw-ratio annotation (imported after the score is set)
import review_utils as ru       # cluster measures of the step 4R review

plt = au.plt
STEP_IN, STEP = "3_embedding", "4_annotation"
FOLDERS = ["clustering", "annotation", "spatial", "characteristics"]
U_MIN = ru.UNIFORM_MIN          # 0.4: uniform shift share from which a cluster is a lean band (step 4R review)
SPEC_MIN = 0.25                 # program-marked: a specific shift of at least this (SD of the corrected score)
J_REPEAT, J_NULL = ru.J_REPEAT, ru.J_NULL   # 0.3 and 0.1, the thresholds of the step 4R review
OVER_CHANCE = 2.0               # an overlap must also be this many times the Jaccard of independent partitions
MIN_SAMPLES_SOLID = ru.MIN_SAMPLES_SOLID    # 3
LEAN_BAND, MARKED, NO_PROGRAM = "lean band", "program-marked", "unmarked"
UNMARKED = "Unmarked"
LEAN_CUTS = [(-0.75, "strongly nucleus-leaning"), (-0.15, "nucleus-leaning"), (0.15, "balanced"),
             (0.75, "cytoplasm-leaning"), (np.inf, "strongly cytoplasm-leaning")]   # words of the automatic label
LEAN_COLOR_SPAN = 1.5           # general lean at which the colour of a lean band saturates
CHARACTERISTICS = {"log_depth": "log10 depth", "nuclear_share": "nuclear share of the transcripts",
                   "nucleus_area_share": "nucleus share of the cell area", "cell_area": "cell area (um2)",
                   "detected_programs": "programs with a transcript", "lean_score": "cell lean score (mean corrected score)"}

# Reviewed configuration. res: None = the resolution suggested by the sweep. manual_labels: cluster id (string) ->
# label; a cluster that is not listed keeps its automatic label.
#
# Audit of the initial run (Claude, 2026-12-20; logs/4_annotation_initial.log: CONFIG empty, resolution 1.0 for
# zscore and 1.5 for depth by the rule, automatic labels; tables clustering/resolution_sweep.csv and
# clusters_by_resolution.csv, the UMAPs and the sweep figures).
#
# What the clusters are. The cells form one continuous arc in the UMAP, ordered by the nuclear share of the
# transcripts (Spearman of the cell lean score with it -0.92 and -0.91; PC1 holds 38 % of the variance against 7 % in
# the null). At resolutions 0.5 to 1.2 every cluster is a lean band under both corrections (U 0.95 to 1.03, except
# zscore cluster 3 at 1.2), the lean explains 95 to 100 % of its program means, no shift beyond the lean exceeds
# 0.08, every cluster repeats in both halves (Jaccard 0.31 to 0.74 against 0.05 to 0.20 by chance) and none is in the
# null (Jaccard with the null 1.0 to 1.4 times chance, below the threshold of 2). The clusters cut a continuum, so
# their number is set by the resolution and not by the data.
#
# Resolution 1.0 for both corrections: the largest resolution at which every cluster is a pure lean band that repeats
# in both halves. zscore 7 bands, depth 6.
#   0.5, 0.8   coarser cuts of the same continuum (4 and 6 bands); nothing differs but the number of bands.
#   1.2        zscore: cluster 3 (92,916 cells, lean +0.06) starts to split the middle of the arc along a second
#              contrast (U 0.64, lean explains 55 %; Fatty acid metabolism +0.13 beyond the lean); the ARI of the two
#              halves falls from 0.20 to 0.16. depth: the same 6 bands as at 1.0 (ARI of the halves 0.20 to 0.17).
#   1.5        the middle of the arc splits further (zscore clusters 3, 4, 5, 8; depth 3, 4) along one contrast,
#              Inflammatory response, TNFa and IL6/JAK/STAT3 against Ribosome biogenesis, RNA localisation and MYC
#              targets (0.19 to 0.30 beyond the lean). These clusters are not repeatable (Jaccard with the halves
#              0.19 to 0.29 under zscore; depth cluster 4: 0.26), and the null splits its cells by the same contrast
#              (null clusters at resolution 1.0: Inflammatory response +0.44 against MYC targets -0.44, with other
#              cells: Jaccard near chance). Programs on one side of the contrast share genes (Jaccard of the gene sets
#              0.08 to 0.18 and 0.01 to 0.10, against 0.00 to 0.01 across the sides). My reading: the contrast is the
#              correlation between programs that count the same genes, driven by sampling noise; it is no substate.
#              The rule suggests 1.5 for depth (7 solid clusters against 6): overridden, because the gain is one
#              split of a lean band (cluster 7, 18,593 cells, the most cytoplasmic tail) and two of the eight
#              clusters carry the non-repeatable contrast.
#   The same resolution under both corrections keeps the two annotations comparable.
#
# Labels. Every cluster is a lean band, named by its rank from the nucleus to the cytoplasm and its lean (median
# nuclear share of the transcripts 0.75 to 0.18 under zscore, 0.78 to 0.23 under depth). No program is named: the
# specific shifts within a band (up to +0.37, Translation in the most cytoplasmic band) are what the lean predicts
# for a program with many transcripts (at most 0.08 beyond the lean). The two outer bands are over-represented in
# LC (1.7 to 2.5 times): LC has the most transcripts (96 % of its pairs have both compartments), its program scores
# agree most, so its cell lean score spreads most (SD 0.85 against 0.52 to 0.65 in the other samples); a technical
# effect of the per-program z-score, not a state of LC.
BAND = "Lean band {} of {}: {}".format
CONFIG = {
    "zscore": {"res": 1.0, "manual_labels": {
        "5": BAND(1, 7, "strongly nucleus-leaning"), "1": BAND(2, 7, "nucleus-leaning"), "0": BAND(3, 7, "slightly nucleus-leaning"),
        "2": BAND(4, 7, "balanced"), "3": BAND(5, 7, "slightly cytoplasm-leaning"), "4": BAND(6, 7, "cytoplasm-leaning"),
        "6": BAND(7, 7, "strongly cytoplasm-leaning")}},
    "depth": {"res": 1.0, "manual_labels": {
        "5": BAND(1, 6, "strongly nucleus-leaning"), "2": BAND(2, 6, "nucleus-leaning"), "1": BAND(3, 6, "slightly nucleus-leaning"),
        "0": BAND(4, 6, "balanced"), "3": BAND(5, 6, "cytoplasm-leaning"), "4": BAND(6, 6, "strongly cytoplasm-leaning")}},
}


# ------------------------------------------------------------------------------------------------ input
def task_dir(corr, run):
    return su.step_dir(STEP_IN) + f"{corr}/{run}/"


def load_scores():
    """Per sample, from the local counts with the code of the HGCC step: L, transcripts and the two-sided flag per
    cell and program, and the cell table. Returns (program names, categories, list of dicts)."""
    parts = []
    for j, sample in enumerate(su.SAMPLES):
        C, N, table, names, cats = su.sample_counts(j, sample, "data")
        parts.append({"L": su.program_score(C, N), "T": (C + N).astype(np.float32), "B": ((C > 0) & (N > 0)).astype(np.float32), "table": table})
    return names, cats, parts


def group_means(A, labels, names):
    """Per group of cells and program: the mean of every matrix of A (long table, columns as
    cluster_program_means.csv.gz of 3_embedding.py)."""
    codes, keys = pd.factorize(np.asarray(labels), sort=True)
    M = sparse.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(keys), len(codes)))
    n = np.bincount(codes)[:, None].astype(float)
    out = {"cluster": np.repeat(keys, len(names)), "program": np.tile(names, len(keys))}
    for col, X in A.items():
        out[col] = (np.asarray(M @ X) / n).ravel()
    return pd.DataFrame(out)


# ------------------------------------------------------------------------------------------------ cluster measures
def overlap(a, tables, keys):
    """For every group of a: the best Jaccard with a cluster of the other run over the columns keys (its
    resolutions), and its value by chance: the largest Jaccard expected with any of these clusters if the other
    run were independent of a (shares p and q of the cells: p q / (p + q - p q))."""
    best = None
    for k in keys:
        t = pd.crosstab(np.asarray(a), np.asarray(tables[k]))
        v = t.values.astype(float)
        row, col = v.sum(axis=1, keepdims=True), v.sum(axis=0, keepdims=True)
        j = v / (row + col - v)
        p, q = row / v.sum(), col / v.sum()
        chance = (p * q / (p + q - p * q)).max(axis=1)
        d = pd.DataFrame({"jaccard": j.max(axis=1), "chance": chance}, index=t.index)
        best = d if best is None else pd.concat([best, d]).groupby(level=0).max()
    return best


def cluster_table(gm, cells, runs, key, ctx):
    """One row per group of cells[key] with the measures of the docstring. gm: group means of these groups. Returns
    (table, matrices group x program: mean corrected score, specific shift, beyond the lean, log2 transcripts over
    all cells; spatial ratio of the whole grouping)."""
    names = ctx["names"]
    piv = lambda col: gm.pivot(index="cluster", columns="program", values=col).reindex(columns=names)
    m, tr = piv("mean_corrected"), piv("mean_transcripts")
    idx = m.index
    n = cells[key].value_counts().reindex(idx)
    lean = m.median(axis=1)
    S = m.sub(lean, axis=0)
    U = lean ** 2 / (m ** 2).mean(axis=1)
    lbar = cells.groupby(key)["lean_score"].mean().reindex(idx)
    beyond = m - np.outer(lbar.values, ctx["slope"])
    explained = 1 - (beyond ** 2).sum(axis=1) / (m ** 2).sum(axis=1)
    tr_all = (tr.values * n.values[:, None]).sum(axis=0) / n.sum()
    amount = np.log2(tr / tr_all)

    keys_other = [f"cluster_r{r}" for r in nr.RES_GRID]
    ov = {run: overlap(cells[key], runs[run], keys_other).reindex(idx) for run in ("half_a", "half_b", "null")}
    over = ru.over_representation(cells, key).reindex(idx)
    sp, sp_all = ru.spatial(cells.assign(_k=pd.factorize(cells[key], sort=True)[0]), "_k")
    sp.index = np.sort(cells[key].unique())
    med = cells.groupby(key)[list(CHARACTERISTICS)].median().reindex(idx)
    share = pd.crosstab(cells[key], cells["sample"], normalize="index").reindex(idx)

    top = lambda row, k, sign: "; ".join(f"{p} {v:+.2f}" for p, v in (row.sort_values(ascending=sign < 0).head(k)).items())
    rows = []
    for g in idx:
        worse = "half_a" if ov["half_a"].loc[g, "jaccard"] <= ov["half_b"].loc[g, "jaccard"] else "half_b"
        repeat, repeat_chance = ov[worse].loc[g, "jaccard"], ov[worse].loc[g, "chance"]
        jn, jn_chance = ov["null"].loc[g, "jaccard"], ov["null"].loc[g, "chance"]
        b = beyond.loc[g]
        row = {"cluster": g, "cells": int(n.loc[g]), "share_of_cells": n.loc[g] / len(cells),
               "general_lean": lean.loc[g], "uniform_shift_share": U.loc[g], "mean_lean_score": lbar.loc[g],
               "lean_explained": explained.loc[g],
               "max_specific_shift": S.loc[g].max(), "min_specific_shift": S.loc[g].min(),
               "specific_up": top(S.loc[g], 3, 1), "specific_down": top(S.loc[g], 3, -1),
               "max_abs_beyond_lean": b.abs().max(), "beyond_lean_up": top(b, 2, 1), "beyond_lean_down": top(b, 2, -1),
               "amount_rho": spearmanr(S.loc[g].values, amount.loc[g].values)[0],
               "mean_log2_transcripts_vs_all": amount.loc[g].mean(),
               "jaccard_half_a": ov["half_a"].loc[g, "jaccard"], "jaccard_half_b": ov["half_b"].loc[g, "jaccard"],
               "repeat": repeat, "repeat_chance": repeat_chance, "jaccard_null": jn, "jaccard_null_chance": jn_chance,
               "repeatable": bool(repeat >= max(J_REPEAT, OVER_CHANCE * repeat_chance)),
               "in_null": bool(jn >= max(J_NULL, OVER_CHANCE * jn_chance)),
               "samples_with_half_expected_share": int((over.loc[g] >= 0.5).sum()),
               "top_sample": over.loc[g].idxmax(), "top_sample_over_representation": over.loc[g].max(),
               "spatial_over_chance": sp.loc[g],
               **{f"share_{s}": share.loc[g, s] for s in share.columns}, **{f"median_{c}": med.loc[g, c] for c in CHARACTERISTICS}}
        row["type"] = LEAN_BAND if row["uniform_shift_share"] >= U_MIN else (MARKED if S.loc[g].abs().max() >= SPEC_MIN else NO_PROGRAM)
        row["solid"] = bool(row["repeatable"] and not row["in_null"] and row["samples_with_half_expected_share"] >= MIN_SAMPLES_SOLID)
        rows.append(row)
    return pd.DataFrame(rows), {"mean": m, "specific": S, "beyond": beyond, "amount": amount}, sp_all


def lean_word(lean):
    return next(w for cut, w in LEAN_CUTS if lean < cut)


def auto_annotation(tab, S):
    """Automatic label and its basis for every cluster (docstring, step 4)."""
    bands = tab[tab["type"] == LEAN_BAND].sort_values("general_lean")
    rank = {k: i + 1 for i, k in enumerate(bands["cluster"])}
    labels, basis = [], []
    for r in tab.itertuples():
        if r.type == LEAN_BAND:
            labels.append(f"Lean band {rank[r.cluster]} of {len(rank)}: {lean_word(r.general_lean)}")
            basis.append(f"U = {r.uniform_shift_share:.2f}, lean = {r.general_lean:+.2f}")
        elif r.type == MARKED:
            s = S.loc[r.cluster]
            pick = s.reindex(s.abs().sort_values(ascending=False).index)
            pick = pick[pick.abs() >= SPEC_MIN].head(2)
            labels.append(", ".join(f"{p} ({'cytoplasm' if v > 0 else 'nucleus'})" for p, v in pick.items()))
            basis.append("specific shift: " + "; ".join(f"{p} {v:+.2f}" for p, v in pick.items()) + f"; U = {r.uniform_shift_share:.2f}")
        else:
            labels.append(UNMARKED)
            basis.append(f"U = {r.uniform_shift_share:.2f}, largest specific shift {max(r.max_specific_shift, -r.min_specific_shift):.2f}")
    return labels, basis


def label_order(lt):
    """Lean bands from the nucleus to the cytoplasm, then program-marked labels by size, then unmarked."""
    rank = {LEAN_BAND: 0, MARKED: 1, NO_PROGRAM: 2}
    t = lt.assign(_r=lt["type"].map(rank), _s=np.where(lt["type"] == LEAN_BAND, lt["general_lean"], -lt["cells"]))
    return list(t.sort_values(["_r", "_s"])["cluster"])


def label_colors(lt, order):
    """Lean bands on a blue (nucleus) to red (cytoplasm) scale by their lean (grey in the middle, visible on white);
    other labels from the palette."""
    info, col, k = lt.set_index("cluster"), {}, 0
    for lab in order:
        if info.loc[lab, "type"] == LEAN_BAND:
            col[lab] = plt.cm.coolwarm(0.5 + 0.5 * float(np.clip(info.loc[lab, "general_lean"] / LEAN_COLOR_SPAN, -1, 1)))
        elif info.loc[lab, "type"] == NO_PROGRAM:
            col[lab] = "#8c8c8c"
        else:
            col[lab] = au.PALETTE[k % len(au.PALETTE)]; k += 1
    return col


# ------------------------------------------------------------------------------------------------ embedding, sweep
def embedding_table(corr):
    """Per run: variance explained by the PCs and the checks written by 3_embedding.py (PCs against the covariates,
    sample effect)."""
    rows = []
    for run in su.RUNS:
        v = pd.read_csv(task_dir(corr, run) + "pca_variance.csv")
        rows += [{"run": run, "measure": "variance_ratio", "covariate": "", "pc": int(r.pc), "value": r.variance_ratio} for r in v.itertuples()]
        rows.append({"run": run, "measure": f"variance_first_{nr.N_PCS}_pcs", "covariate": "", "pc": 0, "value": v["variance_ratio"][:nr.N_PCS].sum()})
        c = pd.read_csv(task_dir(corr, run) + "checks.csv")
        sel = c[(c["check"] == "spearman_pc_covariate") & (c["sample"] == "pooled")]
        rows += [{"run": run, "measure": "spearman_pc_covariate", "covariate": r.covariate, "pc": int(r.pc), "value": r.value} for r in sel.itertuples()]
        sel = c[c["check"] == "variance_between_samples"]
        rows += [{"run": run, "measure": "variance_between_samples", "covariate": "sample", "pc": int(r.pc), "value": r.value} for r in sel.itertuples()]
        ratio = ru.own_sample_ratio(c)
        rows += [{"run": run, "measure": "neighbours_from_own_sample_over_chance", "covariate": s, "pc": 0, "value": v_} for s, v_ in ratio.items()]
    return pd.DataFrame(rows)


def embedding_figure(emb, title, path):
    fig, ax = plt.subplots(1, 2, figsize=(17, 5.5), gridspec_kw={"width_ratios": [1, 1.3]})
    for run, c in zip(su.RUNS, ["k", "#999999", "#1f78b4", "#a6cee3"]):
        d = emb[(emb["run"] == run) & (emb["measure"] == "variance_ratio")]
        ax[0].plot(d["pc"], d["value"], marker="o", ms=3, color=c, label=run)
    ax[0].set_yscale("log"); ax[0].set_xlabel("PC"); ax[0].set_ylabel("share of the variance")
    ax[0].set_title("Variance explained by the PCs"); ax[0].legend(frameon=False)
    d = emb[(emb["run"] == "data") & (emb["measure"] == "spearman_pc_covariate")].pivot(index="covariate", columns="pc", values="value").loc[su.COVARIATES]
    im = ax[1].imshow(d.values, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    ax[1].set_xticks(range(d.shape[1])); ax[1].set_xticklabels([f"PC{i}" for i in d.columns])
    ax[1].set_yticks(range(len(d))); ax[1].set_yticklabels(d.index)
    for i in range(d.shape[0]):
        for j in range(d.shape[1]):
            ax[1].text(j, i, f"{d.values[i, j]:+.2f}", ha="center", va="center", fontsize=8, color="w" if abs(d.values[i, j]) > 0.6 else "k")
    fig.colorbar(im, ax=ax[1], shrink=0.8, label="Spearman")
    ax[1].set_title("Data: PCs against the cell covariates (pooled)")
    fig.suptitle(title, fontsize=13)
    fig.savefig(path, dpi=nr.FIG_DPI, bbox_inches="tight"); plt.close(fig)


def resolution_sweep(gm_all, cells, runs, ctx):
    """One row per resolution, and the cluster tables. Suggested: the smallest resolution with the most solid
    clusters."""
    rows, tabs = [], {}
    for res in nr.RES_GRID:
        key = f"cluster_r{res}"
        tab, mats, sp_all = cluster_table(gm_all[np.isclose(gm_all["resolution"], res)], cells, runs, key, ctx)
        tabs[res] = (tab, mats)
        is_ = lambda t: tab["type"] == t
        share = lambda m: float(tab.loc[m, "cells"].sum() / len(cells))
        rows.append({"resolution": res, "clusters": len(tab), "smallest_cluster": int(tab["cells"].min()),
                     "lean_bands": int(is_(LEAN_BAND).sum()), "cells_in_lean_bands": share(is_(LEAN_BAND)),
                     "program_marked": int(is_(MARKED).sum()), "cells_in_program_marked": share(is_(MARKED)),
                     "unmarked": int(is_(NO_PROGRAM).sum()),
                     "repeatable_clusters": int(tab["repeatable"].sum()), "clusters_also_in_null": int(tab["in_null"].sum()),
                     "solid": int(tab["solid"].sum()), "cells_in_solid": share(tab["solid"]),
                     "median_repeat": float(tab["repeat"].median()), "min_repeat": float(tab["repeat"].min()),
                     "max_jaccard_null": float(tab["jaccard_null"].max()),
                     "largest_shift_beyond_lean": float(tab["max_abs_beyond_lean"].max()),
                     "ari_half_a_half_b": adjusted_rand_score(runs["half_a"][key], runs["half_b"][key]),
                     "ari_data_null": adjusted_rand_score(cells[key], runs["null"][key]),
                     "cramers_v_cluster_sample": ru.cramers_v(cells[key], cells["sample"]),
                     "spatial_same_cluster_over_chance": sp_all,
                     "eta2_nuclear_share": ru.eta2(cells["nuclear_share"], cells[key]),
                     "eta2_lean_score": ru.eta2(cells["lean_score"], cells[key])})
    sweep = pd.DataFrame(rows)
    suggested = float(sweep.loc[sweep["solid"] == sweep["solid"].max(), "resolution"].min())
    return sweep, tabs, suggested


def sweep_figure(sweep, used, suggested, title, path):
    fig, ax = plt.subplots(1, 4, figsize=(24, 5))
    x = sweep["resolution"]
    panels = [("Clusters by type", [("clusters", "clusters"), ("lean_bands", "lean bands"), ("program_marked", "program-marked"), ("unmarked", "unmarked")]),
              ("Clusters by quality", [("repeatable_clusters", "repeatable in both halves"), ("clusters_also_in_null", "also in the null"), ("solid", "solid")]),
              ("Overlaps", [("median_repeat", "median Jaccard with the halves"), ("min_repeat", "smallest Jaccard with the halves"),
                            ("max_jaccard_null", "largest Jaccard with the null"), ("ari_half_a_half_b", "ARI of the two halves")]),
              ("Lean, sample and programs", [("eta2_nuclear_share", "variance of the nuclear share between clusters"),
                                            ("cramers_v_cluster_sample", "Cramér's V of cluster and sample"),
                                            ("largest_shift_beyond_lean", "largest shift beyond the lean")])]
    for a, (ttl, cols) in zip(ax, panels):
        for c, lab in cols:
            a.plot(x, sweep[c], marker="o", label=lab)
        a.axvline(used, color="k", ls="--", lw=1, label="used")
        if suggested != used:
            a.axvline(suggested, color="grey", ls=":", lw=1, label="suggested by the rule")
        a.set_title(ttl); a.set_xlabel("resolution"); a.set_xticks(x); a.legend(frameon=False, fontsize=8)
    fig.suptitle(title, fontsize=13)
    fig.savefig(path, dpi=nr.FIG_DPI, bbox_inches="tight"); plt.close(fig)


# ------------------------------------------------------------------------------------------------ figures
def sample_umap(cells, title, path):
    """All samples in random order, then one sample in colour over the others."""
    col = ru.sample_colors(cells["sample"].unique())
    rng = np.random.default_rng(nr.SEED)
    pick = rng.permutation(np.concatenate([rng.choice(ix, min(ru.N_PER_SAMPLE, len(ix)), replace=False) for ix in cells.groupby("sample").indices.values()]))
    x, y, s_ = cells["umap_1"].values[pick], cells["umap_2"].values[pick], cells["sample"].values[pick]
    fig, ax = plt.subplots(1, 6, figsize=(24, 4.3))
    ax[0].scatter(x, y, s=0.6, c=[col[v] for v in s_], linewidths=0, rasterized=True)
    ax[0].set_title("all samples, random order", fontsize=10)
    for a, s in zip(ax[1:], col):
        m = s_ == s
        a.scatter(x[~m], y[~m], s=0.4, color="#d9d9d9", linewidths=0, rasterized=True)
        a.scatter(x[m], y[m], s=0.8, color=col[s], linewidths=0, rasterized=True)
        a.set_title(s, fontsize=10)
    for a in ax:
        a.set_xticks([]); a.set_yticks([])
    fig.suptitle(f"{title}: UMAP by sample ({ru.N_PER_SAMPLE} cells of every sample)", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(path, dpi=nr.FIG_DPI); plt.close(fig)


def characteristics_figure(cells, labels, colors, title, path):
    order, lab = list(colors), np.asarray(labels)
    fig, ax = plt.subplots(2, 3, figsize=(20, 11))
    for a, (col, name) in zip(ax.ravel(), CHARACTERISTICS.items()):
        bp = a.boxplot([cells[col].values[lab == k] for k in order], showfliers=False, patch_artist=True, medianprops={"color": "k"})
        for patch, k in zip(bp["boxes"], order):
            patch.set_facecolor(colors[k])
        a.set_xticks(range(1, len(order) + 1)); a.set_xticklabels(order, rotation=60, ha="right", fontsize=8)
        a.axhline(np.nanmedian(cells[col].values), color="grey", ls=":", lw=1)
        if col == "cell_area":
            a.set_yscale("log")
        a.set_title(name, fontsize=10)
    fig.suptitle(f"{title}: characteristics of the labels (dotted: median of all cells)", fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=nr.FIG_DPI); plt.close(fig)


# ------------------------------------------------------------------------------------------------ one correction
def run_correction(corr, ctx, out, log):
    cfg, names, parts = CONFIG[corr], ctx["names"], ctx["parts"]
    title = f"Raw ratio of gene programs, {corr}"
    shutil.rmtree(out, ignore_errors=True)
    d = {k: f"{out}{k}/" for k in FOLDERS}
    for p in d.values():
        os.makedirs(p, exist_ok=True)

    # 1 checks: same cells in the same order in the four runs and in the local counts
    cells = pd.read_csv(task_dir(corr, "data") + "cells.csv.gz")
    cells["cell_id"] = cells["cell_id"].astype(str)
    assert (cells["sample"].values == ctx["sample"]).all() and (cells["cell_id"].values == ctx["cell_id"]).all(), "cell order differs from the local counts"
    assert np.allclose(cells["log_depth"].values, ctx["log_depth"]), "depth differs from the local counts"
    runs = {}
    for run in ("half_a", "half_b", "null"):
        t = pd.read_csv(task_dir(corr, run) + "cells.csv.gz")
        assert (t["sample"].values == ctx["sample"]).all() and (t["cell_id"].astype(str).values == ctx["cell_id"]).all(), f"cell order of {run} differs"
        runs[run] = t
    cells = pd.concat([cells, ctx["canvas"]], axis=1)

    # corrected scores per cell, the cell lean score and the slope of every program on it
    X = np.vstack([su.corrected(p["L"], p["table"]["log_depth"].values, corr)[0] for p in parts])
    A = {"mean_corrected": X, "mean_L": ctx["L"], "detection_rate": ctx["D"], "two_sided_rate": ctx["B"], "mean_transcripts": ctx["T"]}
    lean_score = X.mean(axis=1, dtype=np.float64)
    cells["lean_score"] = lean_score
    ctx = {**ctx, "slope": (lean_score @ X.astype(np.float64)) / (lean_score @ lean_score)}
    rho_lean = spearmanr(lean_score, cells["nuclear_share"].values)[0]

    # the cluster means recomputed here against those written on HGCC, every resolution
    gm_all = pd.read_csv(task_dir(corr, "data") + "cluster_program_means.csv.gz")
    diff = {c: 0.0 for c in A}
    for res in nr.RES_GRID:
        mine = group_means(A, cells[f"cluster_r{res}"].values, names).set_index(["cluster", "program"])
        ref = gm_all[np.isclose(gm_all["resolution"], res)].set_index(["cluster", "program"]).reindex(mine.index)
        assert not ref["mean_corrected"].isna().any(), "clusters differ from step 3"
        for c in A:
            diff[c] = max(diff[c], float((np.abs(mine[c] - ref[c]) / np.maximum(np.abs(ref[c]), 1.0)).max()))
    assert max(diff.values()) < 1e-3, diff

    # 2 embedding
    emb = embedding_table(corr)
    emb.to_csv(d["clustering"] + "embedding.csv", index=False)
    embedding_figure(emb, f"{title}: embedding", d["clustering"] + "embedding.png")
    var1 = {run: float(emb[(emb["run"] == run) & (emb["measure"] == "variance_ratio") & (emb["pc"] == 1)]["value"].iloc[0]) for run in su.RUNS}
    pcs_cov = emb[(emb["run"] == "data") & (emb["measure"] == "spearman_pc_covariate")].pivot(index="covariate", columns="pc", values="value").loc[su.COVARIATES]

    # 3 resolution sweep
    sweep, tabs, suggested = resolution_sweep(gm_all, cells, runs, ctx)
    res = cfg["res"] or suggested
    key = f"cluster_r{res}"
    sweep.insert(1, "suggested", sweep["resolution"] == suggested)
    sweep.insert(2, "used", sweep["resolution"] == res)
    sweep.to_csv(d["clustering"] + "resolution_sweep.csv", index=False)
    pd.concat([t.assign(resolution=r) for r, (t, _) in tabs.items()]).to_csv(d["clustering"] + "clusters_by_resolution.csv", index=False)
    sweep_figure(sweep, res, suggested, f"{title}: resolution sweep", d["clustering"] + "resolution_sweep.png")

    # 4 annotation
    tab, mats = tabs[res]
    tab = tab.copy()
    tab["auto_label"], tab["basis"] = auto_annotation(tab, mats["specific"])
    manual = {int(k): v for k, v in cfg["manual_labels"].items()}
    assert set(manual) <= set(tab["cluster"]), f"manual label for a cluster that does not exist at resolution {res}"
    tab["label"] = [manual.get(k, a) for k, a in zip(tab["cluster"], tab["auto_label"])]
    tab["reviewed"] = tab["cluster"].isin(manual)
    tab.to_csv(d["annotation"] + "cluster_annotation.csv", index=False)
    labels = cells[key].map(tab.set_index("cluster")["label"]).values
    cells["label"] = labels

    # 5 labels
    gm_lab = group_means(A, labels, names)
    lt, lm, sp_labels = cluster_table(gm_lab, cells, runs, "label", ctx)
    order = label_order(lt)
    colors = label_colors(lt, order)
    lt = lt.set_index("cluster").loc[order]
    lt.insert(0, "clusters", [" ".join(str(k) for k in tab.loc[tab["label"] == lab, "cluster"]) for lab in order])
    lt = lt.reset_index().rename(columns={"cluster": "label"})
    lt.to_csv(d["annotation"] + "label_table.csv", index=False)
    long = gm_lab.rename(columns={"cluster": "label"})
    long.insert(2, "category", long["program"].map(dict(zip(names, ctx["cats"]))))
    for col, M in (("specific_shift", lm["specific"]), ("beyond_lean", lm["beyond"]), ("log2_transcripts_vs_all", lm["amount"])):
        long[col] = [M.loc[a, b] for a, b in zip(long["label"], long["program"])]
    long.to_csv(d["annotation"] + "program_scores_by_label.csv", index=False)

    # 6 figures
    for name, M, cbar, ttl in (
            ("program_scores", lm["mean"], "mean corrected score", "mean corrected score of the programs"),
            ("specific_shift", lm["specific"], "specific shift", "specific shift (mean corrected score minus the label's general lean)"),
            ("beyond_lean", lm["beyond"], "shift beyond the lean", "shift beyond the lean (mean corrected score minus what the label's mean lean score predicts)"),
            ("transcripts", lm["amount"], "log2 transcripts over all cells", "amount: log2 of the mean transcripts of a program in the label over all cells")):
        au.heatmap(M.loc[order], f"{title}: {ttl}; programs in the order of their categories", d["annotation"] + f"heatmap_{name}.png", cbar)
    ids = sorted(tab["cluster"])
    au.umap_figure(cells, cells[key].values, {k: plt.cm.tab20(i % 20) for i, k in enumerate(ids)}, f"{title}: clusters (resolution {res})", d["clustering"] + "umap_clusters.png")
    au.umap_figure(cells, labels, colors, f"{title}: labels", d["clustering"] + "umap_labels.png", text=False)
    sample_umap(cells, title, d["clustering"] + "umap_sample.png")
    au.umap_values_figure(cells, cells[list(CHARACTERISTICS)].rename(columns=CHARACTERISTICS), f"{title}: cell covariates", d["clustering"] + "umap_covariates.png",
                          cmap="viridis", symmetric=False)
    null = runs["null"].assign(nuclear_share=cells["nuclear_share"].values, log_depth=cells["log_depth"].values)
    nk = sorted(null[key].unique())
    au.umap_figure(null, null[key].values, {k: plt.cm.tab20(i % 20) for i, k in enumerate(nk)},
                   f"{title}: count-preserving null, its clusters (resolution {res})", d["clustering"] + "umap_null_clusters.png")
    au.umap_values_figure(null, null[["nuclear_share", "log_depth"]].rename(columns=CHARACTERISTICS), f"{title}: count-preserving null, covariates of the observed cell",
                          d["clustering"] + "umap_null_covariates.png", cmap="viridis", symmetric=False)
    au.composition_figures(cells, cells[key].values, labels, colors, title, d["clustering"])
    ch = cells.groupby("label")[list(CHARACTERISTICS)].median().loc[order]
    ch.loc["all cells"] = cells[list(CHARACTERISTICS)].median()
    ch.to_csv(d["characteristics"] + "label_characteristics.csv")
    characteristics_figure(cells, labels, colors, title, d["characteristics"] + "boxplot_characteristics.png")
    au.tissue_figures(cells, labels, colors, ctx["tiles"], title, d["spatial"])

    pd.DataFrame({"sample": cells["sample"], "cell_id": cells["cell_id"], "cluster": cells[key], "label": labels,
                  "type": cells[key].map(tab.set_index("cluster")["type"]).values, "lean_score": lean_score,
                  "resolution": res}).to_csv(d["annotation"] + "cell_substates.csv.gz", index=False)

    is_ = lambda t: lt["type"] == t
    share = lambda m: float(lt.loc[m, "share_of_cells"].sum())
    summary = {"correction": corr, "resolution_suggested": suggested, "resolution_used": res, "clusters": len(tab), "labels": len(lt),
               "variance_pc1_data": var1["data"], "variance_pc1_null": var1["null"], "variance_pc1_half_a": var1["half_a"],
               "spearman_pc1_nuclear_share": float(pcs_cov.loc["nuclear_share", 1]), "spearman_lean_score_nuclear_share": float(rho_lean),
               "lean_band_labels": int(is_(LEAN_BAND).sum()), "cells_in_lean_bands": share(is_(LEAN_BAND)),
               "program_marked_labels": int(is_(MARKED).sum()), "cells_in_program_marked": share(is_(MARKED)),
               "unmarked_labels": int(is_(NO_PROGRAM).sum()), "cells_unmarked": share(is_(NO_PROGRAM)),
               "repeatable_labels": int(lt["repeatable"].sum()), "labels_also_in_null": int(lt["in_null"].sum()), "solid_labels": int(lt["solid"].sum()),
               "median_repeat": float(lt["repeat"].median()), "largest_jaccard_null": float(lt["jaccard_null"].max()),
               "largest_specific_shift": float(max(lt["max_specific_shift"].max(), -lt["min_specific_shift"].min())),
               "largest_shift_beyond_lean": float(lt["max_abs_beyond_lean"].max()), "min_lean_explained": float(lt["lean_explained"].min()),
               "eta2_nuclear_share_by_label": ru.eta2(cells["nuclear_share"], labels), "eta2_lean_score_by_label": ru.eta2(lean_score, labels),
               "eta2_depth_by_label": ru.eta2(cells["log_depth"], labels),
               "cramers_v_label_sample": ru.cramers_v(labels, cells["sample"]),
               "spatial_same_label_over_chance": sp_labels, "median_spatial_over_chance": float(lt["spatial_over_chance"].median())}

    show = ["cluster", "cells", "type", "general_lean", "uniform_shift_share", "lean_explained", "max_specific_shift", "min_specific_shift",
            "max_abs_beyond_lean", "amount_rho", "repeat", "repeat_chance", "jaccard_null", "jaccard_null_chance", "repeatable", "in_null",
            "samples_with_half_expected_share", "top_sample", "top_sample_over_representation", "spatial_over_chance", "median_nuclear_share", "median_log_depth"]
    text = lambda t, c: [f"  {getattr(r, c)}: specific up {r.specific_up} | down {r.specific_down} || beyond the lean up {r.beyond_lean_up} | down {r.beyond_lean_down}"
                         for r in t.itertuples()]
    log += [f"\n{'=' * 30} {title} {'=' * 30}",
            f"Resolution: suggested {suggested}, used {res} ({'set in CONFIG' if cfg['res'] else 'initial run'}); manual labels: {len(manual)} of {len(tab)} clusters",
            f"Check against step 3, largest relative difference of the recomputed cluster means over all resolutions: {diff}",
            f"\nEmbedding. Variance explained by PC1: " + ", ".join(f"{k} {v:.3f}" for k, v in var1.items())
            + f"; Spearman of the cell lean score with the nuclear share of the transcripts: {rho_lean:+.3f}",
            "Spearman of the PCs of the data with the cell covariates", pcs_cov.round(2).to_string(),
            "\nResolution sweep", sweep.round(3).to_string(index=False)]
    for r, (t, _) in tabs.items():
        log += [f"\nClusters at resolution {r}", t[show].round(3).to_string(index=False)] + text(t, "cluster")
    log += [f"\nAnnotation at resolution {res}", tab[["cluster", "cells", "type", "auto_label", "basis", "label", "reviewed"]].to_string(index=False),
            "\nLabels", lt[["label", "clusters", "share_of_cells"] + show[1:]].round(3).to_string(index=False)] + text(lt, "label")
    log += ["\nMean corrected score by label and program", lm["mean"].loc[order].round(2).T.to_string(),
            "\nShift beyond the lean by label and program", lm["beyond"].loc[order].round(2).T.to_string(),
            "\nMedian characteristics by label", ch.round(3).to_string()]
    return {"res": res, "labels": labels, "labels_table": lt, "summary": summary}


def compare(results, out, log):
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out, exist_ok=True)
    a, b = list(results)
    comp = pd.DataFrame([results[c]["summary"] for c in results]).set_index("correction").T
    comp.to_csv(out + "comparison.csv")
    both = pd.concat([results[c]["labels_table"].assign(correction=c) for c in results], ignore_index=True)
    both.insert(0, "correction", both.pop("correction"))
    both.to_csv(out + "labels_both.csv", index=False)
    cross = pd.crosstab(results[a]["labels"], results[b]["labels"], normalize="index")
    cross = cross.reindex(index=results[a]["labels_table"]["label"], columns=results[b]["labels_table"]["label"])
    cross.to_csv(out + "label_correspondence.csv")
    ari = adjusted_rand_score(results[a]["labels"], results[b]["labels"])
    au.heatmap(cross, f"Share of the cells of a {a} label (rows) in each {b} label (columns); ARI {ari:.3f}", out + "label_correspondence.png",
               "share of the row's cells", vmax=1.0, cmap="Blues", centre=False)
    log += [f"\n{'=' * 30} The two corrections side by side {'=' * 30}", comp.to_string(),
            f"\nARI of the two label sets: {ari:.3f}", f"Share of the cells of a {a} label (rows) in each {b} label", cross.round(2).to_string()]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--correction", choices=su.CORRECTIONS + ["both"], default="both")
    args = ap.parse_args()
    t0 = time.time()
    pd.set_option("display.width", 320); pd.set_option("display.max_columns", 60); pd.set_option("display.max_colwidth", 90)
    corrs = su.CORRECTIONS if args.correction == "both" else [args.correction]
    missing = [f"{c}/{r}" for c, r in su.TASKS if not os.path.exists(task_dir(c, r) + "summary.txt")]
    assert not missing, f"tasks of 3_embedding.py not complete: {missing}"
    out = su.step_dir(STEP)
    os.makedirs(out, exist_ok=True)

    names, cats, parts = load_scores()
    table = pd.concat([p["table"] for p in parts], ignore_index=True)
    canvas = table[["sample", "global_x", "global_y"]].copy()
    tiles = au.add_canvas(canvas)
    T = np.vstack([p["T"] for p in parts])
    ctx = {"names": names, "cats": cats, "parts": parts, "L": np.vstack([p["L"] for p in parts]), "T": T, "D": (T > 0).astype(np.float32),
           "B": np.vstack([p["B"] for p in parts]), "sample": table["sample"].values, "cell_id": table["cell_id"].astype(str).values,
           "log_depth": table["log_depth"].values, "canvas": canvas[["canvas_x", "canvas_y"]], "tiles": tiles}
    print(f"program scores recomputed from the local counts, {time.time() - t0:.0f} s", flush=True)

    log = ["NCD diagnostic check, last step: annotation of the clusters on L of the raw ratio of gene programs, both corrections",
           "plans/ncd_diagnosis.md, section 3",
           f"Score: per cell and program the counts of the program's genes are summed, then L = log2(C / N) (cap {nr.CAP:g}). {len(table)} cells, {len(names)} programs.",
           f"(cell, program) pairs: {float(ctx['D'].mean()):.3f} with a transcript, {float(ctx['B'].mean()):.3f} with transcripts in both compartments.",
           f"Thresholds: lean band U >= {U_MIN}; program-marked specific shift >= {SPEC_MIN}; repeatable Jaccard >= max({J_REPEAT}, {OVER_CHANCE:g} x chance); "
           f"in the null Jaccard >= max({J_NULL}, {OVER_CHANCE:g} x chance); solid: repeatable, not in the null, {MIN_SAMPLES_SOLID} samples.",
           "Corrections: zscore and depth are parallel approaches; no choice is made here."]
    results = {}
    for corr in corrs:
        results[corr] = run_correction(corr, ctx, f"{out}{corr}/", log)
        print(f"{corr} done, {time.time() - t0:.0f} s", flush=True)
    if len(results) == 2:
        compare(results, out + "comparison/", log)
        log.append(f"\n{time.time() - t0:.0f} s")
        open(out + "summary.txt", "w").write("\n".join(log) + "\n")
    print("\n".join(log))


if __name__ == "__main__":
    main()
