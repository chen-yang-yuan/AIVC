"""NCD raw-ratio analysis, step 2 (2R): selection statistics and the candidate target gene lists
(plans/ncd_raw_ratio_exploration.md, sections 2 and 5). Mirror of ../pseudo_ratio/2_selection.py: the same
statistics, rules, tables and figures, computed on the score of the raw-ratio analysis instead of the pseudo-count
score. Differences from that script: the score (nr.use_score), the check of the inputs, and the three added outputs
marked "raw ratio only" below.

Score: q = c / n with the rules empty pair 1, nucleus only 0, cytoplasm only cap, both counts min(c / n, cap);
L = log2 q with q = 0 replaced by 1 / cap (ncd_ratio_utils.raw_ratio, raw_log_ratio; cap = CAP = 10). All statistics
are statistics of L. The columns keep the names of the pseudo-count tables (mean_r, var_r, ...): read "r" as "the
score", here L.

Statistics per sample and gene, on the tumor cells in which the gene is detected (c + n >= 1), for the genes kept
by the filter of step 1:
  mean_r, mean_r_centred   mean of L; centred = minus the sample's median over the genes
  var_r                    variance of L (absolute variation)
  null_var_mean, _sd       the same variance under the count-preserving null (ncd_ratio_utils.null_counts: every
                           pair keeps its total, transcripts reassigned with the gene's cytoplasmic fraction in the
                           sample), mean and SD over N_NULL draws
  excess                   var_r / null_var_mean (size)
  z                        (var_r - null_var_mean) / null_var_sd (evidence)
  excess_t2                the same ratio on the pairs with exactly two transcripts (exact binomial null with the
                           gene's fraction on these pairs): compares all genes at the same count. A check, not used
                           for the ranking.
Single-transcript cells carry no information on variation (their variance is fixed by the mean), so the excess
rests on the cells with two or more transcripts (cells_ge2).

The statistics are computed by ncd_ratio_utils.pair_stats, the rankings by ncd_ratio_utils.entry_ranks.

Three ranked lists. A gene qualifies in a sample if it is in the sample's top K by the statistic; it is selected if
it qualifies in >= MIN_SAMPLES samples. Hence the rank of a gene is its third-best within-sample rank (entry_K), and
the top n genes by entry_K are the list of size n. Genes with the same entry_K are ordered by the median of the
statistic over the samples (larger first).
  V-null  statistic excess; a gene is ranked in a sample only if cells_ge2 >= MIN_CELLS_GE2 and z >= Z_MIN there
  V-abs   statistic var_r; all genes
  M       statistic |mean_r_centred|; all genes; the qualifying samples must agree on the direction
The choice between the lists is step 3 (3R): all three are candidates, no list is preferred in advance (chosen
there by the user on 2026-11-22: V-null). List size: ncd_ratio_utils.LIST_SIZE (500).
direction: sign of the median over samples of mean_r_centred (cytoplasmic if > 0); direction_m: the direction
under which the gene enters list M.

Raw ratio only:
  score_distribution.csv   per sample: the non-empty pairs by type and by value of L, and q and L on the pairs with
                           transcripts in both compartments
  cap_check.csv            the three rankings recomputed with cap CAP_CHECK = 5 (own random stream): genes shared
                           with the main lists by size, rank correlation
  overlap_pseudo.csv       genes shared with the lists of the pseudo-count analysis (its full run of step 2), by
                           size, and the rank correlation over the genes ranked under both scores
  score_overview.png       figure of the three tables, and detection rate and cytoplasmic fraction of the listed genes

Run from this folder (AIVC-env, about 8 min):  python 2_selection.py [--quick]
Output: output/1_exploration/ncd/raw_ratio/2_selection/ (emptied first; --quick writes to 2_selection_quick/)
  gene_stats.csv      per sample and gene
  gene_summary.csv    per gene: medians over samples, entry_K and rank under the three rules, direction
  list_v_null.csv, list_v_abs.csv, list_m.csv     the first TOP genes of each list, ranked
  list_overlap.csv, groups_in_lists.csv, summary.txt, selection_overview.png
"""
import argparse
import os
import shutil
import sys
import time
import warnings

warnings.filterwarnings("ignore")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "shared"))   # shared NCD helpers
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # shared subtype_utils.py
import ncd_ratio_utils as nr
import subtype_utils as su

nr.use_score("raw_ratio")   # the score of this analysis: L, the log2 of the raw ratio (cap nr.CAP)

TOP = nr.LIST_SIZE_POOL   # genes written to the list files
SHOW = nr.LIST_SIZE      # list size shown in the figure: the primary list
GROUP_SIZES = (nr.LIST_SIZE, nr.LIST_SIZE_CHECK)
SIZES = [250, 500, 750, 1000]
TARGET_634 = "../../../../output/1_exploration/enrichment/overlap_genes_3plus_samples.npy"
LISTS = {"v_null": "V-null", "v_abs": "V-abs", "m": "M"}
L_BINS = np.linspace(-3.4, 3.4, 35)   # histogram of L on the pairs with both counts


def score_distribution(sample, c, n):
    """Raw ratio only. The non-empty pairs of one sample by type and by value of L; q and L on the pairs with
    transcripts in both compartments. Returns the rows of score_distribution.csv and the histogram of L on these pairs."""
    q, L, lim = nr.raw_ratio(c, n), nr.raw_log_ratio(c, n), np.log2(nr.CAP)
    both = (c > 0) & (n > 0)
    rows = [("pairs", "non-empty pairs", len(c)),
            ("share of non-empty pairs", "cytoplasm only (q = cap)", np.mean((c > 0) & (n == 0))),
            ("share of non-empty pairs", "nucleus only (q = 0)", np.mean((c == 0) & (n > 0))),
            ("share of non-empty pairs", "both compartments", both.mean()),
            ("share of non-empty pairs", "single transcript", np.mean(c + n == 1)),
            ("share of non-empty pairs", "L at -log2 cap", np.mean(L <= -lim)),
            ("share of non-empty pairs", "L between -log2 cap and 0", np.mean((L > -lim) & (L < 0))),
            ("share of non-empty pairs", "L = 0", np.mean(L == 0)),
            ("share of non-empty pairs", "L between 0 and log2 cap", np.mean((L > 0) & (L < lim))),
            ("share of non-empty pairs", "L at log2 cap", np.mean(L >= lim)),
            ("share of the pairs with both counts", "c / n above the cap", np.mean(c[both] / n[both] > nr.CAP)),
            ("share of the pairs with both counts", "c / n below 1 / cap", np.mean(c[both] / n[both] < 1 / nr.CAP)),
            ("share of the pairs with both counts", "c = n (q = 1)", np.mean(c[both] == n[both]))]
    for name, v in (("q", q[both]), ("L", L[both])):
        rows += [(f"{name} on the pairs with both counts", f"quantile {p:g}", np.quantile(v, p)) for p in (0.05, 0.25, 0.5, 0.75, 0.95)]
        rows.append((f"{name} on the pairs with both counts", "mean", v.mean()))
    hist = np.histogram(L[both], bins=L_BINS)[0] / both.sum()
    return [{"sample": sample, "quantity": a, "item": b, "value": v} for a, b, v in rows], hist


def sample_stats(sample, kept, quick, rng, rng_check):
    Xc, Xn, cells, genes = nr.load_counts(sample, nr.QUICK_CELLS if quick else None, rng)
    cols_keep = np.isin(genes, kept)
    assert (genes[cols_keep] == kept).all(), "filtered genes are not in panel order"
    _, cols, c, n = nr.pairs(Xc[:, cols_keep].tocsr(), Xn[:, cols_keep].tocsr())
    del Xc, Xn
    head = {"sample": nr.short(sample), "gene": kept, "n_cells": len(cells)}
    main = pd.DataFrame({**head, **nr.pair_stats(cols, c, n, len(kept), len(cells), rng)})
    nr.use_score("raw_ratio", nr.CAP_CHECK)   # raw ratio only: the same statistics with the smaller cap
    check = pd.DataFrame({**head, **nr.pair_stats(cols, c, n, len(kept), len(cells), rng_check)})
    nr.use_score("raw_ratio")
    return main, check, score_distribution(nr.short(sample), c, n)


def list_ranks(tables):
    """Rank of every gene under the three rules from the per-sample tables (the rules of main, used for the cap check)."""
    mat = lambda col: np.column_stack([t[col].values for t in tables])
    excess, z, ge2, var, cen = mat("excess"), mat("z"), mat("cells_ge2"), mat("var_r"), mat("mean_r_centred")
    entry, _ = nr.entry_ranks(excess, z, ge2, var, cen)
    med = lambda a: np.nanmedian(a, axis=1)
    tie = {"v_null": -med(excess), "v_abs": -med(var), "m": -np.abs(med(cen))}
    ranks = {}
    for k in LISTS:
        order = np.lexsort((tie[k], entry[k]))
        rk = np.full(len(entry[k]), np.inf)
        finite = np.isfinite(entry[k][order])
        rk[order[finite]] = np.arange(1, finite.sum() + 1)
        ranks[k] = rk
    return ranks


def shared_by_size(rank_a, rank_b, label):
    """Genes shared by two rankings at the sizes SIZES, and the Spearman correlation of the ranks over the genes
    ranked in both."""
    both = np.isfinite(rank_a) & np.isfinite(rank_b)
    rho = spearmanr(rank_a[both], rank_b[both])[0]
    return [{**label, "size": n, "shared": int(((rank_a <= n) & (rank_b <= n)).sum()), "genes_ranked_in_both": int(both.sum()), "rho_rank": rho} for n in SIZES]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--quick", action="store_true", help=f"{nr.QUICK_CELLS} cells per sample, output in 2_selection_quick/")
    args = p.parse_args()
    t0 = time.time()
    out = nr.step_dir("2_selection", args.quick)
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)
    rng = np.random.default_rng(nr.SEED)
    rng_check = np.random.default_rng(nr.SEED + 1)   # raw ratio only: the cap check has its own random stream
    # the rules of the score (plan document, section 2) on test pairs: c, n, q, L
    tc, tn = np.array([0, 1, 3, 0, 1, 2, 20, 9, 1, 12]), np.array([0, 0, 0, 1, 1, 1, 10, 1, 9, 1])
    assert np.allclose(nr.raw_ratio(tc, tn), [1, 10, 10, 0, 1, 2, 2, 9, 1 / 9, 10])
    assert np.allclose(nr.ratio_score(tc, tn), [0, np.log2(10), np.log2(10), -np.log2(10), 0, 1, 1, np.log2(9), -np.log2(9), np.log2(10)])
    kept = nr.load_filtered_genes()
    shorts = [nr.short(s) for s in nr.SAMPLES]
    tables, tables_check, dist_rows, dist_hist = [], [], [], []
    for sample in nr.SAMPLES:
        main, check, (rows, hist) = sample_stats(sample, kept, args.quick, rng, rng_check)
        tables.append(main); tables_check.append(check); dist_rows += rows; dist_hist.append(hist)
        t = tables[-1]
        print(f"[{nr.short(sample)}] {len(kept)} genes; z >= {nr.Z_MIN}: {(t.z >= nr.Z_MIN).sum()}; "
              f"max |null mean - observed mean| of L: {(t.null_mean_r - t.mean_r).abs().max():.4f} ({time.time() - t0:.0f} s)", flush=True)
    stats = pd.concat(tables, ignore_index=True)
    stats.to_csv(out + "gene_stats.csv", index=False)
    mat = lambda col: np.column_stack([t[col].values for t in tables])
    G = len(kept)

    # check against step 0 (full run only): the quantities that do not depend on the score
    if not args.quick:
        ref = pd.read_csv(nr.step_dir("0_counts") + "gene_table.csv").set_index(["sample", "gene"])
        ref = ref.loc[list(zip(stats["sample"], stats["gene"]))]
        assert (ref["cells_detected"].values == stats["cells_detected"].values).all() and (ref["cells_ge2"].values == stats["cells_ge2"].values).all()
        assert np.allclose(ref["cytoplasmic_fraction"].values, stats["cytoplasmic_fraction"].values)
        print("detected cells, cells with two or more transcripts and cytoplasmic fraction reproduce step 0")

    excess, z, ge2, var, cen = mat("excess"), mat("z"), mat("cells_ge2"), mat("var_r"), mat("mean_r_centred")
    enough = ge2 >= nr.MIN_CELLS_GE2
    passing = enough & (z >= nr.Z_MIN)
    entry, direction_m = nr.entry_ranks(excess, z, ge2, var, cen)
    med = lambda a: np.nanmedian(a, axis=1)
    summary = pd.DataFrame({
        "gene": kept, "median_detection_rate": med(mat("detection_rate")), "median_cells_ge2": med(ge2),
        "median_cytoplasmic_fraction": med(mat("cytoplasmic_fraction")), "median_mean_r": med(mat("mean_r")),
        "median_mean_r_centred": med(cen), "n_samples_positive": (cen > 0).sum(axis=1),
        "median_var_r": med(var), "median_excess": med(excess), "median_z": med(z), "median_excess_t2": med(mat("excess_t2")),
        "n_samples_enough_cells": enough.sum(axis=1), "n_samples_z_pass": passing.sum(axis=1),
        "target_634": np.isin(kept, np.load(TARGET_634, allow_pickle=True))})
    tie = {"v_null": -summary["median_excess"].values, "v_abs": -summary["median_var_r"].values, "m": -np.abs(summary["median_mean_r_centred"].values)}
    for k in LISTS:
        summary[f"entry_K_{k}"] = entry[k]
        order = np.lexsort((tie[k], entry[k]))
        rk = np.full(G, np.inf)
        finite = np.isfinite(entry[k][order])
        rk[order[finite]] = np.arange(1, finite.sum() + 1)
        summary[f"rank_{k}"] = rk
    summary["direction_m"] = np.where(direction_m > 0, "cytoplasmic", "nuclear")
    summary["direction"] = np.where(summary["median_mean_r_centred"] > 0, "cytoplasmic", "nuclear")
    summary.to_csv(out + "gene_summary.csv", index=False)
    per_sample_cols = ["detection_rate", "cells_ge2", "mean_r_centred", "var_r", "excess", "z"]
    wide = pd.concat([pd.DataFrame({f"{c}_{s}": t[c].values for s, t in zip(shorts, tables)}) for c in per_sample_cols], axis=1)
    for k in LISTS:
        top = summary[f"rank_{k}"] <= TOP
        pd.concat([summary[top], wide[top]], axis=1).sort_values(f"rank_{k}").to_csv(out + f"list_{k}.csv", index=False)

    # overlaps and groups
    sets = lambda n: {**{LISTS[k]: set(kept[summary[f"rank_{k}"] <= n]) for k in LISTS}, "634 target genes": set(kept[summary["target_634"]])}
    rows = []
    for n in SIZES:
        s = sets(n)
        for a in s:
            rows.append({"size": n, "list": a, **{b: len(s[a] & s[b]) for b in s}})
    overlap = pd.DataFrame(rows)
    overlap.to_csv(out + "list_overlap.csv", index=False)
    groups = {f"curated: {k}": v for k, v in su.CURATED_PROGRAMS.items()}
    groups.update({f"hallmark: {k.replace('HALLMARK_', '').replace('_', ' ').capitalize()}": v
                   for k, v in su.read_gmt(nr.UTILS_PATH + "hallmark_pathways_filtered.gmt").items()})
    rows = []
    for name, g in groups.items():
        m = np.isin(kept, g)
        row = {"group": name, "filtered_genes": int(m.sum())}
        for n in GROUP_SIZES:
            for k in LISTS:
                row[f"{LISTS[k]}_{n}"] = int((m & (summary[f"rank_{k}"].values <= n)).sum())
        rows.append(row)
    group_table = pd.DataFrame(rows)
    group_table.to_csv(out + "groups_in_lists.csv", index=False)

    # raw ratio only: distribution of the score, cap check, overlap with the pseudo-count lists
    dist = pd.DataFrame(dist_rows)
    dist.to_csv(out + "score_distribution.csv", index=False)
    dist_wide = dist.pivot(index=["quantity", "item"], columns="sample", values="value").reindex(
        index=pd.MultiIndex.from_frame(dist[["quantity", "item"]].drop_duplicates()), columns=shorts)
    ranks = {k: summary[f"rank_{k}"].values for k in LISTS}
    ranks_main = list_ranks(tables)
    assert all(np.array_equal(ranks[k], ranks_main[k]) for k in LISTS)
    ranks_check = list_ranks(tables_check)
    cap_check = pd.DataFrame([row for k in LISTS for row in shared_by_size(ranks[k], ranks_check[k], {"list": LISTS[k], "cap_main": nr.CAP, "cap_check": nr.CAP_CHECK})])
    cap_check.to_csv(out + "cap_check.csv", index=False)
    pseudo = pd.read_csv(nr.step_dir("2_selection", score="pseudo_ratio") + "gene_summary.csv").set_index("gene").loc[kept]
    ranks_pseudo = {k: pseudo[f"rank_{k}"].values for k in LISTS}
    overlap_pseudo = pd.DataFrame([row for k in LISTS for j in LISTS
                                   for row in shared_by_size(ranks[k], ranks_pseudo[j], {"list_raw": LISTS[k], "list_pseudo": LISTS[j]})])
    overlap_pseudo.to_csv(out + "overlap_pseudo.csv", index=False)
    listed = []
    for score, rr, tab in (("raw", ranks, summary.set_index("gene")), ("pseudo", ranks_pseudo, pseudo)):
        for k in LISTS:
            sel = rr[k] <= SHOW
            listed.append({"score": score, "list": LISTS[k], "genes": int(sel.sum()),
                           "median_detection_rate": tab["median_detection_rate"].values[sel].tolist(),
                           "median_cytoplasmic_fraction": tab["median_cytoplasmic_fraction"].values[sel].tolist(),
                           "cytoplasmic": int((tab["direction"].values[sel] == "cytoplasmic").sum()),
                           "measurable_share": float((tab["n_samples_enough_cells"].values[sel] >= nr.MIN_SAMPLES).mean())})
    listed_table = pd.DataFrame([{**{a: b for a, b in r.items() if not isinstance(b, list)},
                                  "detection_rate_median": np.median(r["median_detection_rate"]),
                                  "detection_rate_q25": np.quantile(r["median_detection_rate"], 0.25), "detection_rate_q75": np.quantile(r["median_detection_rate"], 0.75),
                                  "cytoplasmic_fraction_median": np.median(r["median_cytoplasmic_fraction"]),
                                  "cytoplasmic_fraction_q25": np.quantile(r["median_cytoplasmic_fraction"], 0.25),
                                  "cytoplasmic_fraction_q75": np.quantile(r["median_cytoplasmic_fraction"], 0.75)} for r in listed])

    # figure
    fig, ax = plt.subplots(2, 3, figsize=(18, 10))
    col = {"v_null": "#d95f02", "v_abs": "#1b9e77", "m": "#7570b3"}
    a = ax[0, 0]
    counts = [(enough[:, j] & (z[:, j] >= nr.Z_MIN)).sum() for j in range(5)]
    a.bar(shorts + ["3 of 5"], counts + [(passing.sum(axis=1) >= nr.MIN_SAMPLES).sum()], color=["#999999"] * 5 + [col["v_null"]])
    a.bar(shorts, [enough[:, j].sum() for j in range(5)], color="none", edgecolor="k", lw=0.8)
    a.set(ylabel="genes", title=f"Genes above the null (z >= {nr.Z_MIN:g}); outline: genes with enough cells")
    a = ax[0, 1]
    x, y = summary["median_detection_rate"], summary["median_excess"]
    a.scatter(x, y, s=4, color="#bbbbbb")
    top = summary["rank_v_null"] <= SHOW
    a.scatter(x[top], y[top], s=5, color=col["v_null"], label=f"V-null first {SHOW}")
    a.axhline(1, color="k", lw=0.6, ls="--")
    a.set(xscale="log", xlabel="detection rate (median over samples)", ylabel="excess: observed / null variance of L (median)",
          title="Excess over the null against expression")
    a.legend(frameon=False)
    a = ax[0, 2]
    for k in LISTS:
        e = np.sort(entry[k][np.isfinite(entry[k])])
        a.plot(np.arange(1, len(e) + 1), e, color=col[k], label=LISTS[k])
    for n in GROUP_SIZES:
        a.axvline(n, color="k", lw=0.6, ls=":")
    a.plot([0, G], [0, G], color="k", lw=0.5, ls="--")
    a.set(xlabel="list size n", ylabel="K: within-sample top K needed (in 3 of 5 samples)", title="Agreement of the samples (dashed: perfect agreement)")
    a.legend(frameon=False)
    a = ax[1, 0]
    x, y = summary["median_cytoplasmic_fraction"], summary["median_var_r"]
    a.scatter(x, y, s=4, color="#bbbbbb")
    top = summary["rank_v_abs"] <= SHOW
    a.scatter(x[top], y[top], s=5, color=col["v_abs"], label=f"V-abs first {SHOW}")
    a.set(xlabel="cytoplasmic fraction of the gene (median over samples)", ylabel="variance of L on detected cells (median)",
          title="Absolute variance against the balance of the gene")
    a.legend(frameon=False)
    a = ax[1, 1]
    lim = np.ceil(np.abs(summary["median_mean_r_centred"]).max() * 10) / 10   # the score reaches +- log2 cap
    bins = np.linspace(-lim, lim, 61)
    a.hist(summary["median_mean_r_centred"], bins=bins, color="#bbbbbb", label="all filtered genes")
    for k in LISTS:
        a.hist(summary["median_mean_r_centred"][summary[f"rank_{k}"] <= SHOW], bins=bins, histtype="step", lw=1.5, color=col[k], label=f"{LISTS[k]} first {SHOW}")
    a.set(xlabel="centred mean score of the gene (median over samples); > 0 more cytoplasmic", ylabel="genes", title="Direction of the listed genes")
    a.legend(frameon=False)
    a = ax[1, 2]
    names = list(sets(SHOW).keys())
    o = overlap[overlap["size"] == SHOW].set_index("list").loc[names, names].values
    im = a.imshow(o, cmap="Blues")
    a.set_xticks(range(len(names))); a.set_xticklabels(names, rotation=20); a.set_yticks(range(len(names))); a.set_yticklabels(names)
    for i in range(len(names)):
        for j in range(len(names)):
            a.text(j, i, str(o[i, j]), ha="center", va="center", color="w" if o[i, j] > o.max() / 2 else "k")
    a.set(title=f"Genes shared by the lists (size {SHOW})")
    fig.tight_layout()
    fig.savefig(out + "selection_overview.png", dpi=nr.FIG_DPI)
    plt.close(fig)

    # raw ratio only: second figure
    fig, ax = plt.subplots(2, 3, figsize=(18, 10))
    a = ax[0, 0]
    share = lambda item: dist_wide.loc[("share of non-empty pairs", item)].values.astype(float)
    bottom = np.zeros(len(shorts))
    for item, colour in (("nucleus only (q = 0)", "#2166ac"), ("both compartments", "#bbbbbb"), ("cytoplasm only (q = cap)", "#b2182b")):
        a.bar(shorts, share(item), bottom=bottom, color=colour, label=item)
        bottom += share(item)
    a.set(ylabel="share of the non-empty pairs", title="Non-empty pairs by type: one-sided pairs take a rule value")
    a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.07), ncol=3, frameon=False, fontsize=9)
    a = ax[0, 1]
    mid = (L_BINS[:-1] + L_BINS[1:]) / 2
    for sname, h in zip(shorts, dist_hist):
        a.step(mid, h, where="mid", label=sname)
    a.set(xlabel="L = log2(c / n) on the pairs with transcripts in both compartments", ylabel="share of these pairs",
          title=f"Distribution of L where a ratio is computed (limits: +- {np.log2(nr.CAP):.2f})")
    a.legend(frameon=False)
    a = ax[0, 2]
    for k in LISTS:
        d = overlap_pseudo[(overlap_pseudo["list_raw"] == LISTS[k]) & (overlap_pseudo["list_pseudo"] == LISTS[k])]
        a.plot(d["size"], d["shared"] / d["size"], marker="o", color=col[k], label=f"{LISTS[k]} (rank rho {d['rho_rank'].iloc[0]:.2f})")
    a.set(xlabel="list size", ylabel="share of the list shared with the pseudo-count list of the same rule", ylim=(0, 1),
          title="Agreement with the pseudo-count lists")
    a.legend(frameon=False)
    a = ax[1, 0]
    for k in LISTS:
        d = cap_check[cap_check["list"] == LISTS[k]]
        a.plot(d["size"], d["shared"] / d["size"], marker="o", color=col[k], label=f"{LISTS[k]} (rank rho {d['rho_rank'].iloc[0]:.2f})")
    a.set(xlabel="list size", ylabel=f"share of the list shared with cap {nr.CAP_CHECK:g}", ylim=(0, 1), title=f"Sensitivity to the cap ({nr.CAP:g} against {nr.CAP_CHECK:g})")
    a.legend(frameon=False)
    box_labels = [f"{r['list']}\n{'L' if r['score'] == 'raw' else 'r'}" for r in listed]
    box_colours = [col[k] for _ in ("raw", "pseudo") for k in LISTS]
    for a, key, label, title in ((ax[1, 1], "median_detection_rate", "detection rate of the gene (median over samples)", f"Expression of the listed genes (first {SHOW}; L: this analysis, r: pseudo-count)"),
                                 (ax[1, 2], "median_cytoplasmic_fraction", "cytoplasmic fraction of the gene (median over samples)", f"Balance of the listed genes (first {SHOW})")):
        bp = a.boxplot([r[key] for r in listed], patch_artist=True, showfliers=False, medianprops={"color": "k"})
        for patch, colour, r in zip(bp["boxes"], box_colours, listed):
            patch.set(facecolor=colour, alpha=1.0 if r["score"] == "raw" else 0.35)
        a.set_xticks(range(1, len(listed) + 1)); a.set_xticklabels(box_labels)
        a.axvline(len(LISTS) + 0.5, color="k", lw=0.6, ls=":")
        a.set(ylabel=label, title=title)
    ax[1, 1].set_yscale("log")
    ax[1, 1].axhline(summary["median_detection_rate"].median(), color="k", lw=0.6, ls="--")
    ax[1, 2].axhline(summary["median_cytoplasmic_fraction"].median(), color="k", lw=0.6, ls="--")
    fig.tight_layout()
    fig.savefig(out + "score_overview.png", dpi=nr.FIG_DPI)
    plt.close(fig)

    # summary
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 200)
    fmt = lambda d, **k: d.to_string(float_format=lambda x: f"{x:.3f}", **k)
    per_sample = pd.DataFrame({
        "sample": shorts, "genes_enough_cells": enough.sum(axis=0), "genes_z_pass": passing.sum(axis=0),
        "median_excess_enough": [np.median(excess[enough[:, j], j]) for j in range(5)],
        "p90_excess_enough": [np.quantile(excess[enough[:, j], j], 0.9) for j in range(5)],
        "median_excess_t2": [np.nanmedian(mat("excess_t2")[:, j]) for j in range(5)],
        "rho_excess_detection": [spearmanr(excess[enough[:, j], j], mat("detection_rate")[enough[:, j], j])[0] for j in range(5)],
        "rho_excess_t2_detection": [spearmanr(mat("excess_t2")[:, j], mat("detection_rate")[:, j], nan_policy="omit")[0] for j in range(5)],
        "rho_var_detection": [spearmanr(var[:, j], mat("detection_rate")[:, j])[0] for j in range(5)],
        "median_mean_r": [np.median(mat("mean_r")[:, j]) for j in range(5)]})
    size_rows = []
    for n in SIZES:
        for k in LISTS:
            sel = summary[f"rank_{k}"] <= n
            size_rows.append({"size": n, "list": LISTS[k], "genes": int(sel.sum()), "K_needed": float(np.sort(entry[k])[min(n, G) - 1]),
                              "cytoplasmic": int((summary["direction"][sel] == "cytoplasmic").sum()), "nuclear": int((summary["direction"][sel] == "nuclear").sum()),
                              "median_detection_rate": summary["median_detection_rate"][sel].median(),
                              "median_excess": summary["median_excess"][sel].median(), "median_excess_t2": summary["median_excess_t2"][sel].median(),
                              "measurable_share": (summary["n_samples_enough_cells"][sel] >= nr.MIN_SAMPLES).mean()})
    size_table = pd.DataFrame(size_rows)
    rho_rank = {LISTS[k]: spearmanr(np.where(np.isfinite(entry[k]), entry[k], G + 1), summary["median_detection_rate"])[0] for k in LISTS}
    v = summary.sort_values("rank_v_null")
    curve = pd.DataFrame({"rank": [50, 100, 250, 500, 750, 1000, 1500, 2000]})
    curve["genes_available"] = int(np.isfinite(entry["v_null"]).sum())
    curve["median_excess_at_rank"] = [v["median_excess"].iloc[r - 1] if r <= np.isfinite(entry["v_null"]).sum() else np.nan for r in curve["rank"]]
    curve["median_z_at_rank"] = [v["median_z"].iloc[r - 1] if r <= np.isfinite(entry["v_null"]).sum() else np.nan for r in curve["rank"]]
    lines = [f"NCD raw-ratio analysis, step 2 (2R): selection statistics and candidate lists{' (QUICK RUN)' if args.quick else ''}",
             f"Score: L = log2 q, q = c / n with the rules empty pair 1, nucleus only 0 (1 / cap on the log scale), cytoplasm only cap, cap {nr.CAP:g}. "
             "Columns named *_r hold the statistics of L.", "",
             f"Genes: {G} (filter of step 1). Null: {nr.N_NULL} draws per sample. Evidence threshold z >= {nr.Z_MIN:g}; "
             f"cells with two or more transcripts required: {nr.MIN_CELLS_GE2}.",
             f"Fewest detected cells of a gene in its third-best sample: {int(np.sort(mat('cells_detected'), axis=1)[:, -nr.MIN_SAMPLES].min())}", "",
             "Per sample (rho = Spearman over genes with the detection rate)", fmt(per_sample, index=False), "",
             f"V-null: genes above the null in >= {nr.MIN_SAMPLES} of 5 samples: {(passing.sum(axis=1) >= nr.MIN_SAMPLES).sum()} "
             f"(in 5: {(passing.sum(axis=1) == 5).sum()}, in 4: {(passing.sum(axis=1) == 4).sum()}, in 3: {(passing.sum(axis=1) == 3).sum()})",
             "V-null along its ranking", fmt(curve, index=False), "",
             "Lists by size (K_needed = within-sample top K that gives the size; direction by the centred mean score)", fmt(size_table, index=False), "",
             "Spearman of the gene's entry K with its detection rate (negative = the list favours highly expressed genes): "
             + ", ".join(f"{k} {r:.2f}" for k, r in rho_rank.items()), "",
             "Genes shared by the lists", fmt(overlap, index=False), ""]
    show = ["gene", "direction", "median_detection_rate", "median_cytoplasmic_fraction", "median_mean_r_centred", "median_var_r", "median_excess", "median_z", "median_excess_t2"]
    for k in LISTS:
        lines += [f"{LISTS[k]}: first 30 genes", fmt(summary.sort_values(f"rank_{k}")[show].head(30), index=False), ""]
    lines += [f"Known gene groups: genes in the lists (sizes {GROUP_SIZES[0]} and {GROUP_SIZES[1]})", fmt(group_table, index=False), ""]
    # raw ratio only
    cross = overlap_pseudo[overlap_pseudo["size"] == SHOW].pivot(index="list_raw", columns="list_pseudo", values="shared").loc[list(LISTS.values()), list(LISTS.values())]
    lines += ["RAW RATIO ONLY", "",
              "Distribution of the score on the non-empty pairs of the filtered genes (score_distribution.csv)", fmt(dist_wide), "",
              f"Cap check: lists with cap {nr.CAP_CHECK:g} against the main lists (cap {nr.CAP:g}); rho_rank over the genes ranked in both", fmt(cap_check, index=False), "",
              f"Genes shared with the pseudo-count lists at size {SHOW} (rows: this analysis; columns: pseudo-count)", fmt(cross), "",
              "Same rule under the two scores, by size", fmt(overlap_pseudo[overlap_pseudo["list_raw"] == overlap_pseudo["list_pseudo"]], index=False), "",
              f"The first {SHOW} genes of each list under the two scores (detection rate and cytoplasmic fraction: median and quartiles over the listed genes; "
              f"all filtered genes: detection rate {summary['median_detection_rate'].median():.3f}, cytoplasmic fraction {summary['median_cytoplasmic_fraction'].median():.3f})",
              fmt(listed_table, index=False), ""]
    with open(out + "summary.txt", "w") as f:
        f.write("\n".join(lines))
    print("\n".join(lines))
    print(f"done in {time.time() - t0:.0f} s -> {out}")


if __name__ == "__main__":
    main()
