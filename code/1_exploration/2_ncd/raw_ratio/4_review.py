"""NCD raw-ratio analysis, step 4 (4R), review: compares the 8 embedding tasks of 4_embedding.py (one gene list, V-null
first 500; two per-sample corrections x data, null, two transcript halves) and describes the embeddings and their
clusters under both corrections (plans/ncd_raw_ratio_exploration.md, section 6; results in 11.3). Mirror of
../pseudo_ratio/4_review.py: the same three parts, measures, rules and files, on the score of the raw-ratio analysis
(L, the log2 of the raw ratio; nr.use_score). Differences from that script: one list, so the review does not choose
a list and has no comparison between lists; and no choice of the correction is made or proposed here: zscore and
depth are parallel approaches and both go on to step 5R (user, 2026-11-22).

Local and light: reads the files of output/1_exploration/ncd/raw_ratio/4_embedding/<list>/<correction>/<run>/ pulled
from HGCC with `make ncd-raw-pull` (cells.csv.gz, pca_variance.csv, checks.csv, cluster_gene_means.csv.gz and, for the
data runs, connectivities.npz). Everything is read at the reference resolution REF_RES; no resolution is chosen
here. Constants and helpers are in ../shared/review_utils.py, imported after nr.use_score so that they take the
gene lists of this analysis. "Combination" below is a (list, correction) pair: here the two corrections.

Part 1, comparison of the (list, correction) combinations               -> review/comparison/
  sample effect        share of a cell's neighbours from its own sample over the sample's share of the cells (mean
                       over the samples; 1 = perfect mixing), data and null; Cramer's V of cluster and sample
  depth and geometry   largest |Spearman| of PC1 to PC10 with log depth and with the nuclear share of the cell's
                       transcripts; share of the variance of both between the clusters (eta squared)
  more than counting   variance explained by the first N_PCS PCs and by PC1, data and null; leading PCs whose variance
                       exceeds the PC of the same rank of the null by more than 10 %; clusters of the null; adjusted
                       Rand index (ARI) of the clusters of the null with those of the data
  repeatable           ARI of the clusters of the two transcript halves (same cells, independent transcripts); mean
                       ARI of a half with the data
  agreement of tasks   ARI of the clusters of the data between the combinations
  spatial pattern      same-cluster share among the K_SPACE nearest tumor cells of the sample, over the share
                       expected from the cluster sizes (mean over the samples), data and null
  Files: comparison.csv (one row per combination), by_resolution.csv (the resolution-dependent numbers at every
  resolution), list_agreement.csv, overview.png, umap_<list>_<correction>.png (data and null by sample, cluster,
  depth, nuclear share)

Part 2, sample effect per sample                                         -> review/sample_effect/
  sample_umap_data.png, sample_umap_null.png   one row per combination: all samples in random order, then one sample
                       in colour over the others; N_PER_SAMPLE cells of every sample
  sample_clusters.png  cluster x sample: share of the sample's cells in the cluster over the cluster's share of all
                       cells (log2)
  sample_effect.csv    per combination and sample: the neighbour ratio of part 1 (data, null); from the neighbour
                       graph of the data: mean number of distinct samples among a cell's graph neighbours, share of
                       cells whose graph neighbours are all from the own sample; clusters in which the sample is
                       over-represented more than OVER_REP times and the share of the sample's cells in them

Part 3, biology of the clusters (from the cluster means of the score)   -> review/biology/
  1 specific markers   the median over the genes of a cluster's mean corrected score is its general lean; the
                       remainder per gene is the specific shift. Markers: the N_MARKERS genes with the largest
                       positive remainder ("up", shifted to the cytoplasm in this cluster) and negative ("down").
  2 expression or      per marker: log2 of the detection rate, cluster over all cells; and the mean score among the
    localisation       detecting cells (mean r / detection rate), cluster minus all cells, minus the cluster's
                       median of this difference over the genes. Localisation marker: the latter is at least LOC_MIN
                       in the marker's direction. Expression marker: detection differs by more than EXPR_FOLD. On
                       the uncorrected score pooled over the samples: a description, not a test.
  3 gene classes       hallmark sets, curated programs, GO BP and Reactome sets (data/_utils), surface and secreted
                       genes (name-based, 3_audit/gene_audit.csv).
                       Hypergeometric test against the genes of the list, both directions, classes with at least
                       MIN_CLASS genes in the list, at least MIN_HITS hits; Benjamini-Hochberg over all tests of a
                       combination, q < P_CLASS.
  4 type               uniform shift share U = (general lean)^2 / (mean over the genes of the squared mean corrected
                       score): near 1 if all genes shift together, near 0 if few genes shift.
                         lean band              U >= UNIFORM_MIN (a class is noted, it does not change the type:
                                                the abundant genes follow the lean most)
                         class-marked substate  U below and a class
                         unmarked               neither
  5 quality            best Jaccard overlap of the cluster with a cluster of half A, of half B and of the null;
                       samples that contribute at least half of their expected
                       share; same-cluster tissue neighbours over chance, per cluster. Solid substate: class-marked,
                       Jaccard >= J_REPEAT with both halves, < J_NULL with the null, >= MIN_SAMPLES_SOLID samples.
  6 control            the clusters of the null go through 1 to 4; the types are also given at every resolution.
  Files: biology.csv (one row per combination), biology_by_resolution.csv, substates.csv (one row per cluster),
  cluster_markers_specific.csv (one row per marker), biology_substates.png, biology_markers_<list>_<correction>.png
  This is a screening: markers come from cluster means of L, not from a test per cell. The annotation of the
  clusters is step 5R.

Run from this folder (AIVC-env, about 1 min):  python 4_review.py [--quick]
Output: output/1_exploration/ncd/raw_ratio/4_embedding/review/ (emptied first; summary.txt holds all tables as text).
--quick reads and writes 4_embedding_quick/ (development; needs `4_embedding.py --all --quick` first).
"""
import argparse
import os
import sys
import shutil
import time
import warnings

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.metrics import adjusted_rand_score

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "shared"))   # shared NCD helpers
import ncd_ratio_utils as nr

nr.use_score("raw_ratio")   # before review_utils is imported: it takes the gene lists of the active score
import review_utils as ru
from review_utils import APPROACHES, KEY, LIST_NAMES, REF_RES


def comparison(root, out, cells, checks):
    """Part 1."""
    rows, rows_res = [], []
    for t in APPROACHES:
        lst, corr = t
        cd, cn, ca, cb = (cells[t][r] for r in nr.RUNS)
        vd = pd.read_csv(ru.task_dir(root, lst, corr, "data") + "pca_variance.csv")["variance_ratio"].values
        vn = pd.read_csv(ru.task_dir(root, lst, corr, "null") + "pca_variance.csv")["variance_ratio"].values
        npc = nr.N_PCS
        m = min(len(vd), len(vn), npc)
        above = vd[:m] > 1.1 * vn[:m]
        depth_rho, lean_rho = ru.pc_spearman(checks[t]["data"], "log_depth"), ru.pc_spearman(checks[t]["data"], "nuclear_share")
        rows.append({
            "list": lst, "correction": corr, "genes": len(nr.load_target_genes(lst)), "cells": len(cd),
            "neighbours_from_own_sample_over_chance": float(ru.own_sample_ratio(checks[t]["data"]).mean()),
            "same_for_the_null": float(ru.own_sample_ratio(checks[t]["null"]).mean()),
            "cramers_v_cluster_sample": ru.cramers_v(cd[KEY], cd["sample"]),
            "max_abs_rho_pc_depth": float(depth_rho.abs().max()), "pc_of_max_depth": int(depth_rho.abs().idxmax()),
            "max_abs_rho_pc_nuclear_share": float(lean_rho.abs().max()), "pc_of_max_nuclear_share": int(lean_rho.abs().idxmax()),
            "eta2_depth_by_cluster": ru.eta2(cd["log_depth"], cd[KEY]), "eta2_nuclear_share_by_cluster": ru.eta2(cd["nuclear_share"], cd[KEY]),
            f"variance_first_{npc}_pcs_data": float(vd[:npc].sum()), f"variance_first_{npc}_pcs_null": float(vn[:npc].sum()),
            "variance_pc1_data": float(vd[0]), "variance_pc1_null": float(vn[0]),
            "leading_pcs_above_null": int(np.argmin(above)) if not above.all() else m,
            "clusters_data": int(cd[KEY].nunique()), "clusters_null": int(cn[KEY].nunique()),
            "ari_half_a_half_b": adjusted_rand_score(ca[KEY], cb[KEY]),
            "ari_half_with_data": float(np.mean([adjusted_rand_score(ca[KEY], cd[KEY]), adjusted_rand_score(cb[KEY], cd[KEY])])),
            "ari_null_with_data": adjusted_rand_score(cn[KEY], cd[KEY]),
            "spatial_same_cluster_over_chance_data": ru.spatial(cd, KEY)[1],
            "spatial_same_cluster_over_chance_null": ru.spatial(cn, KEY)[1]})
        for res in nr.RES_GRID:
            k = f"cluster_r{res}"
            rows_res.append({"list": lst, "correction": corr, "resolution": res, "clusters_data": int(cd[k].nunique()), "clusters_null": int(cn[k].nunique()),
                             "smallest_cluster_data": int(cd[k].value_counts().min()),
                             "ari_half_a_half_b": adjusted_rand_score(ca[k], cb[k]), "ari_null_with_data": adjusted_rand_score(cn[k], cd[k]),
                             "cramers_v_cluster_sample": ru.cramers_v(cd[k], cd["sample"]),
                             "eta2_depth_by_cluster": ru.eta2(cd["log_depth"], cd[k]), "eta2_nuclear_share_by_cluster": ru.eta2(cd["nuclear_share"], cd[k])})
        ru.umap_figure(cd, cn, f"{LIST_NAMES[lst]}, correction {corr}", out + f"umap_{lst}_{corr}.png")
    comp, by_res = pd.DataFrame(rows), pd.DataFrame(rows_res)
    names = ["/".join(t) for t in APPROACHES]
    agree = pd.DataFrame([[adjusted_rand_score(cells[a]["data"][KEY], cells[b]["data"][KEY]) for b in APPROACHES] for a in APPROACHES], index=names, columns=names)
    comp.to_csv(out + "comparison.csv", index=False)
    by_res.to_csv(out + "by_resolution.csv", index=False)
    agree.to_csv(out + "list_agreement.csv")
    ru.overview_figure(comp, agree, out + "overview.png")
    return comp, by_res, agree


def sample_effect(root, out, cells, checks):
    """Part 2."""
    ru.sample_umaps({t: cells[t]["data"] for t in APPROACHES}, "Data", out + "sample_umap_data.png")
    ru.sample_umaps({t: cells[t]["null"] for t in APPROACHES}, "Null", out + "sample_umap_null.png")
    rows, over, sizes = [], {}, {}
    for t in APPROACHES:
        c = cells[t]["data"]
        scode, snames = pd.factorize(c["sample"], sort=True)
        over[t], sizes[t] = ru.over_representation(c, KEY), c[KEY].value_counts()
        ratio = {r: ru.own_sample_ratio(checks[t][r]) for r in ("data", "null")}
        conn = ru.task_dir(root, *t, "data") + "connectivities.npz"
        distinct = own_only = np.full(len(c), np.nan)
        if os.path.exists(conn):
            G = sparse.load_npz(conn).tocsr()
            G.data[:] = 1.0
            onehot = sparse.csr_matrix((np.ones(len(c)), (np.arange(len(c)), scode)), shape=(len(c), len(snames)))
            cnt = np.asarray((G @ onehot).todense())
            distinct, own_only = (cnt > 0).sum(axis=1), cnt[np.arange(len(c)), scode] == cnt.sum(axis=1)
        for j, s in enumerate(snames):
            m = scode == j
            specific = over[t].index[over[t][s] > ru.OVER_REP]
            rows.append({"list": t[0], "correction": t[1], "sample": s, "cells": int(m.sum()),
                         "own_sample_neighbours_over_chance_data": float(ratio["data"][s]),
                         "own_sample_neighbours_over_chance_null": float(ratio["null"][s]),
                         "mean_distinct_samples_among_graph_neighbours": float(np.mean(distinct[m])),
                         "share_of_cells_with_own_sample_neighbours_only": float(np.mean(own_only[m])),
                         f"clusters_over_represented_{ru.OVER_REP:g}x": " ".join(map(str, specific)),
                         "share_of_sample_in_those_clusters": float(c[KEY][m].isin(specific).mean())})
    ru.sample_clusters_figure(over, sizes, out + "sample_clusters.png")
    table = pd.DataFrame(rows)
    table.to_csv(out + "sample_effect.csv", index=False)
    return table


def biology(root, out, cells):
    """Part 3."""
    gene_audit = pd.read_csv(nr.step_dir("3_audit") + "gene_audit.csv").set_index("gene")
    sub_rows, marker_rows, bio_rows, res_rows = [], [], [], []
    for t in APPROACHES:
        lst, corr = t
        genes = nr.load_target_genes(lst)
        classes = ru.gene_classes(lst, genes, gene_audit)
        c, n_cells = cells[t]["data"], len(cells[t]["data"])
        tab, markers, S = ru.cluster_biology(ru.gene_means(root, lst, corr, "data", REF_RES), c, KEY, genes, classes)
        at = lambda s: s.reindex(tab["cluster"]).values
        tab["jaccard_half_a"] = at(ru.best_jaccard(c[KEY], cells[t]["half_a"][KEY]))
        tab["jaccard_half_b"] = at(ru.best_jaccard(c[KEY], cells[t]["half_b"][KEY]))
        tab["jaccard_null"] = at(ru.best_jaccard(c[KEY], cells[t]["null"][KEY]))
        for other in nr.LISTS:
            if other != lst:
                tab[f"jaccard_{other}"] = at(ru.best_jaccard(c[KEY], cells[other, corr]["data"][KEY]))
        tab["samples_with_half_expected_share"] = at((ru.over_representation(c, KEY) >= 0.5).sum(axis=1))
        tab["spatial_over_chance"] = at(ru.spatial(c, KEY)[0])
        marked = tab["type"] == "class-marked substate"
        tab["solid"] = (marked & (tab[["jaccard_half_a", "jaccard_half_b"]].min(axis=1) >= ru.J_REPEAT) & (tab["jaccard_null"] < ru.J_NULL)
                        & (tab["samples_with_half_expected_share"] >= ru.MIN_SAMPLES_SOLID))
        ru.markers_figure(tab, markers, S, f"{LIST_NAMES[lst]}, {corr}: specific markers of the clusters (8 per cluster, shifted to the cytoplasm)",
                          out + f"biology_markers_{lst}_{corr}.png")
        for d in (tab, markers):
            d.insert(0, "correction", corr); d.insert(0, "list", lst)
        sub_rows.append(tab); marker_rows.append(markers)

        null_tab, _, _ = ru.cluster_biology(ru.gene_means(root, lst, corr, "null", REF_RES), cells[t]["null"], KEY, genes, classes)
        share = lambda mask: float(tab.loc[mask, "cells"].sum() / n_cells)
        all_classes = set(tab["class_up"]) | set(tab["class_down"])
        bio_rows.append({
            "list": lst, "correction": corr, "genes": len(genes), "classes_tested": len(classes), "clusters": len(tab),
            "lean_bands": int((tab["type"] == "lean band").sum()), "cells_in_lean_bands": share(tab["type"] == "lean band"),
            "class_marked_substates": int(marked.sum()), "cells_in_class_marked": share(marked), "distinct_classes_class_marked": len(ru.classes_of(tab)),
            "solid_substates": int(tab["solid"].sum()), "cells_in_solid": share(tab["solid"]),
            "unmarked": int((tab["type"] == "unmarked").sum()), "cells_unmarked": share(tab["type"] == "unmarked"),
            "surface_class_in_a_cluster": any("surface" in x for x in all_classes),
            "secreted_class_in_a_cluster": any("secreted" in x for x in all_classes),
            "median_localisation_share_up_class_marked": float(tab.loc[marked, "localisation_share_up"].median()),
            "median_expression_share_up_class_marked": float(tab.loc[marked, "expression_share_up"].median()),
            "null_clusters": len(null_tab), "null_class_marked": int((null_tab["type"] == "class-marked substate").sum()),
            "null_clusters_with_any_class": int(((null_tab["class_up"] != "") | (null_tab["class_down"] != "")).sum()),
            "classes_of_class_marked": "; ".join(ru.short(x) for x in ru.classes_of(tab)),
            "classes_of_solid": "; ".join(ru.short(x) for x in ru.classes_of(tab[tab["solid"]]))})
        gm_all = pd.read_csv(ru.task_dir(root, lst, corr, "data") + "cluster_gene_means.csv.gz")
        for res in nr.RES_GRID:
            tr, _, _ = ru.cluster_biology(gm_all[np.isclose(gm_all["resolution"], res)], c, f"cluster_r{res}", genes, classes)
            mr = tr["type"] == "class-marked substate"
            res_rows.append({"list": lst, "correction": corr, "resolution": res, "clusters": len(tr),
                             "lean_bands": int((tr["type"] == "lean band").sum()), "class_marked_substates": int(mr.sum()),
                             "cells_in_class_marked": float(tr.loc[mr, "cells"].sum() / n_cells),
                             "distinct_classes": len(ru.classes_of(tr)), "classes": "; ".join(ru.short(x) for x in ru.classes_of(tr))})
    substates, markers = pd.concat(sub_rows, ignore_index=True), pd.concat(marker_rows, ignore_index=True)
    bio, by_res = pd.DataFrame(bio_rows), pd.DataFrame(res_rows)
    substates.to_csv(out + "substates.csv", index=False)
    markers.to_csv(out + "cluster_markers_specific.csv", index=False)
    bio.to_csv(out + "biology.csv", index=False)
    by_res.to_csv(out + "biology_by_resolution.csv", index=False)
    ru.substates_figure(substates, n_cells, out + "biology_substates.png")
    return bio, by_res, substates


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help="read and write 4_embedding_quick/")
    args = ap.parse_args()
    t0 = time.time()
    root = nr.step_dir("4_embedding", args.quick)
    out = root + "review/"
    shutil.rmtree(out, ignore_errors=True)
    parts = {p: f"{out}{p}/" for p in ("comparison", "sample_effect", "biology")}
    for d in parts.values():
        os.makedirs(d)

    cells = {t: {r: ru.read_cells(root, *t, r) for r in nr.RUNS} for t in APPROACHES}
    checks = {t: {r: ru.read_checks(root, *t, r) for r in ("data", "null")} for t in APPROACHES}
    ref = cells[APPROACHES[0]]["data"]
    for t in APPROACHES:
        for r in nr.RUNS:
            assert (cells[t][r]["cell_id"].values == ref["cell_id"].values).all() and (cells[t][r]["sample"].values == ref["sample"].values).all(), (t, r)
    print(f"cell tables of {len(APPROACHES) * len(nr.RUNS)} tasks read ({time.time() - t0:.0f} s)", flush=True)

    comp, by_res, agree = comparison(root, parts["comparison"], cells, checks)
    print(f"part 1 done ({time.time() - t0:.0f} s)", flush=True)
    samples = sample_effect(root, parts["sample_effect"], cells, checks)
    print(f"part 2 done ({time.time() - t0:.0f} s)", flush=True)
    bio, bio_res, substates = biology(root, parts["biology"], cells)
    print(f"part 3 done ({time.time() - t0:.0f} s)", flush=True)

    pd.set_option("display.width", 400); pd.set_option("display.max_columns", 80); pd.set_option("display.max_colwidth", 70)
    num = lambda v: f"{v:.0f}" if float(v).is_integer() else f"{v:.3f}"
    show = ["list", "correction", "cluster", "cells", "type", "solid", "uniform_shift_share", "nuclear_share_z", "class_up", "class_down", "jaccard_half_a",
            "jaccard_half_b", "jaccard_null", "samples_with_half_expected_share", "spatial_over_chance", "localisation_share_up", "expression_share_up", "markers_up"]
    clusters = substates[show].assign(class_up=substates["class_up"].map(ru.short), class_down=substates["class_down"].map(ru.short),
                                      markers_up=substates["markers_up"].str.split().str[:8].str.join(" "))
    lines = [f"NCD raw-ratio analysis, step 4 (4R), review of the embeddings{' (QUICK RUN)' if args.quick else ''}", "",
             f"Score: L, the log2 of the raw ratio (cap {nr.CAP:g}). List: " + ", ".join(f"{l} ({LIST_NAMES[l]})" for l in nr.LISTS) + ".",
             "Corrections: zscore and depth are parallel approaches; no choice is made here and both go on to step 5R.",
             "Procedure and results: plans/ncd_raw_ratio_exploration.md, sections 6 and 11.3.", "",
             f"Everything at resolution {REF_RES} unless a table says otherwise; {ru.K_SPACE} tissue neighbours.", "",
             "=" * 100, "PART 1: comparison (comparison/)", "",
             comp.set_index(["list", "correction"]).T.to_string(float_format=num), "",
             "By resolution", by_res.to_string(index=False, float_format=num), "",
             "Agreement of the clusters of the data between tasks (ARI)", agree.to_string(float_format=lambda v: f"{v:.2f}"), "",
             "=" * 100, "PART 2: sample effect per sample (sample_effect/)", "", samples.to_string(index=False, float_format=num), "",
             "=" * 100, "PART 3: biology of the clusters (biology/)",
             f"markers: {ru.N_MARKERS} per direction; class: q < {ru.P_CLASS}, at least {ru.MIN_HITS} hits; lean band: uniform shift share >= {ru.UNIFORM_MIN}; "
             f"solid: Jaccard with both halves >= {ru.J_REPEAT}, with the null < {ru.J_NULL}, at least {ru.MIN_SAMPLES_SOLID} samples", "",
             bio.set_index(["list", "correction"]).T.to_string(), "",
             "By resolution", bio_res.to_string(index=False, float_format=num), "",
             "Clusters", clusters.to_string(index=False, float_format=lambda v: f"{v:.2f}"), ""]
    with open(out + "summary.txt", "w") as f:
        f.write("\n".join(lines))
    print("\n".join(lines))
    print(f"done in {time.time() - t0:.0f} s -> {out}")


if __name__ == "__main__":
    main()
