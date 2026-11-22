"""NCD ratio analysis, step 5: resolution, annotation and figures of the clusters of step 4, for the target list
(V-abs 500) under BOTH per-sample corrections (zscore, depth), and the final comparison of the two corrections
(plans/ncd_pseudo_ratio_exploration.md, section 5.6; results in 10.11).

The correction is not chosen here. The two corrections go through exactly the same steps and produce the same
files, so that the user can decide on the comparison (which gives the more distinct and more meaningful substates).
The annotation is independent of the cytoplasmic substates; the cross-table with them is a side result.

Local (2.5 min): reads the task folders of 4_embedding.py (4_embedding/primary/<correction>/<run>/) and
recomputes the corrected scores per cell from the local counts. No re-clustering: the clusters at the five stored
resolutions are used.

Workflow, as in the cytoplasmic analysis (1_cytoplasmic/4_pooled_sample_corrected.ipynb):
  initial run   CONFIG[correction] = {"res": None, "manual_labels": {}}: resolution suggested by the sweep, automatic
                labels
  audit         Claude reads the tables and figures of the initial run and writes the resolution and the labels per
                cluster into CONFIG, with a dated comment per decision
  refined run   the same script with the reviewed CONFIG

Steps per correction (helpers in annotation_utils.py; the cluster measures are those of review_utils.py):
  1 resolution sweep   per resolution: clusters by type (class-marked substate, follows expression level, unmarked;
                       annotation_utils.cluster_table), distinct gene classes, clusters repeated in both transcript
                       halves (Jaccard >= J_REPEAT), clusters the null also shows (>= J_NULL), solid clusters
                       (class-marked, repeated, not in the null, MIN_SAMPLES_SOLID samples), ARI of the halves,
                       Cramer's V with sample, spatial ratio. Suggested: the smallest resolution with the most
                       distinct classes among solid clusters.
  2 cluster table      at the resolution used: size, samples, covariates, markers, classes, type, quality
  3 annotation         automatic, one rule for every cluster: the best gene class of its specific markers (30 per
                       direction, at least 4 hits, BH q < 0.01) with the direction of the markers that carry it;
                       without a class "Unmarked". The uniform shift share U of the step 4 review is reported and
                       decides nothing (user, 2026-11-20). Flag: expression_rho, the Spearman correlation over the
                       genes of the specific shift with the detection rate in all cells; from |rho| >= EXPR_RHO the
                       cluster "follows expression level" (its enriched genes are the frequently or the rarely
                       detected ones, which is what the cell-wide lean produces), noted in the label with the
                       direction of the lean. Confidence: high = solid; review = also in the null, or fewer than 2
                       samples, or Jaccard with a half below REVIEW_J; medium = other class-marked;
                       expression-level; low = no class. manual_labels override (confidence "reviewed"). Clusters
                       with the same label merge.
  4 labels             the measures of step 2 for the merged labels (Jaccard: best over all resolutions of the
                       halves and of the null), specific markers in both directions with the expression or
                       localisation reading, share of graph neighbours with the same label over chance, silhouette
  5 class scores       per cell the mean corrected score over the genes of a class, z-scored; label x class means
  6 characteristics    depth, nuclear share, areas, detected genes, distance to the tumor boundary (nearest non-tumor
                       cell), to immune cells and to fibroblasts, per label
  7 cytoplasmic        cross-table, ARI and AMI with the cytoplasmic substates of the same cells (reported only)

Output, output/1_exploration/ncd/pseudo_ratio/5_annotation/:
  <correction>/clustering/       resolution_sweep.csv/.png, clusters_by_resolution.csv, umap_clusters.png,
                                 umap_labels.png, umap_sample.png, umap_covariates.png, label_composition.png,
                                 label_sample_composition.png, cluster_sample_composition.png
  <correction>/annotation/       cluster_annotation.csv, label_table.csv, class_scores_by_label.csv,
                                 heatmap_class_scores.png, umap_class_scores.png, expression_follow.png,
                                 cell_substates.csv.gz
  <correction>/markers/          label_markers.csv, cluster_markers.csv, markers_<label>.csv, dotplot_markers.png
  <correction>/spatial/          tissue_labels.png, tissue_<label>.png
  <correction>/characteristics/  label_characteristics.csv, boxplot_characteristics.png
  <correction>/cytoplasmic/      crosstab_cytoplasmic.csv, heatmap_cytoplasmic.png
  comparison/                    comparison.csv, labels_both.csv, label_correspondence.csv, comparison.png
  summary.txt

Usage (from this folder):  python3 5_annotation.py
--correction zscore|depth runs one correction only; comparison/ and summary.txt are written when both run.
"""
import argparse
import os
import sys
import shutil
import time

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.metrics import adjusted_rand_score

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "shared"))   # shared NCD helpers
import annotation_utils as au
import ncd_ratio_utils as nr
import review_utils as ru

LIST = au.LIST

# Reviewed configuration. res: None = the resolution suggested by the sweep. manual_labels: cluster id (string) ->
# label; a cluster that is not listed keeps its automatic label.
#
# Audit of the initial run (Claude, 2026-11-20; initial run: resolution 0.8 for both, automatic labels; tables
# clustering/clusters_by_resolution.csv, markers and covariates per cluster at every resolution).
#
# Resolution 1.2 for both corrections. The sweep rule suggests 0.8 because only the EMT cluster is "solid" at any
# resolution (the halves carry half the transcripts and split the small clusters differently), so the rule does not
# separate the resolutions. Read by content instead, with the rule of the cytoplasmic analysis (the smallest
# resolution that separates the programs): at 0.8 interferon is merged with the CC-dominated EMP1/HOPX cluster
# (zscore) or G2/M has no cytoplasm-shifted cluster (depth); at 1.0 every program is separate, but G2/M has 2,308
# cells under zscore; at 1.2 the same programs are complete under both corrections (G2/M 5 to 9 thousand cells,
# interferon 6 to 8 thousand) and depth gains the ER / membrane cluster; 1.5 adds no program under zscore (the
# large clusters split, and an LC cluster appears) and under depth one more nucleus-shifted mirror, at the price of
# three unmarked clusters with 32 % of the cells. The same resolution for both keeps the two annotations comparable.
#
# Labels. The class-marked clusters keep their program, named once per program and direction: a cluster whose
# markers shifted to the cytoplasm carry the class is the program; a cluster in which the same genes are the
# markers shifted to the nucleus is its "nuclear" mirror (same genes, opposite compartment). Decisions on the
# clusters without a class:
#   EMP1/HOPX cluster (zscore 7, depth 7)   EMP1, HOPX, MXD1, DUSP5, CDKN1A, TMPRSS2, BCL2L1, ANXA2 to the
#       cytoplasm; 74 to 75 % of its cells from CC; hypoxia class at resolution 1.5 under depth (CDKN1A, ANXA2,
#       NDRG1, SLC2A1). Differentiation and stress-response genes: "Differentiation / stress (EMP1, HOPX)".
#   zscore 4 and 6   nuclear-retained genes (NOTCH2NLA, HNRNPH1, DDX39B, VEGFA) "to the cytoplasm" and abundant
#       cytoplasmic genes (EEF1G, YWHAZ, APP, HSPA8) "to the nucleus", 70 to 87 % of the markers differ in
#       detection, median depth 167 and 220 transcripts against 287 for all cells: with few transcripts every
#       score moves towards 0. A depth effect, not a state: "Low depth".
#   zscore 1   the opposite pattern (EEF1G, LDHA, YWHAZ, APP, TUBB to the cytoplasm, the nuclear-retained genes to
#       the nucleus), median depth 307: "Housekeeping mRNAs cytoplasmic".
#   depth 4   CANX, LAPTM4B, LAMP1, EPCAM, APP, RPN1, PDIA4 to the cytoplasm (ER residents, lysosomal and membrane
#       proteins, all translated at the ER), nuclear-retained genes to the nucleus, all markers localisation
#       markers, none an expression marker, median depth 269, five samples: "ER / membrane mRNAs cytoplasmic".
#   depth 11   86 % of its cells from LC, median depth 1,687 transcripts, strong nuclear lean: a sample-specific
#       tail, not a shared state: "LC-specific (high depth)".
#
# Audit of the run with the enrichment rule (Claude, 2026-11-20; logs/5_annotation_enrichment_initial.log). The user
# asked for every cluster to be named by the classes of its enriched genes instead of by the uniform shift share.
# This concerns the large clusters formed by the cell-wide lean (uniform shift share 0.44 to 0.78), which the first
# version of this step named by the direction of the lean; the program labels and the labels above are unchanged.
# All of these clusters follow expression level (|rho| 0.63 to 0.98; programs and their mirrors at most 0.52):
#   zscore 3, 5 and depth 0, 2, 5 (cytoplasm-leaning cells)   secreted genes are the markers shifted to the nucleus
#       (POSTN, SFRP4, INHBA, COL5A1, CXCL10, SERPINE1; q 2e-5 to 3e-3; in depth 0 the first class is TNFa
#       signalling with the same genes and secreted genes second); the markers shifted to the cytoplasm are EEF1G,
#       H3F3B, YWHAZ, PKM, HNRNPs, with a class (Myc targets, RNA metabolism) only in zscore 5 and depth 2, 5.
#       Named by the class every one of them has: "Secreted genes relatively nuclear (expression-level)".
#   zscore 2 and depth 3 (nucleus-leaning cells)   the mirror: secreted genes shifted to the cytoplasm (q 2e-4 to
#       3e-4), RNA metabolism to the nucleus in depth 3: "Secreted genes relatively cytoplasmic (expression-level)".
#       "Relatively": against the other genes of the same cells, whose scores are shifted as a whole.
#   zscore 0 and depth 1 (weak nuclear lean, rho -0.71 and -0.75)   no class in either direction:
#       "Unmarked, nucleus-leaning (expression-level)".
#   zscore 6 stays in "Low depth" and depth 11 stays "LC-specific (high depth)" (reasons above); both are flagged too.
E_NUC = "Secreted genes relatively nuclear (expression-level)"
E_CYT = "Secreted genes relatively cytoplasmic (expression-level)"
E_NONE = "Unmarked, nucleus-leaning (expression-level)"
PROGRAMS = {"emt": "EMT / matrix", "ifn": "Interferon", "g2m": "G2/M"}
NUCLEAR = {k: v + ", nuclear" for k, v in PROGRAMS.items()}
DIFF = "Differentiation / stress (EMP1, HOPX)"
CONFIG = {
    "zscore": {"res": 1.2, "manual_labels": {
        "0": E_NONE, "2": E_CYT, "3": E_NUC, "5": E_NUC,
        "1": "Housekeeping mRNAs cytoplasmic", "4": "Low depth", "6": "Low depth", "7": DIFF,
        "8": PROGRAMS["emt"], "9": NUCLEAR["emt"], "10": PROGRAMS["ifn"], "13": NUCLEAR["ifn"],
        "11": PROGRAMS["g2m"], "12": NUCLEAR["g2m"]}},
    "depth": {"res": 1.2, "manual_labels": {
        "0": E_NUC, "1": E_NONE, "2": E_NUC, "3": E_CYT, "5": E_NUC,
        "4": "ER / membrane mRNAs cytoplasmic", "7": DIFF, "11": "LC-specific (high depth)",
        "6": PROGRAMS["emt"], "8": NUCLEAR["emt"], "10": PROGRAMS["ifn"], "13": NUCLEAR["ifn"],
        "9": PROGRAMS["g2m"], "12": NUCLEAR["g2m"]}},
}


def run_correction(corr, ctx, out, log):
    cfg, root, genes, classes = CONFIG[corr], ctx["root"], ctx["genes"], ctx["classes"]
    title = f"{ru.LIST_NAMES[LIST]}, {corr}"
    shutil.rmtree(out, ignore_errors=True)
    d = {k: f"{out}{k}/" for k in au.FOLDERS}
    for p in d.values():
        os.makedirs(p)

    cells = au.read_data_cells(root, corr)
    assert (cells["sample"].values == ctx["sample"]).all() and (cells["cell_id"].astype(str).values == ctx["cell_id"]).all(), "cell order differs from step 4"
    cells = pd.concat([cells, ctx["context"]], axis=1)
    runs = {r: ru.read_cells(root, LIST, corr, r) for r in ("half_a", "half_b", "null")}
    gm_all = pd.read_csv(ru.task_dir(root, LIST, corr, "data") + "cluster_gene_means.csv.gz")

    # 1 resolution sweep
    sweep, tabs, suggested = au.resolution_sweep(gm_all, cells, runs, genes, classes)
    res = cfg["res"] or suggested
    key = f"cluster_r{res}"
    sweep.insert(1, "suggested", sweep["resolution"] == suggested)
    sweep.insert(2, "used", sweep["resolution"] == res)
    sweep.to_csv(d["clustering"] + "resolution_sweep.csv", index=False)
    pd.concat([t.assign(resolution=r) for r, (t, _, _) in tabs.items()]).to_csv(d["clustering"] + "clusters_by_resolution.csv", index=False)
    au.sweep_figure(sweep, res, suggested, f"{title}: resolution sweep", d["clustering"] + "resolution_sweep.png")

    # corrected scores per cell, checked against the cluster means of step 4
    X = au.corrected_scores(ctx["parts"], corr)
    gm_check = au.group_means(X, ctx["R"], ctx["D"], cells[key].values, genes)
    ref = gm_all[np.isclose(gm_all["resolution"], res)].set_index(["cluster", "gene"])
    diff = {c: float(np.abs(gm_check.set_index(["cluster", "gene"])[c] - ref[c]).max()) for c in ("mean_corrected", "mean_r", "detection_rate")}
    assert max(diff.values()) < 1e-3, diff

    # 2, 3 cluster table and annotation
    tab, cl_markers, S_cl = tabs[res]
    tab = tab.copy()
    med = cells.groupby(key)[list(au.CHARACTERISTICS)].median().add_prefix("median_")
    tab = tab.merge(med, left_on="cluster", right_index=True)
    tab["auto_label"], tab["confidence"], tab["basis"] = au.auto_annotation(tab)
    manual = {int(k): v for k, v in cfg["manual_labels"].items()}
    assert set(manual) <= set(tab["cluster"]), f"manual label for a cluster that does not exist at resolution {res}"
    tab["label"] = [manual.get(k, a) for k, a in zip(tab["cluster"], tab["auto_label"])]
    tab.loc[tab["cluster"].isin(manual), "confidence"] = "reviewed"
    tab.to_csv(d["annotation"] + "cluster_annotation.csv", index=False)
    cl_markers.to_csv(d["markers"] + "cluster_markers.csv", index=False)
    det_all = au.detection_all(gm_all[np.isclose(gm_all["resolution"], res)], tab.set_index("cluster")["cells"], genes)
    au.expression_figure(S_cl, det_all, tab, f"{title}: does the enrichment of a cluster follow the expression level of the genes? (resolution {res})",
                         d["annotation"] + "expression_follow.png")
    labels = cells[key].map(tab.set_index("cluster")["label"]).values
    cells["label"] = labels

    # 4 labels
    gm_lab = au.group_means(X, ctx["R"], ctx["D"], labels, genes)
    lt, lab_markers, S, _ = au.cluster_table(gm_lab, cells, runs, "label", genes, classes, keys_other=[f"cluster_r{r}" for r in nr.RES_GRID])
    order = au.label_order(lt)
    colors = au.label_colors(order)
    lt = lt.set_index("cluster").loc[order]
    conn = sparse.load_npz(ru.task_dir(root, LIST, corr, "data") + "connectivities.npz").tocsr()
    sep, sep_all = au.graph_separation(conn, labels)
    del conn
    pcs = np.load(ru.task_dir(root, LIST, corr, "data") + "pca.npy")
    sil, sil_all = au.silhouette(pcs, labels)
    del pcs
    lt["graph_neighbours_same_label_over_chance"] = sep.reindex(order).values
    lt["silhouette"] = sil.reindex(order).values
    top = lab_markers[lab_markers.groupby(["cluster", "direction"]).cumcount() < ru.N_MARKERS]
    lt["marker_strength_up"] = top[top["direction"] == "up"].groupby("cluster")["specific_shift"].mean().reindex(order).values
    lt["marker_strength_down"] = -top[top["direction"] == "down"].groupby("cluster")["specific_shift"].mean().reindex(order).values
    lt["clusters"] = [" ".join(str(k) for k in tab.loc[tab["label"] == lab, "cluster"]) for lab in order]
    lt["confidence"] = ["; ".join(sorted(set(tab.loc[tab["label"] == lab, "confidence"]))) for lab in order]
    lt.insert(1, "share_of_cells", lt["cells"] / len(cells))
    lt = lt.reset_index().rename(columns={"cluster": "label"})
    lt.to_csv(d["annotation"] + "label_table.csv", index=False)
    lab_markers = lab_markers.rename(columns={"cluster": "label"})
    lab_markers.to_csv(d["markers"] + "label_markers.csv", index=False)
    for lab in order:
        lab_markers[lab_markers["label"] == lab].to_csv(d["markers"] + f"markers_{au.su.slug(lab)}.csv", index=False)
    det = gm_lab.pivot(index="cluster", columns="gene", values="detection_rate")
    au.marker_dotplot(order, lab_markers.rename(columns={"label": "cluster"}), S, det, f"{title}: specific markers of the labels (dot area: detection rate, relative per gene)",
                      d["markers"] + "dotplot_markers.png")

    # 5 class scores
    found = sorted({x for c in ("class_up", "class_down") for x in tab[c] if x} | {x for c in ("class_up", "class_down") for x in lt[c] if x})
    names = list(dict.fromkeys([k for k in classes if k.startswith("curated: ") or "name-based" in k] + found))
    scores = au.class_scores(X, genes, classes, names)
    del X
    by_label = scores.groupby(labels).mean().loc[order]
    by_label.to_csv(d["annotation"] + "class_scores_by_label.csv")
    au.heatmap(by_label, f"{title}: mean class score of the labels (z over the cells; score = mean corrected score of the class genes)",
               d["annotation"] + "heatmap_class_scores.png", "mean z of the class score")
    au.umap_values_figure(cells, scores[by_label.abs().max().sort_values(ascending=False).index[:12]], f"{title}: class scores (z)", d["annotation"] + "umap_class_scores.png")

    # figures of the clustering
    ids = sorted(tab["cluster"])
    au.umap_figure(cells, cells[key].values, {k: au.plt.cm.tab20(i % 20) for i, k in enumerate(ids)}, f"{title}: clusters (resolution {res})", d["clustering"] + "umap_clusters.png")
    au.umap_figure(cells, labels, colors, f"{title}: labels", d["clustering"] + "umap_labels.png", text=False)
    ru.sample_umaps({(LIST, corr): cells}, title, d["clustering"] + "umap_sample.png")
    au.umap_values_figure(cells, cells[["log_depth", "nuclear_share", "nucleus_area_share", "detected_genes"]].rename(columns=au.CHARACTERISTICS),
                          f"{title}: cell covariates", d["clustering"] + "umap_covariates.png", cmap="viridis", symmetric=False)
    au.composition_figures(cells, cells[key].values, labels, colors, title, d["clustering"])

    # 6 characteristics, tissue maps
    ch = cells.groupby("label")[list(au.CHARACTERISTICS)].median().loc[order]
    ch.loc["all cells"] = cells[list(au.CHARACTERISTICS)].median()
    ch.to_csv(d["characteristics"] + "label_characteristics.csv")
    au.characteristics_figure(cells, labels, colors, title, d["characteristics"] + "boxplot_characteristics.png")
    au.tissue_figures(cells, labels, colors, ctx["tiles"], title, d["spatial"])

    # 7 cytoplasmic substates
    cross, agree = au.cytoplasmic_comparison(cells, labels, d["cytoplasmic"] + "crosstab_cytoplasmic.csv")
    au.heatmap(cross.reindex(order), f"{title}: share of the cells of a label in each cytoplasmic substate (ARI {agree['ari']:.3f}, AMI {agree['ami']:.3f})",
               d["cytoplasmic"] + "heatmap_cytoplasmic.png", "share of the label's cells", vmax=1.0, cmap="Blues", centre=False)

    conf = cells[key].map(tab.set_index("cluster")["confidence"])
    pd.DataFrame({"sample": cells["sample"], "cell_id": cells["cell_id"], "cluster": cells[key], "label": labels, "confidence": conf.values,
                  "resolution": res}).to_csv(d["annotation"] + "cell_substates.csv.gz", index=False)

    marked, flagged = lt["type"] == au.MARKED, lt["type"] == au.EXPRESSION
    solid = marked & lt["solid"]
    checks = ru.read_checks(root, LIST, corr, "data")
    summary = {
        "correction": corr, "resolution_suggested": suggested, "resolution_used": res, "clusters": len(tab), "labels": len(lt),
        "class_marked_labels": int(marked.sum()), "cells_in_class_marked_labels": float(lt.loc[marked, "share_of_cells"].sum()),
        "solid_labels": int(solid.sum()), "cells_in_solid_labels": float(lt.loc[solid, "share_of_cells"].sum()),
        "labels_following_expression": int(flagged.sum()),
        "cells_in_labels_following_expression": float(lt.loc[flagged, "share_of_cells"].sum()),
        "cells_unmarked": float(lt.loc[lt["type"] == au.NO_CLASS, "share_of_cells"].sum()),
        "labels_also_in_null": int((lt["jaccard_null"] >= ru.J_NULL).sum()),
        "median_repeat_class_marked": float(lt.loc[marked, "repeat"].median()),
        "median_spatial_class_marked": float(lt.loc[marked, "spatial_over_chance"].median()),
        "median_silhouette_class_marked": float(lt.loc[marked, "silhouette"].median()), "silhouette_all": sil_all,
        "median_graph_separation_class_marked": float(lt.loc[marked, "graph_neighbours_same_label_over_chance"].median()),
        "graph_separation_all": sep_all,
        "median_marker_strength_up_class_marked": float(lt.loc[marked, "marker_strength_up"].median()),
        "median_localisation_share_up_class_marked": float(lt.loc[marked, "localisation_share_up"].median()),
        "cramers_v_label_sample": ru.cramers_v(labels, cells["sample"]),
        "neighbours_from_own_sample_over_chance": float(ru.own_sample_ratio(checks).mean()),
        "eta2_depth_by_label": ru.eta2(cells["log_depth"], labels), "eta2_nuclear_share_by_label": ru.eta2(cells["nuclear_share"], labels),
        "ari_with_cytoplasmic_substates": agree["ari"], "ami_with_cytoplasmic_substates": agree["ami"],
        "class_marked": "; ".join(lt.loc[marked, "label"]), "solid": "; ".join(lt.loc[solid, "label"]),
        "following_expression": "; ".join(lt.loc[flagged, "label"])}

    show = ["cluster", "cells", "type", "expression_rho", "general_lean", "uniform_shift_share", "class_up", "class_down", "repeat", "jaccard_null",
            "samples_with_half_expected_share", "top_sample", "top_sample_over_representation", "spatial_over_chance", "auto_label", "confidence", "label"]
    show_l = ["label", "clusters", "cells", "share_of_cells", "type", "expression_rho", "general_lean", "class_up", "class_down", "repeat", "jaccard_null", "samples_with_half_expected_share",
              "spatial_over_chance", "graph_neighbours_same_label_over_chance", "silhouette", "marker_strength_up", "localisation_share_up",
              "expression_share_up", "solid", "confidence"]
    log += [f"\n{'=' * 30} {title} {'=' * 30}",
            f"Resolution: suggested {suggested}, used {res} ({'set in CONFIG' if cfg['res'] else 'initial run'}); "
            f"manual labels: {len(manual)} of {len(tab)} clusters",
            f"Check against step 4, largest difference of the recomputed cluster means: {diff}",
            "\nResolution sweep", sweep.drop(columns=["classes", "classes_solid", "classes_following_expression"]).round(3).to_string(index=False),
            "\n" + "\n".join(f"  {r.resolution}: {r.classes}  |  solid: {r.classes_solid}  |  following expression level: {r.classes_following_expression}"
                             for r in sweep.itertuples()),
            f"\nClusters at resolution {res}", tab[show].round(3).to_string(index=False),
            "\nLabels", lt[show_l].round(3).to_string(index=False),
            "\nMarkers of the labels (first 12 per direction)"]
    log += [f"  {r.label}\n    cytoplasm: {r.markers_up}\n    nucleus:   {r.markers_down}" for r in lt.itertuples()]
    log += ["\nMean class score by label (z)", by_label.round(2).T.to_string(),
            "\nMedian characteristics by label", ch.round(3).to_string(),
            f"\nCytoplasmic substates: {agree}", cross.reindex(order).round(2).to_string()]
    return {"res": res, "labels": labels, "labels_table": lt, "summary": summary}


def compare(results, out, log):
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)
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
    au.comparison_figure(results, cross, ari, out + "comparison.png")
    log += [f"\n{'=' * 30} Comparison of the two corrections {'=' * 30}", comp.to_string(),
            f"\nARI of the two label sets: {ari:.3f}", f"Share of the cells of a {a} label (rows) in each {b} label", cross.round(2).to_string()]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--correction", choices=nr.CORRECTIONS + ["both"], default="both")
    args = ap.parse_args()
    t0 = time.time()
    corrs = nr.CORRECTIONS if args.correction == "both" else [args.correction]
    out = nr.step_dir(au.STEP)
    os.makedirs(out, exist_ok=True)

    genes, parts = au.load_scores()
    gene_audit = pd.read_csv(nr.step_dir("3_audit") + "gene_audit.csv").set_index("gene")
    root = nr.step_dir("4_embedding")
    base = au.read_data_cells(root, corrs[0])[["sample", "cell_id", "global_x", "global_y"]]
    tiles = au.add_canvas(base)
    ctx = {"root": root, "genes": genes, "classes": ru.gene_classes(LIST, genes, gene_audit), "parts": parts,
           "R": sparse.vstack([p["R"] for p in parts]).tocsr(), "D": sparse.vstack([p["D"] for p in parts]).tocsr(),
           "sample": np.concatenate([np.repeat(p["sample"], len(p["cell_id"])) for p in parts]),
           "cell_id": np.concatenate([p["cell_id"] for p in parts]),
           "context": pd.concat([au.spatial_context(base), base[["canvas_x", "canvas_y"]]], axis=1), "tiles": tiles}
    print(f"scores and spatial context loaded, {time.time() - t0:.0f} s", flush=True)

    log = [f"NCD ratio analysis, step 5: annotation of the clusters of {ru.LIST_NAMES[LIST]} under both corrections",
           f"{len(base)} cells, {len(genes)} genes, {len(ctx['classes'])} gene classes tested. The correction is not chosen here."]
    results = {}
    for corr in corrs:
        results[corr] = run_correction(corr, ctx, f"{out}{corr}/", log)
        print(f"{corr} done, {time.time() - t0:.0f} s", flush=True)
    if len(results) == 2:
        compare(results, out + "comparison/", log)
        open(out + "summary.txt", "w").write("\n".join(log) + "\n")
    print("\n".join(log))
    print(f"\n{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
