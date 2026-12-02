"""NCD raw-ratio analysis, step 5 (5R): resolution, annotation and figures of the clusters of step 4R, for the target
list (V-null 500) under BOTH per-sample corrections (zscore, depth), and the two annotations side by side
(plans/ncd_raw_ratio_exploration.md, section 6.5; results in 11.4). Mirror of ../pseudo_ratio/5_annotation.py: the
same steps, rules, thresholds and files, on the score of the raw-ratio analysis (L, the log2 of the raw ratio;
nr.use_score). Differences from that script: the reviewed CONFIG belongs to this analysis, and
no correction is chosen or recommended: zscore and depth are parallel approaches (user, 2026-11-22). The labels of
the pseudo-count analysis are not read and not compared (user, 2026-11-22).

The two corrections go through exactly the same steps and produce the same files. The annotation is independent of
the cytoplasmic substates; the cross-table with them is a side result.

Local (about 3 min): reads the task folders of 4_embedding.py (4_embedding/primary/<correction>/<run>/) and
recomputes the corrected scores per cell from the local counts. No re-clustering: the clusters at the five stored
resolutions are used.

Workflow, as in the cytoplasmic analysis (1_cytoplasmic/4_pooled_sample_corrected.ipynb):
  initial run   CONFIG[correction] = {"res": None, "manual_labels": {}}: resolution suggested by the sweep, automatic
                labels
  audit         Claude reads the tables and figures of the initial run and writes the resolution and the labels per
                cluster into CONFIG, with a dated comment per decision
  refined run   the same script with the reviewed CONFIG

Steps per correction (helpers in ../shared/annotation_utils.py; the cluster measures are those of review_utils.py):
  1 resolution sweep   per resolution: clusters by type (class-marked substate, follows expression level, unmarked;
                       annotation_utils.cluster_table), distinct gene classes, clusters repeated in both transcript
                       halves (Jaccard >= J_REPEAT), clusters the null also shows (>= J_NULL), solid clusters
                       (class-marked, repeated, not in the null, MIN_SAMPLES_SOLID samples), ARI of the halves,
                       Cramer's V with sample, spatial ratio. Suggested: the smallest resolution with the most
                       distinct classes among solid clusters.
  2 cluster table      at the resolution used: size, samples, covariates, markers, classes, type, quality
  3 annotation         automatic, one rule for every cluster: the best gene class of its specific markers (30 per
                       direction, at least 4 hits, BH q < 0.01) with the direction of the markers that carry it;
                       without a class "Unmarked". The uniform shift share U of the step 4R review is reported and
                       decides nothing. Flag: expression_rho, the Spearman correlation over the genes of the
                       specific shift with the detection rate in all cells; from |rho| >= EXPR_RHO the cluster
                       "follows expression level" (its enriched genes are the frequently or the rarely detected
                       ones, which is what the cell-wide lean produces: an empty pair has L = 0, so the mean of L of
                       a frequently detected gene moves most with the lean), noted in the label with the direction
                       of the lean. Confidence: high = solid; review = also in the null, or fewer than 2 samples, or
                       Jaccard with a half below REVIEW_J; medium = other class-marked; expression-level; low = no
                       class. manual_labels override (confidence "reviewed"). Clusters with the same label merge.
  4 labels             the measures of step 2 for the merged labels (Jaccard: best over all resolutions of the
                       halves and of the null), specific markers in both directions with the expression or
                       localisation reading, share of graph neighbours with the same label over chance, silhouette
  5 class scores       per cell the mean corrected score over the genes of a class, z-scored; label x class means
  6 characteristics    depth, nuclear share, areas, detected genes, distance to the tumor boundary (nearest non-tumor
                       cell), to immune cells and to fibroblasts, per label
  7 cytoplasmic        cross-table, ARI and AMI with the cytoplasmic substates of the same cells (reported only)

Output, output/1_exploration/ncd/raw_ratio/5_annotation/:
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
import ncd_ratio_utils as nr

nr.use_score("raw_ratio")   # before annotation_utils and review_utils are imported: they take the lists of the active score
import annotation_utils as au
import review_utils as ru

LIST = au.LIST

# Reviewed configuration. res: None = the resolution suggested by the sweep. manual_labels: cluster id (string) ->
# label; a cluster that is not listed keeps its automatic label.
#
# Audit of the initial run (Claude, 2026-11-23; logs/5_annotation_initial.log: CONFIG empty, resolution 0.5 for both,
# automatic labels; tables clustering/clusters_by_resolution.csv, markers, covariates and samples per cluster at
# every resolution).
#
# Resolution 1.2 for both corrections. No cluster is solid at any resolution under either correction (the halves
# carry half the transcripts; the best cluster, EMT, has a Jaccard of at most 0.29 with them, below J_REPEAT), so the
# sweep rule returns the smallest resolution, 0.5, where only EMT is a cluster of its own. Read by content instead,
# with the rule of the cytoplasmic analysis (the smallest resolution that separates the programs): at 0.8 interferon
# is merged with the CC-dominated EMP1/MXD1 cluster under zscore, and under depth the TNFa and the proliferation
# genes have no cluster; at 1.0 zscore has no cluster of the E2F / G2M genes (depth has one, 9,918 cells) and the
# mitotic genes have no class under either; at 1.2 every program is a cluster under both corrections (E2F / G2M
# 12,107 and 15,836 cells); 1.5 adds no program, splits the large clusters (9 and 8 of them, against 6) and adds
# small clusters without a class. Cost of 1.2: small clusters without a class (zscore 18, 19; depth 16, 17; 0.2 to
# 0.4 % of the cells). The same resolution for both keeps the two annotations comparable.
#
# The flag "follows expression level". The cut EXPR_RHO = 0.6 is kept. The program clusters are clear of it (at most
# 0.49 over all resolutions and both corrections) and the clusters of the cell-wide lean are far above (0.88 to 0.98).
# Between them the large clusters form a continuous band (0.54 to 0.77), so no other value separates better. One
# pair of matched clusters lies on the cut (zscore 2: -0.62, depth 1: -0.58; 69 % of the cells of the first are in
# the second, same markers) and is given one label by hand.
#
# Labels. A cluster is named by the gene class of its specific markers. A cluster whose markers shifted to the
# cytoplasm carry the class is the program; a cluster in which the same genes are the markers shifted to the nucleus
# is its "nuclear" mirror (same genes, opposite compartment).
#   Programs (class and direction as tested; ids zscore | depth)
#     EMT / matrix 6 | 6 (hallmark EMT, q 7e-9 | 2e-7) and its mirror 10 | 9 (secreted genes | extracellular
#       structure organisation: COL5A1, COL4A1, SERPINE1, POSTN, MMP14).
#     Interferon 13 | 13 (interferon gamma response, q 1e-13 | 5e-12) and its mirror 16 | 14.
#     E2F / G2M, nuclear 9 | 7 (G2M checkpoint, q 1e-5: TYMS, E2F1, ORC6, EZH2, BIRC5, CDK1 to the nucleus). Its
#       cytoplasmic counterpart 14 | 12 holds the mitotic genes (CCNB1, NEK2, BIRC5, KNSTRN, KPNA2, CENPF, CDK1, ASPM
#       to the cytoplasm); it has a class only under depth (Myc targets, q 3e-3, through KPNA2, TYMS, XRCC6) and at
#       resolution 1.5 under zscore. Named by its genes: "Mitosis (CCNB1, CDK1)".
#     TNFa / immediate early, nuclear 12 | 11 (TNFa signalling via NFkB, q 5e-4 | 3e-4: EGR3, CCN1, NR4A1, SOCS3,
#       GADD45A to the nucleus). No cytoplasmic counterpart with these genes.
#     Inflammatory (ITGB2, FCGBP) 15 | 15 (ITGB2, FCGBP, STAT5A, SGK1, MMP14, CTSL, GRN, LGMN to the cytoplasm; class
#       TNFa signalling under depth, q 3e-4, none under zscore) and its mirror 17 | 18 (inflammatory response under
#       zscore, q 1e-3, none under depth). Each pair shares 64 to 74 % of its cells between the corrections.
#   Clusters without a program
#     zscore 8, depth 8   MXD1, EMP1, HSPB8, TMPRSS2, SH3BGRL2, BCL2L1, CDKN1A, TNIP1 to the cytoplasm; 74 to 75 % of
#       the cells from CC; Myc targets to the nucleus under zscore, no class under depth:
#       "Differentiation / stress (EMP1, MXD1)".
#     zscore 3, depth 4, 5   class RNA splicing shifted to the nucleus (q 1e-3 to 9e-5: LENG8, PABPC1L, NOTCH2NLA,
#       SOST, SF3B1, SRSF2), abundant cytoplasmic mRNAs (EEF1G, YWHAZ, HSPA8, APP, LAMP1) to the cytoplasm; 90 to 100 % of
#       these markers are localisation markers; not flagged (|rho| 0.39 to 0.47): "RNA splicing, nuclear".
#     zscore 2, 4, 5, depth 1   the opposite pattern: class RNA splicing shifted to the cytoplasm (zscore 4, 5 and
#       depth 1, q 8e-3 to 9e-5; zscore 2 has it at resolution 1.0), abundant cytoplasmic mRNAs or Myc targets to the
#       nucleus. Median depth 169 to 217 transcripts against 287 for all cells. With few transcripts most pairs are
#       empty (L = 0), so after centring a gene that is nuclear on average scores above its mean and a cytoplasmic
#       gene below: a depth effect, also present after the depth correction. "RNA splicing genes cytoplasmic (low depth)".
#     Clusters of the cell-wide lean (|rho| 0.77 to 0.97): the abundant RNA-metabolism genes (EEF1G, H3F3B, YWHAZ,
#       HNRNPH1, HNRNPD, SRSF1) follow the lean of the cell. Cytoplasm-leaning cells, zscore 1 and depth 0, 3 (class
#       RNA metabolism or RNA processing to the cytoplasm, q 2e-3 to 6e-3): E_CYT. Nucleus-leaning cells, zscore 0
#       and depth 2 (the same genes to the nucleus; the class reaches q < 0.01 at resolution 1.5 under zscore and 1.0
#       under depth, not at 1.2; 67 % of the cells of zscore 0 are in depth 2): E_NUC.
#     zscore 7, 11 and depth 10   64 to 82 % of the cells from LC, median depth 918 to 1,576 transcripts, strong
#       lean: sample-specific tails, not shared states: "LC-specific, ..." by the direction of the lean.
#     zscore 18, 19 and depth 16, 17   429 to 1,253 cells, no class, markers without a common function: "Unmarked".
E_CYT = "RNA metabolism genes relatively cytoplasmic (expression-level)"
E_NUC = "RNA metabolism genes relatively nuclear (expression-level)"
SPL_CYT = "RNA splicing genes cytoplasmic (low depth)"
SPL_NUC = "RNA splicing, nuclear"
PROGRAMS = {"emt": "EMT / matrix", "ifn": "Interferon", "inf": "Inflammatory (ITGB2, FCGBP)"}
NUCLEAR = {k: v + ", nuclear" for k, v in PROGRAMS.items()}
PROLIF_NUC, MITOSIS, TNF_NUC = "E2F / G2M, nuclear", "Mitosis (CCNB1, CDK1)", "TNFa / immediate early, nuclear"
DIFF = "Differentiation / stress (EMP1, MXD1)"
LC_NUC, LC_CYT = "LC-specific, nucleus-leaning (high depth)", "LC-specific, cytoplasm-leaning (high depth)"
CONFIG = {
    "zscore": {"res": 1.2, "manual_labels": {
        "0": E_NUC, "1": E_CYT, "2": SPL_CYT, "4": SPL_CYT, "5": SPL_CYT, "3": SPL_NUC,
        "6": PROGRAMS["emt"], "10": NUCLEAR["emt"], "13": PROGRAMS["ifn"], "16": NUCLEAR["ifn"],
        "9": PROLIF_NUC, "14": MITOSIS, "12": TNF_NUC, "15": PROGRAMS["inf"], "17": NUCLEAR["inf"],
        "8": DIFF, "7": LC_NUC, "11": LC_CYT, "18": au.UNMARKED, "19": au.UNMARKED}},
    "depth": {"res": 1.2, "manual_labels": {
        "0": E_CYT, "3": E_CYT, "2": E_NUC, "1": SPL_CYT, "4": SPL_NUC, "5": SPL_NUC,
        "6": PROGRAMS["emt"], "9": NUCLEAR["emt"], "13": PROGRAMS["ifn"], "14": NUCLEAR["ifn"],
        "7": PROLIF_NUC, "12": MITOSIS, "11": TNF_NUC, "15": PROGRAMS["inf"], "18": NUCLEAR["inf"],
        "8": DIFF, "10": LC_NUC, "16": au.UNMARKED, "17": au.UNMARKED}},
}
# The fixed colours of these labels are in ../shared/annotation_utils.py (LABEL_COLORS), for steps 5R and 6R.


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

    log = [f"NCD raw-ratio analysis, step 5 (5R): annotation of the clusters of {ru.LIST_NAMES[LIST]} under both corrections",
           f"Score: L, the log2 of the raw ratio (cap {nr.CAP:g}). {len(base)} cells, {len(genes)} genes, {len(ctx['classes'])} gene classes tested.",
           "Corrections: zscore and depth are parallel approaches; no choice is made here."]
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
