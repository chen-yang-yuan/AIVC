"""Helpers of step 5 of both NCD analyses (5_annotation.py in pseudo_ratio/ and raw_ratio/;
plans/ncd_pseudo_ratio_exploration.md, section 5.6, and plans/ncd_raw_ratio_exploration.md, section 6.5): the corrected
scores per cell, the resolution sweep, the automatic annotation, the tables per label, the spatial context and the
figures. The score, the gene list and the output folder are those of the active analysis (nr.use_score, called by a
raw-ratio script before this module is imported). 5_annotation.py documents the steps and holds the reviewed
configuration. The measures of the clusters (specific
markers, gene classes, Jaccard overlaps, spatial ratio) are those of the review of step 4 (review_utils.py); the
type of a cluster is defined here (cluster_table) and replaces the type of that review.
"""
import anndata
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from sklearn.metrics import adjusted_mutual_info_score, adjusted_rand_score, silhouette_samples

import ncd_ratio_utils as nr
import review_utils as ru

su = ru.su                      # subtype_utils.py of the cytoplasmic analysis (slug, spatial_refs)
LIST = nr.CHOSEN_LIST           # the chosen list of the active analysis (V-abs 500 or V-null 500); the only list of step 5
STEP = "5_annotation"
FOLDERS = ["clustering", "annotation", "markers", "spatial", "characteristics", "cytoplasmic"]
N_PLOT = 200000                 # cells drawn in a UMAP panel
N_SILHOUETTE = 30000            # cells of the silhouette (on the PCs of the neighbour graph)
N_DOT = 5                       # markers per label and direction in the dot plot
REVIEW_J = 0.1                  # confidence "review": smaller Jaccard with a half below this
EXPR_RHO = 0.6                  # a cluster "follows expression level" from this absolute Spearman correlation, over the
                                # genes, of its specific shifts with the detection rate (set 2026-11-20 after the values
                                # were seen: programs at most 0.52, the clusters of the cell-wide lean at least 0.63)
MARKED, EXPRESSION, NO_CLASS = "class-marked substate", "follows expression level", "unmarked"
TYPES = {MARKED: "#d95f02", EXPRESSION: "#7570b3", NO_CLASS: "#aaaaaa"}
LEAN_WORDS = {True: "cytoplasm-leaning cells", False: "nucleus-leaning cells"}
UNMARKED = "Unmarked"
CANVAS_LAYOUT = [["BC", "OC", "CC"], ["LC", "Prostate"]]   # tiles of the pooled tissue map, as in the cytoplasmic analysis
CANVAS_GAP = 0.03
CHARACTERISTICS = {"log_depth": "log10 depth", "nuclear_share": "nuclear share of the transcripts", "cell_area": "cell area (um2)",
                   "nucleus_area_share": "nucleus share of the cell area", "detected_genes": "detected genes of the list",
                   "dist_boundary": "distance to the nearest non-tumor cell (um)", "dist_immune": "distance to the nearest immune cell (um)",
                   "dist_fibroblast": "distance to the nearest fibroblast (um)"}
SPATIAL_REFS = {"immune": su.spatial_refs["immune"], "fibroblast": su.spatial_refs["fibroblast"]}
NOT_BOUNDARY = ["Malignant cell", "Unknown"]   # the tumor boundary is the nearest cell of any other type
CYTO_LABELS = "../../../../output/1_exploration/pooled_sample_corrected/annotation/cell_subtypes_pooled.csv"
PALETTE = ["#00a6a6", "#fb9a99", "#b2df8a", "#cab2d6", "#fdbf6f", "#8dd3c7", "#bc80bd", "#ffed6f"]   # labels without a fixed colour
# Fixed colours, so that a label has the same colour under both corrections (labels of the reviewed CONFIG of the
# two analyses).
LABEL_COLORS = {"EMT / matrix": "#d95f02", "EMT / matrix, nuclear": "#1b9e77", "Interferon": "#66a61e", "Interferon, nuclear": "#a6761d",
                "G2/M": "#e7298a", "G2/M, nuclear": "#e6ab02", "Differentiation / stress (EMP1, HOPX)": "#b2182b",
                "ER / membrane mRNAs cytoplasmic": "#1f78b4", "Housekeeping mRNAs cytoplasmic": "#6a3d9a",
                "Secreted genes relatively nuclear (expression-level)": "#f4a582",
                "Secreted genes relatively cytoplasmic (expression-level)": "#92c5de",
                "Unmarked, nucleus-leaning (expression-level)": "#c6dbef", "Low depth": "#d9d9d9",
                "LC-specific (high depth)": "#4d4d4d", UNMARKED: "#8c8c8c",
                # labels of the raw-ratio analysis (reviewed CONFIG of raw_ratio/5_annotation.py); the program labels
                # with the same name as above keep their colour
                "Inflammatory (ITGB2, FCGBP)": "#7570b3", "Inflammatory (ITGB2, FCGBP), nuclear": "#b3a2d6",
                "E2F / G2M, nuclear": "#e6ab02", "Mitosis (CCNB1, CDK1)": "#e7298a", "TNFa / immediate early, nuclear": "#00a6a6",
                "Differentiation / stress (EMP1, MXD1)": "#b2182b", "RNA splicing genes cytoplasmic (low depth)": "#d9d9d9",
                "RNA splicing, nuclear": "#6a3d9a",
                "RNA metabolism genes relatively cytoplasmic (expression-level)": "#f4a582",
                "RNA metabolism genes relatively nuclear (expression-level)": "#92c5de",
                "LC-specific, nucleus-leaning (high depth)": "#4d4d4d", "LC-specific, cytoplasm-leaning (high depth)": "#8c6d31"}


# ---------------------------------------------------------------------------------------------------- scores
def load_scores():
    """Per sample: the sparse score r and the detected pairs of the genes of the list, the cell ids and log depth
    (as sample_part of 4_embedding.py, data run). Returns (genes, list of dicts)."""
    genes = nr.load_target_genes(LIST)
    parts = []
    for sample in nr.SAMPLES:
        Xc, Xn, cells, all_genes = nr.load_counts(sample)
        depth = np.asarray(Xc.sum(axis=1)).ravel() + np.asarray(Xn.sum(axis=1)).ravel()
        pos = pd.Series(np.arange(len(all_genes)), index=all_genes).reindex(genes).values.astype(int)
        rows, cols, c, n = nr.pairs(Xc[:, pos].tocsr(), Xn[:, pos].tocsr())
        shape = (len(cells), len(genes))
        parts.append({"sample": nr.short(sample), "cell_id": cells, "log_depth": np.log10(depth + 1.0),
                      "R": sparse.csr_matrix((nr.ratio_score(c, n).astype(np.float32), (rows, cols)), shape=shape),
                      "D": sparse.csr_matrix((np.ones(len(rows), np.float32), (rows, cols)), shape=shape)})
    return genes, parts


def corrected_scores(parts, correction):
    """Corrected score matrix of all cells (dense float32), in the cell order of step 4."""
    return np.vstack([nr.correct_within_sample(p["R"].toarray(), p["log_depth"], correction)[0] for p in parts])


def group_means(X, R, D, labels, genes):
    """Per group of cells and gene: mean corrected score, mean r, detection rate (long table, columns as
    cluster_gene_means.csv.gz of step 4, so that review_utils.cluster_biology reads it)."""
    codes, names = pd.factorize(np.asarray(labels), sort=True)
    M = sparse.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(names), len(codes)))
    n = np.bincount(codes)[:, None].astype(float)
    cols = {"mean_corrected": _dense_dot(M.tocsc(), X) / n,
            "mean_r": (M @ R).toarray() / n, "detection_rate": (M @ D).toarray() / n}
    return pd.DataFrame({"cluster": np.repeat(names, len(genes)), "gene": np.tile(genes, len(names)),
                         **{k: v.ravel() for k, v in cols.items()}})


def _dense_dot(M, X, block=100000):
    """M @ X in float64 without a float64 copy of X."""
    out = np.zeros((M.shape[0], X.shape[1]))
    for a in range(0, X.shape[0], block):
        out += M[:, a:a + block] @ X[a:a + block].astype(np.float64)
    return out


# ---------------------------------------------------------------------------------------------------- cells
def read_data_cells(root, correction):
    """All columns of the cell table of the data run."""
    return pd.read_csv(ru.task_dir(root, LIST, correction, "data") + "cells.csv.gz")


def spatial_context(cells):
    """Per cell: distance (um) to the nearest non-tumor cell (tumor boundary), immune cell and fibroblast of the
    same sample. Coordinates and cell types of all cells from intermediate_data/adata.h5ad."""
    out = pd.DataFrame(np.nan, index=cells.index, columns=["dist_boundary"] + [f"dist_{k}" for k in SPATIAL_REFS])
    for sample in nr.SAMPLES:
        obs = anndata.read_h5ad(f"../../../../data/{sample}/intermediate_data/adata.h5ad", backed="r").obs
        ct, xy_all = obs["cell_type_merged"].astype(str).values, obs[["global_x", "global_y"]].values
        idx = np.where(cells["sample"].values == nr.short(sample))[0]
        xy = cells[["global_x", "global_y"]].values[idx]
        masks = {"dist_boundary": ~np.isin(ct, NOT_BOUNDARY), **{f"dist_{k}": np.isin(ct, v) for k, v in SPATIAL_REFS.items()}}
        for name, m in masks.items():
            if m.sum():
                out.iloc[idx, out.columns.get_loc(name)] = cKDTree(xy_all[m]).query(xy)[0]
    return out


def add_canvas(cells):
    """Adds canvas_x, canvas_y: the five samples as tiles of one map (CANVAS_LAYOUT). Returns the tile label positions."""
    ext = cells.groupby("sample")[["global_x", "global_y"]].agg(["min", "max"])
    w = ext[("global_x", "max")] - ext[("global_x", "min")]
    h = ext[("global_y", "max")] - ext[("global_y", "min")]
    width = max(w[row].sum() for row in CANVAS_LAYOUT)
    gap = CANVAS_GAP * width
    cells["canvas_x"], cells["canvas_y"] = 0.0, 0.0
    tiles, y0 = {}, 0.0
    for row in CANVAS_LAYOUT[::-1]:                      # bottom row first
        x0 = 0.0
        for s in row:
            m = (cells["sample"] == s).values
            cells.loc[m, "canvas_x"] = cells.loc[m, "global_x"] - ext.loc[s, ("global_x", "min")] + x0
            cells.loc[m, "canvas_y"] = cells.loc[m, "global_y"] - ext.loc[s, ("global_y", "min")] + y0
            tiles[s] = (x0, y0 + h[s])
            x0 += w[s] + gap
        y0 += h[row].max() + gap
    return tiles


# ---------------------------------------------------------------------------------------------------- sweep, annotation
def cluster_table(gm, cells, runs, key, genes, classes, keys_other=None):
    """Clusters (or labels) of one grouping: markers and classes (review_utils.cluster_biology), type and the quality
    columns. runs: cell tables of half_a, half_b, null. keys_other: the columns of those tables compared with (default:
    the same resolution; for merged labels all resolutions, the best overlap counts).

    Type of step 5 (it replaces the type of the step 4 review; the uniform shift share is reported, it decides nothing):
    every cluster is read by the gene classes of its specific markers. expression_rho is the Spearman correlation,
    over the genes, of the specific shift with the detection rate of the gene in all cells: an empty pair scores 0 under both scores, so
    a frequently detected gene follows the cell-wide lean and a rarely detected one stays near 0, so in a cluster made
    by the cell-wide lean the "enriched" genes are the frequently detected ones. Types: "follows expression level"
    (|rho| >= EXPR_RHO, with or without a class), else "class-marked substate" (a class in either direction), else
    "unmarked"."""
    tab, markers, S = ru.cluster_biology(gm, cells, key, genes, classes)
    tab["expression_rho"] = expression_rho(gm, S, tab.set_index("cluster")["cells"], genes).reindex(tab["cluster"]).values
    tab["follows_expression"] = tab["expression_rho"].abs() >= EXPR_RHO
    has_class = [any(bool(x) and not str(x).startswith("union part") for x in (u, v)) for u, v in zip(tab["class_up"], tab["class_down"])]
    tab["type"] = np.where(tab["follows_expression"], EXPRESSION, np.where(has_class, MARKED, NO_CLASS))
    keys_other = keys_other or [key]
    at = lambda s: s.reindex(tab["cluster"]).values
    for run in ("half_a", "half_b", "null"):
        tab[f"jaccard_{run}"] = np.max([at(ru.best_jaccard(cells[key], runs[run][k])) for k in keys_other], axis=0)
    tab["repeat"] = tab[["jaccard_half_a", "jaccard_half_b"]].min(axis=1)
    over = ru.over_representation(cells, key)
    tab["samples_with_half_expected_share"] = at((over >= 0.5).sum(axis=1))
    tab["top_sample"] = at(over.idxmax(axis=1))
    tab["top_sample_over_representation"] = at(over.max(axis=1))
    sp, sp_all = ru.spatial(cells.assign(_k=pd.factorize(cells[key], sort=True)[0]), "_k")
    sp.index = np.sort(cells[key].unique())
    tab["spatial_over_chance"] = at(sp)
    marked = tab["type"] == MARKED
    tab["solid"] = (marked & (tab["repeat"] >= ru.J_REPEAT) & (tab["jaccard_null"] < ru.J_NULL)
                    & (tab["samples_with_half_expected_share"] >= ru.MIN_SAMPLES_SOLID))
    return tab, markers, S, sp_all


def detection_all(gm, n, genes):
    """Detection rate of every gene in all cells, from the group means (n: cells per group)."""
    D = gm.pivot(index="cluster", columns="gene", values="detection_rate").reindex(index=n.index, columns=np.asarray(genes))
    return pd.Series((D.values * n.values[:, None]).sum(axis=0) / n.sum(), index=D.columns)


def expression_rho(gm, S, n, genes):
    """Per group: Spearman correlation over the genes of the specific shift with the detection rate in all cells."""
    d = detection_all(gm, n, genes).values
    return pd.Series([spearmanr(S.loc[k].values, d)[0] for k in S.index], index=S.index)


def classes_flagged(tab):
    """Names of the classes of the clusters that follow expression level (counterpart of review_utils.classes_of)."""
    d = tab[tab["type"] == EXPRESSION]
    return sorted(x for x in set(d["class_up"]) | set(d["class_down"]) if x)


def resolution_sweep(gm_all, cells, runs, genes, classes):
    """One row per resolution, and the cluster tables. Suggested resolution: the smallest one with the largest number
    of distinct classes among the solid clusters (class-marked and not following expression level, repeated in both
    halves, not in the null, in at least MIN_SAMPLES_SOLID samples); the rule of the cytoplasmic sweep with the checks
    of step 4 added. The classes of the clusters that follow expression level are listed apart."""
    rows, tabs = [], {}
    for res in nr.RES_GRID:
        key = f"cluster_r{res}"
        tab, markers, S, sp_all = cluster_table(gm_all[np.isclose(gm_all["resolution"], res)], cells, runs, key, genes, classes)
        tabs[res] = (tab, markers, S)
        marked, flagged = tab["type"] == MARKED, tab["type"] == EXPRESSION
        share = lambda m: float(tab.loc[m, "cells"].sum() / len(cells))
        rows.append({"resolution": res, "clusters": len(tab), "smallest_cluster": int(tab["cells"].min()),
                     "follow_expression": int(flagged.sum()), "cells_following_expression": share(flagged),
                     "class_marked": int(marked.sum()), "cells_in_class_marked": share(marked),
                     "distinct_classes": len(ru.classes_of(tab)),
                     "repeatable_clusters": int((tab["repeat"] >= ru.J_REPEAT).sum()),
                     "clusters_also_in_null": int((tab["jaccard_null"] >= ru.J_NULL).sum()),
                     "solid": int(tab["solid"].sum()), "cells_in_solid": share(tab["solid"]),
                     "distinct_classes_solid": len(ru.classes_of(tab[tab["solid"]])),
                     "ari_half_a_half_b": adjusted_rand_score(runs["half_a"][key], runs["half_b"][key]),
                     "cramers_v_cluster_sample": ru.cramers_v(cells[key], cells["sample"]),
                     "spatial_same_cluster_over_chance": sp_all,
                     "classes": "; ".join(ru.short(x) for x in ru.classes_of(tab)),
                     "classes_solid": "; ".join(ru.short(x) for x in ru.classes_of(tab[tab["solid"]])),
                     "classes_following_expression": "; ".join(ru.short(x) for x in classes_flagged(tab))})
    sweep = pd.DataFrame(rows)
    suggested = float(sweep.loc[sweep["distinct_classes_solid"] == sweep["distinct_classes_solid"].max(), "resolution"].min())
    return sweep, tabs, suggested


def auto_annotation(tab):
    """Automatic label and confidence of every cluster, one rule for all (docstring of 5_annotation.py, step 3)."""
    labels, conf, basis = [], [], []
    for r in tab.itertuples():
        up = bool(r.class_up) and (not r.class_down or r.q_up <= r.q_down)
        cls = r.class_up if up else r.class_down
        name = f"{ru.short(cls)} ({'cytoplasm' if up else 'nucleus'}-shifted)" if cls else UNMARKED
        why = f"{cls}, q = {(r.q_up if up else r.q_down):.1e}" if cls else "no class"
        if r.follows_expression:
            labels.append(f"{name}; expression-level, {LEAN_WORDS[r.general_lean > 0]}"); conf.append("expression-level")
            basis.append(f"{why}; rho with detection = {r.expression_rho:.2f}")
            continue
        labels.append(name); basis.append(why)
        if not cls:
            conf.append("low")
        elif r.solid:
            conf.append("high")
        elif r.jaccard_null >= ru.J_NULL or r.samples_with_half_expected_share < 2 or r.repeat < REVIEW_J:
            conf.append("review")
        else:
            conf.append("medium")
    return labels, conf, basis


def label_order(table):
    """Labels in the order of the figures: class-marked substates by size, then the labels that follow expression
    level, then unmarked."""
    rank = {MARKED: 0, EXPRESSION: 1, NO_CLASS: 2}
    t = table.assign(_r=table["type"].map(rank)).sort_values(["_r", "cells"], ascending=[True, False])
    return list(t["cluster"])


def label_colors(labels):
    col, k = {}, 0
    for lab in labels:
        if lab in LABEL_COLORS:
            col[lab] = LABEL_COLORS[lab]
        else:
            col[lab] = PALETTE[k % len(PALETTE)]; k += 1
    return col


def class_scores(X, genes, classes, names):
    """Per cell: mean corrected score over the genes of each class, z-scored over the cells (cells x classes)."""
    out = {}
    for name in names:
        v = X[:, np.isin(genes, classes[name])].mean(axis=1, dtype=np.float64)
        out[ru.short(name)] = (v - v.mean()) / v.std()
    return pd.DataFrame(out)


def graph_separation(conn, labels):
    """Share of a cell's graph neighbours with its own label, per label and overall, over the share expected from
    the label sizes."""
    codes, names = pd.factorize(np.asarray(labels), sort=True)
    A = conn.copy(); A.data[:] = 1.0
    L = sparse.csr_matrix((np.ones(len(codes)), (np.arange(len(codes)), codes)), shape=(len(codes), len(names)))
    N = np.asarray((A @ L).todense())
    same = N[np.arange(len(codes)), codes] / np.maximum(N.sum(axis=1), 1)
    p = np.bincount(codes) / len(codes)
    per = pd.Series(same).groupby(codes).mean().values / p
    return pd.Series(per, index=names), float(same.mean() / (p ** 2).sum())


def silhouette(pcs, labels):
    """Mean silhouette per label on N_SILHOUETTE random cells, on the PCs of the neighbour graph."""
    pick = np.random.default_rng(nr.SEED).choice(len(labels), N_SILHOUETTE, replace=False)
    lab = np.asarray(labels)[pick]
    s = silhouette_samples(pcs[pick, :nr.N_PCS], lab)
    return pd.Series(s).groupby(lab).mean(), float(s.mean())


def cytoplasmic_comparison(cells, labels, path_csv):
    """Cross-table of the labels with the cytoplasmic substates of the same cells (share of the row), ARI and AMI."""
    cyto = pd.read_csv(CYTO_LABELS, usecols=["sample", "cell_id", "subtype_label_pooled"])
    cyto["sample"] = cyto["sample"].map(nr.short)
    m = cells[["sample", "cell_id"]].assign(label=np.asarray(labels)).merge(cyto, on=["sample", "cell_id"], how="left")
    ok = m["subtype_label_pooled"].notna()
    t = pd.crosstab(m.loc[ok, "label"], m.loc[ok, "subtype_label_pooled"], normalize="index")
    t.to_csv(path_csv)
    return t, {"cells_matched": int(ok.sum()), "ari": adjusted_rand_score(m.loc[ok, "label"], m.loc[ok, "subtype_label_pooled"]),
               "ami": adjusted_mutual_info_score(m.loc[ok, "label"], m.loc[ok, "subtype_label_pooled"])}


# ---------------------------------------------------------------------------------------------------- figures
def _save(fig, path, tight=True):
    fig.savefig(path, dpi=nr.FIG_DPI, bbox_inches="tight" if tight else None)
    plt.close(fig)


def _blank(ax):
    ax.set_xticks([]); ax.set_yticks([])


def sweep_figure(sweep, used, suggested, title, path):
    fig, ax = plt.subplots(1, 4, figsize=(24, 5))
    x = sweep["resolution"]
    for c, lab in [("clusters", "clusters"), ("follow_expression", "follow expression level"), ("class_marked", "class-marked"), ("solid", "solid"),
                   ("clusters_also_in_null", "also in the null")]:
        ax[0].plot(x, sweep[c], marker="o", label=lab)
    ax[0].set_title("Clusters by type")
    for c, lab in [("distinct_classes", "class-marked clusters"), ("distinct_classes_solid", "solid clusters")]:
        ax[1].plot(x, sweep[c], marker="o", label=lab)
    ax[1].set_title("Distinct gene classes")
    for c, lab in [("cells_following_expression", "follow expression level"), ("cells_in_class_marked", "class-marked"), ("cells_in_solid", "solid")]:
        ax[2].plot(x, sweep[c], marker="o", label=lab)
    ax[2].set_title("Share of the cells")
    for c, lab in [("ari_half_a_half_b", "ARI of the two halves"), ("cramers_v_cluster_sample", "Cramér's V of cluster and sample")]:
        ax[3].plot(x, sweep[c], marker="o", label=lab)
    ax[3].set_title("Repeatability and sample effect")
    for a in ax:
        a.axvline(used, color="k", ls="--", lw=1, label="used")
        if suggested != used:
            a.axvline(suggested, color="grey", ls=":", lw=1, label="suggested by the rule")
        a.set_xlabel("resolution"); a.set_xticks(x); a.legend(frameon=False, fontsize=8)
    fig.suptitle(title, fontsize=13)
    _save(fig, path)


def umap_figure(cells, values, colors, title, path, text=True):
    """UMAP coloured by a categorical value (clusters or labels), N_PLOT random cells."""
    pick = np.random.default_rng(nr.SEED).permutation(len(cells))[:N_PLOT]
    x, y, v = cells["umap_1"].values[pick], cells["umap_2"].values[pick], np.asarray(values)[pick]
    fig, ax = plt.subplots(figsize=(11, 8.5))
    ax.scatter(x, y, s=0.5, c=[colors[k] for k in v], linewidths=0, rasterized=True)
    if text:
        for k in colors:
            if (v == k).any():
                ax.text(np.median(x[v == k]), np.median(y[v == k]), str(k), fontsize=9, ha="center", weight="bold")
    ax.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=c, label=str(k), markersize=8) for k, c in colors.items()],
              loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=9)
    ax.set_title(title, fontsize=12); _blank(ax)
    _save(fig, path)


def umap_values_figure(cells, values, title, path, cmap="RdBu_r", symmetric=True):
    """UMAP panels coloured by continuous values (DataFrame, one column per panel)."""
    pick = np.random.default_rng(nr.SEED).permutation(len(cells))[:N_PLOT]
    x, y = cells["umap_1"].values[pick], cells["umap_2"].values[pick]
    n = values.shape[1]
    ncol = min(4, n)
    nrow = int(np.ceil(n / ncol))
    fig, ax = plt.subplots(nrow, ncol, figsize=(6 * ncol, 5 * nrow), squeeze=False)
    for a, name in zip(ax.ravel(), values.columns):
        v = values[name].values[pick]
        lo, hi = np.nanquantile(v, [0.02, 0.98])
        if symmetric:
            hi = max(abs(lo), abs(hi)); lo = -hi
        fig.colorbar(a.scatter(x, y, s=0.4, c=v, cmap=cmap, vmin=lo, vmax=hi, linewidths=0, rasterized=True), ax=a, shrink=0.7)
        a.set_title(name, fontsize=10)
    for a in ax.ravel():
        _blank(a)
    for a in ax.ravel()[n:]:
        a.axis("off")
    fig.suptitle(title, fontsize=13)
    fig.tight_layout()
    _save(fig, path, tight=False)


def composition_figures(cells, clusters, labels, colors, title, out):
    """Cells per label; labels within each sample; samples within each cluster and label."""
    order = list(colors)
    n = pd.Series(np.asarray(labels)).value_counts().reindex(order)
    fig, ax = plt.subplots(figsize=(9, 0.5 * len(order) + 1.5))
    ax.barh(order[::-1], n.values[::-1], color=[colors[k] for k in order[::-1]])
    for i, v in enumerate(n.values[::-1]):
        ax.text(v, i, f" {v:,} ({v / n.sum():.1%})", va="center", fontsize=9)
    ax.set_xlim(0, n.max() * 1.25); ax.set_xlabel("cells"); ax.set_title(f"{title}: cells per label")
    _save(fig, out + "label_composition.png")

    t = pd.crosstab(cells["sample"].values, np.asarray(labels), normalize="index").reindex(columns=order)
    fig, ax = plt.subplots(figsize=(9, 5))
    bottom = np.zeros(len(t))
    for k in order:
        ax.bar(t.index, t[k], bottom=bottom, color=colors[k], label=k); bottom += t[k].values
    ax.legend(loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=9)
    ax.set_ylabel("share of the sample's tumor cells"); ax.set_title(f"{title}: labels within each sample")
    _save(fig, out + "label_sample_composition.png")

    sc = ru.sample_colors(cells["sample"].unique())
    fig, ax = plt.subplots(1, 2, figsize=(18, 5.5))
    for a, (grp, name) in zip(ax, [(np.asarray(clusters).astype(str), "cluster"), (np.asarray(labels), "label")]):
        t = pd.crosstab(grp, cells["sample"].values, normalize="index")
        t = t.reindex(order) if name == "label" else t.loc[sorted(t.index, key=int)]
        bottom = np.zeros(len(t))
        for s in t.columns:
            a.bar(t.index, t[s], bottom=bottom, color=sc[s], label=s); bottom += t[s].values
        a.set_ylabel(f"share of the {name}'s cells"); a.set_title(f"Samples within each {name}")
        a.tick_params(axis="x", rotation=60 if name == "label" else 0)
    share = cells["sample"].value_counts(normalize=True).sort_index()
    ax[1].legend(title="sample (share of all cells)", labels=[f"{s} ({share[s]:.0%})" for s in share.index],
                 loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False)
    fig.suptitle(title, fontsize=13)
    _save(fig, out + "cluster_sample_composition.png")


def heatmap(table, title, path, cbar, fmt="{:.2f}", vmax=None, cmap="RdBu_r", centre=True):
    v = vmax or float(np.nanquantile(np.abs(table.values), 0.98))
    fig, ax = plt.subplots(figsize=(max(8, 0.55 * table.shape[1] + 4), 0.5 * len(table) + 2.5))
    im = ax.imshow(table.values, cmap=cmap, vmin=-v if centre else 0, vmax=v, aspect="auto")
    ax.set_xticks(range(table.shape[1])); ax.set_xticklabels(table.columns, rotation=60, ha="right", fontsize=8)
    ax.set_yticks(range(len(table))); ax.set_yticklabels(table.index, fontsize=9)
    if fmt:
        for i in range(table.shape[0]):
            for j in range(table.shape[1]):
                x = table.values[i, j]
                if np.isfinite(x):
                    ax.text(j, i, fmt.format(x), ha="center", va="center", fontsize=6.5, color="w" if abs(x) > 0.6 * v else "k")
    fig.colorbar(im, ax=ax, shrink=0.7, label=cbar)
    ax.set_title(title, fontsize=11)
    _save(fig, path)


def marker_dotplot(order, markers, S, det, title, path):
    """Labels x specific markers, one panel per direction: colour = specific shift of the score, dot area =
    detection rate of the gene in the label relative to the label where it is highest."""
    fig, axes = plt.subplots(2, 1, figsize=(26, 2 * (0.42 * len(order) + 2.2)))
    for ax, (direction, name) in zip(axes, [("up", "shifted to the cytoplasm"), ("down", "shifted to the nucleus")]):
        genes = []
        for lab in order:
            m = markers[(markers["cluster"] == lab) & (markers["direction"] == direction)]
            genes += [g for g in m["gene"].values if g not in genes][:N_DOT]
        M, Dm = S.loc[order, genes], det.loc[order, genes]
        size = 15 + 160 * (Dm / Dm.max(axis=0)).values
        v = float(np.quantile(np.abs(M.values), 0.98))
        xx, yy = np.meshgrid(range(len(genes)), range(len(order)))
        im = ax.scatter(xx, yy, s=size, c=M.values, cmap="RdBu_r", vmin=-v, vmax=v, edgecolors="grey", linewidths=0.3)
        ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes, rotation=90, fontsize=7)
        ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontsize=9)
        ax.set_ylim(len(order) - 0.5, -0.5); ax.set_xlim(-0.7, len(genes) - 0.3)
        ax.set_title(f"{N_DOT} specific markers per label, {name}", fontsize=10)
        fig.colorbar(im, ax=ax, shrink=0.8, pad=0.01, label="specific shift (label mean minus the label's lean)")
    fig.suptitle(title, fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.97))   # room for the title above the first panel
    _save(fig, path, tight=False)


def tissue_figures(cells, labels, colors, tiles, title, out):
    """Pooled tissue map of all labels, and one map per label over the other tumor cells."""
    x, y, lab = cells["canvas_x"].values, cells["canvas_y"].values, np.asarray(labels)
    size = (18, 18 * (y.max() - y.min()) / (x.max() - x.min()))

    def frame(ax, ttl):
        for s, (tx, ty) in tiles.items():
            ax.text(tx, ty, s, fontsize=14, weight="bold", va="bottom")
        ax.set_aspect("equal"); ax.axis("off"); ax.set_title(ttl, fontsize=14)

    o = np.random.default_rng(nr.SEED).permutation(len(cells))
    fig, ax = plt.subplots(figsize=size)
    ax.scatter(x[o], y[o], s=0.25, c=[colors[k] for k in lab[o]], linewidths=0, rasterized=True)
    ax.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=c, label=k, markersize=9) for k, c in colors.items()],
              loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=11)   # outside: not over the tissue
    frame(ax, f"{title}: tumor cells by label")
    _save(fig, out + "tissue_labels.png")
    for k, c in colors.items():
        m = lab == k
        fig, ax = plt.subplots(figsize=size)
        ax.scatter(x[~m], y[~m], s=0.15, color="#dddddd", linewidths=0, rasterized=True)
        ax.scatter(x[m], y[m], s=0.6, color=c, linewidths=0, rasterized=True)
        frame(ax, f"{title}: {k} ({m.sum():,} cells) over the other tumor cells")
        _save(fig, out + f"tissue_{su.slug(k)}.png")


def characteristics_figure(cells, labels, colors, title, path):
    order = list(colors)
    lab = np.asarray(labels)
    fig, ax = plt.subplots(2, 4, figsize=(24, 10))
    for a, (col, name) in zip(ax.ravel(), CHARACTERISTICS.items()):
        data = [cells[col].values[(lab == k) & cells[col].notna().values] for k in order]
        bp = a.boxplot(data, showfliers=False, patch_artist=True, medianprops={"color": "k"})
        for patch, k in zip(bp["boxes"], order):
            patch.set_facecolor(colors[k])
        a.set_xticks(range(1, len(order) + 1)); a.set_xticklabels(order, rotation=60, ha="right", fontsize=8)
        a.axhline(np.nanmedian(cells[col].values), color="grey", ls=":", lw=1)
        if col.startswith("dist_") or col == "cell_area":
            a.set_yscale("log")
        a.set_title(name, fontsize=10)
    fig.suptitle(f"{title}: characteristics of the labels (dotted: median of all cells)", fontsize=13)
    fig.tight_layout()
    _save(fig, path, tight=False)


def expression_figure(S, det_all, tab, title, path):
    """Per cluster: specific shift of every gene against its detection rate in all cells (the flag of step 5)."""
    ids = list(tab["cluster"])
    ncol = 5
    nrow = int(np.ceil(len(ids) / ncol))
    fig, ax = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 3.6 * nrow), squeeze=False)
    info = tab.set_index("cluster")
    for a, k in zip(ax.ravel(), ids):
        r = info.loc[k]
        a.scatter(det_all.values, S.loc[k].values, s=5, alpha=0.5, color=TYPES[r["type"]], linewidths=0)
        a.axhline(0, color="grey", lw=0.6)
        a.set_xscale("log")
        a.set_title(f"cluster {k}: {str(r['label'])[:60]}\nrho {r['expression_rho']:.2f}, lean {r['general_lean']:.2f}", fontsize=8)
        a.tick_params(labelsize=7)
    for a in ax.ravel()[len(ids):]:
        a.axis("off")
    fig.supxlabel("detection rate of the gene in all cells (share of cells with a transcript)", fontsize=10)
    fig.supylabel("specific shift of the gene in the cluster (mean corrected score minus the cluster's median)", fontsize=10)
    fig.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=v, label=k, markersize=8) for k, v in TYPES.items()],
               loc="upper right", ncol=3, frameon=False, fontsize=9)
    fig.suptitle(title, fontsize=12)
    fig.tight_layout(rect=(0.01, 0.01, 1, 0.96))
    _save(fig, path, tight=False)


def comparison_figure(results, cross, ari, path):
    """Final comparison: label tables of the two corrections (repeatability against spatial pattern, as in the
    review of step 4) and the correspondence of the two label sets."""
    corrs = list(results)
    fig, ax = plt.subplots(1, 3, figsize=(27, 7.5), gridspec_kw={"width_ratios": [1, 1, 1.1]})
    for a, corr in zip(ax, corrs):
        d = results[corr]["labels_table"]
        n = d["cells"].sum()
        a.scatter(d["repeat"], d["spatial_over_chance"], s=40 + 900 * np.sqrt(d["cells"] / n), c=[TYPES[x] for x in d["type"]],
                  alpha=0.75, edgecolors="k", linewidths=0.6)
        for r in d.itertuples():
            a.annotate(f"{r.label} ({r.cells / n:.1%})", (r.repeat, r.spatial_over_chance), fontsize=8, xytext=(5, 4), textcoords="offset points")
        a.axvline(ru.J_REPEAT, color="grey", ls=":", lw=1); a.axhline(1, color="grey", ls=":", lw=1)
        a.set_yscale("log"); a.set_xlim(0, 1)
        a.set_xlabel("repeatable: smaller of the best Jaccard overlaps with half A and half B")
        a.set_ylabel("spatial: same-label tissue neighbours over chance")
        a.set_title(f"{corr}, resolution {results[corr]['res']}: labels (dot area: cells)", fontsize=11)
    a = ax[2]
    im = a.imshow(cross.values, cmap="Blues", vmin=0, vmax=1, aspect="auto")
    a.set_xticks(range(cross.shape[1])); a.set_xticklabels(cross.columns, rotation=60, ha="right", fontsize=8)
    a.set_yticks(range(len(cross))); a.set_yticklabels(cross.index, fontsize=8)
    for i in range(cross.shape[0]):
        for j in range(cross.shape[1]):
            if cross.values[i, j] >= 0.05:
                a.text(j, i, f"{cross.values[i, j]:.2f}", ha="center", va="center", fontsize=7, color="w" if cross.values[i, j] > 0.5 else "k")
    a.set_xlabel(f"labels, {corrs[1]}"); a.set_ylabel(f"labels, {corrs[0]}")
    a.set_title(f"Share of the cells of a {corrs[0]} label in each {corrs[1]} label (ARI {ari:.2f})", fontsize=11)
    fig.colorbar(im, ax=a, shrink=0.7)
    fig.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=v, label=k, markersize=10) for k, v in TYPES.items()],
               loc="upper left", ncol=3, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    _save(fig, path, tight=False)
