"""Helpers of the review of step 4 of both NCD analyses (4_review.py in pseudo_ratio/ and raw_ratio/;
plans/ncd_pseudo_ratio_exploration.md, section 5.4, and plans/ncd_raw_ratio_exploration.md, section 6.4): constants,
reading of the task folders of 4_embedding.py, the measures and the figures. 4_review.py documents the parts and the
rules. The gene lists and their names are those of the active score (ncd_ratio_utils.use_score, called before this
module is imported).
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import hypergeom

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # shared subtype_utils.py
import ncd_ratio_utils as nr
import subtype_utils as su

REF_RES = 1.0          # resolution at which the tasks are compared (no resolution is chosen in step 4)
KEY = f"cluster_r{REF_RES}"
K_SPACE = 10           # tissue neighbours of the spatial ratio
N_PLOT = 150000        # cells drawn in a panel of the UMAP figure of one task
N_PER_SAMPLE = 20000   # cells of every sample drawn in the UMAPs by sample
OVER_REP = 3.0         # a sample is over-represented in a cluster above this ratio
N_MARKERS = 30         # specific markers per cluster and direction
P_CLASS = 0.01         # Benjamini-Hochberg q of a gene class among the markers
MIN_HITS = 4           # marker genes of the class required
MIN_CLASS = 5          # genes of a class in the list required to test it
UNIFORM_MIN = 0.4      # uniform shift share from which a cluster is a lean band
LOC_MIN = 0.1          # localisation marker: shift of the score among detecting cells, in the marker's direction
EXPR_FOLD = 1.5        # expression marker: fold difference of the detection rate
J_REPEAT = 0.3         # solid substate: Jaccard with both halves at least this
J_NULL = 0.1           # solid substate: Jaccard with the null below this
MIN_SAMPLES_SOLID = 3  # solid substate: samples with at least half their expected share
# display names of the gene lists of step 4, of the active score (set by nr.use_score BEFORE this module is imported)
LIST_NAMES = {"pseudo_ratio": {"primary": "V-abs 500", "larger": "V-abs 1000", "union": "union 630"},
              "raw_ratio": {"primary": "V-null 500"}}[nr.SCORE]
TYPES = {"class-marked substate": "#d95f02", "lean band": "#7570b3", "unmarked": "#aaaaaa"}
APPROACHES = [(l, c) for l in nr.LISTS for c in nr.CORRECTIONS]
DATA_COLS = ["sample", "cell_id", "global_x", "global_y", "log_depth", "nuclear_share", "umap_1", "umap_2"]


# ---------------------------------------------------------------------------------------------------- reading
def task_dir(root, lst, corr, run):
    return f"{root}{lst}/{corr}/{run}/"


def read_cells(root, lst, corr, run):
    """Cell table of one task: the clusters at every resolution; for data and null also coordinates, covariates, UMAP."""
    d = task_dir(root, lst, corr, run)
    assert os.path.exists(d + "summary.txt"), f"task {lst}/{corr}/{run} is not complete in {root}"
    head = pd.read_csv(d + "cells.csv.gz", nrows=0).columns
    want = DATA_COLS if run in ("data", "null") else DATA_COLS[:2]
    return pd.read_csv(d + "cells.csv.gz", usecols=[c for c in want if c in head] + [c for c in head if c.startswith("cluster_r")])


def read_checks(root, lst, corr, run):
    return pd.read_csv(task_dir(root, lst, corr, run) + "checks.csv")


def gene_means(root, lst, corr, run, res):
    g = pd.read_csv(task_dir(root, lst, corr, run) + "cluster_gene_means.csv.gz")
    return g[np.isclose(g["resolution"], res)]


def own_sample_ratio(checks):
    """Per sample: share of a cell's neighbours from its own sample over the sample's share of the cells."""
    t = checks[checks["check"].isin(["same_sample_neighbour_share", "sample_share_of_cells"])].pivot(index="sample", columns="check", values="value")
    return t["same_sample_neighbour_share"] / t["sample_share_of_cells"]


def pc_spearman(checks, covariate):
    k = checks[(checks["check"] == "spearman_pc_covariate") & (checks["sample"] == "pooled") & (checks["covariate"] == covariate)]
    return k.set_index("pc")["value"]


# ---------------------------------------------------------------------------------------------------- measures
def cramers_v(a, b):
    t = pd.crosstab(a, b).values.astype(float)
    n = t.sum()
    e = t.sum(axis=1, keepdims=True) * t.sum(axis=0, keepdims=True) / n
    chi2 = ((t - e) ** 2 / np.maximum(e, 1e-12)).sum()
    return float(np.sqrt(chi2 / (n * max(min(t.shape) - 1, 1))))


def eta2(values, labels):
    """Share of the variance of values that lies between the groups of labels."""
    v = pd.Series(np.asarray(values, float))
    ok = v.notna().values
    v, g = v[ok], np.asarray(labels)[ok]
    m = v.groupby(g).agg(["mean", "size"])
    return float((m["size"] * (m["mean"] - v.mean()) ** 2).sum() / ((v - v.mean()) ** 2).sum())


def spatial(cells, key):
    """Same-cluster share among the K_SPACE nearest tumor cells of the same sample, over the share expected from the
    cluster sizes in the sample. Returns (ratio per cluster, mean over the samples of the ratio of a whole sample)."""
    obs, exp, per_sample = np.zeros(len(cells)), np.zeros(len(cells)), []
    for _, idx in cells.groupby("sample").indices.items():
        xy = cells[["global_x", "global_y"]].values[idx]
        lab = cells[key].values[idx]
        _, nb = cKDTree(xy).query(xy, k=K_SPACE + 1)
        obs[idx] = (lab[nb[:, 1:]] == lab[:, None]).mean(axis=1)
        p = np.bincount(lab) / len(lab)
        exp[idx] = p[lab]
        per_sample.append(obs[idx].mean() / (p ** 2).sum())
    g = pd.DataFrame({"k": cells[key].values, "obs": obs, "exp": exp}).groupby("k").mean()
    return g["obs"] / g["exp"], float(np.mean(per_sample))


def best_jaccard(a, b):
    """For every cluster of a: the largest Jaccard overlap with a cluster of b (same cells)."""
    t = pd.crosstab(np.asarray(a), np.asarray(b))
    v = t.values.astype(float)
    j = v / (v.sum(axis=1, keepdims=True) + v.sum(axis=0, keepdims=True) - v)
    return pd.Series(j.max(axis=1), index=t.index)


def over_representation(cells, key):
    """Cluster x sample: share of the sample's cells in the cluster over the cluster's share of all cells."""
    t = pd.crosstab(cells[key], cells["sample"])
    return (t / t.sum(axis=0)).div(t.sum(axis=1) / len(cells), axis=0)


def bh(p, n_tests):
    """Benjamini-Hochberg q values of p, counted among n_tests tests (the tests not in p have p = 1)."""
    p = np.asarray(p, float)
    if not len(p):
        return p
    o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n_tests / np.arange(1, len(p) + 1))[::-1])[::-1]
    out = np.empty(len(p))
    out[o] = np.minimum(q, 1)
    return out


# ---------------------------------------------------------------------------------------------------- biology
def short(name):
    for p in ("hallmark: ", "curated: ", "GO BP: ", "Reactome: "):
        name = name.replace(p, "")
    return name[:34]


def gene_classes(lst, genes, gene_audit):
    """Gene classes tested among the markers, restricted to the genes of the list (at least MIN_CLASS genes)."""
    groups = {f"curated: {k}": v for k, v in su.CURATED_PROGRAMS.items()}
    pretty = lambda k, p: k.replace(p, "").replace("_", " ").capitalize()
    for path in ("all_pathways_filtered.gmt", "hallmark_pathways_filtered.gmt"):
        for k, v in su.read_gmt(nr.UTILS_PATH + path).items():
            for p, lab in (("HALLMARK_", "hallmark: "), ("GOBP_", "GO BP: "), ("REACTOME_", "Reactome: ")):
                if k.startswith(p):
                    groups.setdefault(lab + pretty(k, p), v)
    groups["surface genes (name-based)"] = list(gene_audit.index[gene_audit["surface"]])
    groups["secreted genes (name-based)"] = list(gene_audit.index[gene_audit["secreted"]])
    if lst == "union":
        for s in ("only V-abs", "only V-null"):
            groups[f"union part: {s}"] = list(gene_audit.index[gene_audit["set"] == s])
    out = {k: np.intersect1d(genes, v) for k, v in groups.items()}
    return {k: v for k, v in out.items() if len(v) >= MIN_CLASS}


def cluster_biology(gm, cells, key, genes, classes):
    """Markers, classes and type of the clusters of one clustering (rules in the docstring of 4_review.py, part 3).
    gm: cluster_gene_means at one resolution. Returns (table per cluster, table per marker, specific shifts)."""
    genes = np.asarray(genes)
    piv = lambda col: gm.pivot(index="cluster", columns="gene", values=col).reindex(columns=genes)
    C, R, D = piv("mean_corrected"), piv("mean_r"), piv("detection_rate")
    n = cells[key].value_counts().reindex(C.index).values.astype(float)
    lean = C.median(axis=1)
    S = C.sub(lean, axis=0)                                      # specific shift
    uniform = lean ** 2 / (C ** 2).mean(axis=1)
    w = n / n.sum()
    d_all, r_all = (D.values * w[:, None]).sum(axis=0), (R.values * w[:, None]).sum(axis=0)
    cond = R.values / np.maximum(D.values, 1e-9) - r_all / np.maximum(d_all, 1e-9)   # score among detecting cells
    cond = cond - np.median(cond, axis=1, keepdims=True)
    ldet = np.log2(np.maximum(D.values, 1e-9) / np.maximum(d_all, 1e-9))
    ns = cells["nuclear_share"]
    ns_z = (cells.groupby(key)["nuclear_share"].mean().reindex(C.index) - ns.mean()) / ns.std()

    tests, mrows = [], []
    for i, k in enumerate(C.index):
        order = np.argsort(-S.values[i])
        for direction, idx, sign in (("up", order[:N_MARKERS], 1), ("down", order[::-1][:N_MARKERS], -1)):
            top = genes[idx]
            for j, g in zip(idx, top):
                mrows.append({"cluster": k, "direction": direction, "gene": g, "specific_shift": S.values[i, j],
                              "score_among_detecting_cells_vs_all": cond[i, j], "log2_detection_vs_all": ldet[i, j],
                              "localisation_marker": bool(sign * cond[i, j] >= LOC_MIN),
                              "expression_marker": bool(abs(ldet[i, j]) >= np.log2(EXPR_FOLD))})
            for name, gg in classes.items():
                hit = np.isin(top, gg)
                if hit.sum() >= MIN_HITS:
                    tests.append({"cluster": k, "direction": direction, "class": name, "hits": int(hit.sum()),
                                  "p": hypergeom.sf(hit.sum() - 1, len(genes), len(gg), len(top)), "hit_genes": " ".join(top[hit])})
    tests = pd.DataFrame(tests, columns=["cluster", "direction", "class", "hits", "p", "hit_genes"])
    tests["q"] = bh(tests["p"].values, len(C.index) * 2 * len(classes))
    markers = pd.DataFrame(mrows)

    rows = []
    for k in C.index:
        row = {"cluster": k, "cells": int(n[list(C.index).index(k)]), "general_lean": float(lean.loc[k]),
               "uniform_shift_share": float(uniform.loc[k]), "nuclear_share_z": float(ns_z.loc[k])}
        has_class = False
        for direction in ("up", "down"):
            sig = tests[(tests["cluster"] == k) & (tests["direction"] == direction) & (tests["q"] < P_CLASS)].sort_values("p")
            has_class |= bool((~sig["class"].str.startswith("union part")).any())
            mk = markers[(markers["cluster"] == k) & (markers["direction"] == direction)]
            row.update({f"class_{direction}": sig["class"].iloc[0] if len(sig) else "",
                        f"q_{direction}": float(sig["q"].iloc[0]) if len(sig) else np.nan,
                        f"class_genes_{direction}": sig["hit_genes"].iloc[0] if len(sig) else "",
                        f"other_classes_{direction}": "; ".join(sig["class"].iloc[1:5]),
                        f"localisation_share_{direction}": float(mk["localisation_marker"].mean()),
                        f"expression_share_{direction}": float(mk["expression_marker"].mean()),
                        f"markers_{direction}": " ".join(mk["gene"].values[:12])})
        row["type"] = "lean band" if row["uniform_shift_share"] >= UNIFORM_MIN else ("class-marked substate" if has_class else "unmarked")
        rows.append(row)
    return pd.DataFrame(rows), markers, S


def classes_of(table):
    """Names of the classes of the class-marked substates of a cluster table."""
    d = table[table["type"] == "class-marked substate"]
    return sorted(x for x in set(d["class_up"]) | set(d["class_down"]) if x)


# ---------------------------------------------------------------------------------------------------- figures
def sample_colors(samples):
    return {s: plt.cm.tab10(j) for j, s in enumerate(sorted(samples))}


def umap_figure(cd, cn, title, path):
    """One task pair: data (top) and null (bottom) by sample, cluster, depth and nuclear share."""
    pick = np.random.default_rng(nr.SEED).permutation(len(cd))[:N_PLOT]
    col = sample_colors(cd["sample"].unique())
    size = max(0.3, 30000 / len(pick))
    fig, ax = plt.subplots(2, 4, figsize=(22, 10.5))
    for i, (c, nm) in enumerate([(cd, "data"), (cn, "null")]):
        x, y = c["umap_1"].values[pick], c["umap_2"].values[pick]
        ax[i, 0].scatter(x, y, s=size, c=[col[s] for s in c["sample"].values[pick]], rasterized=True, linewidths=0)
        ax[i, 0].legend(handles=[plt.Line2D([], [], marker="o", ls="", color=v, label=k) for k, v in col.items()], frameon=False, fontsize=8)
        lab = c[KEY].values[pick]
        ax[i, 1].scatter(x, y, s=size, c=lab, cmap="tab20", rasterized=True, linewidths=0)
        for k in np.unique(lab):
            ax[i, 1].text(np.median(x[lab == k]), np.median(y[lab == k]), str(k), fontsize=9, ha="center", weight="bold")
        for j, name, cmap in [(2, "log_depth", "viridis"), (3, "nuclear_share", "coolwarm")]:
            v = c[name].values[pick]
            lo, hi = np.quantile(v, [0.02, 0.98])
            fig.colorbar(ax[i, j].scatter(x, y, s=size, c=v, cmap=cmap, vmin=lo, vmax=hi, rasterized=True, linewidths=0), ax=ax[i, j], shrink=0.7)
        for j, ttl in enumerate(["sample (cells in random order)", f"clusters (resolution {REF_RES})", "log10 depth of the cell", "nuclear share of the cell's transcripts"]):
            ax[i, j].set_title(f"{nm}: {ttl}"); ax[i, j].set_xticks([]); ax[i, j].set_yticks([])
    fig.suptitle(title, fontsize=14)
    fig.tight_layout()
    fig.savefig(path, dpi=nr.FIG_DPI)
    plt.close(fig)


def overview_figure(comp, agree, path):
    names = [f"{LIST_NAMES[l]}\n{c}" for l, c in zip(comp["list"], comp["correction"])]
    xx, w = np.arange(len(comp)), 0.38
    panels = [("Sample effect: neighbours from the own sample / chance", "neighbours_from_own_sample_over_chance", "same_for_the_null", "data", "null"),
              (f"Variance explained by the first {nr.N_PCS} PCs", f"variance_first_{nr.N_PCS}_pcs_data", f"variance_first_{nr.N_PCS}_pcs_null", "data", "null"),
              (f"Clusters at resolution {REF_RES}", "clusters_data", "clusters_null", "data", "null"),
              ("Spatial pattern: same-cluster tissue neighbours / chance", "spatial_same_cluster_over_chance_data", "spatial_same_cluster_over_chance_null", "data", "null"),
              ("Agreement of the clusters (ARI)", "ari_half_a_half_b", "ari_null_with_data", "half A with half B", "null with data"),
              ("Largest |Spearman| of PC1-10 with a cell covariate", "max_abs_rho_pc_depth", "max_abs_rho_pc_nuclear_share", "depth", "nuclear share"),
              ("Share of the variance between clusters", "eta2_depth_by_cluster", "eta2_nuclear_share_by_cluster", "depth", "nuclear share")]
    fig, ax = plt.subplots(2, 4, figsize=(26, 11))
    for a, (ttl, c1, c2, l1, l2) in zip(ax.ravel(), panels):
        a.bar(xx - w / 2, comp[c1], w, color="#1b9e77", label=l1)
        a.bar(xx + w / 2, comp[c2], w, color="#bbbbbb", label=l2)
        a.set_xticks(xx); a.set_xticklabels(names, fontsize=8); a.set_title(ttl, fontsize=10)
        a.set_ylim(0, a.get_ylim()[1] * 1.15)   # room for the legend above the bars
        a.legend(frameon=False, ncol=2, loc="upper right")
    a = ax.ravel()[-1]
    a.imshow(agree.values, cmap="Blues", vmin=0, vmax=1)
    a.set_xticks(xx); a.set_xticklabels(names, fontsize=7, rotation=45); a.set_yticks(xx); a.set_yticklabels(names, fontsize=7)
    for i in range(len(agree)):
        for j in range(len(agree)):
            a.text(j, i, f"{agree.values[i, j]:.2f}", ha="center", va="center", fontsize=8, color="w" if agree.values[i, j] > 0.5 else "k")
    a.set_title(f"ARI of the clusters of the data between tasks (resolution {REF_RES})", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=nr.FIG_DPI)
    plt.close(fig)


def sample_umaps(tables, title, path):
    """One row per (list, correction): all samples in random order, then one sample in colour over the others."""
    col = sample_colors(next(iter(tables.values()))["sample"].unique())
    fig, ax = plt.subplots(len(tables), 6, figsize=(24, 4 * len(tables)), squeeze=False)
    for i, ((lst, corr), c) in enumerate(tables.items()):
        rng = np.random.default_rng(nr.SEED)
        pick = np.concatenate([rng.choice(ix, min(N_PER_SAMPLE, len(ix)), replace=False) for ix in c.groupby("sample").indices.values()])
        pick = rng.permutation(pick)
        x, y, s_ = c["umap_1"].values[pick], c["umap_2"].values[pick], c["sample"].values[pick]
        ax[i, 0].scatter(x, y, s=0.6, c=[col[v] for v in s_], linewidths=0, rasterized=True)
        ax[i, 0].set_title("all samples, random order", fontsize=10)
        ax[i, 0].set_ylabel(f"{LIST_NAMES[lst]}\n{corr}", fontsize=12)
        for j, s in enumerate(col):
            m = s_ == s
            ax[i, j + 1].scatter(x[~m], y[~m], s=0.4, color="#d9d9d9", linewidths=0, rasterized=True)
            ax[i, j + 1].scatter(x[m], y[m], s=0.8, color=col[s], linewidths=0, rasterized=True)
            ax[i, j + 1].set_title(s, fontsize=10)
        for a in ax[i]:
            a.set_xticks([]); a.set_yticks([])
    fig.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=v, label=k) for k, v in col.items()], loc="upper right", ncol=5, frameon=False)
    fig.suptitle(f"{title}: UMAP by sample ({N_PER_SAMPLE} cells of every sample)", fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    fig.savefig(path, dpi=nr.FIG_DPI)
    plt.close(fig)


def sample_clusters_figure(over, sizes, path):
    """over, sizes: {(list, correction): cluster x sample over-representation, cells per cluster}."""
    fig, ax = plt.subplots(1, len(over), figsize=(4.6 * len(over), 6), squeeze=False)
    fig.subplots_adjust(wspace=0.3)   # room for the cluster labels of the next panel
    for a, (t, o) in zip(ax[0], over.items()):
        im = a.imshow(np.log2(np.maximum(o.values, 1e-3)), cmap="RdBu_r", vmin=-3, vmax=3, aspect="auto")
        a.set_xticks(range(o.shape[1])); a.set_xticklabels(o.columns, rotation=45, fontsize=8)
        a.set_yticks(range(len(o))); a.set_yticklabels([f"{k} ({sizes[t][k] / 1000:.0f}k)" for k in o.index], fontsize=7)
        a.set_title(f"{LIST_NAMES[t[0]]}, {t[1]}", fontsize=10)
    fig.colorbar(im, ax=ax, shrink=0.6, label="log2 (share of the sample in the cluster / share of all cells in the cluster)")
    fig.suptitle(f"Clusters (resolution {REF_RES}) by sample", fontsize=13)
    fig.savefig(path, dpi=nr.FIG_DPI, bbox_inches="tight")
    plt.close(fig)


def substates_figure(substates, n_cells, path):
    narrow = len(nr.LISTS) < 2   # one column of panels: title on two lines, legend below it
    sep = "\n" if narrow else " "
    fig, ax = plt.subplots(len(nr.CORRECTIONS), len(nr.LISTS), figsize=(8 * len(nr.LISTS), 6.5 * len(nr.CORRECTIONS)), sharex=True, sharey=True, squeeze=False)
    for i, corr in enumerate(nr.CORRECTIONS):
        for j, lst in enumerate(nr.LISTS):
            a, d = ax[i, j], substates[(substates["list"] == lst) & (substates["correction"] == corr)]
            rep = d[["jaccard_half_a", "jaccard_half_b"]].min(axis=1)
            a.scatter(rep, d["spatial_over_chance"], s=30 + 600 * np.sqrt(d["cells"] / n_cells), c=[TYPES[x] for x in d["type"]],
                      alpha=0.75, edgecolors=["k" if s else "none" for s in d["solid"]], linewidths=1.5)
            for x, y, r in zip(rep, d["spatial_over_chance"], d.itertuples()):
                a.annotate(f"{r.cluster}: {short(r.class_up or r.class_down) or 'no class'}", (x, y), fontsize=7.5, xytext=(4, 4), textcoords="offset points")
            a.axvline(J_REPEAT, color="grey", ls=":", lw=1); a.axhline(1, color="grey", ls=":", lw=1)
            a.set_yscale("log")
            a.set_title(f"{LIST_NAMES[lst]}, {corr}", fontsize=12)
            a.set_xlabel("repeatable: smaller of the Jaccard overlaps with half A and half B")
            a.set_ylabel("spatial: same-cluster tissue neighbours over chance")
    fig.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=v, label=k, markersize=10) for k, v in TYPES.items()]
               + [plt.Line2D([], [], marker="o", ls="", markerfacecolor="w", markeredgecolor="k", label="solid substate", markersize=10)],
               loc="upper center" if narrow else "upper right", bbox_to_anchor=(0.5, 0.955) if narrow else None, ncol=4, frameon=False)
    fig.suptitle(f"Clusters at resolution {REF_RES}: type, class of the specific markers,{sep}repeatability and spatial pattern (dot area: cells)", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.93 if narrow else 0.97))
    fig.savefig(path, dpi=nr.FIG_DPI)
    plt.close(fig)


def markers_figure(table, markers, S, title, path):
    """Heat map clusters x specific markers (8 cytoplasm-side markers per cluster) of one (list, correction)."""
    up = markers[markers["direction"] == "up"]
    genes = []
    for k in table["cluster"]:
        genes += [g for g in up[up["cluster"] == k]["gene"].values[:8] if g not in genes]
    M = S.loc[table["cluster"].values, genes]
    fig, a = plt.subplots(figsize=(max(14, 0.21 * len(genes)), 1.5 + 0.45 * len(table)))
    v = float(np.quantile(np.abs(M.values), 0.98))
    im = a.imshow(M.values, cmap="RdBu_r", vmin=-v, vmax=v, aspect="auto")
    a.set_xticks(range(len(genes))); a.set_xticklabels(genes, rotation=90, fontsize=6.5)
    a.set_yticks(range(len(table)))
    a.set_yticklabels([f"{r.cluster} ({r.cells / 1000:.0f}k) {r.type}: {short(r.class_up or r.class_down) or 'no class'}" for r in table.itertuples()], fontsize=8)
    fig.colorbar(im, ax=a, shrink=0.7, label="specific shift of the score (cluster mean minus the cluster's lean)")
    a.set_title(title, fontsize=11)
    fig.savefig(path, dpi=nr.FIG_DPI, bbox_inches="tight")
    plt.close(fig)
