"""Diagnostic check of the NCD framework: checks behind the reading of the maps
(plans/ncd_diagnosis.md, section 2.5). Tables only, no figure.

The script does not import the helpers of the map script: every score is computed again from the raw matrices
with its own code (the cell shift by Newton steps, where 1_maps.py uses bisection), so that its first table is an
independent recomputation.

Tables, per sample (OC, CC) and category, for the three single genes and the gene set of step 0:
  recomputation.csv         mean and SD of every measure on the detected cells, against 1_maps/limits.csv
  spatial_structure.csv     neighbour correlation = correlation over cells between a value and its mean over the
                            10 nearest tumor cells; for "detected" the cells with a transcript of the item and
                            their 10 nearest such cells. Given for the detection indicator, and for every measure
                            on all cells and on the detected cells, in the data and in a control in which the
                            compartment of every transcript of the item is drawn at random with the share of its
                            gene (detection unchanged). The control is not given for the measure with the cell
                            baseline, because the cell shift is fitted on the data. For the gene set also the
                            correlation of the absolute score with the number of transcripts of the set.
  by_transcripts.csv        cells grouped by the number of transcripts of the gene set (compartment ignored):
                            cytoplasmic share observed and expected, and the gene-set score with the gene
                            baseline and with gene and cell baseline (weighted by transcripts)
  label_inside_outside.csv  detection and mean score inside and outside the raw-ratio label. Biased by
                            construction: the label was formed from cells in which these genes are cytoplasmic
  summary.txt

Run from this folder:  python 2_checks.py        (local, about 3 min)
Writes output/1_exploration/ncd/diagnostic/2_checks/ (emptied first).
"""
import os
import shutil
import time

import anndata
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", "..", ".."))
DIAG = os.path.join(ROOT, "output", "1_exploration", "ncd", "diagnostic")
OUT = os.path.join(DIAG, "2_checks") + os.sep
LABELS = os.path.join(ROOT, "output", "1_exploration", "ncd", "raw_ratio", "5_annotation", "depth", "annotation",
                      "cell_substates.csv.gz")

SAMPLES = ["OC", "CC"]
LABEL_OF = {"interferon": "Interferon", "differentiation_stress": "Differentiation / stress (EMP1, MXD1)"}
GENE_KEYS = ["1_cytoplasmic_expression", "2_raw_ratio", "3_residual_no_baseline", "4_residual_gene_baseline",
             "5_residual_gene_cell_baseline"]
BASELINES = ["no_baseline", "gene_baseline", "gene_cell_baseline"]
K = 10                    # neighbours
BINS = [(1, 1, "1"), (2, 2, "2"), (3, 4, "3 to 4"), (5, 9, "5 to 9"), (10, 10 ** 9, "10 or more")]
SEED = 0
L_MAX = np.log2(10.0)


def load(sample):
    """Counts (csc, cells x coding genes), cytoplasmic depth, gene names, coordinates and raw-ratio labels of the
    tumor cells with a nuclear transcript."""
    processed = os.path.join(ROOT, "data", f"Xenium_5K_{sample}", "processed_data")
    genes = np.load(os.path.join(processed, "gene_ids.npy"), allow_pickle=True).astype(str)
    cells = np.load(os.path.join(processed, "cell_ids.npy"), allow_pickle=True).astype(str)
    Xc = sparse.load_npz(os.path.join(processed, "cytoplasmic_expression_matrix.npz")).tocsr().astype(np.float64)
    Xn = sparse.load_npz(os.path.join(processed, "nuclear_expression_matrix.npz")).tocsr().astype(np.float64)
    keep = np.asarray(Xn.sum(axis=1)).ravel() > 0
    depth = np.asarray(Xc.sum(axis=1)).ravel()[keep]
    biotype = pd.read_csv(os.path.join(ROOT, "data", "_utils", "gene_biotype.csv"))
    coding = np.isin(genes, biotype.loc[biotype["biotype"] == "protein_coding", "gene"].astype(str))
    Xc, Xn, genes, cells = Xc[keep][:, coding].tocsc(), Xn[keep][:, coding].tocsc(), genes[coding], cells[keep]
    ad = anndata.read_h5ad(os.path.join(ROOT, "data", f"Xenium_5K_{sample}", "intermediate_data", "adata.h5ad"),
                           backed="r")
    obs = ad.obs[["cell_id", "global_x", "global_y"]].copy()
    ad.file.close()
    obs["cell_id"] = obs["cell_id"].astype(str)
    xy = obs.set_index("cell_id").reindex(cells).values.astype(np.float64)
    lab = pd.read_csv(LABELS, usecols=["sample", "cell_id", "label"], dtype=str)
    lab = lab[lab["sample"] == sample].set_index("cell_id")["label"].reindex(cells).values
    assert not np.isnan(xy).any() and not pd.isna(lab).any()
    return Xc, Xn, depth, genes, xy, lab


def newton_shift(Xc, Xn, b):
    """Cell shift a_i with sum_g (c - t * expit(b_g + a_i)) = 0, by damped Newton steps."""
    T = (Xc + Xn).tocoo()
    row, t, bg = T.row, T.data, b[T.col]
    n = Xc.shape[0]
    C = np.asarray(Xc.sum(axis=1)).ravel()
    a = np.zeros(n)
    for _ in range(60):
        p = 1 / (1 + np.exp(-(bg + a[row])))
        f = C - np.bincount(row, t * p, n)
        slope = np.bincount(row, t * p * (1 - p), n)
        a = np.clip(a + np.clip(f / np.maximum(slope, 1e-12), -1, 1), -12, 12)
    return a


def log_ratio(c, n):
    """L of the raw-ratio analysis, elementwise."""
    out = np.zeros(c.shape)
    both = (c > 0) & (n > 0)
    out[both] = np.clip(np.log2(c[both] / n[both]), -L_MAX, L_MAX)
    out[(c > 0) & (n == 0)] = L_MAX
    out[(c == 0) & (n > 0)] = -L_MAX
    return out


def standardised(e, v):
    out = np.zeros(e.shape)
    ok = v > 1e-12
    out[ok] = e[ok] / np.sqrt(v[ok])
    return out


def all_scores(C, T, depth, shares):
    """Scores of the genes (cells x genes) and of the gene set, from cytoplasmic counts C and totals T.
    shares: dict baseline -> cells x genes matrix of expected cytoplasmic shares.
    Returns genes: dict key -> cells x genes; gene set: dict key -> cells."""
    size = np.maximum(depth, 1.0)
    L = log_ratio(C, T - C)
    gene = {GENE_KEYS[0]: np.log1p(1e4 * C / size[:, None]), GENE_KEYS[1]: L}
    gset = {GENE_KEYS[0]: np.log1p(1e4 * C.sum(axis=1) / size), GENE_KEYS[1]: L.mean(axis=1)}
    for key, name in zip(GENE_KEYS[2:], BASELINES):
        pi = shares[name]
        e, v = C - T * pi, T * pi * (1 - pi)
        z = standardised(e, v)
        m = (v > 1e-12).sum(axis=1)
        gene[key] = z
        gset[key + "_weighted"] = standardised(e.sum(axis=1), v.sum(axis=1))
        gset[key + "_equal"] = np.where(m > 0, z.sum(axis=1) / np.sqrt(np.maximum(m, 1)), 0.0)
        gset["e_" + name], gset["v_" + name] = e.sum(axis=1), v.sum(axis=1)
    return gene, gset


def neighbour_correlation(value, xy, index=None, neighbours=None):
    """Correlation between a value and its mean over the K nearest cells. index: restrict to these cells (their
    neighbours are then sought among them); neighbours: precomputed neighbour table for all cells."""
    if index is None:
        return float(np.corrcoef(value, value[neighbours].mean(axis=1))[0, 1])
    if len(index) <= K + 1:
        return np.nan
    v = value[index]
    _, nb = cKDTree(xy[index]).query(xy[index], k=K + 1)
    return float(np.corrcoef(v, v[nb[:, 1:]].mean(axis=1))[0, 1])


def main():
    t0 = time.time()
    if os.path.isdir(OUT):
        shutil.rmtree(OUT)
    os.makedirs(OUT)
    rng = np.random.default_rng(SEED)
    gene_sets = pd.read_csv(os.path.join(DIAG, "0_genes", "gene_sets.csv"))
    limits = pd.read_csv(os.path.join(DIAG, "1_maps", "limits.csv")).set_index(["sample", "category", "item", "measure"])
    recomputation, structure, bins, labels, notes = [], [], [], [], []
    for s in SAMPLES:
        Xc, Xn, depth, genes, xy, lab = load(s)
        pos = {g: i for i, g in enumerate(genes)}
        cg, ng = np.asarray(Xc.sum(axis=0)).ravel(), np.asarray(Xn.sum(axis=0)).ravel()
        pi_g = cg / np.maximum(cg + ng, 1)
        pi_0 = cg.sum() / (cg.sum() + ng.sum())
        with np.errstate(divide="ignore", invalid="ignore"):
            b = np.nan_to_num(np.clip(np.log(cg / ng), -15, 15))
        a = newton_shift(Xc, Xn, b)
        _, nb = cKDTree(xy).query(xy, k=K + 1)
        nb = nb[:, 1:]
        notes.append(f"{s}: {len(xy)} cells; pi_0 {pi_0:.4f}; cell shift median {np.median(a):+.3f}")
        for cat, label in LABEL_OF.items():
            pick = gene_sets[(gene_sets["sample"] == s) & (gene_sets["category"] == cat)].sort_values("rank_in_sample")
            names = list(pick["gene"])
            single = list(pick.loc[pick["drawn_singly"], "gene"])
            cols = [pos[g] for g in names]
            C = Xc[:, cols].toarray()
            T = C + Xn[:, cols].toarray()
            shares = {"no_baseline": np.full(C.shape, pi_0),
                      "gene_baseline": np.broadcast_to(pi_g[cols], C.shape),
                      "gene_cell_baseline": 1 / (1 + np.exp(-(b[cols][None, :] + a[:, None])))}
            gene, gset = all_scores(C, T, depth, shares)
            C_control = rng.binomial(T.astype(np.int64), pi_g[cols][None, :]).astype(np.float64)
            gene_control, gset_control = all_scores(C_control, T, depth, shares)
            inside = lab == label
            n_tx = T.sum(axis=1)

            items = [(g, T[:, names.index(g)] > 0, {k: gene[k][:, names.index(g)] for k in GENE_KEYS},
                      {k: gene_control[k][:, names.index(g)] for k in GENE_KEYS}, T[:, names.index(g)])
                     for g in single]
            set_keys = GENE_KEYS[:2] + [k + w for w in ("_weighted", "_equal") for k in GENE_KEYS[2:]]
            items.append(("gene_set", n_tx > 0, {k: gset[k] for k in set_keys},
                          {k: gset_control[k] for k in set_keys}, n_tx))
            for item, detected, values, control, tx in items:
                idx = np.flatnonzero(detected)
                indicator = detected.astype(np.float64)
                common = {"sample": s, "category": cat, "item": item}
                for key, v in values.items():
                    ref = limits.loc[(s, cat, item, key)]
                    recomputation.append({**common, "measure": key, "mean_detected": v[idx].mean(),
                                          "sd_detected": v[idx].std(), "mean_in_limits_csv": ref["mean_detected"],
                                          "sd_in_limits_csv": ref["sd_detected"],
                                          "largest_difference": max(abs(v[idx].mean() - ref["mean_detected"]),
                                                                    abs(v[idx].std() - ref["sd_detected"]))})
                    with_control = "gene_cell_baseline" not in key
                    vc = control[key]
                    structure.append({
                        **common, "measure": key, "detection_rate": detected.mean(),
                        "share_one_transcript": float((tx[idx] == 1).mean()),
                        "nc_detection_indicator": neighbour_correlation(indicator, xy, neighbours=nb),
                        "nc_all_cells": neighbour_correlation(v, xy, neighbours=nb),
                        "nc_all_cells_control": neighbour_correlation(vc, xy, neighbours=nb) if with_control else np.nan,
                        "nc_detected_cells": neighbour_correlation(v, xy, index=idx),
                        "nc_detected_cells_control": neighbour_correlation(vc, xy, index=idx) if with_control else np.nan,
                        "abs_score_vs_transcripts": float(np.corrcoef(np.abs(v[idx]), tx[idx])[0, 1])
                        if item == "gene_set" else np.nan})
                    labels.append({**common, "measure": key, "cells_in_label": int(inside.sum()),
                                   "detection_in_label": detected[inside].mean(),
                                   "detection_outside": detected[~inside].mean(),
                                   "mean_detected_in_label": v[detected & inside].mean(),
                                   "mean_detected_outside": v[detected & ~inside].mean()})
            for lo, hi, name in BINS:
                m = (n_tx >= lo) & (n_tx <= hi)
                if m.sum() < 50:
                    continue
                row = {"sample": s, "category": cat, "transcripts_of_the_set": name, "cells": int(m.sum()),
                       "cytoplasmic_share_observed": C[m].sum() / T[m].sum(), "mean_cell_shift": a[m].mean()}
                for name_b in BASELINES[1:]:
                    e, v = gset["e_" + name_b][m], gset["v_" + name_b][m]
                    z = e / np.sqrt(v)
                    row.update({f"share_expected_{name_b}": (C[m].sum() - e.sum()) / T[m].sum(),
                                f"score_mean_{name_b}": z.mean(), f"score_sd_{name_b}": z.std(),
                                f"delta_{name_b}": e.sum() / v.sum()})
                bins.append(row)
            notes.append(f"{s} {cat}: label '{label}' {int(inside.sum())} cells; mean cell shift in the label "
                         f"{a[inside].mean():+.3f}, outside {a[~inside].mean():+.3f}; transcripts of the set per cell "
                         f"in the label {n_tx[inside].mean():.2f}, outside {n_tx[~inside].mean():.2f}")
            print(f"{s} {cat}: done, {time.time() - t0:.0f} s", flush=True)

    recomputation, structure = pd.DataFrame(recomputation), pd.DataFrame(structure)
    bins, labels = pd.DataFrame(bins), pd.DataFrame(labels)
    recomputation.to_csv(OUT + "recomputation.csv", index=False)
    structure.to_csv(OUT + "spatial_structure.csv", index=False)
    bins.to_csv(OUT + "by_transcripts.csv", index=False)
    labels.to_csv(OUT + "label_inside_outside.csv", index=False)

    def text(table):
        return table.to_string(index=False, float_format=lambda x: f"{x:.3f}")

    lines = ["Diagnostic check: checks behind the reading of the maps (plans/ncd_diagnosis.md, 2.5)",
             "", *notes, "",
             f"Recomputation against 1_maps/limits.csv: {len(recomputation)} rows, largest difference "
             f"{recomputation['largest_difference'].max():.1e}",
             "", f"Spatial structure (neighbour correlation over the {K} nearest cells; control = compartments drawn "
             "at random, not given for the cell baseline):", text(structure),
             "", "Gene-set score by the number of transcripts of the set in the cell:", text(bins),
             "", "Inside and outside the raw-ratio label (biased by the selection of the label):", text(labels)]
    with open(OUT + "summary.txt", "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines[:8]))
    print(f"total {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
