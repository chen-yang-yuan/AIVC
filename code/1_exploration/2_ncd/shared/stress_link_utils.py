"""Helpers of step 6 of both NCD analyses (6_stress.py in pseudo_ratio/ and raw_ratio/;
plans/ncd_pseudo_ratio_exploration.md, section 5.7, and plans/ncd_raw_ratio_exploration.md, section 6.6): the link of
the NCD substates to tumor stress. The labels, the embedding and the output folder are those of the active analysis
(nr.use_score, called by a raw-ratio script before this module is imported). The statistics and the figure helpers are those of the stress analysis of the cytoplasmic substates
(1_cytoplasmic/stress_utils.py and stress_figures.py, imported and not changed); this module holds what is inline
code in 1_cytoplasmic/6_stress_substates.ipynb (the loops over axes and labels, the information analysis, the
summaries), the reading of the inputs for the cells of the NCD analysis, and the figures with more than three series.

Two differences from the notebook:
  - block_resamples draws the spatial blocks within each sample. stress_utils.block_resample pools the blocks of
    all samples (it reads the sample as the text before the first "_" of the block id, which is "Xenium" for every
    block). The reference labels of step 6 go through block_resamples too.
  - every figure is saved at ncd_ratio_utils.FIG_DPI (force_dpi), also those of stress_figures.py.
"""
import os
import sys

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from anndata.io import read_elem
from matplotlib.figure import Figure

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "1_cytoplasmic"))
import stress_figures as sf
import stress_utils as st

import annotation_utils as au
import ncd_ratio_utils as nr

STEP = "6_stress"
B_BOOT = 100                    # block-bootstrap resamples (200 um tiles, drawn within sample)
B_BOOT_QUICK = 10
N_FOLDS = 5                     # spatial-block folds of the cross-validation
EXCLUDED = ["Low depth"]        # labels left out of the association measures, as in the cytoplasmic analysis (a label of the
                                # pseudo-count analysis and a substate of the reference labels; no label of the raw-ratio analysis)
N_HEADLINE = 3                  # spatial figures: the pairs reproducible within sample with the largest |log2 OR|, one per label
N_FOREST = 16
MIN_ABS = 0.5                   # reproducible: |log2 OR| or |log2 enrichment| above this, CI excludes 0,
MIN_SAME = 3                    # and the same sign in at least this many samples
MIN_CELLS_SIGN = 20             # a sample counts for the sign only with at least this many cells of the label (the
                                # continuity correction gives a label that is absent from a sample a sign as well)
STRESS_DIR = "../../../../output/1_exploration/stress/stress_axes/"
POOLED = {"cyto": "../../../../output/1_exploration/pooled_sample_corrected/",
          "nuc": "../../../../output/1_exploration/pooled_sample_corrected_nuclear/"}
OBJ = {"cyto": POOLED["cyto"] + "adata_pooled_cytoplasmic_embedded.h5ad",
       "nuc": POOLED["nuc"] + "adata_pooled_nuclear_embedded.h5ad"}
REF_NAME = {"cyto": "cytoplasmic", "nuc": "nuclear"}

AX = list(st.AXES)
AXIS_SET = {a: st.axis_set(a) for a in AX}                   # env | signature | other
AX_ENV = [a for a in AX if AXIS_SET[a] == "env"]
AX_SIG = list(st.EXPR_SIG)
AX_OTHER = [a for a in AX if AXIS_SET[a] == "other"]
AX_ORDER = AX_ENV + AX_SIG + AX_OTHER                        # row order of every axis table and heat map
ROW_BREAKS = [len(AX_ENV), len(AX_ENV) + len(AX_SIG)]
MORPHOLOGY = ["cell_area", "nucleus_ratio"]                  # cell-shape axes: cell area follows depth and the nucleus ratio the
AX_ENV_SPATIAL = [a for a in AX_ENV if a not in MORPHOLOGY]  # nuclear share of the transcripts; summaries are also given without them
AXSETS = [("env", AX_ENV), ("env without cell shape", AX_ENV_SPATIAL), ("signature", AX_SIG)]
AX_NAMES = [f"{a} [{AXIS_SET[a]}]" for a in AX_ORDER]
STRESS_LABELLINGS = ["stress_env", "stress_expr"]
STRESS_TITLES = {"stress_env": "environmental archetype (expression-free)", "stress_expr": "expression archetype (signature scores)"}
BOX_AXES = ["vascular_dist", "vascular_n100", "n_cells_30um", "tumor_frac", "tcell_n50", "k_cytotoxic", "fibroblast_dist", "cell_area",
            "hypoxia", "ifng", "tnfa_nfkb", "heat_shock", "sg_markers", "granule_count", "granule_sg_transcripts"]
AXIS_TITLES = {
    "vascular_dist": "distance to nearest endothelial cell (um)", "vascular_n100": "endothelial cells within 100 um",
    "crowding": "crowding (1 / mean distance to 10 nearest cells)", "n_cells_30um": "cells within 30 um",
    "tumor_frac": "tumor fraction within 50 um", "nontumor_dist": "distance to nearest non-tumor cell (um)",
    "tcell_n50": "T cells within 50 um", "tcell_dist": "distance to nearest T cell (um)",
    "tcell_gzm_kernel": "GZM-weighted T-cell kernel", "immune_n50": "immune cells within 50 um",
    "myeloid_n50": "myeloid cells within 50 um", "myeloid_dist": "distance to nearest myeloid cell (um)",
    "fibroblast_n50": "fibroblasts within 50 um", "fibroblast_dist": "distance to nearest fibroblast (um)",
    "cell_area": "cell area (um2)", "nucleus_ratio": "nucleus / cell area", "k_vascular": "vascular marker kernel (label-free)",
    "k_cytotoxic": "cytotoxic marker kernel (label-free)", "k_myeloid": "myeloid marker kernel (label-free)",
    "k_stromal": "stromal marker kernel (label-free)", "hypoxia": "HALLMARK_HYPOXIA score",
    "heat_shock": "heat-shock (11 HSP) score", "tnfa_nfkb": "TNFA/NFKB score", "ifng": "IFNG response score",
    "sg_markers": "SG-marker score", "hypoxia_tf": "8-TF hypoxia rule", "granule_count": "granules per cell (log1p)",
    "granule_sg_transcripts": "SG transcripts in granules (log1p)"}
# Feature sets of the information analysis: the PCs of the NCD embedding of one correction, of the nuclear and of the
# cytoplasmic expression embedding (same cells), nuclear + NCD, and nuclear + cytoplasmic as the benchmark of the gain.
FEATURES = {"ncd": "NCD score", "nuc": "nuclear expression", "cyto": "cytoplasmic expression", "nuc_ncd": "nuclear expression + NCD score",
            "nuc_cyto": "nuclear + cytoplasmic expression"}
FEATURE_COLORS = {"ncd": "#e7298a", "nuc": "#1b9e77", "cyto": "#d95f02", "nuc_ncd": "#7570b3", "nuc_cyto": "#a6761d"}
LABELLING_COLORS = {"zscore": "#e7298a", "depth": "#7570b3", "cyto": "#d95f02", "nuc": "#1b9e77"}
LABELLING_NAMES = {"zscore": "NCD labels, zscore", "depth": "NCD labels, depth", "cyto": "cytoplasmic substates", "nuc": "nuclear substates"}


def grp_names(ax):
    return ("Away", "Close") if st.AXES[ax][1] == "count" else st.GROUP_NAMES.get(ax, ("Low", "Mid", "High"))


def top_low(ax):
    g = grp_names(ax)
    return g[-1], g[0]


def force_dpi():
    """Every figure saved from here on has FIG_DPI, whatever the dpi argument (stress_figures.py passes 200)."""
    if getattr(Figure.savefig, "_ncd_forced", False):
        return
    plain = Figure.savefig

    def savefig(self, *args, **kwargs):
        kwargs["dpi"] = nr.FIG_DPI
        return plain(self, *args, **kwargs)

    savefig._ncd_forced = True
    Figure.savefig = savefig


def register_labels(order, colors):
    """Order and colours of the labels drawn by stress_figures.py (its own vocabulary is that of the expression
    substates; names outside it would get colours that change between runs)."""
    sf.LABEL_ORDER, sf.LABEL_COLORS = list(order), dict(colors)


# ---------------------------------------------------------------------------------------------------- inputs
def load_stress(cells):
    """Stress table of the cells of the NCD analysis, in their order: the cached per-cell table of the stress
    analysis (axes, pooled z, groups, 200 um block) with the two stress labellings. Also returns the row of every
    cell in the cached table, which is the row order of the pooled expression objects."""
    key = ("Xenium_5K_" + cells["sample"].astype(str) + "|" + cells["cell_id"].astype(str)).values
    tab = pd.read_csv(STRESS_DIR + "stress_scores.csv", low_memory=False)
    sub = pd.read_csv(STRESS_DIR + "stress_subtypes.csv", usecols=["key"] + STRESS_LABELLINGS)
    assert (tab["key"].values == sub["key"].values).all(), "stress_scores.csv and stress_subtypes.csv differ in their rows"
    tab[STRESS_LABELLINGS] = sub[STRESS_LABELLINGS].values
    pos = pd.Series(np.arange(len(tab)), index=tab["key"].values).reindex(key)
    assert pos.notna().all(), f"{int(pos.isna().sum())} cells of the NCD analysis have no row in the stress table"
    pos = pos.values.astype(int)
    return tab.iloc[pos].reset_index(drop=True), pos, len(tab)


def reference_labels(comp, keys):
    """Cluster and label of the pooled sample-corrected expression substates (cyto or nuc) for the cells `keys`."""
    ann = pd.read_csv(POOLED[comp] + "annotation/cell_subtypes_pooled.csv", usecols=["sample", "cell_id", "subtype_louvain_pooled", "subtype_label_pooled"])
    ann.index = ann["sample"] + "|" + ann["cell_id"]
    ann = ann.reindex(keys)
    assert ann["subtype_label_pooled"].notna().all()
    return ann["subtype_label_pooled"].values.astype(object), ann["subtype_louvain_pooled"].values


def reference_embedding(comp, pos, n_all, keys):
    """Standardised PCs and neighbour graph of the pooled expression object, for the cells at rows `pos`."""
    with h5py.File(OBJ[comp]) as f:
        obs = read_elem(f["obs"])[["sample", "cell_id"]]
        assert len(obs) == n_all and ((obs["sample"].astype(str) + "|" + obs["cell_id"].astype(str)).values[pos] == keys).all(), \
            f"rows of the {comp} object differ from the stress table"
        pcs = f["obsm/X_pca"][...].astype(np.float64)[pos]
        graph = read_elem(f["obsp/connectivities"]).tocsr()[pos][:, pos]
    return st.standardize(pcs), graph


# ---------------------------------------------------------------------------------------------------- resampling
def block_resamples(blocks, sample_codes, n_boot, rng):
    """Index arrays of n_boot spatial block bootstrap resamples: blocks drawn with replacement within each sample."""
    codes, uniq = pd.factorize(blocks)
    order = np.argsort(codes, kind="stable")
    bounds = np.searchsorted(codes[order], np.arange(len(uniq) + 1))
    sample_of_block = np.zeros(len(uniq), dtype=int)
    sample_of_block[codes] = sample_codes
    strata = [np.where(sample_of_block == s)[0] for s in np.unique(sample_codes)]
    out = []
    for _ in range(n_boot):
        draw = np.concatenate([rng.choice(bl, size=len(bl), replace=True) for bl in strata])
        out.append(np.concatenate([order[bounds[b]:bounds[b + 1]] for b in draw]))
    return out


def subset_boot(boot_idx, keep):
    """The resamples restricted to the cells of `keep`, as indices into the kept cells."""
    pos = np.full(len(keep), -1)
    pos[np.where(keep)[0]] = np.arange(keep.sum())
    out = []
    for idx in boot_idx:
        i = pos[idx]
        out.append(i[i >= 0])
    return out


# ---------------------------------------------------------------------------------------------------- labels and stress
def r2_beyond_covariates(Y, sample_codes, label_codes, C):
    """R2(Y ~ sample + covariates within sample + label) - R2(Y ~ sample + covariates within sample)."""
    Ds = st.dummies(sample_codes)
    base = np.hstack([Ds] + [Ds * C[:, [j]] for j in range(C.shape[1])]).astype(np.float64)
    return st.r2_matrix(Y, np.hstack([base, st.dummies(label_codes)[:, 1:]])) - st.r2_matrix(Y, base)


def stratified_enrichment(a, b, sample_codes):
    """log2(observed / expected) of every pair of labels of a and b, with the expected count summed over the samples
    (independence within each sample), 0.5 continuity correction. Rows: labels of a, columns: labels of b."""
    tab = pd.crosstab(a, b)
    exp = np.zeros(tab.shape)
    for s in np.unique(sample_codes):
        t = pd.crosstab(a[sample_codes == s], b[sample_codes == s]).reindex(index=tab.index, columns=tab.columns, fill_value=0).values
        exp += np.outer(t.sum(axis=1), t.sum(axis=0)) / t.sum()
    return np.log2((tab + 0.5) / (exp + 0.5))


def analyse_labels(lab, clu, D, label_order, types=None):
    """Parts A and B and the stress subtypes for one labelling of the cells (notebook cell 10). D: the shared data
    (stress, Z, Z_filled, sample_codes, sample_levels, boot_idx, covariates). Returns the tables and what the
    figures need."""
    stress, Z, Zf, sc, levels = D["stress"], D["Z"], D["Z_filled"], D["sample_codes"], D["sample_levels"]
    keep = ~np.isin(lab, EXCLUDED)
    lab_codes, lab_levels = pd.factorize(lab[keep])
    label_order = [l for l in label_order if l in set(lab_levels)]
    assert set(label_order) == set(lab_levels), "label order does not cover the labels"
    bk = subset_boot(D["boot_idx"], keep)
    sc_k = sc[keep]
    types = types or {}
    pos_ax = {a: j for j, a in enumerate(AX)}
    cols = [pos_ax[a] for a in AX_ORDER]

    # A: profile
    med = pd.DataFrame(Z[keep], columns=AX).groupby(lab[keep]).median().T.reindex(AX_ORDER)[label_order]
    share_high = pd.DataFrame({l: [np.mean(stress.loc[keep & (lab == l), f"grp_{a}"].values == top_low(a)[0]) for a in AX_ORDER]
                               for l in label_order}, index=AX_ORDER)
    r2 = st.r2_beyond_sample(Zf[keep], sc_k, lab_codes)
    r2_boot = np.array([st.r2_beyond_sample(Zf[keep][idx], sc_k[idx], lab_codes[idx]) for idx in bk])
    r2_cov = r2_beyond_covariates(Zf[keep], sc_k, lab_codes, D["covariates"][keep])
    eps = np.array([st.epsilon2(Z[keep][:, j], lab_codes) for j in range(len(AX))])
    prof = med.copy()
    prof.insert(0, "axis_set", [AXIS_SET[a] for a in AX_ORDER])
    prof.insert(1, "r2_beyond_sample", r2[cols])
    prof.insert(2, "r2_ci_low", np.percentile(r2_boot, 2.5, axis=0)[cols])
    prof.insert(3, "r2_ci_high", np.percentile(r2_boot, 97.5, axis=0)[cols])
    prof.insert(4, "r2_beyond_sample_depth_nuclear_share", r2_cov[cols])
    prof.insert(5, "epsilon2", eps[cols])
    prof.index.name = "axis"

    # B: groups against labels
    ax_rows, lab_rows = [], []
    for a in AX_ORDER:
        grp = stress[f"grp_{a}"].values
        top, low = top_low(a)
        m = keep & np.isin(grp, [top, low])
        excl = [l for l, axes_ in st.LABEL_AXIS_EXCLUSIONS.items() if a in axes_ and l in set(lab_levels)]
        if excl:
            m &= ~np.isin(lab, excl)
        high = grp[m] == top
        lc, ll = pd.factorize(lab[m])
        cc = pd.factorize(clu[m])[0]
        ax_rows.append({"axis": a, "axis_set": AXIS_SET[a], "n_cells": int(m.sum()), "excluded_labels": ";".join(excl),
                        "cramers_v_label": st.cramers_v(lc, high), "ami_label": st.ami(lc, high),
                        "cramers_v_cluster": st.cramers_v(cc, high), "ami_cluster": st.ami(cc, high)})
        pooled_or = st.log2_or_table(lc, high, len(ll))
        mh = st.mantel_haenszel_log2_or(lc, high, sc[m], len(ll))
        per_s = np.full((len(ll), len(levels)), np.nan)
        for si in range(len(levels)):
            ms = sc[m] == si
            if high[ms].sum() > 0 and (~high[ms]).sum() > 0:
                per_s[:, si] = st.log2_or_table(lc[ms], high[ms], len(ll))
                per_s[np.bincount(lc[ms], minlength=len(ll)) < MIN_CELLS_SIGN, si] = np.nan
        boots = np.array([st.log2_or_table(lc[idx], high[idx], len(ll)) for idx in subset_boot(D["boot_idx"], m)])
        lo, hi = np.percentile(boots, 2.5, axis=0), np.percentile(boots, 97.5, axis=0)
        for k, l in enumerate(ll):
            same = int(np.sum(np.sign(per_s[k][np.isfinite(per_s[k])]) == np.sign(pooled_or[k])))
            lab_rows.append({"axis": a, "axis_set": AXIS_SET[a], "label": l, "label_type": types.get(l, ""), "high_group": top,
                             "log2_or_pooled": pooled_or[k], "ci_low": lo[k], "ci_high": hi[k], "log2_or_mh": mh[k],
                             **{f"log2_or_{levels[si]}": per_s[k, si] for si in range(len(levels))}, "n_samples_same_sign": same,
                             "reproducible": bool(abs(pooled_or[k]) > MIN_ABS and same >= MIN_SAME and (lo[k] > 0 or hi[k] < 0))})
    corr_axis, corr_label = pd.DataFrame(ax_rows).set_index("axis"), pd.DataFrame(lab_rows)
    # the pooled odds ratio of a label that sits in one sample is a difference between samples: the stricter flag
    # also asks for the sample-stratified odds ratio
    corr_label["reproducible_within_sample"] = (corr_label["reproducible"] & (corr_label["log2_or_mh"].abs() > MIN_ABS)
                                                & (np.sign(corr_label["log2_or_mh"]) == np.sign(corr_label["log2_or_pooled"])))

    # stress subtypes
    conts, longs, srows = {}, [], []
    for name in STRESS_LABELLINGS:
        b = stress[name].values.astype(object)
        cont, long, smm = st.label_correspondence(lab[keep], b[keep], bk, sc_k, levels, min_abs=MIN_ABS, min_same=MIN_SAME)
        cont = cont.reindex(index=label_order, columns=sf.ordered(b[keep]))
        n_ls = pd.crosstab(lab[keep], sc_k).reindex(columns=range(len(levels)), fill_value=0)
        e_cols = [f"log2_enr_{s}" for s in levels]
        for si, c in enumerate(e_cols):          # samples with too few cells of the label do not count for the sign
            long.loc[long["substate"].map(n_ls[si]).values < MIN_CELLS_SIGN, c] = np.nan
        E = long[e_cols].values
        long["n_samples_same_sign"] = (np.isfinite(E) & (E != 0) & (np.sign(E) == np.sign(long[["log2_enrichment"]].values))).sum(axis=1)
        long["reproducible"] = (long["log2_enrichment"].abs() > MIN_ABS) & (long["n_samples_same_sign"] >= MIN_SAME) & ((long["ci_low"] > 0) | (long["ci_high"] < 0))
        # as for the odds ratios: the enrichment against the expectation within sample
        strat = stratified_enrichment(lab[keep], b[keep], sc_k)
        long["log2_enrichment_stratified"] = [strat.loc[i, j] for i, j in zip(long["substate"], long["stress_subtype"])]
        long["reproducible_within_sample"] = (long["reproducible"] & (long["log2_enrichment_stratified"].abs() > MIN_ABS)
                                              & (np.sign(long["log2_enrichment_stratified"]) == np.sign(long["log2_enrichment"])))
        long.insert(0, "stress_labelling", name)
        long.insert(2, "label_type", long["substate"].map(types).fillna(""))
        longs.append(long)
        conts[name] = (cont, long)
        rep = long[long["reproducible_within_sample"]]
        best = rep.reindex(rep["log2_enrichment_stratified"].abs().sort_values(ascending=False).index).head(1)
        srows.append({"stress_labelling": name, "n_stress_subtypes": cont.shape[1],
                      "cramers_v": smm["cramers_v"], "v_ci_low": smm["v_ci_low"], "v_ci_high": smm["v_ci_high"],
                      "ami": smm["ami"], "ami_ci_low": smm["ami_ci_low"], "ami_ci_high": smm["ami_ci_high"],
                      "cramers_v_cluster": st.cramers_v(clu[keep], b[keep]), "ami_cluster": st.ami(clu[keep], b[keep]),
                      "n_reproducible": int(long["reproducible"].sum()), "n_reproducible_within_sample": int(len(rep)),
                      "strongest_pair": "" if best.empty else f"{best['substate'].iloc[0]} x {best['stress_subtype'].iloc[0]} "
                                                                  f"(log2 enr within sample {best['log2_enrichment_stratified'].iloc[0]:+.2f})"})
    stress_long, stress_summ = pd.concat(longs, ignore_index=True), pd.DataFrame(srows)

    # signal strength per approach and axis set
    sig = []
    for vname, axset in AXSETS:
        ca, cl = corr_axis.loc[axset], corr_label[corr_label["axis"].isin(axset)]
        rep = cl[cl["reproducible"]]
        best = rep.reindex(rep["log2_or_pooled"].abs().sort_values(ascending=False).index).head(1)
        sig.append({"approach": "1: stress groups across labels", "axis_set": vname, "n_items": len(axset),
                    "max_V": ca["cramers_v_label"].max(), "median_V": ca["cramers_v_label"].median(),
                    "max_AMI": ca["ami_label"].max(), "median_AMI": ca["ami_label"].median(),
                    "max_R2_beyond_sample": prof.loc[axset, "r2_beyond_sample"].max(), "median_R2_beyond_sample": prof.loc[axset, "r2_beyond_sample"].median(),
                    "median_R2_beyond_sample_depth_nuclear_share": prof.loc[axset, "r2_beyond_sample_depth_nuclear_share"].median(),
                    "n_reproducible": int(len(rep)), "n_reproducible_within_sample": int(rep["reproducible_within_sample"].sum()),
                    "strongest": "" if best.empty else f"{best['label'].iloc[0]} x {best['axis'].iloc[0]} (log2 OR {best['log2_or_pooled'].iloc[0]:+.2f})"})
    for r in stress_summ.itertuples():
        sig.append({"approach": "2: stress subtypes", "axis_set": r.stress_labelling, "n_items": 1, "max_V": r.cramers_v, "median_V": r.cramers_v,
                    "max_AMI": r.ami, "median_AMI": r.ami, "n_reproducible": r.n_reproducible,
                    "n_reproducible_within_sample": r.n_reproducible_within_sample, "strongest": r.strongest_pair})
    return {"keep": keep, "label_order": label_order, "profile": prof, "med": med, "share_high": share_high, "corr_axis": corr_axis,
            "corr_label": corr_label, "conts": conts, "stress_long": stress_long, "stress_summ": stress_summ, "signal": pd.DataFrame(sig)}


def write_label_tables(res, out, prefix=""):
    res["profile"].to_csv(out + prefix + "profile.csv")
    res["corr_axis"].to_csv(out + prefix + "correspondence_axes.csv")
    res["corr_label"].to_csv(out + prefix + "correspondence_labels.csv", index=False)
    for name in STRESS_LABELLINGS:
        res["conts"][name][0].to_csv(out + prefix + f"contingency_{name}.csv")
    res["stress_long"].to_csv(out + prefix + "stress_subtype_correspondence.csv", index=False)
    res["stress_summ"].to_csv(out + prefix + "stress_subtype_summary.csv", index=False)
    res["signal"].to_csv(out + prefix + "signal_strength.csv", index=False)


def class_correlation(scores, D):
    """Part D: Spearman correlation of every class score with every axis, pooled, partial on sample, per sample."""
    S, Z, sc, levels = scores.values.astype(np.float64), D["Z"], D["sample_codes"], D["sample_levels"]
    M = {"pooled": st.spearman_matrix(S, Z, None), "partial": st.spearman_matrix(S, Z, sc)}
    for si, s in enumerate(levels):
        M[s] = st.spearman_matrix(S[sc == si], Z[sc == si], None)
    rows = [{"class": c, "axis": a, "axis_set": AXIS_SET[a], "rho_pooled": M["pooled"][i, AX.index(a)], "rho_partial": M["partial"][i, AX.index(a)],
             **{f"rho_{s}": M[s][i, AX.index(a)] for s in levels}} for i, c in enumerate(scores.columns) for a in AX_ORDER]
    return pd.DataFrame(rows), M["partial"][:, [AX.index(a) for a in AX_ORDER]]


# ---------------------------------------------------------------------------------------------------- information
def information(features, D):
    """Part C for the feature sets `features` (name -> standardised matrix): ridge on the PCs, out-of-fold over the
    spatial-block folds and over the samples (R2 and AUROC of High against Low), the same for the axes standardised
    within sample (block folds), and the block-fold R2 within the deciles of depth."""
    Z, sc, levels, stress = D["Z"], D["sample_codes"], D["sample_levels"], D["stress"]
    info, ws, by_depth = [], [], []
    for j, a in enumerate(AX):
        y, yw = Z[:, j], D["Z_ws"][:, j]
        top, low = top_low(a)
        grp = stress[f"grp_{a}"].values
        yb = np.where(grp == top, 1.0, np.where(grp == low, 0.0, np.nan))
        base = {"axis": a, "axis_set": AXIS_SET[a]}
        for feat, X in features.items():
            for scheme, folds in (("blockCV", D["folds"]), ("LOSO", sc)):
                p = st.cv_predictions(X, y, folds)
                info.append({**base, "features": feat, "scheme": scheme, "r2": st.r2_of(y, p), "auroc": st.auroc_of(yb, p),
                             **{f"r2_{s}": st.r2_of(y, p, sc == si) for si, s in enumerate(levels)},
                             **{f"auroc_{s}": st.auroc_of(yb, p, sc == si) for si, s in enumerate(levels)}})
                if scheme == "blockCV":
                    by_depth += [{**base, "features": feat, "depth_decile": d, "median_log_depth": float(np.median(D["log_depth"][D["decile"] == d])),
                                  "r2": st.r2_of(y, p, D["decile"] == d), "auroc": st.auroc_of(yb, p, D["decile"] == d)} for d in range(10)]
            pw = st.cv_predictions(X, yw, D["folds"])
            ws.append({**base, "features": feat, "scheme": "blockCV_within_sample", "r2": st.r2_of(yw, pw),
                       **{f"r2_{s}": st.r2_of(yw, pw, sc == si) for si, s in enumerate(levels)}})
    return pd.DataFrame(info), pd.DataFrame(ws), pd.DataFrame(by_depth)


def morans(graph, D, name):
    """Moran's I of every axis on a neighbour graph, pooled and per sample."""
    Z, sc, levels = D["Z"], D["sample_codes"], D["sample_levels"]
    parts = [np.where(sc == si)[0] for si in range(len(levels))]
    sub = [graph[ms][:, ms] for ms in parts]
    rows = [{"axis": a, "axis_set": AXIS_SET[a], "graph": name, "I": st.morans_i(Z[:, j], graph),
             **{f"I_{s}": st.morans_i(Z[ms, j], g) for s, ms, g in zip(levels, parts, sub)}} for j, a in enumerate(AX)]
    return pd.DataFrame(rows)


def information_summary(info, ws, moran):
    """One row per axis: block-fold R2 (pooled z, within-sample z), leave-one-sample-out R2 and AUROC per feature
    set, the gain of nuclear + NCD and of nuclear + cytoplasmic over nuclear, Moran's I per graph."""
    piv = info.pivot_table(index="axis", columns=["scheme", "features"], values=["r2", "auroc"]).reindex(AX_ORDER)
    pws = ws.pivot_table(index="axis", columns="features", values="r2").reindex(AX_ORDER)
    out = pd.DataFrame({"axis_set": [AXIS_SET[a] for a in AX_ORDER]}, index=pd.Index(AX_ORDER, name="axis"))
    for f in FEATURES:
        out[f"r2_cv_{f}"], out[f"r2_ws_{f}"] = piv[("r2", "blockCV", f)], pws[f]
        out[f"r2_loso_{f}"], out[f"auroc_cv_{f}"] = piv[("r2", "LOSO", f)], piv[("auroc", "blockCV", f)]
    out["gain_cv_nuc_ncd_over_nuc"] = out["r2_cv_nuc_ncd"] - out["r2_cv_nuc"]
    out["gain_ws_nuc_ncd_over_nuc"] = out["r2_ws_nuc_ncd"] - out["r2_ws_nuc"]
    out["gain_cv_nuc_cyto_over_nuc"] = out["r2_cv_nuc_cyto"] - out["r2_cv_nuc"]
    out["gain_ws_nuc_cyto_over_nuc"] = out["r2_ws_nuc_cyto"] - out["r2_ws_nuc"]
    blk = info[info["scheme"] == "blockCV"].set_index(["axis", "features"])
    s_cols = [c for c in info.columns if c.startswith("r2_")]
    out["n_samples_nuc_ncd_above_nuc"] = [(blk.loc[(a, "nuc_ncd"), s_cols] > blk.loc[(a, "nuc"), s_cols]).sum() for a in AX_ORDER]
    for g, t in moran.groupby("graph"):
        out[f"I_{g}"] = t.set_index("axis")["I"].reindex(AX_ORDER)
    return out


# ---------------------------------------------------------------------------------------------------- figures
def _save(fig, path):
    fig.savefig(path, dpi=nr.FIG_DPI, bbox_inches="tight")
    plt.close(fig)


def grouped_bars(ax, series, colors, names, title, xline=0.0, legend=False):
    """Horizontal bars of several series (dict label -> values in the order of `names`), one group per name."""
    y, w = np.arange(len(names)), 0.8 / len(series)
    for k, (lab, v) in enumerate(series.items()):
        ax.barh(y - 0.4 + (k + 0.5) * w, np.asarray(v, dtype=float), w, label=lab, color=colors[k])
    ax.set_yticks(y); ax.set_yticklabels(names, fontsize=7); ax.invert_yaxis()
    ax.set_title(title, fontsize=9); ax.grid(alpha=0.3); ax.tick_params(axis="x", labelsize=7)
    for rb in ROW_BREAKS:
        ax.axhline(rb - 0.5, color="k", lw=0.6)
    if xline is not None:
        ax.axvline(xline, color="grey", lw=0.8)
    if legend:
        ax.legend(fontsize=7, frameon=False)


def headline_pairs(corr_label):
    """The (label, axis) pairs reproducible within sample with the largest |log2 OR| on the environmental axes
    without cell shape and on the signature axes, one per label."""
    cl = corr_label[corr_label["axis"].isin(AX_ENV_SPATIAL + AX_SIG) & corr_label["reproducible_within_sample"]]
    cl = cl.reindex(cl["log2_or_pooled"].abs().sort_values(ascending=False).index).drop_duplicates("label")
    return list(zip(cl["label"], cl["axis"]))[:N_HEADLINE]


def label_figures(res, lab, D, out, title):
    """The figures of one labelling (notebook cell 11)."""
    stress, sc, levels = D["stress"], D["sample_codes"], D["sample_levels"]
    keep, order, prof, corr_label, med = res["keep"], res["label_order"], res["profile"], res["corr_label"], res["med"]
    size = (0.55 * len(order) + 4, 10)

    fig, ax = plt.subplots(figsize=size)
    im = sf.heatmap(ax, med.values, AX_NAMES, order, f"{title}: median pooled z of each stress axis", vmax=1.0, row_breaks=ROW_BREAKS)
    for i, a in enumerate(AX_ORDER):
        ax.text(len(order) - 0.4, i, f"R2 {prof.loc[a, 'r2_beyond_sample']:.3f}", fontsize=5, va="center")
    fig.colorbar(im, ax=ax, shrink=0.5, label="median z (pooled)", pad=0.12)
    _save(fig, out + "profile_heatmap.png")

    piv = corr_label.pivot(index="axis", columns="label", values="log2_or_pooled").reindex(index=AX_ORDER, columns=order)
    rep = corr_label.pivot(index="axis", columns="label", values="reproducible_within_sample").reindex(index=AX_ORDER, columns=order)
    fig, ax = plt.subplots(figsize=size)
    im = sf.heatmap(ax, piv.values, AX_NAMES, order, f"{title}: log2 OR of the High / Close group (dot: reproducible within sample)", vmax=2.0, row_breaks=ROW_BREAKS)
    ii, jj = np.where(rep.fillna(False).values.astype(bool))
    ax.scatter(jj, ii, s=6, c="k", linewidths=0)
    fig.colorbar(im, ax=ax, shrink=0.5, label="log2 odds ratio")
    _save(fig, out + "odds_ratio_heatmap.png")

    sf.dotplot_figure(med, res["share_high"], out + "dotplot_label_axes.png", f"{title}: median z (colour) and share of cells in the High / Close group (size)")
    sf.boxplot_axes_figure(stress[keep], lab[keep], sc[keep], levels, {a: AXIS_TITLES[a] for a in BOX_AXES}, out + "boxplot_axes_by_label.png", order)
    sf.stacked_groups_figure(stress[keep], lab[keep], AX_ENV + AX_SIG, {a: grp_names(a) for a in AX}, out + "stacked_groups_by_label.png", order)

    sf.enrichment_heatmaps([(STRESS_TITLES[n], res["conts"][n][0], res["conts"][n][1]) for n in STRESS_LABELLINGS], out + "stress_subtype_enrichment.png",
                           f"{title} against the stress subtypes: log2 (observed / expected), text = cells")
    sf.composition_figure([(STRESS_TITLES[n], lab[keep], stress[n].values[keep]) for n in STRESS_LABELLINGS],
                          out + "stress_subtype_composition.png", f"{title} and the stress subtypes")
    hl = set()
    for k, name in enumerate(STRESS_LABELLINGS):
        lg = res["conts"][name][1]
        for r in lg[lg["reproducible_within_sample"] & (lg["log2_enrichment"] > 0)].itertuples():
            hl.add((0, r.stress_subtype, r.substate) if k == 0 else (1, r.substate, r.stress_subtype))
    sf.alluvial_figure([(STRESS_TITLES["stress_env"], stress["stress_env"].values[keep]), (title, lab[keep]),
                        (STRESS_TITLES["stress_expr"], stress["stress_expr"].values[keep])], out + "sankey_labels_vs_stress.png",
                       f"{title} between the environmental (left) and the expression (right) stress subtypes; ribbon width = cells, "
                       "opaque = pair enriched reproducibly within sample", color_col=1, highlight=hl)

    for l, a in headline_pairs(corr_label):
        sf.spatial_pair_figure(stress, lab, levels, sc, (l, a), AXIS_TITLES[a], out + f"spatial_{au.su.slug(l)}_vs_{a}.png")
    for si, s in enumerate(levels):
        cols = {title: lab, **{STRESS_TITLES[n]: stress[n].values for n in STRESS_LABELLINGS}}
        sf.spatial_labels_figure(stress, cols, sc == si, f"{s}: {title} next to the stress subtypes", out + f"spatial_labels_vs_stress_{s}.png")

    cl = corr_label[corr_label["axis"].isin(AX_ENV_SPATIAL + AX_SIG) & corr_label["reproducible_within_sample"]].copy()
    cl["name"] = cl["label"] + "  x  " + cl["axis"] + " (" + cl["high_group"] + ")"
    cl = cl.reindex(cl["log2_or_pooled"].abs().sort_values(ascending=False).index).head(N_FOREST)
    if len(cl):
        sf.forest_figure(cl, levels, out + "forest_reproducible.png", f"{title}: strongest associations reproducible within sample, cell-shape axes left out")


def class_figure(partial, classes, title, path):
    fig, ax = plt.subplots(figsize=(13, 0.3 * len(classes) + 3.5))
    im = sf.heatmap(ax, partial, list(classes), AX_NAMES, f"{title}: class scores against the stress axes (partial Spearman given sample)", vmax=0.4)
    for rb in ROW_BREAKS:
        ax.axvline(rb - 0.5, color="k", lw=0.8)
    fig.colorbar(im, ax=ax, shrink=0.6, label="Spearman rho")
    _save(fig, path)


def information_figures(summ, by_depth, title, out):
    feats, cols = list(FEATURES), [FEATURE_COLORS[f] for f in FEATURES]
    series = lambda prefix: {FEATURES[f]: summ[f"{prefix}_{f}"] for f in feats}
    fig, axes = plt.subplots(1, 4, figsize=(24, 9))
    grouped_bars(axes[0], series("r2_cv"), cols, AX_NAMES, "R2, spatial-block folds (ridge on the PCs; pooled z)", legend=True)
    grouped_bars(axes[1], series("r2_ws"), cols, AX_NAMES, "R2, spatial-block folds, axes standardised within sample")
    grouped_bars(axes[2], series("r2_loso"), cols, AX_NAMES, "R2, leave one sample out")
    grouped_bars(axes[3], series("auroc_cv"), cols, AX_NAMES, "AUROC of High against Low, spatial-block folds", xline=0.5)
    axes[2].set_xlim(left=max(axes[2].get_xlim()[0], -0.5))
    axes[3].set_xlim(left=0.45)
    for ax in axes[1:]:
        ax.set_yticklabels([])
    fig.suptitle(f"{title}: stress information in the PCs", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    _save(fig, out + "information.png")

    fig, axes = plt.subplots(1, 2, figsize=(12, 9))
    grouped_bars(axes[0], {"adding the NCD score": summ["gain_cv_nuc_ncd_over_nuc"], "adding cytoplasmic expression": summ["gain_cv_nuc_cyto_over_nuc"]},
                 [FEATURE_COLORS["nuc_ncd"], FEATURE_COLORS["nuc_cyto"]], AX_NAMES,
                 "gain in R2 over nuclear expression alone (spatial-block folds, pooled z)", legend=True)
    graphs = [c for c in summ.columns if c.startswith("I_")]   # ncd, nuc, cyto
    grouped_bars(axes[1], {FEATURES.get(g[2:], g[2:]) + " graph": summ[g] for g in graphs}, [FEATURE_COLORS.get(g[2:], "#888888") for g in graphs],
                 AX_NAMES, "Moran's I of each stress axis on the neighbour graph", legend=True)
    axes[1].set_yticklabels([])
    fig.suptitle(f"{title}: what the NCD score adds to nuclear expression, and the stress axes on the graphs", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    _save(fig, out + "information_gain_and_morans_i.png")

    fig, axes = plt.subplots(4, 5, figsize=(18, 12), sharex=True)
    for k, a in enumerate(AX_ENV):
        ax = axes.flat[k]
        for f in ("ncd", "nuc", "cyto"):
            d = by_depth[(by_depth["axis"] == a) & (by_depth["features"] == f)]
            ax.plot(d["depth_decile"], d["r2"], marker="o", ms=3, color=FEATURE_COLORS[f], label=FEATURES[f])
        ax.set_title(a, fontsize=8); ax.grid(alpha=0.3); ax.axhline(0, color="grey", lw=0.6); ax.tick_params(labelsize=6)
        if k % 5 == 0:
            ax.set_ylabel("R2, spatial-block folds", fontsize=7)
        if k >= 15:
            ax.set_xlabel("decile of depth (all transcripts of the cell)", fontsize=7)
    axes.flat[0].legend(fontsize=7, frameon=False)
    fig.suptitle(f"{title}: R2 within the deciles of depth (environmental axes)", fontsize=10)
    fig.tight_layout()
    _save(fig, out + "information_by_depth.png")


def comparison_figure(axes_both, info_both, path):
    labs = [l for l in LABELLING_NAMES if f"r2_{l}" in axes_both.columns]
    col = [LABELLING_COLORS[l] for l in labs]
    fig, axes = plt.subplots(2, 3, figsize=(21, 18))
    for ax, (prefix, t) in zip(axes[0], [("r2", "R2 of the axis explained by the labels beyond sample"),
                                           ("r2_depth", "R2 beyond sample, depth and nuclear share"),
                                           ("AMI", "AMI of the High / Low group with the labels")]):
        grouped_bars(ax, {LABELLING_NAMES[l]: axes_both[f"{prefix}_{l}"] for l in labs}, col, AX_NAMES, t, legend=prefix == "r2")
    grouped_bars(axes[1, 0], {LABELLING_NAMES[l]: axes_both[f"repro_pairs_within_{l}"] for l in labs}, col, AX_NAMES,
                 "(label, axis) pairs reproducible within sample")
    feats = {"NCD score, zscore": ("r2_cv_ncd_zscore", "#e7298a"), "NCD score, depth": ("r2_cv_ncd_depth", "#7570b3"),
             "nuclear expression": ("r2_cv_nuc", "#1b9e77"), "cytoplasmic expression": ("r2_cv_cyto", "#d95f02")}
    feats = {k: v for k, v in feats.items() if v[0] in info_both.columns}
    grouped_bars(axes[1, 1], {k: info_both[v[0]] for k, v in feats.items()}, [v[1] for v in feats.values()], AX_NAMES,
                 "R2 of the axis from the PCs, spatial-block folds", legend=True)
    cs = [c for c in nr.CORRECTIONS if f"gain_cv_{c}" in info_both.columns]
    gain = {**{f"adding the NCD score, {c}": info_both[f"gain_cv_{c}"] for c in cs}, "adding cytoplasmic expression": info_both["gain_cv_nuc_cyto"]}
    grouped_bars(axes[1, 2], gain, [LABELLING_COLORS[c] for c in cs] + [FEATURE_COLORS["nuc_cyto"]], AX_NAMES,
                 "gain in R2 over nuclear expression alone (brown: adding cytoplasmic expression)", legend=True)
    for ax in list(axes[0, 1:]) + list(axes[1, 1:]):
        ax.set_yticklabels([])
    fig.suptitle("Link to stress: the NCD labels under the two corrections, with the expression substates of the same cells as reference", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    _save(fig, path)


# ---------------------------------------------------------------------------------------------------- text
def summarize(res, title, n_all, n_samples):
    """Text summary of one labelling (notebook cell 12)."""
    left_out = f" ({', '.join(EXCLUDED)} left out)" if res["keep"].sum() < n_all else ""
    L = [f"{title} against tumor stress; {int(res['keep'].sum()):,} of {n_all:,} cells{left_out}", "",
         "Approach 1: stress groups across the labels (profile.csv, correspondence_*.csv)"]
    for vname, axset in [("env (20 expression-free axes)", AX_ENV), ("env without cell shape (18 axes; cell_area and nucleus_ratio left out)", AX_ENV_SPATIAL),
                         ("signature (5 whole-cell signature scores)", AX_SIG), ("other (8-TF rule, granule burden)", AX_OTHER)]:
        ca, pr = res["corr_axis"].loc[axset], res["profile"].loc[axset]
        L.append(f"  {vname}: median / max Cramer's V {ca['cramers_v_label'].median():.3f} / {ca['cramers_v_label'].max():.3f}; "
                 f"median / max AMI {ca['ami_label'].median():.3f} / {ca['ami_label'].max():.3f}; median / max R2 beyond sample "
                 f"{pr['r2_beyond_sample'].median():.4f} / {pr['r2_beyond_sample'].max():.4f}; beyond sample, depth and nuclear share "
                 f"{pr['r2_beyond_sample_depth_nuclear_share'].median():.4f} / {pr['r2_beyond_sample_depth_nuclear_share'].max():.4f}")
    rep = res["corr_label"][res["corr_label"]["reproducible"]]
    L.append(f"  reproducible (label, axis) pairs: {len(rep)} (env {int(rep['axis_set'].eq('env').sum())}, signature "
             f"{int(rep['axis_set'].eq('signature').sum())}, other {int(rep['axis_set'].eq('other').sum())}); by type of the label: "
             f"{rep['label_type'].value_counts().to_dict()}")
    rep = rep[rep["reproducible_within_sample"]]
    L.append(f"  of them reproducible within sample (Mantel-Haenszel log2 OR of the same sign and above {MIN_ABS} in absolute value): {len(rep)} "
             f"(env {int(rep['axis_set'].eq('env').sum())}, signature {int(rep['axis_set'].eq('signature').sum())}, other "
             f"{int(rep['axis_set'].eq('other').sum())}); by type of the label: {rep['label_type'].value_counts().to_dict()}; strongest 20:")
    for r in rep.reindex(rep["log2_or_pooled"].abs().sort_values(ascending=False).index).head(20).itertuples():
        L.append(f"     {r.label} x {r.axis} [{r.axis_set}] log2 OR {r.log2_or_pooled:+.2f} (MH {r.log2_or_mh:+.2f}, same sign in {r.n_samples_same_sign}/{n_samples})")
    L.append("  per label, associations with the expression-free axes that are reproducible within sample (pooled log2 OR):")
    for l in res["label_order"]:
        rr = rep[(rep["label"] == l) & (rep["axis_set"] == "env")].sort_values("log2_or_pooled", key=np.abs, ascending=False)
        L.append(f"     {l}: " + (", ".join(f"{a} {o:+.1f}" for a, o in zip(rr["axis"], rr["log2_or_pooled"])) or "none"))
    L += ["", "Approach 2: labels against the stress subtypes (contingency_*.csv, stress_subtype_correspondence.csv)"]
    for r in res["stress_summ"].itertuples():
        L.append(f"  {r.stress_labelling} ({r.n_stress_subtypes} subtypes): Cramer's V {r.cramers_v:.3f} [{r.v_ci_low:.3f}, {r.v_ci_high:.3f}], "
                 f"AMI {r.ami:.3f} [{r.ami_ci_low:.3f}, {r.ami_ci_high:.3f}], {r.n_reproducible} reproducible pairs, "
                 f"{r.n_reproducible_within_sample} of them within sample; strongest within sample: {r.strongest_pair}")
    for name in STRESS_LABELLINGS:
        lg = res["stress_long"]
        lg = lg[(lg["stress_labelling"] == name) & lg["reproducible_within_sample"] & (lg["log2_enrichment"] > 0)].sort_values("log2_enrichment", ascending=False)
        L.append(f"  {name}, pairs enriched reproducibly within sample (label -> stress subtype, log2 enrichment pooled, stratified, % of the label's cells): " +
                 ("; ".join(f"{r.substate} -> {r.stress_subtype} {r.log2_enrichment:+.2f}, {r.log2_enrichment_stratified:+.2f} ({r.pct_of_substate:.0f} %)"
                            for r in lg.head(8).itertuples()) or "none"))
    return L
