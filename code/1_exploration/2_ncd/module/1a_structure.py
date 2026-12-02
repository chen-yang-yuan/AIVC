"""Module-level NCD analysis, step 1a: is there module structure in the gene-level NCD? Rung 0
(plans/ncd_module_exploration.md, sections 5, 8.3 and 13.2). No stress score is read and no module list is fixed.

Per sample, on its own (BC, OC, CC). Input: the matrix Z of z (units x genes) at rung 0 (module_utils.z_matrix).
Units: the anchor cells of step 0, each with its 20 nearest tumor cells. Genes: at least MIN_MEAN transcripts per
cell in the sample. Z is 0 where a unit has no transcript of the gene.

Data sets, as in step 0, each scored with its own gene baselines and each with two halves of its transcripts:
  data        the observed counts
  null_gene   null (i), no NCD
  null_lean   null (ii), lean only: every gene at its baseline, shifted by one value of its cell. Z = delta x
              sqrt(variance), and the variance follows the transcripts of the gene, so the lean appears in Z
              multiplied by the expression pattern. This null holds exactly that; the data are read against it.

A  Without a factorisation. C = Z1' Z2 / units between the two halves of the transcripts, made symmetric. The
   counting noise of the halves is independent, so C holds shared signal only. Its eigenvalues are written; the
   noise floor of a data set is the size of its most negative eigenvalue (noise alone gives a spectrum symmetric
   around 0). The genes are not centred: the mean of z over the units is near 0, and centring changes the first
   eigenvalues by at most 0.5 % (BC, full size). Gene-gene correlation of Z of all transcripts, genes ordered by
   hierarchical clustering.
B  NMF of [Z+, Z-] (two columns per gene: shift to the cytoplasm, shift to the nucleus) for every K of KS;
   scikit-learn, Frobenius loss, initialisation nndsvda. Five fits per data set and K: all transcripts (the
   reference), the two halves of the transcripts, the two halves of the units in space (BLOCK_UM blocks, assigned
   alternately). A component is a row of loadings over the 2 x genes columns, scaled to length 1.
     signed loading loading on Z+ minus loading on Z-, one value per gene. [Z+, Z-] is not centred: its mean follows
                    the transcripts of a gene in a unit, so every component, also of counting noise, carries a
                    common part on both columns of a gene (cosine of the full loadings of a real and a noise
                    component: about 0.97). Components are therefore compared by the cosine of their signed
                    loadings, in which the common part cancels
     stability      a reference component has a partner (one-to-one matching) in each of the four other fits. The
                    reference holds the transcripts and the units of both halves, so the stability is the cosine
                    between the two partners of a split, which share no transcript (stab_transcripts) or no unit
                    (stab_space); the stability of a component is the smaller of the two. The four cosines with
                    the reference are written too
     nulls          data only: the largest absolute cosine with any reference component of null_lean (lean_cos)
                    and of null_gene (noise_cos), over all K
     mirror         the other component with the most opposite signed loadings (the other end of one axis) and
                    minus that cosine (mirror_cos)
   The computation writes these cosines only. The classes are set in the assembly (classify), so a threshold can be
   changed without a new computation:
     above_noise    stability above the largest stability of any component of null_gene of the sample (noise_level;
                    counting noise gives stabilities around 0)
     reproducible   stability at least COS_MIN (a strict fixed limit, for reference)
     beyond_nulls   data: above_noise and lean_cos and noise_cos both below COS_MIN
     mirror pair    two components that name each other with mirror_cos at least COS_MIN
     convergence    iterations of every fit; a fit that reaches MAX_ITER has not converged and is counted
     usage          Spearman of the usage of the component over the units with the all-gene component and with the
                    transcripts of the unit

Run from this folder. Two stages: the computation of a sample and data set writes parts/<sample>/<data set>/ (tables,
the arrays of the figures, the signed reference loadings); the assembly reads the nine parts, compares the data
components with the null components and writes the tables and figures. A data set has its own random stream
(SEED, sample, STREAM, data set), so the nine parts can be computed in any order or side by side. The fits of a part
run side by side as threads (--jobs; the solver releases the interpreter lock), the long ones first.
  python 1a_structure.py --quick          both stages on a subsample (AIVC-env, 24 min); folder emptied first
  python 1a_structure.py                  both stages, full (time not measured; hours); folder emptied first
  python 1a_structure.py --sample 0|1|2 --dataset 0|1|2
                                          computation of one part (HGCC, 1a_structure.sh: array of 9 tasks)
  python 1a_structure.py --assemble       assembly from the parts (local, after `make ncd-module-pull`)
Output: output/1_exploration/ncd/module/1a_structure/R0_gene/ (--quick: 1a_structure_quick/R0_gene/)
  samples.csv, spectrum.csv, spectrum_summary.csv, eigenvectors.csv, components.csv, stability_summary.csv,
  loadings.csv, summary.txt
  spectrum.png, stability.png
  <sample>/gene_correlation.png, <sample>/loadings_K<k>.png, <sample>/usage_maps_K<k>.png
  parts/<sample>/<data set>/  the output of the computation stage
"""
import argparse
import os
import shutil
import time
import warnings

warnings.filterwarnings("ignore")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.cluster.hierarchy import leaves_list, linkage
from sklearn.decomposition import NMF

import module_utils as mu

pu = mu.pu
STEP = "1a_structure"
RUNG = 0
MIN_MEAN = 0.03           # genes of the search: mean transcripts per cell, at least (user, 2026-11-29)
N_ANCHOR = 40000          # anchor cells per sample (quick run: 5000); the draw of step 0
K = mu.MAIN_NEIGHBOURS
KS = [2, 3, 4, 5, 6, 8, 10, 12, 15]
KS_QUICK = [2, 3, 5, 8]
MAP_KS = [5, 10]          # loadings and usage maps are drawn for these K
COS_MIN = 0.7             # two components are the same at this cosine of the signed loadings or more
BLOCK_UM = 200.0          # spatial blocks of the split of the units
MAX_ITER = 2000           # limit of the iterations of a fit; 300 was too few (full-size fits need about 850)
N_JOBS = 5                # fits run side by side (--jobs)
N_EIG = 50                # eigenvalues written per data set
N_VEC = 10                # eigenvectors written (data)
N_TOP = 10                # top genes listed per direction of a component
STREAM = 1                # random streams of this step: SEED, index of the sample, STREAM (subsample of a quick run),
                          # and SEED, index of the sample, STREAM, index of the data set (null draw, halves)
DATASETS = ["data", "null_gene", "null_lean"]
DATA_LABEL = {"data": "data", "null_gene": "null (i): no NCD", "null_lean": "null (ii): lean only"}
DATA_COLOR = {"data": "#C44E52", "null_gene": "#8C8C8C", "null_lean": "#4C72B0"}
FITS = ["ref", "h1", "h2", "spA", "spB"]
TABLES = ["samples", "spectrum", "eigenvectors", "components", "stability_summary", "loadings"]


def tables_of(dataset):
    """Tables a part writes: eigenvectors and loadings for the data only."""
    return [t for t in TABLES if dataset == "data" or t not in ("eigenvectors", "loadings")]


def sign_split(Z):
    """[Z+, Z-]: units x 2 genes, non-negative."""
    return np.concatenate([np.maximum(Z, 0), np.maximum(-Z, 0)], axis=1)


def fit_nmf(X, k):
    """NMF of X with k components. Returns the usages (units x k), the loadings (k x columns, rows of length 1), the
    relative reconstruction error and the number of iterations (MAX_ITER: not converged)."""
    model = NMF(n_components=k, init="nndsvda", solver="cd", tol=1e-4, max_iter=MAX_ITER, random_state=mu.SEED)
    U = model.fit_transform(X)
    H = model.components_
    norm = np.maximum(np.linalg.norm(H, axis=1), 1e-12)
    return U * norm, H / norm[:, None], float(model.reconstruction_err_ / np.linalg.norm(X)), int(model.n_iter_)


def cross_spectrum(Z1, Z2):
    """Eigenvalues (descending) and eigenvectors of the symmetric part of Z1' Z2 / units."""
    C = (Z1.T.astype(np.float64) @ Z2.astype(np.float64)) / len(Z1)
    w, v = np.linalg.eigh((C + C.T) / 2)
    return w[::-1], v[:, ::-1]


def signed(H):
    """Signed loadings of the components (components x genes): loading on Z+ minus loading on Z-, rows scaled to
    length 1; and the length before the scaling (the signed part of a component whose full loadings have length 1).
    The part common to Z+ and Z- follows the transcripts of the genes and is nearly the same for every component,
    also in counting noise; components are compared on the signed loadings, which are free of it."""
    g = H.shape[1] // 2
    S = H[:, :g] - H[:, g:]
    norm = np.linalg.norm(S, axis=1)
    return S / np.maximum(norm, 1e-12)[:, None], norm


def analyse(sample, i_sample, quick, ks, part, n_jobs, datasets=DATASETS):
    """Computation of one sample for the data sets `datasets`: one folder part/<data set>/ each, with the tables of
    tables_of(data set), figures.npz, signed.npz (signed reference loadings of every K) and done.txt. A data set has
    its own random stream, so the folders can be computed in separate jobs."""
    s = mu.short(sample)
    t0 = time.time()
    Xc, Xn, cells, genes = mu.load_sample(sample, mu.QUICK_CELLS if quick else None, np.random.default_rng([mu.SEED, i_sample, STREAM]))
    n_cells = len(cells)
    base = mu.gene_baseline(Xc, Xn)
    cols = np.where(base["t"].values / n_cells >= MIN_MEAN)[0]
    names = genes[cols]
    G = len(cols)
    anchors = mu.anchor_cells(n_cells, i_sample, 5000 if quick else N_ANCHOR)
    W, radius = mu.unit_matrix(cells, K, anchors)
    ca = cells.iloc[anchors]
    ix, iy = np.floor(ca["global_x"].values / BLOCK_UM), np.floor(ca["global_y"].values / BLOCK_UM)
    set_a = ((ix + iy) % 2 == 0)
    info = {"sample": s, "cells": n_cells, "units": len(anchors), "genes": G, "radius_um": radius,
            "units_space_A": int(set_a.sum()), "units_space_B": int((~set_a).sum()),
            "quick": bool(quick), "K_list": " ".join(str(k) for k in ks), "max_iter": MAX_ITER}

    for name in datasets:
        t1 = time.time()
        folder = part + name + "/"
        shutil.rmtree(folder, ignore_errors=True)
        os.makedirs(folder)
        rng = np.random.default_rng([mu.SEED, i_sample, STREAM, DATASETS.index(name)])
        if name == "data":
            Yc, Yn = Xc, Xn
        elif name == "null_gene":
            Yc, Yn = mu.null_counts(Xc, Xn, base["b"].values, rng)
        else:
            a_cell, b_joint = mu.fit_cell_shift(Xc, Xn)
            Yc, Yn = mu.null_counts(Xc, Xn, b_joint, rng, a_cell)
        spec, comps, summ, load, vec = [], [], [], [], []
        fig = {"x": ca["global_x"].values, "y": ca["global_y"].values}
        S_ref = {}
        b = mu.gene_baseline(Yc, Yn)["b"].values
        (H1c, H1n), (H2c, H2n) = mu.thin(Yc, Yn, rng)
        E, V = mu.residuals(Yc, Yn, b)
        Z = mu.z_matrix(W, E, V, cols)
        Z1 = mu.z_matrix(W, *mu.residuals(H1c, H1n, b), cols)
        Z2 = mu.z_matrix(W, *mu.residuals(H2c, H2n, b), cols)
        ea, va = np.asarray(W @ np.asarray(E.sum(axis=1))).ravel(), np.asarray(W @ np.asarray(V.sum(axis=1))).ravel()
        allgene = ea / va
        log_t = np.log10(np.asarray(W @ np.asarray((Yc + Yn).sum(axis=1))).ravel())
        del E, V

        # A: spectrum between the halves; correlation of all transcripts
        w, v = cross_spectrum(Z1, Z2)
        floor = float(-w[-1])
        for r in range(min(N_EIG, G)):
            spec.append({"sample": s, "dataset": name, "rank": r + 1, "eigenvalue": w[r], "noise_floor": floor})
        if name == "data":
            for r in range(N_VEC):
                sign = np.sign(v[:, r].sum()) or 1.0
                vec.append(pd.DataFrame({"sample": s, "gene": names, "rank": r + 1, "eigenvalue": w[r], "loading": sign * v[:, r]}))
        if name in ("data", "null_lean"):
            fig["corr_" + name] = np.corrcoef(Z.T.astype(np.float64)).astype(np.float32)

        # B: NMF, five fits per K
        mats = {"ref": sign_split(Z), "h1": sign_split(Z1), "h2": sign_split(Z2)}
        mats["spA"], mats["spB"] = mats["ref"][set_a], mats["ref"][~set_a]
        del Z, Z1, Z2
        tasks = [(k, f) for k in sorted(ks, reverse=True) for f in FITS]        # the long fits first
        res = Parallel(n_jobs=n_jobs, backend="threading")(delayed(fit_nmf)(mats[f], k) for k, f in tasks)
        res = dict(zip(tasks, res))
        del mats
        for k in ks:
            U, H, err, n_iter = res[(k, "ref")]
            S, s_norm = signed(H)
            S_ref[f"K{k}"] = S
            S_fit = {f: signed(res[(k, f)][1])[0] for f in FITS[1:]}
            partner, cos = {}, {}
            for f in FITS[1:]:
                partner[f], cos[f] = mu.match_components(S, S_fit[f])
            between = lambda f1, f2: (S_fit[f1][partner[f1]] * S_fit[f2][partner[f2]]).sum(axis=1)
            stab_t, stab_s = between("h1", "h2"), between("spA", "spB")
            M = -(S @ S.T)                                 # mirror: the same genes with reversed signs
            np.fill_diagonal(M, -1.0)
            m_partner, m_cos = M.argmax(axis=1), M.max(axis=1)
            if name == "data" and k in MAP_KS:
                fig[f"U_{k}"], fig[f"H_{k}"] = U, H
            rows = []
            for j in range(k):
                order = np.argsort(S[j])
                rows.append({"sample": s, "dataset": name, "K": k, "component": j + 1,
                             "cos_h1": cos["h1"][j], "cos_h2": cos["h2"][j], "cos_spA": cos["spA"][j], "cos_spB": cos["spB"][j],
                             "stab_transcripts": stab_t[j], "stab_space": stab_s[j], "stability": min(stab_t[j], stab_s[j]),
                             "lean_K": 0, "lean_component": 0, "lean_cos": np.nan, "noise_K": 0, "noise_component": 0, "noise_cos": np.nan,
                             "mirror_component": int(m_partner[j] + 1), "mirror_cos": m_cos[j],
                             "signed_norm": float(s_norm[j]),                     # length of the signed part; the full loadings have length 1
                             "share_plus": float((H[j, :G] ** 2).sum()),          # share of the squared loading on Z+
                             "usage_share": float(U[:, j].sum() / U.sum()),
                             "rho_usage_allgene": pu.spearman(U[:, j], allgene), "rho_usage_log_transcripts": pu.spearman(U[:, j], log_t),
                             "top_cytoplasmic": " ".join(names[order[::-1][:N_TOP]][S[j][order[::-1][:N_TOP]] > 0]),
                             "top_nuclear": " ".join(names[order[:N_TOP]][S[j][order[:N_TOP]] < 0])})
                if name == "data":
                    load.append(pd.DataFrame({"sample": s, "K": k, "component": j + 1, "gene": names,
                                              "plus": H[j, :G], "minus": H[j, G:]}))
            comps += rows
            summ.append({"sample": s, "dataset": name, "K": k, "relative_error": err, "relative_error_h1": res[(k, "h1")][2],
                         "n_iter": n_iter, "fits_at_max_iter": int(sum(res[(k, f)][3] >= MAX_ITER for f in FITS))})
        tabs = {"samples": pd.DataFrame([{**info, "dataset": name}]), "spectrum": pd.DataFrame(spec), "components": pd.DataFrame(comps),
                "stability_summary": pd.DataFrame(summ)}
        if name == "data":
            tabs["eigenvectors"], tabs["loadings"] = pd.concat(vec, ignore_index=True), pd.concat(load, ignore_index=True)
        assert set(tabs) == set(tables_of(name))
        for tab_name, tab in tabs.items():
            tab.to_csv(folder + tab_name + ".csv", index=False)
        np.savez(folder + "figures.npz", **fig)
        np.savez(folder + "signed.npz", **S_ref)
        with open(folder + "done.txt", "w") as f:
            f.write(f"{s} {name} quick={quick} K={ks} {time.strftime('%Y-%m-%d %H:%M')} {time.time() - t1:.0f} s\n")
        print(f"    {s} {name}: {time.time() - t0:.0f} s", flush=True)


def against_nulls(comps, signed_ref):
    """Data components against the components of the two nulls: the largest absolute cosine of the signed loadings
    with any reference component of null_lean (lean_*) and of null_gene (noise_*), over all K, with K and index of
    that component. signed_ref: {(sample, data set): {"K<k>": signed loadings}}. Returns the table with the columns
    filled for the data."""
    comps = comps.copy()
    ks = sorted(comps["K"].unique())
    null_k, null_j = np.repeat(ks, ks), np.concatenate([np.arange(1, k + 1) for k in ks])
    for s in comps["sample"].unique():
        for null, col in (("null_lean", "lean"), ("null_gene", "noise")):
            S_null = np.concatenate([signed_ref[(s, null)][f"K{k}"] for k in ks])
            for k in ks:
                m = (comps["sample"] == s) & (comps["dataset"] == "data") & (comps["K"] == k)
                assert list(comps.loc[m, "component"]) == list(range(1, k + 1))
                C = np.abs(signed_ref[(s, "data")][f"K{k}"] @ S_null.T)          # either end of a null axis
                best = C.argmax(axis=1)
                comps.loc[m, col + "_K"], comps.loc[m, col + "_component"], comps.loc[m, col + "_cos"] = null_k[best], null_j[best], C.max(axis=1)
    return comps


def classify(comps, summ):
    """Classes of the components from the cosines of the computation (see the module docstring) and their counts per
    sample, data set and K. Returns the two tables with the new columns."""
    comps = comps.copy()
    level = comps[comps["dataset"] == "null_gene"].groupby("sample")["stability"].max()
    comps["noise_level"] = comps["sample"].map(level)
    comps["above_noise"] = comps["stability"] > comps["noise_level"]
    comps["reproducible"] = comps["stability"] >= COS_MIN
    comps["beyond_nulls"] = (comps["dataset"] == "data") & comps["above_noise"] & (comps[["lean_cos", "noise_cos"]].max(axis=1) < COS_MIN)
    key = ["sample", "dataset", "K"]
    x = comps[comps["mirror_cos"] >= COS_MIN][key + ["component", "mirror_component"]]
    x = x.merge(x, left_on=key + ["mirror_component"], right_on=key + ["component"], suffixes=("", "_partner"))
    x = x[x["mirror_component_partner"] == x["component"]]                  # two components that name each other
    counts = comps.groupby(key).agg(n_above_noise=("above_noise", "sum"), n_reproducible=("reproducible", "sum"),
                                    n_beyond_nulls=("beyond_nulls", "sum")).astype(float)
    counts["n_mirror_pairs"] = x.groupby(key).size().floordiv(2).reindex(counts.index, fill_value=0)
    summ = summ.merge(counts.reset_index(), on=key, how="left")
    summ.loc[summ["dataset"] != "data", "n_beyond_nulls"] = np.nan
    return comps, summ


def figures(out, shorts, spec, comps, summ, figs, ks):
    ns = len(shorts)
    clean = lambda ax: ax.spines[["top", "right"]].set_visible(False)

    # spectrum between the halves
    fig, axs = plt.subplots(1, ns, figsize=(5.0 * ns, 4.5))
    for ax, s in zip(axs, shorts):
        for d in DATASETS[::-1]:
            x = spec[(spec["sample"] == s) & (spec["dataset"] == d)]
            ax.plot(x["rank"], np.maximum(x["eigenvalue"], 1e-6), color=DATA_COLOR[d], marker="o", ms=3, lw=1.2, label=DATA_LABEL[d])
            ax.axhline(x["noise_floor"].iloc[0], color=DATA_COLOR[d], lw=0.8, ls=":")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("rank of the eigenvalue")
        ax.set_ylabel("eigenvalue")
        ax.set_title(f"{s}: {figs[s]['corr_data'].shape[0]:,} genes", fontsize=10)
        clean(ax)
    axs[-1].legend(fontsize=8, frameon=False, title="dotted: noise floor of the data set", title_fontsize=8)
    fig.suptitle("Eigenvalues of the gene-gene covariance of z between two halves of the transcripts (shared structure of the gene-level NCD, no factorisation)", fontsize=11, y=1.0)
    fig.tight_layout()
    pu.save_figure(fig, out + "spectrum.png")

    # stability by K
    fig, axs = plt.subplots(2, ns, figsize=(5.0 * ns, 8.0))
    pos = np.arange(len(ks))
    for j, s in enumerate(shorts):
        ax = axs[0, j]
        for d in DATASETS:
            y = summ[(summ["sample"] == s) & (summ["dataset"] == d)].set_index("K").reindex(ks)
            ax.plot(pos, y["n_above_noise"], color=DATA_COLOR[d], marker="o", ms=4, lw=1.6, label=DATA_LABEL[d] + (" (0 by definition)" if d == "null_gene" else ""))
            if d == "data":
                ax.plot(pos, y["n_beyond_nulls"], color=DATA_COLOR[d], marker="s", ms=4, lw=1.4, ls="--", label="data, not matched in a null")
        ax.plot(pos, ks, color="k", lw=0.6, ls=":", label="K")
        ax.set_xticks(pos)
        ax.set_xticklabels(ks)
        ax.set_xlabel("K, components of the NMF")
        ax.set_ylabel("components above the noise level")
        ax.set_title(s, fontsize=10)
        clean(ax)
        ax = axs[1, j]
        rng = np.random.default_rng(0)
        for i, d in enumerate(DATASETS):
            x = comps[(comps["sample"] == s) & (comps["dataset"] == d)]
            y = x["stability"]
            xp = np.searchsorted(ks, x["K"].values) + (i - 1) * 0.25 + rng.uniform(-0.08, 0.08, len(x))
            ax.scatter(xp, y, s=9, color=DATA_COLOR[d], alpha=0.7, linewidths=0)
        ax.axhline(COS_MIN, color="k", lw=0.6, ls="--")
        ax.axhline(comps[comps["sample"] == s]["noise_level"].iloc[0], color=DATA_COLOR["null_gene"], lw=0.8, ls=":")
        ax.axhline(0, color="k", lw=0.4)
        ax.set_xticks(pos)
        ax.set_xticklabels(ks)
        ax.set_ylim(-0.4, 1.02)
        ax.set_xlabel("K, components of the NMF")
        ax.set_ylabel("stability of a component")
        clean(ax)
    axs[0, -1].legend(fontsize=7.5, frameon=False)
    fig.suptitle("Components of the NMF of [z+, z-], compared on their signed loadings. Stability: cosine between the fits on the two halves of the transcripts, or of the tissue (the smaller).\n"
                 f"Top: components above the noise level (dotted line below: the largest stability in null (i)). Bottom: stability of every component (dashed: {COS_MIN:g})", fontsize=10.5, y=1.0)
    fig.tight_layout()
    pu.save_figure(fig, out + "stability.png")

    for s in shorts:
        f = figs[s]
        # gene-gene correlation
        C, C0 = np.nan_to_num(f["corr_data"]), np.nan_to_num(f["corr_null_lean"])      # nan: a gene with constant z
        np.fill_diagonal(C, 0)
        np.fill_diagonal(C0, 0)
        order = leaves_list(linkage(C, method="average", metric="correlation"))
        lim = float(np.percentile(np.abs(C), 99))
        fig, axs = plt.subplots(1, 3, figsize=(21, 7.2))
        for ax, (M, title) in zip(axs, ((C, "data"), (C0, "null (ii): lean only"), (C - C0, "data minus null (ii)"))):
            im = ax.imshow(M[np.ix_(order, order)], cmap="RdBu_r", vmin=-lim, vmax=lim, interpolation="nearest", rasterized=True)
            ax.set_title(title, fontsize=11)
            ax.set_xticks([])
            ax.set_yticks([])
            fig.colorbar(im, ax=ax, shrink=0.7, label="correlation of z between two genes over the units")
        fig.suptitle(f"{s}: gene-gene correlation of the gene-level NCD (z at rung 0, a cell and its {K} nearest tumor cells), {len(order):,} genes "
                     "in the same order in the three panels (hierarchical clustering of the data)", fontsize=12, y=0.88)
        pu.save_figure(fig, out + s + "/gene_correlation.png")

        for k in [k for k in ks if f"H_{k}" in f]:
            H, U = f[f"H_{k}"], f[f"U_{k}"]
            G = H.shape[1] // 2
            x = comps[(comps["sample"] == s) & (comps["dataset"] == "data") & (comps["K"] == k)].set_index("component")
            # loadings
            S = (H[:, :G] - H[:, G:]).T
            S = S / np.abs(S).max(axis=0, keepdims=True)
            fig, ax = plt.subplots(figsize=(1.6 + 0.9 * k, 9.5))
            im = ax.imshow(S[order], cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto", interpolation="nearest", rasterized=True)
            ax.set_xticks(np.arange(k))
            ax.set_xticklabels([f"{j}\n{x.loc[j, 'stability']:.2f}\n{x.loc[j, 'lean_cos']:.2f}\n{x.loc[j, 'noise_cos']:.2f}\n{x.loc[j, 'rho_usage_allgene']:+.2f}" for j in range(1, k + 1)], fontsize=7)
            ax.set_yticks([])
            ax.set_ylabel(f"{G:,} genes, order of the correlation figure")
            ax.set_xlabel("component / stability / largest cosine with null (ii) / with null (i) /\nSpearman of the usage with the all-gene component\n(cosines of the signed loadings)", fontsize=7.5)
            fig.colorbar(im, ax=ax, shrink=0.5, label="signed loading (red: to the cytoplasm, blue: to the nucleus), scaled per component")
            ax.set_title(f"{s}: loadings of the NMF with K = {k}", fontsize=10)
            pu.save_figure(fig, out + s + f"/loadings_K{k}.png")
            # usage maps (anchor cells)
            ncol = min(k, 5)
            nrow = int(np.ceil(k / ncol))
            shape = np.ptp(f["y"]) / np.ptp(f["x"])
            fig, axs = plt.subplots(nrow, ncol, figsize=(5.4 * ncol, nrow * min(max(5.0 * shape, 3.0), 7.0) + 1.2), squeeze=False)
            for j, ax in enumerate(axs.ravel()):
                if j >= k:
                    ax.axis("off")
                    continue
                sc = ax.scatter(f["x"], f["y"], s=0.5, c=U[:, j], cmap="viridis", vmin=0, vmax=np.percentile(U[:, j], 98), linewidths=0, rasterized=True)
                pu.tissue_axis(ax)
                r = x.loc[j + 1]
                ax.set_title(f"component {j + 1}: stability {r['stability']:.2f}, null (ii) {r['lean_cos']:.2f}, null (i) {r['noise_cos']:.2f}", fontsize=10)
                fig.colorbar(sc, ax=ax, shrink=0.6)
            fig.suptitle(f"{s}: usage of the components of the NMF with K = {k} on the anchor cells (unit: the cell and its {K} nearest tumor cells)", fontsize=12)
            fig.tight_layout(rect=(0, 0, 1, 0.97))
            pu.save_figure(fig, out + s + f"/usage_maps_K{k}.png")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help=f"{mu.QUICK_CELLS} cells per sample, 5000 anchor cells, K in {KS_QUICK}")
    ap.add_argument("--sample", type=int, choices=range(len(mu.SAMPLES)), help="computation of this sample only (index in module_utils.SAMPLES)")
    ap.add_argument("--dataset", type=int, choices=range(len(DATASETS)), help=f"with --sample: this data set only (index in {DATASETS})")
    ap.add_argument("--assemble", action="store_true", help="tables and figures from the nine parts (sample x data set)")
    ap.add_argument("--jobs", type=int, default=N_JOBS, help="NMF fits run side by side")
    args = ap.parse_args()
    assert not (args.assemble and args.sample is not None), "--sample and --assemble are separate stages"
    assert args.dataset is None or args.sample is not None, "--dataset needs --sample"
    t0 = time.time()
    ks = KS_QUICK if args.quick else KS
    out = mu.step_dir(STEP, args.quick, RUNG)
    shorts = [mu.short(s) for s in mu.SAMPLES]
    if args.sample is None and not args.assemble:
        shutil.rmtree(out, ignore_errors=True)
    if not args.assemble:                                   # computation stage
        for i_sample in (range(len(mu.SAMPLES)) if args.sample is None else [args.sample]):
            analyse(mu.SAMPLES[i_sample], i_sample, args.quick, ks, out + "parts/" + shorts[i_sample] + "/", args.jobs,
                    DATASETS if args.dataset is None else [DATASETS[args.dataset]])
            print(f"  {shorts[i_sample]}: {time.time() - t0:.0f} s", flush=True)
        if args.sample is not None:
            return

    # assembly stage
    parts = {(s, d): out + "parts/" + s + "/" + d + "/" for s in shorts for d in DATASETS}
    missing = [f"{s} {d}" for (s, d), folder in parts.items() if not os.path.exists(folder + "done.txt")]
    assert not missing, f"no complete part for {missing} in {out}parts/"
    for name in os.listdir(out):
        if name != "parts":
            shutil.rmtree(out + name) if os.path.isdir(out + name) else os.remove(out + name)
    for s in shorts:
        os.makedirs(out + s)
    read = lambda name: pd.concat([pd.read_csv(folder + name + ".csv") for (s, d), folder in parts.items() if name in tables_of(d)], ignore_index=True)
    runs, spec, vec, comps, summ, load = (read(name) for name in TABLES)
    run_cols = [c for c in runs.columns if c not in ("sample", "dataset")]
    assert (runs["quick"] == args.quick).all() and runs["K_list"].nunique() == 1 and runs["max_iter"].nunique() == 1 \
        and (runs.groupby("sample")[run_cols].nunique() == 1).all().all(), \
        "the parts come from different runs:\n" + runs[["sample", "dataset", "cells", "genes", "quick", "K_list", "max_iter"]].to_string()
    samples = runs[runs["dataset"] == "data"].drop(columns="dataset").reset_index(drop=True)
    figs = {s: {k: v for d in DATASETS for k, v in np.load(parts[(s, d)] + "figures.npz").items()} for s in shorts}
    comps = against_nulls(comps, {key: dict(np.load(folder + "signed.npz")) for key, folder in parts.items()})
    ks = sorted(comps["K"].unique())

    # eigenvalues above the noise floor of the data set
    rows = []
    for s in shorts:
        for d in DATASETS:
            x = spec[(spec["sample"] == s) & (spec["dataset"] == d)].set_index("rank")
            w, floor = x["eigenvalue"].values, x["noise_floor"].iloc[0]
            rows.append({"sample": s, "dataset": d, "noise_floor": floor, "eigenvalue_1": w[0], "eigenvalue_2": w[1],
                         "n_above_floor": int((w > floor).sum()), "n_above_1.5_floor": int((w > 1.5 * floor).sum()),
                         "sum_above_floor_from_rank_2": float(w[1:][w[1:] > floor].sum())})
    spec_sum = pd.DataFrame(rows)
    comps, summ = classify(comps, summ)

    samples.to_csv(out + "samples.csv", index=False)
    spec.to_csv(out + "spectrum.csv", index=False)
    spec_sum.to_csv(out + "spectrum_summary.csv", index=False)
    vec.round({"loading": 6}).to_csv(out + "eigenvectors.csv", index=False)
    comps.to_csv(out + "components.csv", index=False)
    summ.to_csv(out + "stability_summary.csv", index=False)
    load.round({"plus": 5, "minus": 5}).to_csv(out + "loadings.csv", index=False)
    figures(out, shorts, spec, comps, summ, figs, ks)

    si, ss = samples.set_index("sample"), spec_sum.set_index(["sample", "dataset"])
    tri = lambda f: " / ".join(f(s) for s in shorts)
    L = [f"Module-level NCD analysis, step 1a: module structure of the gene-level NCD at rung 0 ({time.strftime('%Y-%m-%d')})" + (" QUICK RUN" if args.quick else ""),
         "No stress score is read and no module list is fixed. Values in the order " + " / ".join(shorts) + ".",
         f"Genes with at least {MIN_MEAN:g} transcripts per cell: " + tri(lambda s: f"{si.loc[s, 'genes']}") + "; units (anchor cells with "
         f"{K} neighbours): " + tri(lambda s: f"{si.loc[s, 'units']:,}") + "; units of the two halves in space: " + tri(lambda s: f"{si.loc[s, 'units_space_A']:,} + {si.loc[s, 'units_space_B']:,}") + ".", "",
         "A. Gene-gene covariance of z between two halves of the transcripts: eigenvalues",
         f"  data set: largest eigenvalue; second; noise floor; eigenvalues (of the first {N_EIG}) above the floor; above 1.5 times the floor; sum above the floor from rank 2"]
    for d in DATASETS:
        L.append(f"    {d:<10} " + "; ".join(tri(lambda s: f"{ss.loc[(s, d), c]:{fmt}}") for c, fmt in (
            ("eigenvalue_1", ".3f"), ("eigenvalue_2", ".4f"), ("noise_floor", ".4f"), ("n_above_floor", "d"), ("n_above_1.5_floor", "d"), ("sum_above_floor_from_rank_2", ".3f"))))
    L += ["", "B. NMF of [z+, z-], components compared on their signed loadings. Stability: cosine between the fits on the two halves of the transcripts, or of the tissue (the smaller)",
          "  noise level (largest stability of a component of null (i), all K): " + tri(lambda s: f"{comps[comps['sample'] == s]['noise_level'].iloc[0]:.3f}"),
          f"  K: data components above the noise level; of null (ii); data beyond the nulls (above the noise level, cosine below {COS_MIN:g} with every component of both nulls at every K); "
          f"data with a stability of at least {COS_MIN:g}; mirror pairs in the data"]
    for k in ks:
        g = lambda s, d, c: summ[(summ["sample"] == s) & (summ["dataset"] == d) & (summ["K"] == k)][c].iloc[0]
        L.append(f"    {k:>2}: " + "; ".join(tri(lambda s: f"{int(g(s, d, c))}") for d, c in (
            ("data", "n_above_noise"), ("null_lean", "n_above_noise"), ("data", "n_beyond_nulls"), ("data", "n_reproducible"), ("data", "n_mirror_pairs"))))
    L.append("  largest stability of a component (K: data; null (i); null (ii)):")
    for k in ks:
        L.append(f"    {k:>2}: " + "; ".join(tri(lambda s: f"{comps[(comps['sample'] == s) & (comps['dataset'] == d) & (comps['K'] == k)]['stability'].max():.2f}") for d in DATASETS))
    L.append("  relative reconstruction error, all transcripts (K: data; null (i); null (ii)):")
    for k in ks:
        L.append(f"    {k:>2}: " + "; ".join(tri(lambda s: f"{summ[(summ['sample'] == s) & (summ['dataset'] == d) & (summ['K'] == k)]['relative_error'].iloc[0]:.4f}") for d in DATASETS))
    L.append(f"  fits that reached the limit of {int(samples['max_iter'].iloc[0])} iterations (not converged), of {5 * len(ks) * len(DATASETS)} per sample: " + tri(lambda s: f"{int(summ[summ['sample'] == s]['fits_at_max_iter'].sum())}")
             + "; most iterations of a reference fit: " + tri(lambda s: f"{int(summ[summ['sample'] == s]['n_iter'].max())}"))
    L.append("\nComputation: " + "; ".join(open(folder + "done.txt").read().strip() for folder in parts.values()))
    with open(out + "summary.txt", "w") as f:
        f.write("\n".join(L) + "\n")
    print("\n".join(L), flush=True)


if __name__ == "__main__":
    main()
