"""NCD diagnostic check: direct evidence that the NCD score of a gene program reflects the cell-wide lean
(plans/ncd_diagnosis.md, section 3.7). Asked for by the advisor after the embedding of section 3: the UMAPs show
it only indirectly. Three panels per sample, for two score definitions; nothing is clustered and no stress score
is read.

Samples: BC, OC, CC, each on its own (the samples of the residual-based analysis). Cells: tumor cells with at
least one nuclear transcript. Programs: the 46 primary programs (set_utils.load_programs).

Scores of program p in cell i (single cells; C, N = cytoplasmic and nuclear transcripts summed over the genes of p)
  ratio      L = log2(C / N) with the rules of the raw ratio (set_utils.program_score): the score of the embedding
             of section 3. Its per-sample z-score is a linear change per program and leaves every correlation here
             unchanged; the depth correction is not applied.
  residual   z = sum of (c - t pi_g) / sqrt(sum of t pi_g (1 - pi_g)) over the genes of p, pi_g = cytoplasmic share
             of gene g over the cells of the sample: the pooled program score of the gene-baseline task
             (plans/ncd_module_gene_baseline.md; module/shared/residual_utils.py). 0 without a transcript.
No other score (in particular none with a cell baseline).

Panel 1  every program follows the lean
  Spearman over the cells of the program score with
    nuclear share (other genes)   nuclear transcripts / all transcripts of the cell, counted over the coding genes
                                  that are NOT in the program, so the program does not enter its own covariate
    nucleus share of the cell area   nucleus area / cell area: uses no transcript
  A score is positive towards the cytoplasm, so a program that follows the lean has a negative correlation.
Panel 2  all programs look alike
  Pearson correlation of the scores between every pair of programs (46 x 46), in the data and in one draw of the
  count-preserving null (every (cell, gene) pair keeps its transcripts; their compartments are drawn with pi_g).
  The null removes the lean and keeps what programs share by counting the same genes.
Panel 3  what is reproducible beyond the lean
  The transcripts are split into two halves A and B (each transcript to A with probability 0.5). Per program:
    total        Pearson correlation of the score between the halves: what is reproducible in a single cell
    lean         the part of that correlation that goes through the cell-wide lean. Lean of a cell for program p in
                 a half = the same score computed on all coding genes outside p in that half (l_A, l_B). Part =
                 cov(s_A, l_B) cov(s_B, l_A) / cov(l_A, l_B) / (sd(s_A) sd(s_B)).
    beyond       total - lean
  s_A and l_B share neither a gene nor a transcript, so their counting noise is independent, and the two lean
  estimates l_A, l_B stand in for the true lean without the bias a regression on one noisy estimate would have.
  The decomposition is linear: a part of the lean that is not linear in l counts as "beyond".
    control      the same decomposition on counts simulated with a cell-wide lean and nothing else: every (cell,
                 gene) pair keeps its transcripts and their compartments are drawn with
                 expit(logit pi_g + a_i), a_i = logit of the cell's cytoplasmic share minus logit of the share
                 expected from its genes. Its "beyond" is what the method returns when nothing is there.

Checks: the pooled counts equal those of set_utils.sample_counts (the embedding); the residual z equals the
z stored by the gene-baseline task (module/gene_baseline/1_scores/<sample>_scores.npz).

Output, output/3_ncd/diagnostic/5_lean_evidence/:
  <sample>/summary.png                         the three panels in one figure
  <sample>/1_correlation_with_lean.png, .csv   panel 1
  <sample>/2_program_correlation.png           panel 2 (data and null, both scores)
  <sample>/2_program_correlation_<score>_<data|null>.csv
  <sample>/3_split_half.png, .csv              panel 3
  summary.csv, summary.txt                     one row per sample and score

Usage (from this folder):  python3 5_lean_evidence.py        (local, about 3 min)
"""
import os
import shutil
import time
import warnings

warnings.filterwarnings("ignore")

import anndata
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata

import set_utils as su

nr = su.nr
STEP = "5_lean_evidence"
SAMPLES = ["Xenium_5K_BC", "Xenium_5K_OC", "Xenium_5K_CC"]
SCORES = {"ratio": "Ratio-based score (L of the pooled counts)", "residual": "Residual-based score (gene baseline)"}
COVARIATES = {"nuclear_share_other_genes": "nuclear share\n(other genes)", "nucleus_area_share": "nucleus share\nof the cell area"}
MODULE_SCORES = "../../../output/3_ncd/module/gene_baseline/1_scores/{}_scores.npz"
COLORS = {"total": "#bdbdbd", "beyond": "#b2182b"}


# ------------------------------------------------------------------------------------------------ scores
def program_scores(Xc, Xn, pi, M):
    """Both scores of every program, and the same scores on the coding genes outside the program, from the counts
    given (csr, cells x genes) and the baseline shares pi. Returns a dict of dense arrays cells x programs:
    ratio, residual (the program), ratio_other, residual_other (the lean without the program), C, N, C_other,
    N_other."""
    Xc, Xn = Xc.astype(np.float64), Xn.astype(np.float64)
    T = Xc + Xn
    p = np.nan_to_num(pi, nan=0.5)
    dense = lambda X: np.asarray(X.todense()) if sparse.issparse(X) else np.asarray(X)
    C, N = dense(Xc @ M), dense(Xn @ M)
    E = C - dense(T @ sparse.csr_matrix(M.multiply(p[:, None])))            # sum of c - t pi over the program
    V = dense(T @ sparse.csr_matrix(M.multiply((p * (1 - p))[:, None])))    # sum of t pi (1 - pi)
    c_all, n_all = np.asarray(Xc.sum(axis=1)), np.asarray(Xn.sum(axis=1))
    e_all = c_all - np.asarray(T @ p)[:, None]
    v_all = np.asarray(T @ (p * (1 - p)))[:, None]
    z = lambda e, v: np.where(v > 1e-12, e / np.sqrt(np.where(v > 1e-12, v, 1.0)), 0.0)
    C_o, N_o = c_all - C, n_all - N
    return {"ratio": su.program_score(C, N).astype(np.float64), "residual": z(E, V),
            "ratio_other": su.program_score(C_o, N_o).astype(np.float64), "residual_other": z(e_all - E, v_all - V),
            "C": C, "N": N, "C_other": C_o, "N_other": N_o}


def null_draw(Xc, Xn, pi, rng):
    """One draw of the count-preserving null: every (cell, gene) pair keeps its transcripts, their compartments are
    drawn with the cytoplasmic share of the gene."""
    T = (Xc + Xn).tocsr().astype(np.int64)
    T.sort_indices()
    c0 = rng.binomial(T.data, np.nan_to_num(pi, nan=0.5)[T.indices])
    mk = lambda d: sparse.csr_matrix((d, T.indices.copy(), T.indptr.copy()), shape=T.shape)
    return mk(c0), mk(T.data - c0)


def lean_only_draw(Xc, Xn, pi, rng):
    """Counts simulated with a cell-wide lean and nothing else (control of panel 3): every (cell, gene) pair keeps
    its transcripts; their compartments are drawn with expit(logit pi_g + a_i), a_i = logit of the cytoplasmic share
    of the cell (with half a transcript added to each compartment) minus logit of the share expected from its
    genes. Shares are limited to [0.001, 0.999] before the logit."""
    logit = lambda x: np.log(np.clip(x, 1e-3, 1 - 1e-3) / (1 - np.clip(x, 1e-3, 1 - 1e-3)))
    p = np.nan_to_num(pi, nan=0.5)
    T = (Xc + Xn).tocsr().astype(np.int64)
    T.sort_indices()
    total = np.asarray(T.sum(axis=1)).ravel()
    a = logit((np.asarray(Xc.sum(axis=1)).ravel() + 0.5) / (total + 1.0)) - logit(np.asarray(T @ p).ravel() / total)
    rows = np.repeat(np.arange(T.shape[0]), np.diff(T.indptr))
    c0 = rng.binomial(T.data, 1 / (1 + np.exp(-(logit(p[T.indices]) + a[rows]))))
    mk = lambda d: sparse.csr_matrix((d, T.indices.copy(), T.indptr.copy()), shape=T.shape)
    return mk(c0), mk(T.data - c0)


def split_half(Xc, Xn, pi, M, rng):
    """Panel 3 for the counts given, per score: split-half correlation of every program (total), its part through
    the lean, and the split-half correlation of the lean itself (arrays over the programs)."""
    (Ac, An), (Bc, Bn) = halves(Xc, Xn, rng)
    HA, HB = program_scores(Ac, An, pi, M), program_scores(Bc, Bn, pi, M)
    out = {}
    for sc in SCORES:
        sA, sB, lA, lB = HA[sc], HB[sc], HA[sc + "_other"], HB[sc + "_other"]
        sd = sA.std(axis=0) * sB.std(axis=0)
        out[sc] = {"total": cov_columns(sA, sB) / sd,
                   "through": cov_columns(sA, lB) * cov_columns(sB, lA) / cov_columns(lA, lB) / sd,
                   "lean": cov_columns(lA, lB) / (lA.std(axis=0) * lB.std(axis=0))}
    return out


def halves(Xc, Xn, rng):
    """Two halves of the transcripts: every transcript goes to half A with probability 0.5, within its compartment."""
    out = []
    for X in (Xc, Xn):
        X = X.tocsr().astype(np.int64)
        A = X.copy()
        A.data = rng.binomial(X.data, 0.5)
        out.append((A, X - A))
    return (out[0][0], out[1][0]), (out[0][1], out[1][1])


def spearman_columns(A, B):
    """Spearman correlation of every column of A with the same column of B; rows with a missing value in the
    column of B are left out of that column."""
    out = np.full(A.shape[1], np.nan)
    for j in range(A.shape[1]):
        ok = np.isfinite(B[:, j])
        a, b = rankdata(A[ok, j]), rankdata(B[ok, j])
        a, b = a - a.mean(), b - b.mean()
        den = np.sqrt((a ** 2).sum() * (b ** 2).sum())
        out[j] = (a * b).sum() / den if den > 0 else np.nan
    return out


def cov_columns(A, B):
    """Covariance of every column of A with the same column of B."""
    return ((A - A.mean(axis=0)) * (B - B.mean(axis=0))).mean(axis=0)


# ------------------------------------------------------------------------------------------------ figures
def category_breaks(cats):
    return [i for i in range(1, len(cats)) if cats[i] != cats[i - 1]]


def draw_lean(ax, t, names, cats, fig, labels=True):
    """Panel 1: programs x (score, covariate) heat map of the Spearman correlation."""
    cols = [(s, c) for s in SCORES for c in COVARIATES]
    v = np.column_stack([t.loc[t["score"] == s].set_index("program").loc[names, c].values for s, c in cols])
    im = ax.imshow(v, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    for i in range(v.shape[0]):
        for j in range(v.shape[1]):
            ax.text(j, i, f"{v[i, j]:+.2f}", ha="center", va="center", fontsize=7, color="w" if abs(v[i, j]) > 0.6 else "k")
    for b in category_breaks(cats):
        ax.axhline(b - 0.5, color="k", lw=0.6)
    ax.axvline(len(COVARIATES) - 0.5, color="k", lw=1.2)
    ax.set_xticks(range(len(cols))); ax.set_xticklabels([f"{s}\n{COVARIATES[c]}" for s, c in cols], fontsize=8)
    ax.set_yticks(range(len(names))); ax.set_yticklabels(names if labels else [], fontsize=8)
    ax.xaxis.tick_top()
    fig.colorbar(im, ax=ax, shrink=0.5, pad=0.02, label="Spearman over the cells")
    ax.set_title("1  Program score against the cell-wide lean\n(negative: the program follows the lean)", fontsize=11, pad=42)


def draw_matrix(ax, R, cats, title, fig, names=None):
    """Panel 2: one program x program correlation matrix."""
    im = ax.imshow(R, cmap="RdBu_r", vmin=-1, vmax=1)
    for b in category_breaks(cats):
        ax.axhline(b - 0.5, color="k", lw=0.4); ax.axvline(b - 0.5, color="k", lw=0.4)
    if names is None:
        ax.set_xticks([]); ax.set_yticks([])
    else:
        ax.set_xticks(range(len(names))); ax.set_xticklabels(names, rotation=90, fontsize=6)
        ax.set_yticks(range(len(names))); ax.set_yticklabels(names, fontsize=6)
    off = R[~np.eye(len(R), dtype=bool)]
    ax.set_title(f"{title}\nmedian r between programs {np.median(off):+.2f}", fontsize=10)
    return im


def draw_split(axs, t, names, cats, labels=True):
    """Panel 3: per program the split-half correlation (total) and its part beyond the lean, one axis per score."""
    y = np.arange(len(names))
    for ax, s in zip(axs, SCORES):
        d = t[t["score"] == s].set_index("program").loc[names]
        ax.barh(y, d["split_half_total"], color=COLORS["total"], height=0.8, label="total (split-half correlation)")
        ax.barh(y, d["split_half_beyond_lean"], color=COLORS["beyond"], height=0.45, label="beyond the lean")
        ax.plot(d["control_beyond_lean"], y, "k|", ms=7, mew=1.2, label="beyond the lean if the lean were all (simulated control)")
        for b in category_breaks(cats):
            ax.axhline(b - 0.5, color="k", lw=0.4)
        ax.axvline(0, color="k", lw=0.6)
        ax.set_ylim(len(names) - 0.5, -0.5)
        ax.set_yticks(y); ax.set_yticklabels(names if (labels and ax is axs[0]) else [], fontsize=8)
        ax.set_xlabel("correlation between the two transcript halves", fontsize=9)
        ax.set_title(f"{s} score\nmedian total {d['split_half_total'].median():.2f}, beyond the lean {d['split_half_beyond_lean'].median():+.3f} "
                     f"(control {d['control_beyond_lean'].median():+.3f})", fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
    axs[0].legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(1.0, -0.045), ncol=3)


def save(fig, path):
    fig.savefig(path, dpi=nr.FIG_DPI, bbox_inches="tight")
    plt.close(fig)


def figures(s, lean, mats, split, names, cats, out):
    fig, ax = plt.subplots(figsize=(8.5, 15))
    draw_lean(ax, lean, names, cats, fig)
    fig.suptitle(f"{s}: correlation of the program scores with the nuclear share of the cell", fontsize=12, y=1.0)
    save(fig, out + "1_correlation_with_lean.png")

    fig, axs = plt.subplots(2, 2, figsize=(21, 20))
    for i, sc in enumerate(SCORES):
        for j, run in enumerate(("data", "null")):
            im = draw_matrix(axs[i, j], mats[(sc, run)], cats, f"{sc} score, {'data' if run == 'data' else 'count-preserving null'}", fig, names)
    fig.colorbar(im, ax=axs, shrink=0.4, pad=0.02, label="Pearson r of the scores between two programs")
    fig.suptitle(f"{s}: 2  Correlation of the scores between programs (programs in the order of their categories)", fontsize=13, y=0.93)
    save(fig, out + "2_program_correlation.png")

    fig, axs = plt.subplots(1, 2, figsize=(13, 13), gridspec_kw={"wspace": 0.08})
    draw_split(axs, split, names, cats)
    fig.suptitle(f"{s}: 3  What is reproducible in a program score, and how much of it is beyond the cell-wide lean", fontsize=12, y=0.95)
    save(fig, out + "3_split_half.png")

    # the three panels in one figure
    fig = plt.figure(figsize=(40, 16))
    outer = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.9, 1.5], wspace=0.2)
    draw_lean(fig.add_subplot(outer[0]), lean, names, cats, fig)
    mid = outer[1].subgridspec(2, 2, wspace=0.05, hspace=0.12)
    for i, sc in enumerate(SCORES):
        for j, run in enumerate(("data", "null")):
            draw_matrix(fig.add_subplot(mid[i, j]), mats[(sc, run)], cats,
                        f"{'2  Correlation between programs (colours as in panel 1).  ' if (i, j) == (0, 0) else ''}{sc} score, "
                        f"{'data' if run == 'data' else 'count-preserving null'}", fig)
    right = outer[2].subgridspec(1, 2, wspace=0.06)
    a1, a2 = fig.add_subplot(right[0]), fig.add_subplot(right[1])
    draw_split([a1, a2], split, names, cats)
    a1.set_title("3  Reproducible signal and its part beyond the lean\n" + a1.get_title(), fontsize=10)
    fig.suptitle(f"{s}: do the NCD scores of gene programs carry more than the cell-wide lean? "
                 f"({SCORES['ratio']}; {SCORES['residual']})", fontsize=15, y=0.97)
    save(fig, out + "summary.png")


# ------------------------------------------------------------------------------------------------ one sample
def analyse(j, sample, root):
    s = nr.short(sample)
    out = f"{root}{s}/"
    os.makedirs(out, exist_ok=True)
    Xc, Xn, cells, genes = nr.load_counts(sample)
    names, cats, M = su.load_programs(genes)
    M = M.astype(np.float64)
    tc, tn = np.asarray(Xc.sum(axis=0)).ravel().astype(float), np.asarray(Xn.sum(axis=0)).ravel().astype(float)
    with np.errstate(invalid="ignore"):
        pi = np.where(tc + tn > 0, tc / (tc + tn), np.nan)
    D = program_scores(Xc, Xn, pi, M)

    # checks: counts of the embedding, z of the gene-baseline task
    C0, N0, table, _, _ = su.sample_counts(j_embedding(sample), sample, "data")
    assert (table["cell_id"].values == cells).all() and (C0 == D["C"]).all() and (N0 == D["N"]).all(), "counts differ from the embedding"
    ref = np.load(MODULE_SCORES.format(s), allow_pickle=True)
    assert (ref["cells"].astype(str) == cells).all() and list(ref["programs"].astype(str)) == names, "cells or programs differ from the gene-baseline task"
    z_diff = float(np.abs(ref["z"] - D["residual"]).max())
    assert z_diff < 1e-3, z_diff

    # panel 1
    with np.errstate(invalid="ignore"):
        share_other = np.where(D["C_other"] + D["N_other"] > 0, D["N_other"] / (D["C_other"] + D["N_other"]), np.nan)
    area = np.repeat(table["nucleus_area_share"].values[:, None], len(names), axis=1)
    n_genes = np.asarray(M.sum(axis=0)).ravel().astype(int)
    lean = pd.concat([pd.DataFrame({"sample": s, "score": sc, "program": names, "category": cats, "genes": n_genes,
                                    "mean_transcripts": (D["C"] + D["N"]).mean(axis=0),
                                    "nuclear_share_other_genes": spearman_columns(D[sc], share_other),
                                    "nucleus_area_share": spearman_columns(D[sc], area)}) for sc in SCORES], ignore_index=True)
    lean.to_csv(out + "1_correlation_with_lean.csv", index=False)

    # panel 2
    N_ = null_draw(Xc, Xn, pi, np.random.default_rng([nr.SEED, j, 11]))
    D0 = program_scores(N_[0], N_[1], pi, M)
    shared = np.asarray((M.T @ M).todense()) > 0
    offd = ~np.eye(len(names), dtype=bool)
    mats, rows = {}, {sc: {} for sc in SCORES}
    for sc in SCORES:
        for run, d in (("data", D), ("null", D0)):
            R = np.corrcoef(d[sc].T)
            mats[(sc, run)] = R
            pd.DataFrame(R, index=names, columns=names).to_csv(out + f"2_program_correlation_{sc}_{run}.csv")
            rows[sc].update({f"median_r_programs_{run}": float(np.median(R[offd])), f"min_r_programs_{run}": float(R[offd].min()),
                             f"share_pairs_positive_{run}": float((R[offd] > 0).mean()),
                             f"median_r_programs_no_shared_gene_{run}": float(np.median(R[offd & ~shared])),
                             f"median_r_programs_shared_gene_{run}": float(np.median(R[offd & shared])),
                             f"variance_first_component_{run}": float(np.linalg.eigvalsh(R)[-1] / len(R))})
    del D0, N_

    # panel 3
    obs = split_half(Xc, Xn, pi, M, np.random.default_rng([nr.SEED, j, 12]))
    sim = split_half(*lean_only_draw(Xc, Xn, pi, np.random.default_rng([nr.SEED, j, 13])), pi, M, np.random.default_rng([nr.SEED, j, 14]))
    parts = []
    for sc in SCORES:
        o, c = obs[sc], sim[sc]
        parts.append(pd.DataFrame({"sample": s, "score": sc, "program": names, "category": cats, "genes": n_genes,
                                   "split_half_total": o["total"], "split_half_through_lean": o["through"],
                                   "split_half_beyond_lean": o["total"] - o["through"], "share_through_lean": o["through"] / o["total"],
                                   "lean_split_half": o["lean"],
                                   "control_total": c["total"], "control_beyond_lean": c["total"] - c["through"]}))
    split = pd.concat(parts, ignore_index=True)
    split.to_csv(out + "3_split_half.csv", index=False)

    figures(s, lean, mats, split, names, cats, out)
    summary = []
    for sc in SCORES:
        a, b = lean[lean["score"] == sc], split[split["score"] == sc]
        summary.append({"sample": s, "score": sc, "cells": len(cells), "programs": len(names),
                        **{f"{k}_{c}": f(a[c]) for c in COVARIATES for k, f in (("median_rho", np.median), ("weakest_rho", np.max), ("strongest_rho", np.min))},
                        "programs_negative_with_nuclear_share": int((a["nuclear_share_other_genes"] < 0).sum()),
                        **rows[sc],
                        "median_split_half_total": float(b["split_half_total"].median()),
                        "median_split_half_beyond_lean": float(b["split_half_beyond_lean"].median()),
                        "largest_split_half_beyond_lean": float(b["split_half_beyond_lean"].max()),
                        "program_largest_beyond_lean": b.loc[b["split_half_beyond_lean"].idxmax(), "program"],
                        "median_share_through_lean": float(b["share_through_lean"].median()),
                        "lowest_share_through_lean": float(b["share_through_lean"].min()),
                        "median_lean_split_half": float(b["lean_split_half"].median()),
                        "control_median_split_half_total": float(b["control_total"].median()),
                        "control_median_beyond_lean": float(b["control_beyond_lean"].median()),
                        "control_largest_beyond_lean": float(b["control_beyond_lean"].max()),
                        "check_largest_difference_of_z_from_gene_baseline_task": z_diff})
    return summary, lean, split


def j_embedding(sample):
    """Index of the sample in the embedding step (its random seeds; not used for the observed counts)."""
    return su.SAMPLES.index(sample)


def main():
    t0 = time.time()
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60)
    root = su.step_dir(STEP)
    shutil.rmtree(root, ignore_errors=True)
    os.makedirs(root, exist_ok=True)
    summary, leans, splits = [], [], []
    for j, sample in enumerate(SAMPLES):
        a, b, c = analyse(j, sample, root)
        summary += a; leans.append(b); splits.append(c)
        print(f"{nr.short(sample)} done, {time.time() - t0:.0f} s", flush=True)
    summary = pd.DataFrame(summary)
    summary.to_csv(root + "summary.csv", index=False)
    lean, split = pd.concat(leans), pd.concat(splits)
    show = lambda t, col: t.pivot_table(index="program", columns=["sample", "score"], values=col, sort=False).round(3).to_string()
    lines = ["NCD diagnostic check: do the NCD scores of gene programs carry more than the cell-wide lean?",
             "plans/ncd_diagnosis.md, section 3.7", "",
             "Scores: ratio = L of the pooled counts of a program (the score of the embedding of section 3); residual = pooled z against the gene baseline.",
             "Samples on their own; single cells; 46 primary programs.", "",
             "Summary (one column per sample and score)", summary.set_index(["sample", "score"]).T.to_string(), "",
             "Panel 1: Spearman of the program score with the nuclear share of the cell over the genes outside the program", show(lean, "nuclear_share_other_genes"), "",
             "Panel 1: Spearman of the program score with the nucleus share of the cell area", show(lean, "nucleus_area_share"), "",
             "Panel 3: split-half correlation of the program score (total)", show(split, "split_half_total"), "",
             "Panel 3: its part beyond the cell-wide lean", show(split, "split_half_beyond_lean"), "",
             f"{time.time() - t0:.0f} s"]
    open(root + "summary.txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
