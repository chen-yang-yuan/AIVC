"""Helpers of the analysis "cytoplasmic activity given the nucleus" (framework F1; plans/ncd_conditional_exploration.md).

Score of gene g in cell i of sample s (sections 2.2 to 2.4 of the plan):
    y    = cytoplasmic value: log1p(1e4 c / C), regressed on log10(C + 1) and z-scored per gene over ALL tumor cells
           of the sample (clip 10); exactly X of output/3_ncd/expression/<sample>/adata_cytoplasmic_embedded.h5ad
    z    = (1, K nuclear principal components, log10(N + 1), log10(C + 1)); the components come from the same
           transform of the nuclear counts of the genes H_s (top N_NUCLEAR_GENES by mean nuclear count + all target genes)
    yhat = z' beta, least squares per gene and sample, cross-fitted over folds of spatial blocks
    r    = y - yhat, centred per gene within the sample; not scaled again
Cells of the analysis (I_s): tumor cells with at least one nuclear transcript.

Paths are resolved from the location of this file; the scripts are still run from their own folder (project rule).
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import sparse

_HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(_HERE, "..", "..", ".."))                      # repository root
DATA = os.path.join(ROOT, "data")
OUT_NCD = os.path.join(ROOT, "output", "3_ncd")
OUT_ROOT = os.path.join(OUT_NCD, "conditional")
GENE_SET_FILE = os.path.join(OUT_NCD, "expression", "enrichment", "overlap_genes_3plus_samples.npy")   # the 634 target genes
UTILS_PATH = os.path.join(DATA, "_utils") + os.sep

sys.path.insert(0, os.path.join(_HERE, ".."))                    # subtype_utils.py
sys.path.insert(0, os.path.join(_HERE, "..", "expression"))   # stress_utils.py (spatial blocks and folds)

SAMPLES = ["Xenium_5K_BC", "Xenium_5K_OC", "Xenium_5K_CC", "Xenium_5K_LC", "Xenium_5K_Prostate"]
SEED = 0
FIG_DPI = 300
QUICK_CELLS = 15000          # cells of I_s per sample in a development run (--quick)
N_NUCLEAR_GENES = 3000       # genes of the nuclear state: top by mean nuclear count in the sample (+ target genes)
K_GRID = [10, 20, 50, 100]   # numbers of nuclear components tried
K_MAIN = 50                  # number used for the score (proposed; reviewed after step 0)
N_FOLDS = 5                  # cross-fitting folds of 200 um spatial blocks
SCALE_MAX = 10.0             # clip of the z-scores, as in expression/2_embedding.py
TARGET_SUM = 1e4


def short(sample):
    return sample.replace("Xenium_5K_", "")


def step_dir(name, quick=False):
    """Output folder of a step: output/3_ncd/conditional/<name>/ (or <name>_quick/)."""
    return os.path.join(OUT_ROOT, name + ("_quick" if quick else "")) + os.sep


def save_figure(fig, path):
    fig.savefig(path, dpi=FIG_DPI, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------------------------------------------
def load_counts(sample):
    """Cytoplasmic and nuclear count matrices (csr, all tumor cells x all panel genes), cell ids, gene names."""
    processed = os.path.join(DATA, sample, "processed_data") + os.sep
    genes = np.load(processed + "gene_ids.npy", allow_pickle=True).astype(str)
    cells = np.load(processed + "cell_ids.npy", allow_pickle=True).astype(str)
    Xc = sparse.load_npz(processed + "cytoplasmic_expression_matrix.npz").tocsr()
    Xn = sparse.load_npz(processed + "nuclear_expression_matrix.npz").tocsr()
    assert Xc.shape == Xn.shape == (len(cells), len(genes)), "matrices do not match tumor cells x panel"
    return Xc, Xn, cells, genes


def thin(X, rng):
    """Two halves of the transcripts of one compartment: every transcript goes to half A with probability 0.5."""
    X = X.tocsr()
    A = X.copy()
    A.data = rng.binomial(X.data.astype(np.int64), 0.5).astype(X.data.dtype)
    B = X - A
    A.eliminate_zeros()
    B.eliminate_zeros()
    return A, B


def depth_of(X):
    """Depth of a compartment per cell: all decoded transcripts of the full panel."""
    return np.asarray(X.sum(axis=1)).ravel().astype(np.float64)


# ---------------------------------------------------------------------------------------------------------------
# Transform (2.2, 2.3)
# ---------------------------------------------------------------------------------------------------------------
def transform(counts, depth, block=256):
    """The transform of the subtype analysis on a dense count matrix (cells x genes) with the compartment depth of
    each cell: log1p(1e4 * count / depth), per-gene regression on log10(depth + 1) (with intercept), z-score per
    gene (ddof 1, as sc.pp.scale), clip at +-SCALE_MAX. A cell with depth 0 has the value 0 before the regression
    (as sc.pp.normalize_total leaves it). Works in place on a float32 copy, gene block by gene block.
    Returns the matrix and the parameters (mean of the log values, slope, sd, log depth and its mean)."""
    A = np.asarray(counts, dtype=np.float32)
    A = A.copy() if A is counts else A
    scale = np.where(depth > 0, TARGET_SUM / np.maximum(depth, 1.0), 0.0).astype(np.float32)
    logd = np.log10(depth + 1.0)
    lc = logd - logd.mean()
    lc32 = lc.astype(np.float32)
    n, m = A.shape
    mean_x, slope, sd = np.zeros(m), np.zeros(m), np.ones(m)
    for j in range(0, m, block):
        B = A[:, j:j + block]
        B *= scale[:, None]
        np.log1p(B, out=B)
        B64 = B.astype(np.float64)
        mu = B64.mean(axis=0)
        b = (lc @ B64) / (lc @ lc)
        B64 -= mu + np.outer(lc, b)
        B64 = B64.astype(np.float32).astype(np.float64)   # the stored objects keep the residuals as float32
        m2 = B64.mean(axis=0)
        s = B64.std(axis=0, ddof=1)
        s[s == 0] = 1.0
        B[:] = np.clip((B64 - m2) / s, -SCALE_MAX, SCALE_MAX).astype(np.float32)
        mean_x[j:j + block], slope[j:j + block], sd[j:j + block] = mu, b, s
    return A, {"mean_x": mean_x, "slope": slope, "sd": sd, "logd": logd, "logd_mean": logd.mean()}


def nuclear_gene_list(Xn_cells, genes, target_genes):
    """Genes H_s of the nuclear state: the N_NUCLEAR_GENES panel genes with the highest mean nuclear count over the
    cells of the analysis, plus every target gene not among them. Returns the column indices (panel order) and a
    boolean array (same order) that marks the genes that are in the top list."""
    mean_n = np.asarray(Xn_cells.mean(axis=0)).ravel()
    top = np.zeros(len(genes), dtype=bool)
    top[np.argsort(-mean_n, kind="stable")[:N_NUCLEAR_GENES]] = True
    keep = top | np.isin(genes, target_genes)
    idx = np.flatnonzero(keep)
    return idx, top[idx]


def principal_components(U, k):
    """First k principal components of the (already centred) matrix U (cells x genes, float32) through the gene by
    gene covariance. Returns the scores (cells x k, float32), the loadings (genes x k) and the share of the total
    variance held by each component."""
    n = U.shape[0]
    C = (U.T @ U).astype(np.float64) / (n - 1)
    w, V = np.linalg.eigh(C)
    order = np.argsort(-w)[:k]
    V = V[:, order]
    V *= np.sign(V[np.abs(V).argmax(axis=0), np.arange(V.shape[1])])     # fixed sign: largest loading positive
    return (U @ V.astype(np.float32)), V, w[order] / w.sum()


def nuclear_state(Xn_cells, depth_n, idx, k):
    """Nuclear transform on the genes idx over the cells of the analysis and its first k principal components.
    Returns the scores, the share of variance per component and the transformed matrix U (cells x genes)."""
    U, _ = transform(Xn_cells[:, idx].toarray().astype(np.float32), depth_n)
    P, _, share = principal_components(U, k)
    return P, share, U


def design(P, k, logn, logc):
    """z = (1, first k components, log10(N + 1), log10(C + 1)) as float64."""
    return np.column_stack([np.ones(len(logn)), P[:, :k].astype(np.float64), logn, logc])


# ---------------------------------------------------------------------------------------------------------------
# Prediction and score (2.4)
# ---------------------------------------------------------------------------------------------------------------
def fit_predict(Z, Y, folds=None):
    """Least-squares prediction of every column of Y (cells x genes) from Z (cells x predictors).
    folds=None: in-sample fit. Else cross-fitted: the coefficients of a cell come from the cells of the other folds.
    Returns the prediction (float32)."""
    G = Z.T @ Z
    Y64 = None
    B = Z.T @ Y.astype(np.float64) if Y.shape[1] <= 1024 else np.column_stack(
        [Z.T @ Y[:, j:j + 512].astype(np.float64) for j in range(0, Y.shape[1], 512)])
    if folds is None:
        return (Z @ np.linalg.solve(G, B)).astype(np.float32)
    out = np.empty(Y.shape, dtype=np.float32)
    for f in np.unique(folds):
        m = folds == f
        Zf = Z[m]
        Gf, Bf = Zf.T @ Zf, Zf.T @ Y[m].astype(np.float64)
        out[m] = (Zf @ np.linalg.solve(G - Gf, B - Bf)).astype(np.float32)
    return out


def residual(Y, Yhat):
    """Score r = y - yhat, centred per gene."""
    R = Y - Yhat
    R -= R.mean(axis=0, dtype=np.float64).astype(np.float32)
    return R


def r_squared(Y, R):
    """1 - sum r^2 / sum (y - mean y)^2 per column (r centred)."""
    Yc = Y - Y.mean(axis=0, dtype=np.float64).astype(np.float32)
    return 1.0 - np.einsum("ij,ij->j", R, R, dtype=np.float64) / np.einsum("ij,ij->j", Yc, Yc, dtype=np.float64)


def column_correlation(A, B):
    """Pearson correlation of matching columns of A and B."""
    A = A - A.mean(axis=0, dtype=np.float64).astype(np.float32)
    B = B - B.mean(axis=0, dtype=np.float64).astype(np.float32)
    num = np.einsum("ij,ij->j", A, B, dtype=np.float64)
    den = np.sqrt(np.einsum("ij,ij->j", A, A, dtype=np.float64) * np.einsum("ij,ij->j", B, B, dtype=np.float64))
    return num / np.where(den > 0, den, np.nan)


def spearman_brown(rho):
    """Reliability at full depth from the correlation of two halves."""
    return 2 * rho / (1 + rho)
