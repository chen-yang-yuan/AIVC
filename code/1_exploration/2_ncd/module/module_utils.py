"""Shared constants and helpers of the module-level NCD analysis (plans/ncd_module_exploration.md).

The analysis revises the pathway-level analysis (../pathway/, plans/ncd_pathway_exploration.md), which stays as it
is: nothing in ../pathway/ and nothing in output/1_exploration/ncd/pathway/ is written by this folder. Helpers of the
pathway analysis are imported unchanged (pathway_utils as pu; ncd_ratio_utils as nr through it).

Score. Within one sample, cell i, gene g, c = cytoplasmic count, n = nuclear count, t = c + n:
    c | t ~ Binomial(t, p),  logit p = expected log ratio c / n
    rung 0   expected log ratio b_g (gene baseline, per sample);  rung 1   b_g + a_i (one shift per cell)
    residual e = c - t p,  variance v = t p (1 - p);  both are summed over the cells of a unit
    gene-level NCD of a unit:  delta = sum e / sum v (one-step estimate of the log odds ratio; the effect size)
                               z = sum e / sqrt(sum v) (test statistic; variance 1 under the model)
A unit is a cell, or a cell and its k nearest tumor cells (the neighbourhood).

Importing this module puts ../pathway on the import path. Scripts run from their own folder (relative paths).

Contents
  constants, step_dir (output folder, guarded: always inside output/1_exploration/ncd/module/)
  data            load_sample
  model           gene_baseline, pairs, expected_fraction, residuals, fit_cell_shift
  units           anchor_cells, unit_matrix, unit_sums, unit_ncd, z_matrix
  halves, nulls   thin, null_counts
  components      match_components
"""
import os
import sys

sys.dont_write_bytecode = True    # no __pycache__ in ../pathway/: that folder is not written by this analysis
_HERE = os.path.dirname(os.path.abspath(__file__))
_p = os.path.join(_HERE, "..", "pathway")
if _p not in sys.path:
    sys.path.insert(0, _p)

import anndata
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import linear_sum_assignment
from scipy.special import expit

import pathway_utils as pu

nr = pu.nr

# ---------------------------------------------------------------------------------------------------------------
# Constants
SAMPLES = pu.SAMPLES                      # BC, OC, CC; each analysed on its own
OUT_ROOT = "../../../../output/1_exploration/ncd/module/"
FIG_DPI = pu.FIG_DPI                      # 300
SEED = pu.SEED
QUICK_CELLS = pu.QUICK_CELLS              # 20000 cells per sample in a quick run
MAIN_NEIGHBOURS = pu.MAIN_NEIGHBOURS      # 20
UNIT_SIZES = [0] + list(pu.NEIGHBOUR_SIZES)   # neighbours of a unit: 0 = the single cell, then 10, 20, 50
RUNGS = {0: "R0_gene", 1: "R1_cell"}      # adjustment ladder; folder of the steps that depend on the rung
B_LIMIT = 15.0                            # limit of a log ratio (a gene seen in one compartment only)
A_LIMIT = 10.0                            # limit of a cell shift
TIE_DECIMALS = 9                          # delta and z are rounded to this before a rank statistic (ties)
short = pu.short


def step_dir(name, quick=False, rung=None):
    """Output folder of a step: OUT_ROOT/<name>/ (or <name>_quick/), with the folder of the rung below it if a rung
    is given. Guard: the folder is always inside output/1_exploration/ncd/module/, so a script of this analysis
    cannot write to or empty a folder of another analysis."""
    d = os.path.join(OUT_ROOT, name + ("_quick" if quick else ""), RUNGS[rung] if rung is not None else "")
    d = os.path.normpath(d) + "/"
    root = os.path.realpath(OUT_ROOT)
    assert os.path.realpath(d).startswith(root + os.sep) and root.endswith(os.path.join("ncd", "module")), d
    return d


# ---------------------------------------------------------------------------------------------------------------
# Data
def load_sample(sample, quick_cells=None, rng=None):
    """Counts and cell table of one sample. Xc, Xn: csr, cells x protein-coding panel genes (cells: tumor cells with
    at least one nuclear transcript; ncd_ratio_utils.load_counts). Cell table: cell_id, cyto and nuc (transcripts of
    the cell over all coding genes), depth, log_depth, cyto_share, coordinates and areas from
    intermediate_data/adata.h5ad, nucleus_area_share. No output of another analysis is read."""
    Xc, Xn, cells, genes = nr.load_counts(sample, quick_cells, rng)
    tc, tn = np.asarray(Xc.sum(axis=1)).ravel(), np.asarray(Xn.sum(axis=1)).ravel()
    ad = anndata.read_h5ad(f"../../../../data/{sample}/intermediate_data/adata.h5ad", backed="r")
    obs = ad.obs[["cell_id"] + pu.OBS_COLS].copy()
    obs["cell_id"] = obs["cell_id"].astype(str)
    obs = obs.set_index("cell_id").reindex(cells)
    assert not obs[pu.OBS_COLS].isna().any().any(), "a cell of the analysis lacks coordinates or areas in the AnnData"
    table = pd.DataFrame({"cell_id": cells, "cyto": tc.astype(int), "nuc": tn.astype(int),
                          "depth": (tc + tn).astype(int), "log_depth": np.log10(tc + tn + 1.0),
                          "cyto_share": tc / (tc + tn), **{k: obs[k].values.astype(float) for k in pu.OBS_COLS}})
    table["nucleus_area_share"] = table["nucleus_area"] / table["cell_area"]
    return Xc, Xn, table, np.asarray(genes, dtype=str)


# ---------------------------------------------------------------------------------------------------------------
# Model
def gene_baseline(Xc, Xn):
    """Baseline of every gene over the cells of the sample: DataFrame with c, n, t (transcripts), cells (cells with
    the gene), pi = c / t (nan for a gene without transcripts), b = log(c / n) limited to +-B_LIMIT, and
    se_b = sqrt(1 / c + 1 / n) (nan if one of them is 0)."""
    c = np.asarray(Xc.sum(axis=0)).ravel().astype(np.float64)
    n = np.asarray(Xn.sum(axis=0)).ravel().astype(np.float64)
    t = c + n
    cells = np.asarray(((Xc + Xn) > 0).sum(axis=0)).ravel()
    with np.errstate(invalid="ignore", divide="ignore"):
        pi = np.where(t > 0, c / t, np.nan)
        b = np.clip(np.log(c / n), -B_LIMIT, B_LIMIT)
        se = np.where((c > 0) & (n > 0), np.sqrt(1 / c + 1 / n), np.nan)
    return pd.DataFrame({"c": c.astype(np.int64), "n": n.astype(np.int64), "t": t.astype(np.int64), "cells": cells,
                         "pi": pi, "b": b, "se_b": se})


def pairs(Xc, Xn):
    """Non-empty (cell, gene) pairs: row, column, cytoplasmic count c and total t (float64)."""
    r, g, c, n = nr.pairs(Xc, Xn)
    return r, g, c.astype(np.float64), (c + n).astype(np.float64)


def expected_fraction(rows, cols, b, a=None):
    """Expected cytoplasmic fraction of the pairs: expit(b_g) at rung 0, or expit(b_g + a_i) with the cell shifts a."""
    return expit(b[cols] if a is None else b[cols] + a[rows])


def residuals(Xc, Xn, b, a=None):
    """Residual and variance of every non-empty pair as sparse matrices (csc, cells x genes, float64) on the pattern
    of t = c + n: E = c - t p, V = t p (1 - p), with p from expected_fraction. A gene seen in one compartment only
    has p at the limit (0 or 1), so its E and V are 0 within rounding. Sums of E and V over a unit carry rounding
    noise of the order 1e-15; round a statistic (TIE_DECIMALS) before ranking it, so that equal values stay tied."""
    r, g, c, t = pairs(Xc, Xn)
    p = expected_fraction(r, g, np.nan_to_num(b), a)
    E = sparse.csc_matrix((c - t * p, (r, g)), shape=Xc.shape)
    V = sparse.csc_matrix((t * p * (1 - p), (r, g)), shape=Xc.shape)
    return E, V


def fit_cell_shift(Xc, Xn, rounds=3, n_newton=6):
    """Maximum-likelihood fit of logit p = b_g + a_i (one shift per cell, no scale): alternating Newton steps for the
    shifts and the gene baselines, the shifts centred at a transcript-weighted mean of 0. Genes seen in one
    compartment only keep their limit and do not enter the fit of the shifts. Returns a (cells) and b (genes).
    Used in step 0 for the lean-only null; how the cell baseline of rung 1 is estimated is decided with rung 1."""
    row, col, c, t = pairs(Xc, Xn)
    base = gene_baseline(Xc, Xn)
    b = np.nan_to_num(base["b"].values.copy())
    free = ((base["c"].values > 0) & (base["n"].values > 0))
    use = free[col]
    row, col, c, t = row[use], col[use], c[use], t[use]
    n_cells, n_genes = Xc.shape
    a = np.zeros(n_cells)
    Cc, Cg, Tc = np.bincount(row, c, n_cells), np.bincount(col, c, n_genes), np.bincount(row, t, n_cells)
    for _ in range(rounds):
        for _ in range(n_newton):       # shifts
            p = expit(b[col] + a[row])
            f = np.bincount(row, t * p, n_cells) - Cc
            h = np.bincount(row, t * p * (1 - p), n_cells)
            a = np.clip(a - np.where(h > 1e-8, f / np.maximum(h, 1e-8), 0.0), -A_LIMIT, A_LIMIT)
        a[(Cc == 0) & (Tc > 0)] = -A_LIMIT
        a[(Cc == Tc) & (Tc > 0)] = A_LIMIT
        inner = np.abs(a) < A_LIMIT
        a[inner] -= np.average(a[inner], weights=np.maximum(Tc[inner], 1e-8))
        for _ in range(n_newton):       # gene baselines
            p = expit(b[col] + a[row])
            f = np.bincount(col, t * p, n_genes) - Cg
            h = np.bincount(col, t * p * (1 - p), n_genes)
            b = np.where(free, np.clip(b - np.where(h > 1e-8, f / np.maximum(h, 1e-8), 0.0), -B_LIMIT, B_LIMIT), b)
    return a, b


# ---------------------------------------------------------------------------------------------------------------
# Units
def anchor_cells(n_cells, i_sample, n_anchor):
    """Random anchor cells of the unit statistics (sorted indices). The stream (SEED, index of the sample, 0) is the
    one of step 0, so a full run of a later step evaluates the units of step 0."""
    rng = np.random.default_rng([SEED, i_sample, 0])
    return np.sort(rng.choice(n_cells, min(n_cells, n_anchor), replace=False))


def unit_matrix(cells, k, rows=None):
    """Sparse matrix units x cells: a 1 for the cell of the unit and each of its k nearest tumor cells (k = 0: the
    cell alone). rows: the anchor cells of the units (default: every cell). Returns the matrix and the median
    distance to the k-th neighbour (um; 0 for k = 0)."""
    n = len(cells)
    if k == 0:
        W, radius = sparse.identity(n, format="csr"), 0.0
    else:
        W, dist = pu.neighbour_matrix(cells, k)
        radius = float(np.median(dist))
    return (W if rows is None else W[rows]).tocsr(), radius


def unit_sums(W, M, cols=None):
    """Sum of the columns `cols` of the sparse matrix M (cells x genes) over the units of W: dense, units x genes."""
    return np.asarray((W @ (M if cols is None else M[:, cols])).todense(), dtype=np.float64)


def unit_ncd(SE, SV):
    """Gene-level NCD of units from the summed residuals and variances: delta = SE / SV and z = SE / sqrt(SV),
    rounded to TIE_DECIMALS; nan where the unit has no information on the gene (SV = 0)."""
    with np.errstate(invalid="ignore", divide="ignore"):
        ok = SV > 1e-9
        return (np.where(ok, np.round(SE / SV, TIE_DECIMALS), np.nan),
                np.where(ok, np.round(SE / np.sqrt(SV), TIE_DECIMALS), np.nan))


def z_matrix(W, E, V, cols, block=250):
    """Dense matrix units x genes (float32) of z for the genes `cols`, from the residuals E and variances V of the
    cells: the input of the module search. 0 where the unit has no transcript of the gene."""
    cols = np.asarray(cols)
    Z = np.empty((W.shape[0], len(cols)), dtype=np.float32)
    for start in range(0, len(cols), block):
        c = cols[start:start + block]
        Z[:, start:start + block] = np.nan_to_num(unit_ncd(unit_sums(W, E, c), unit_sums(W, V, c))[1])
    return Z


# ---------------------------------------------------------------------------------------------------------------
# Halves and nulls
def thin(Xc, Xn, rng):
    """Two halves of the transcripts: every transcript goes to half 1 with probability 0.5, within its compartment.
    Returns (Xc1, Xn1), (Xc2, Xn2)."""
    out = []
    for X in (Xc, Xn):
        X = X.tocsr()
        X1 = X.copy()
        X1.data = rng.binomial(X.data.astype(np.int64), 0.5).astype(X.data.dtype)
        X2 = X - X1
        X1.eliminate_zeros()
        X2.eliminate_zeros()
        out.append((X1, X2))
    return (out[0][0], out[1][0]), (out[0][1], out[1][1])


def null_counts(Xc, Xn, b, rng, a=None):
    """Count-preserving null: the t transcripts of every non-empty pair are reassigned with probability
    expit(b_g) of the cytoplasm (no NCD), or expit(b_g + a_i) with cell shifts (lean only). Returns Xc0, Xn0 (csr)."""
    r, g, c, t = pairs(Xc, Xn)
    t = t.astype(np.int64)
    c0 = rng.binomial(t, expected_fraction(r, g, np.nan_to_num(b), a))
    Xc0 = sparse.csr_matrix((c0, (r, g)), shape=Xc.shape)
    Xn0 = sparse.csr_matrix((t - c0, (r, g)), shape=Xc.shape)
    Xc0.eliminate_zeros()
    Xn0.eliminate_zeros()
    return Xc0, Xn0


# ---------------------------------------------------------------------------------------------------------------
# Components of a factorisation
def match_components(A, B):
    """One-to-one matching of the rows of A (components x features) to the rows of B by the cosine of the two
    loading vectors, maximising the sum of the cosines. Returns, per row of A, the index of its partner in B and the
    cosine (-1 and nan for a row without partner, when B has fewer rows)."""
    unit = lambda M: M / np.maximum(np.linalg.norm(M, axis=1, keepdims=True), 1e-12)
    C = unit(np.asarray(A, dtype=np.float64)) @ unit(np.asarray(B, dtype=np.float64)).T
    i, j = linear_sum_assignment(-C)
    partner, cosine = np.full(len(C), -1), np.full(len(C), np.nan)
    partner[i], cosine[i] = j, C[i, j]
    return partner, cosine
