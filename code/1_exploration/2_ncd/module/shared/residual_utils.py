"""Shared helpers of the residual-based NCD analysis of tumor substates (plans/ncd_module_gene_baseline.md and
plans/ncd_module_cell_baseline.md). Imported by the scripts in ../gene_baseline/ and ../cell_baseline/, which add
this folder to the import path. Paths are resolved from the location of this file, so they do not depend on the
working directory; the scripts are still run from their own folder (project rule).

Model, for cell i and gene g with c cytoplasmic, n nuclear and t = c + n transcripts: c given t is Binomial(t, pi).
Baseline of a gene: b_g = log(sum c / sum n) over the tumor cells of the sample, pi_g = expit(b_g) = sum c / sum t.
  residual, variance   e = c - t * pi,  v = t * pi * (1 - pi)        (0 for a pair without transcripts)
  score of a feature (a gene, or a gene program: sums over its genes) in a cell
      z = sum e / sqrt(sum v)     variance 1 under the model; 0 where the cell has no transcript of the feature
      delta = sum e / sum v       one-step estimate of the shift of the log ratio c / n against the baseline; nan there
  plain ratio of a feature in a cell, with the rules of the raw-ratio analysis: C / N capped at CAP; cytoplasm
      only = CAP, nucleus only = 0, empty = 1; used as log2 with the floor 1 / CAP

  gene-level z of a pair: e / sqrt(v) (0 without transcripts). A program can also be scored with equal weight
      per gene: sum of the gene-level z over its genes with a transcript in the cell / sqrt(their number)

The module holds what the steps implemented so far need (steps 0, 1 and 2a); a function is added with the step
that first uses it.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse

# ---------------------------------------------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------------------------------------------
_HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(_HERE, "..", "..", "..", "..", ".."))       # repository root
DATA = os.path.join(ROOT, "data")
OUT_ROOT = os.path.join(ROOT, "output", "1_exploration", "ncd", "module")
TASKS = ("gene_baseline", "cell_baseline")            # the two tasks; a script writes inside its task folder only

SAMPLES = ["Xenium_5K_BC", "Xenium_5K_OC", "Xenium_5K_CC"]   # each analysed on its own, nothing is pooled
SEED = 0
FIG_DPI = 300                 # every saved figure
QUICK_CELLS = 20000           # cells per sample in a development run (--quick)
MIN_PER_CELL = 0.03           # abundant genes (gene-level work): at least this many transcripts per cell in the sample
B_LIMIT = 15.0                # limit of a log ratio (a gene seen in one compartment only)
CAP = 10.0                    # plain ratio: value of a cytoplasm-only cell and upper limit of C / N
CLASSES = ["empty", "nucleus only", "cytoplasm only", "two-sided"]     # class codes 0 to 3 of a cell for a feature
FEATURE_SETS = ["pooled", "equal", "genes"]      # feature sets of the embedding (step 2a), see feature_matrix
PROGRAMS_GMT = os.path.join(ROOT, "output", "1_exploration", "ncd", "pathway", "0_programs", "programs.gmt")


def short(sample):
    """Xenium_5K_BC -> BC."""
    return sample.replace("Xenium_5K_", "")


def step_dir(task, name, quick=False):
    """Output folder of a step: OUT_ROOT/<task>/<name>/ (or <name>_quick/). The folder is always inside the folder
    of one of the two tasks, so a script cannot write to the archive (old/) or to another analysis."""
    assert task in TASKS, task
    d = os.path.normpath(os.path.join(OUT_ROOT, task, name + ("_quick" if quick else "")))
    assert os.path.dirname(d) == os.path.join(OUT_ROOT, task), d
    return d + os.sep


def save_figure(fig, path):
    """Save at FIG_DPI and close."""
    fig.savefig(path, dpi=FIG_DPI, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------------------------------------------
def coding_genes():
    """Names of the protein-coding panel genes (data/_utils/gene_biotype.csv)."""
    t = pd.read_csv(os.path.join(DATA, "_utils", "gene_biotype.csv"))
    return t.loc[t["biotype"] == "protein_coding", "gene"].astype(str).values


def load_counts(sample, quick_cells=None, rng=None):
    """Counts of one sample: Xc, Xn (csr, cells x genes; cytoplasmic and nuclear transcripts, all decoded
    transcripts), cell ids, gene names.
    Cells: the tumor cells with at least one nuclear transcript (counted over all panel genes). Genes: the
    protein-coding panel genes, in panel order. quick_cells: random subsample of the cells, drawn after the removal."""
    processed = os.path.join(DATA, sample, "processed_data")
    genes = np.load(os.path.join(processed, "gene_ids.npy"), allow_pickle=True).astype(str)
    cells = np.load(os.path.join(processed, "cell_ids.npy"), allow_pickle=True).astype(str)
    Xc = sparse.load_npz(os.path.join(processed, "cytoplasmic_expression_matrix.npz")).tocsr()
    Xn = sparse.load_npz(os.path.join(processed, "nuclear_expression_matrix.npz")).tocsr()
    assert Xc.shape == Xn.shape == (len(cells), len(genes)), "matrices do not match tumor cells x panel"
    keep = np.asarray(Xn.sum(axis=1)).ravel() > 0
    cells, Xc, Xn = cells[keep], Xc[keep], Xn[keep]
    coding = np.isin(genes, coding_genes())
    genes, Xc, Xn = genes[coding], Xc[:, coding].tocsr(), Xn[:, coding].tocsr()
    if quick_cells and len(cells) > quick_cells:
        pick = np.sort(rng.choice(len(cells), quick_cells, replace=False))
        cells, Xc, Xn = cells[pick], Xc[pick], Xn[pick]
    return Xc, Xn, cells, genes


# ---------------------------------------------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------------------------------------------
def gene_baseline(Xc, Xn):
    """Baseline of every gene over the cells given: c, n, t (transcripts), cells (cells with the gene),
    per_cell (t / number of cells), pi = c / t (nan without transcripts), b = log(c / n) limited to +-B_LIMIT."""
    c = np.asarray(Xc.sum(axis=0)).ravel().astype(np.float64)
    n = np.asarray(Xn.sum(axis=0)).ravel().astype(np.float64)
    t = c + n
    cells = np.asarray(((Xc + Xn) > 0).sum(axis=0)).ravel()
    with np.errstate(invalid="ignore", divide="ignore"):
        pi = np.where(t > 0, c / t, np.nan)
        b = np.clip(np.log(c / n), -B_LIMIT, B_LIMIT)
    return pd.DataFrame({"c": c.astype(np.int64), "n": n.astype(np.int64), "t": t.astype(np.int64), "cells": cells,
                         "per_cell": t / Xc.shape[0], "pi": pi, "b": b})


def load_programs(genes):
    """The primary curated programs of the pathway analysis (0_programs/programs.gmt, read only; the description of
    a set starts with its tier). Returns the program names (display order) and the indicator matrix M (csr, genes x
    programs, 1 for a gene of the program), for the gene names given; program genes not among them are left out."""
    pos = {g: i for i, g in enumerate(genes)}
    names, rows, cols = [], [], []
    with open(PROGRAMS_GMT) as f:
        for line in f:
            name, desc, *members = line.rstrip("\n").split("\t")
            if desc.split(" | ")[0] != "primary":
                continue
            idx = sorted({pos[g] for g in members if g in pos})
            rows += idx
            cols += [len(names)] * len(idx)
            names.append(name)
    M = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(genes), len(names)))
    return names, M


def residuals(Xc, Xn, pi):
    """Sparse matrices E (residual c - t * pi) and V (variance t * pi * (1 - pi)), cells x genes, float64, on the
    non-empty pairs. pi: baseline share per gene. A gene without transcripts (pi nan) has no pair; a gene seen in
    one compartment only (pi 0 or 1) has e = 0 and v = 0 in every cell."""
    pi = np.nan_to_num(np.asarray(pi, dtype=np.float64), nan=0.5)
    T = (Xc + Xn).astype(np.float64).tocsr()
    E = (Xc.astype(np.float64) - T @ sparse.diags(pi)).tocsr()
    V = (T @ sparse.diags(pi * (1 - pi))).tocsr()
    return E, V


def scores(se, sv):
    """z and delta from the sums of e and v of a feature (arrays of the same shape): z = se / sqrt(sv), 0 where
    sv = 0; delta = se / sv, nan where sv = 0."""
    ok = sv > 1e-12
    safe = np.where(ok, sv, 1.0)
    return np.where(ok, se / np.sqrt(safe), 0.0), np.where(ok, se / safe, np.nan)


def plain_ratio(C, N):
    """Plain ratio of a feature with the rules of the raw-ratio analysis, from its cytoplasmic and nuclear counts
    (arrays of the same shape). Returns L = log2 of the ratio (two-sided: C / N limited to [1 / CAP, CAP];
    cytoplasm only: CAP; nucleus only: floor 1 / CAP; empty: ratio 1, L = 0) and the class code (CLASSES)."""
    C, N = np.asarray(C, dtype=np.float64), np.asarray(N, dtype=np.float64)
    cls = np.where(C > 0, np.where(N > 0, 3, 2), np.where(N > 0, 1, 0)).astype(np.int8)
    ratio = np.ones_like(C)
    two = cls == 3
    ratio[two] = C[two] / N[two]
    ratio[cls == 2] = CAP
    ratio[cls == 1] = 0.0
    return np.log2(np.clip(ratio, 1 / CAP, CAP)), cls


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


def gene_z(Xc, Xn, pi):
    """Gene-level z = e / sqrt(v) as a sparse matrix (csr, cells x genes, float64), on the pairs with a transcript
    and v > 0 (a gene seen in one compartment only, pi 0 or 1, has none). Also returns T (transcripts, csr) and,
    for the stored pairs of T, the flag v > 0."""
    pi = np.nan_to_num(np.asarray(pi, dtype=np.float64), nan=0.5)
    T = (Xc + Xn).astype(np.float64).tocsr()
    U = (2 * Xc + Xn).astype(np.float64).tocsr()      # same pattern as T (counts are positive); c = U - T
    for X in (T, U):
        X.sort_indices()
    assert np.array_equal(T.indptr, U.indptr) and np.array_equal(T.indices, U.indices)
    p = pi[T.indices]
    v = T.data * p * (1 - p)
    ok = v > 0
    Z = sparse.csr_matrix((np.where(ok, (U.data - T.data - T.data * p) / np.sqrt(np.where(ok, v, 1.0)), 0.0),
                           T.indices.copy(), T.indptr.copy()), shape=T.shape)
    Z.eliminate_zeros()
    return Z, ok, T


def feature_matrix(kind, Xc, Xn, pi, M, abundant):
    """Feature matrix of the embedding (cells x features) from the counts given, scored against the baseline
    shares pi. kind (FEATURE_SETS):
      pooled   z of every program from the sums of e and v over its genes (dense)
      equal    every program with equal weight per gene: sum of the gene-level z over its genes with a transcript
               in the cell (and v > 0) / sqrt(their number); 0 where there is none (dense)
      genes    gene-level z of the genes in abundant (index array), sparse csr, 0 where no transcript
    M: genes x programs indicator matrix (load_programs)."""
    assert kind in FEATURE_SETS, kind
    if kind == "pooled":
        E, V = residuals(Xc, Xn, pi)
        return scores(np.asarray((E @ M).todense()), np.asarray((V @ M).todense()))[0]
    Z, ok, T = gene_z(Xc, Xn, pi)
    if kind == "genes":
        return Z[:, abundant].tocsr()
    D = sparse.csr_matrix((ok.astype(np.float64), T.indices, T.indptr), shape=T.shape)      # pairs that count
    m = np.asarray((D @ M).todense())
    return np.where(m > 0, np.asarray((Z @ M).todense()) / np.sqrt(np.where(m > 0, m, 1.0)), 0.0)
