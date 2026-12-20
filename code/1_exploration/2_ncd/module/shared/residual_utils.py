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

The module holds what the steps implemented so far need (steps 0, 1, 2a, 2b and 3); a function is
added with the step that first uses it.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors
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
STRESS_DIR = os.path.join(ROOT, "output", "1_exploration", "stress", "stress_axes")     # cached stress tables, read only
NOT_STRESS = ["cell_area", "nucleus_ratio"]      # axes of the stress table that are cell geometry, not stress
FLAGS = ["environmental", "expression"]          # kind of a stress source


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


def cell_table(sample, cells):
    """Position and shape of the cells given (ids, in their order), read from intermediate_data/adata.h5ad:
    global_x, global_y (um), cell_area, nucleus_area (um2) and nucleus_share = nucleus_area / cell_area."""
    import anndata
    cols = ["global_x", "global_y", "cell_area", "nucleus_area"]
    ad = anndata.read_h5ad(os.path.join(DATA, sample, "intermediate_data", "adata.h5ad"), backed="r")
    obs = ad.obs[["cell_id"] + cols].copy()
    ad.file.close()
    obs["cell_id"] = obs["cell_id"].astype(str)
    obs = obs.set_index("cell_id").reindex(cells)
    assert not obs.isna().any().any(), "a cell of the analysis lacks coordinates or areas in the AnnData"
    table = obs.astype(float).reset_index(drop=True)
    table["nucleus_share"] = table["nucleus_area"] / table["cell_area"]
    return table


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


def program_and_lean(Xc, Xn, pi, M):
    """Pooled z of every program (cells x programs, dense) and the lean (z over all genes), from the counts given,
    scored against the baseline shares pi."""
    E, V = residuals(Xc, Xn, pi)
    z = scores(np.asarray((E @ M).todense()), np.asarray((V @ M).todense()))[0]
    lean = scores(np.asarray(E.sum(axis=1)).ravel(), np.asarray(V.sum(axis=1)).ravel())[0]
    return z, lean


# ---------------------------------------------------------------------------------------------------------------
# Substates (step 2b)
# ---------------------------------------------------------------------------------------------------------------
def beyond_lean(P, lean):
    """What is left of every column of P (cells x programs) after a straight-line fit on the lean over the cells
    (least squares, with intercept). The columns of the result have mean 0."""
    P = P - P.mean(axis=0)
    x = lean - lean.mean()
    return P - x[:, None] * ((P * x[:, None]).sum(axis=0) / (x ** 2).sum())


def contingency(a, b):
    """Counts of the cells by label a (rows) and label b (columns); labels are integers from 0."""
    a, b = np.asarray(a, dtype=np.int64), np.asarray(b, dtype=np.int64)
    ka, kb = a.max() + 1, b.max() + 1
    return np.bincount(a * kb + b, minlength=ka * kb).reshape(ka, kb).astype(np.float64)


def adjusted_rand(a, b):
    """Adjusted Rand index of two labellings of the same cells (1 when both have one group)."""
    c = contingency(a, b)
    pairs = lambda x: (x * (x - 1) / 2).sum()
    n = c.sum()
    both, sa, sb = pairs(c), pairs(c.sum(axis=1)), pairs(c.sum(axis=0))
    expected, largest = sa * sb / (n * (n - 1) / 2), (sa + sb) / 2
    return 1.0 if largest == expected else (both - expected) / (largest - expected)


def best_jaccard(a, b):
    """For every group of a: the largest Jaccard overlap with a group of b (same cells)."""
    c = contingency(a, b)
    return (c / (c.sum(axis=1)[:, None] + c.sum(axis=0)[None, :] - c)).max(axis=1)


def between_share(X, labels):
    """Share of the variation of every column of X (cells x columns, or one vector) that lies between the groups
    of labels: sum of squares of the group means around the overall mean / total sum of squares."""
    X = np.asarray(X, dtype=np.float64)
    X = (X[:, None] if X.ndim == 1 else X)
    X = X - X.mean(axis=0)
    labels = np.asarray(labels, dtype=np.int64)
    G = sparse.csr_matrix((np.ones(len(labels)), (labels, np.arange(len(labels)))), shape=(labels.max() + 1, len(labels)))
    sums = G @ X
    return (sums ** 2 / np.asarray(G.sum(axis=1))).sum(axis=0) / (X ** 2).sum(axis=0)


SUBSTATE_CMAP = matplotlib.colors.LinearSegmentedColormap.from_list("substates", ["#2b4bb5", "#7fa6e8", "#8a8a8a", "#f08a5d", "#b2182b"])
GENE_PALETTE = ["#1b9e77", "#7b3294", "#e6ab02", "#8c510a", "#e7298a", "#66a61e"]
GENE_COLOUR = {}


def substate_colours(table):
    """One colour per substate (rows of the substate table of step 2b: type, lean_mean_sd, single_gene). Substates of
    the lean: by their mean lean, from blue (-1.5 SD and below) over a mid grey (0; it stays visible on white and on
    the light grey of the other cells in a tissue map) to red (1.5 SD and above), so a colour means the same lean in
    every sample and set. A single-gene substate is not a level of the lean and gets the colour of its gene: genes
    take the colours of GENE_PALETTE in the order they are met, so a gene has one colour in all samples of a run."""
    single = (table["type"] == "single gene").values
    ramp = iter(SUBSTATE_CMAP(float(np.clip(0.5 + x / 3, 0, 1))) for x in table["lean_mean_sd"].values[~single])
    out = []
    for i, one in enumerate(single):
        if one:
            gene = table["single_gene"].iloc[i]
            GENE_COLOUR.setdefault(gene, GENE_PALETTE[len(GENE_COLOUR) % len(GENE_PALETTE)])
            out.append(GENE_COLOUR[gene])
        else:
            out.append(next(ramp))
    return out


# ---------------------------------------------------------------------------------------------------------------
# Tumor stress (step 3): the cached tables of the stress analysis, read and not changed
# ---------------------------------------------------------------------------------------------------------------
def stress_definitions():
    """Definitions of the stress sources, taken from code/1_exploration/1_cytoplasmic/stress_utils.py (constants
    only; the module has no side effects): the 18 environmental axes (positions, labels and expression of the cells
    around the tumor cell; the two cell-geometry axes NOT_STRESS left out), the 8 expression-based axes (the tumor
    cell's own transcripts), and the composites as {name: {member axis: sign}} (6 environmental, 4 expression-based
    with one member each)."""
    folder = os.path.join(ROOT, "code", "1_exploration", "1_cytoplasmic")
    if folder not in sys.path:
        sys.path.insert(0, folder)
    import stress_utils as st
    env = [a for a in st.AXES if st.axis_set(a) == "env" and a not in NOT_STRESS]
    expr = list(st.EXPR_SIG) + list(st.EXPR_OTHER)
    return env, expr, dict(st.COMPOSITES_ENV), dict(st.COMPOSITES_EXPR)


_STRESS_CACHE = {}


def load_stress(sample, cells):
    """Stress of the cells given (ids of one sample, in their order). Returns
      sources   DataFrame cells x 36: the 10 composites, then the 26 axes, each standardised within the sample (over
                the cells given; a missing value stays missing). An environmental composite is the mean of its
                sign-aligned members, each standardised within the sample first (a missing member is left out); an
                expression-based composite is its one axis.
      flag      {source: "environmental" | "expression"}
      extra     DataFrame: block (200 um tissue tile of the stress analysis), stress_env, stress_expr (the two
                pre-defined stress subtypes of the cell: its leading composite, or Unstressed)
    Every cell must have a row in the cached tables."""
    env, expr, comp_env, comp_expr = stress_definitions()
    if "scores" not in _STRESS_CACHE:
        t = pd.read_csv(os.path.join(STRESS_DIR, "stress_scores.csv"), usecols=["key", "sample", "block"] + env + expr)
        _STRESS_CACHE["scores"] = t[t["sample"].isin(SAMPLES)].set_index("key")
        t = pd.read_csv(os.path.join(STRESS_DIR, "stress_subtypes.csv"), usecols=["key", "sample", "stress_env", "stress_expr"])
        _STRESS_CACHE["subtypes"] = t[t["sample"].isin(SAMPLES)].set_index("key")
    key = np.char.add(sample + "|", np.asarray(cells, dtype=str))
    tab, sub = _STRESS_CACHE["scores"].reindex(key), _STRESS_CACHE["subtypes"].reindex(key)
    assert tab["block"].notna().all() and sub["stress_env"].notna().all(), "a cell of the analysis has no row in the stress tables"
    A = tab[env + expr].astype(float)
    A = (A - A.mean()) / A.std(ddof=0)                       # pandas leaves missing values out
    out = {}
    for name, members in comp_env.items():
        out[name] = np.nanmean(np.column_stack([sign * A[a].values for a, sign in members.items()]), axis=1)
    for name, members in comp_expr.items():
        (a, sign), = members.items()
        out[name] = sign * A[a].values
    S = pd.concat([pd.DataFrame(out), A.reset_index(drop=True)], axis=1)
    S = (S - S.mean()) / S.std(ddof=0)
    flag = {c: ("environmental" if c in env or c in comp_env else "expression") for c in S.columns}
    extra = pd.DataFrame({"block": tab["block"].values, "stress_env": sub["stress_env"].values, "stress_expr": sub["stress_expr"].values})
    return S, flag, extra
