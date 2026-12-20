"""Helpers of the last diagnostic step (plans/ncd_diagnosis.md, section 3): embedding and subtyping of the tumor
cells on the raw ratio grouped by gene programs. Used by 3_embedding.py (HGCC) and 4_annotation.py (local), so
that the local step recomputes exactly the scores of the HGCC step.

Score of program p in cell i: C, N = cytoplasmic and nuclear transcripts of the cell summed over the genes of p;
L = log2(C / N) limited to -log2 cap and +log2 cap (cap 10: +-3.32); cytoplasm only +3.32, nucleus only -3.32, no
transcript of the program 0 (ncd_ratio_utils.raw_log_ratio). Single cells; nothing is pooled over cells; the
cell-wide lean stays in. A gene that belongs to several programs counts in each of them.

Programs: the 46 primary programs of the pathway analysis (output/1_exploration/ncd/pathway/0_programs/programs.gmt,
read only; the description of a set is "tier | category | function"). Cells and genes: ncd_ratio_utils.load_counts
(tumor cells with at least one nuclear transcript; protein-coding panel genes), the five samples of the raw-ratio
analysis.

The scripts run from this folder (relative paths).
"""
import os
import sys

import anndata
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "shared"))   # shared NCD helpers
import ncd_ratio_utils as nr

nr.use_score("raw_ratio")   # L of the raw ratio, cap nr.CAP

OUT_ROOT = "../../../../output/1_exploration/ncd/diagnostic/"
PROGRAMS_GMT = "../../../../output/1_exploration/ncd/pathway/0_programs/programs.gmt"
SAMPLES = nr.SAMPLES
CORRECTIONS = nr.CORRECTIONS            # zscore, depth: parallel approaches, as in the raw-ratio analysis
RUNS = nr.RUNS                          # data, null, half_a, half_b
TASKS = [(c, r) for c in CORRECTIONS for r in RUNS]
OBS_COLS = ["global_x", "global_y", "cell_area", "nucleus_area"]
COVARIATES = ["log_depth", "nuclear_share", "nucleus_area_share", "cell_area", "detected_programs"]
LIMIT = float(np.log2(nr.CAP))          # 3.32: value of a program seen in one compartment only


def step_dir(name, quick=False):
    return OUT_ROOT + name + ("_quick" if quick else "") + "/"


def load_programs(genes):
    """The primary programs for the gene names given: program names (display order), their categories, and the
    indicator matrix M (csr, genes x programs; 1 for a gene of the program). Program genes that are not among
    the genes given are left out."""
    pos = {g: i for i, g in enumerate(genes)}
    names, cats, rows, cols = [], [], [], []
    with open(PROGRAMS_GMT) as f:
        for line in f:
            name, desc, *members = line.rstrip("\n").split("\t")
            parts = desc.split(" | ")
            if parts[0] != "primary":
                continue
            idx = sorted({pos[g] for g in members if g in pos})
            rows += idx
            cols += [len(names)] * len(idx)
            names.append(name)
            cats.append(parts[1])
    M = sparse.csr_matrix((np.ones(len(rows), np.int64), (rows, cols)), shape=(len(genes), len(names)))
    return names, cats, M


def sample_counts(j, sample, run, quick_cells=None):
    """Pooled counts of one sample for a run: C, N (cells x programs, int64), the cell table and the program names
    and categories.
      data            observed counts
      null            one draw of the count-preserving null, per (cell, gene) pair BEFORE the genes are summed:
                      the pair keeps its total, the transcripts are reassigned with the cytoplasmic share of the
                      gene in the sample (ncd_ratio_utils.null_counts)
      half_a, half_b  every transcript of a pair goes to half A with probability 0.5, otherwise to half B (the same
                      split in both runs, so the halves sum to the data)
    The cell table (depth, nuclear share, areas, coordinates) is always that of the observed cell; its column
    detected_programs counts the programs with a transcript in the run. j: index of the sample (random seeds)."""
    assert run in RUNS
    Xc, Xn, cells, genes = nr.load_counts(sample, quick_cells, np.random.default_rng([nr.SEED, j, 0]))
    tc, tn = np.asarray(Xc.sum(axis=1)).ravel(), np.asarray(Xn.sum(axis=1)).ravel()
    names, cats, M = load_programs(genes)
    used = np.where(np.asarray(M.sum(axis=1)).ravel() > 0)[0]        # genes of at least one program
    Xc, Xn, Mu = Xc[:, used].tocsr(), Xn[:, used].tocsr(), M[used]
    if run != "data":
        rows, cols, c, n = nr.pairs(Xc, Xn)
        if run == "null":
            G = len(used)
            p = np.bincount(cols, weights=c, minlength=G) / np.maximum(np.bincount(cols, weights=c + n, minlength=G), 1)
            c0, n0 = nr.null_counts(c, n, p[cols], np.random.default_rng([nr.SEED, j, 1]))
            assert (c0 + n0 == c + n).all()
            c, n = c0, n0
        else:
            rng = np.random.default_rng([nr.SEED, j, 2])             # the same split in both half runs
            ca, na = rng.binomial(c, 0.5), rng.binomial(n, 0.5)
            c, n = (ca, na) if run == "half_a" else (c - ca, n - na)
        shape = (len(cells), len(used))
        Xc = sparse.csr_matrix((c.astype(np.int64), (rows, cols)), shape=shape)
        Xn = sparse.csr_matrix((n.astype(np.int64), (rows, cols)), shape=shape)
    C = np.asarray((Xc.astype(np.int64) @ Mu).todense())
    N = np.asarray((Xn.astype(np.int64) @ Mu).todense())

    ad = anndata.read_h5ad(f"../../../../data/{sample}/intermediate_data/adata.h5ad", backed="r")
    obs = ad.obs[["cell_id"] + OBS_COLS].copy()
    obs["cell_id"] = obs["cell_id"].astype(str)
    obs = obs.set_index("cell_id").reindex(cells)
    assert not obs["cell_area"].isna().any(), "a cell of the analysis is missing from the AnnData"
    table = pd.DataFrame({"sample": nr.short(sample), "cell_id": cells, **{k: obs[k].values for k in OBS_COLS},
                          "depth": (tc + tn).astype(int), "log_depth": np.log10(tc + tn + 1.0),
                          "nuclear_share": tn / np.maximum(tc + tn, 1),
                          "nucleus_area_share": (obs["nucleus_area"] / obs["cell_area"]).values,
                          "detected_programs": ((C + N) > 0).sum(axis=1).astype(int)})
    return C, N, table, names, cats


def program_score(C, N):
    """L of the pooled counts (float32, cells x programs)."""
    return nr.raw_log_ratio(C, N, nr.CAP).astype(np.float32)


def corrected(L, log_depth, correction):
    """Per-sample correction of the program scores (ncd_ratio_utils.correct_within_sample): corrected matrix and
    the per-program scaling (mean and SD of L, slope on depth, SD after the depth regression)."""
    return nr.correct_within_sample(L, log_depth, correction)
