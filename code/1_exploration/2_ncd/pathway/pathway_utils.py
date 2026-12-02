"""Shared constants and helpers of the pathway-level, sample-specific NCD analysis (plans/ncd_pathway_exploration.md).

The analysis runs within each of three samples (BC, OC, CC) on gene programs: per cell and program the cytoplasmic
and nuclear counts of the program's genes are pooled (C, N; T = C + N). The helper modules of the two earlier NCD
analyses (../shared/) are imported and not changed; this module adds what is specific to the pathway analysis.

Importing this module puts ../shared (ncd_ratio_utils, stress_link_utils), ../.. (subtype_utils) and
../../1_cytoplasmic (stress_utils) on the import path. Scripts run from their own folder (relative paths).

Contents
  constants
  programs            read_gmt, load_program_table, load_programs, figure_order                      (step 0 outputs)
  pooled counts       program_counts (from the matrices, step 1), load_program_counts (cache of step 1)
  scores, cell sets   scores (q, L, r), cell_sets, rest_counts, relative_ratio, fraction_difference
  activity, tiles     activity, active_cells, active_cells_z, tile_codes
  neighbourhoods      neighbour_matrix, pool_neighbours, pooled_relative_ratio
  stress sources      STRESS_ENV, STRESS_EXPR, STRESS_AXES, COMPOSITES, stress_flag, read_stress_table, load_stress, standardise,
                      stress_sources, neighbour_mean, pooled_stress                                   (from step 1c on)
  nulls, statistics   null_draw, spearman, partial_spearman, masked_spearman, pair_correlation, spearman_columns
  figures             save_figure, style_program_axis, color_program_labels, category_handles; for steps 2 and 3
                      draw_heat, row_labels, legend_handles, slug, tissue_axis
"""
import os
import re
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (os.path.join(_HERE, "..", "shared"), os.path.join(_HERE, "..", ".."),
           os.path.join(_HERE, "..", "..", "1_cytoplasmic")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import anndata
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch, Rectangle
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.stats import rankdata

import ncd_ratio_utils as nr
import stress_utils as st

# ---------------------------------------------------------------------------------------------------------------
# Constants
SAMPLES = ["Xenium_5K_BC", "Xenium_5K_OC", "Xenium_5K_CC"]   # each analysed on its own, nothing is pooled
OUT_ROOT = "../../../../output/1_exploration/ncd/pathway/"
UTILS_PATH = nr.UTILS_PATH
FIG_DPI = nr.FIG_DPI          # 300; every saved figure
SEED = nr.SEED
QUICK_CELLS = nr.QUICK_CELLS  # 20000 cells per sample in a quick run
CAP = nr.CAP                  # 10: value of a cytoplasm-only cell and upper limit of C / N

MSIGDB_RELEASE = "2026.2.Hs"  # one fixed human MSigDB release for every set (newest on 2026-11-27)
MSIGDB_URL = "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/{rel}/{coll}.v{rel}.symbols.gmt"
MSIGDB_CHIP_URL = ("https://data.broadinstitute.org/gsea-msigdb/msigdb/annotations/human/"
                   "Human_Gene_Symbol_with_Remapping_MSigDB.v{rel}.chip")
MIN_PANEL_GENES = 30          # line in the size figure of step 0; no primary program is below it
CATEGORIES = ["Cell cycle and genome integrity", "Growth and developmental signalling", "Hormone response",
              "Immune and inflammatory signalling", "Stress response", "Metabolism", "Tissue architecture",
              "RNA processing and translation", "Protein homeostasis"]
CATEGORY_COLORS = dict(zip(CATEGORIES, ["#4C72B0", "#DD8452", "#DA8BC3", "#C44E52", "#8172B3", "#55A868", "#937860",
                                        "#64B5CD", "#8C8C8C"]))

OBS_COLS = ["global_x", "global_y", "cell_area", "nucleus_area"]
METRICS = ["q", "L", "r"]
TILE_UM = 200.0               # side of a spatial tile
MIN_TILE_CELLS = 20           # a tile is used with at least this many tumor cells
ACTIVE_TOP = 0.25             # active cells of a program: the top quarter of the activity within the sample
ACTIVE_Z = 2.0                # check of the active cells: neighbourhood activity (excess, a z-like scale) of at least this
MAIN_NEIGHBOURS = 20          # neighbourhood of the main analysis: the cell and its 20 nearest tumor cells (user, 2026-11-27)
NEIGHBOUR_SIZES = [10, 20, 50]   # sizes compared in step 1b; 10 and 50 are checks

# Stress sources (single axes): the cached table of the stress analysis, read and not changed
STRESS_TABLE = "../../../../output/1_exploration/stress/stress_axes/stress_scores.csv"
NOT_STRESS = ["cell_area", "nucleus_ratio"]   # cell shape: covariates here, not stress sources
STRESS_ENV = [a for a in st.AXES if st.axis_set(a) == "env" and a not in NOT_STRESS]   # 18, no transcript of the tumor cell
STRESS_EXPR = list(st.EXPR_SIG) + list(st.EXPR_OTHER)                                  # 8, from the tumor cell's own transcripts
STRESS_AXES = STRESS_ENV + STRESS_EXPR
COMPOSITES_ENV = dict(st.COMPOSITES_ENV)      # 6: member axis -> sign; built from the cached z columns, standardised within the sample
COMPOSITES_EXPR = dict(st.COMPOSITES_EXPR)    # 4: one signature each
COMPOSITES = list(COMPOSITES_ENV) + list(COMPOSITES_EXPR)
Z_MEMBERS = sorted({a for m in COMPOSITES_ENV.values() for a in m})   # axes whose z column is read
ZERO_HEAVY = ["tcell_n50", "immune_n50", "myeloid_n50", "tcell_gzm_kernel", "hypoxia_tf", "granule_count", "granule_sg_transcripts"]
FLAG_COLORS = {"environmental": "#3B7EA1", "expression": "#E08A3C"}   # bar of every figure with stress sources
SOURCES = COMPOSITES + STRESS_AXES             # the 36 columns of steps 2 and 3: composites, then single axes
REF_ROW = "Cell-wide ratio"                   # reference row of steps 2 and 3


def step_dir(name, quick=False):
    """Output folder of a step: OUT_ROOT/<name>/, or <name>_quick/ for a quick run."""
    return os.path.join(OUT_ROOT, name + ("_quick" if quick else "")) + "/"


def short(sample):
    """Short name of a sample (BC, OC, CC)."""
    return nr.short(sample)


# ---------------------------------------------------------------------------------------------------------------
# Programs (outputs of step 0)
def read_gmt(path):
    """Gene sets of a GMT file: name -> (description, genes)."""
    sets = {}
    with open(path) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3:
                sets[parts[0]] = (parts[1], [g for g in parts[2:] if g])
    return sets


def load_program_table():
    """The table of the programs of step 0 (0_programs/programs.csv), in display order: program, tier (primary, or
    secondary = sparse secondary check), primary_program (of a secondary program), category, function, sizes."""
    return pd.read_csv(step_dir("0_programs") + "programs.csv", keep_default_na=False, na_values=[""])


def load_programs(tier=None):
    """The gene programs of step 0: name -> list of panel genes (0_programs/programs.gmt, in display order).
    tier: None for all programs, "primary" or "secondary"."""
    assert tier in (None, "primary", "secondary")
    sets = read_gmt(step_dir("0_programs") + "programs.gmt")
    return {k: genes for k, (desc, genes) in sets.items() if tier is None or desc.split(" | ")[0] == tier}


def figure_order(table):
    """Order of the programs in the figures: the primary programs by category (order of step 0), then the secondary
    programs as a separate block. Returns the positions in the table."""
    tier = table["tier"].values
    return np.concatenate([np.where(tier == "primary")[0], np.where(tier == "secondary")[0]])


# ---------------------------------------------------------------------------------------------------------------
# Pooled counts per cell and program
def program_counts(sample, quick_cells=None, rng=None, return_matrices=False):
    """Pooled counts of one sample from the compartment matrices: C and N (cells x programs, int32; cytoplasmic and
    nuclear transcripts summed over the genes of a program), the cell table and the program names (order of
    programs.gmt). Cells: tumor cells with at least one nuclear transcript; genes: the protein-coding panel genes
    (ncd_ratio_utils.load_counts). Cell table: cell_id, cyto and nuc (transcripts of the cell over all coding genes),
    depth, log_depth, cyto_share, coordinates and areas from intermediate_data/adata.h5ad, nucleus_area_share.
    return_matrices: also the gene-level matrices, the gene names and the membership matrix (genes x programs)."""
    Xc, Xn, cells, genes = nr.load_counts(sample, quick_cells, rng)
    programs = load_programs()
    pos = {g: i for i, g in enumerate(genes)}
    rows, cols = [], []
    for j, members in enumerate(programs.values()):
        rows += [pos[g] for g in members]
        cols += [j] * len(members)
    M = sparse.csr_matrix((np.ones(len(rows), np.int32), (rows, cols)), shape=(len(genes), len(programs)))
    C = np.asarray((Xc @ M).todense(), dtype=np.int32)
    N = np.asarray((Xn @ M).todense(), dtype=np.int32)
    tc, tn = np.asarray(Xc.sum(axis=1)).ravel(), np.asarray(Xn.sum(axis=1)).ravel()
    ad = anndata.read_h5ad(f"../../../../data/{sample}/intermediate_data/adata.h5ad", backed="r")
    obs = ad.obs[["cell_id"] + OBS_COLS].copy()
    obs["cell_id"] = obs["cell_id"].astype(str)
    obs = obs.set_index("cell_id").reindex(cells)
    assert not obs[OBS_COLS].isna().any().any(), "a cell of the analysis lacks coordinates or areas in the AnnData"
    table = pd.DataFrame({"cell_id": cells, "cyto": tc.astype(int), "nuc": tn.astype(int),
                          "depth": (tc + tn).astype(int), "log_depth": np.log10(tc + tn + 1.0),
                          "cyto_share": tc / (tc + tn), **{k: obs[k].values.astype(float) for k in OBS_COLS}})
    table["nucleus_area_share"] = table["nucleus_area"] / table["cell_area"]
    if return_matrices:
        return C, N, table, list(programs), (Xc, Xn, M)
    return C, N, table, list(programs)


def load_program_counts(sample, quick=False):
    """Pooled counts written by step 1 (1_coverage/<sample>/): C, N (cells x programs, int64), the cell table and
    the program names."""
    d = step_dir("1_coverage", quick) + short(sample) + "/"
    z = np.load(d + "program_counts.npz", allow_pickle=True)
    cells = pd.read_csv(d + "cells.csv.gz", dtype={"cell_id": str})
    assert (cells["cell_id"].values == z["cell_id"].astype(str)).all()
    return z["C"].astype(np.int64), z["N"].astype(np.int64), cells, [str(p) for p in z["programs"]]


# ---------------------------------------------------------------------------------------------------------------
# Scores and cell sets
def scores(C, N):
    """The three candidate metrics on pooled counts: q = min(C / N, cap) with the rules (empty 1, nucleus only 0,
    cytoplasm only cap), L = log2 q with the floor 1 / cap, r = log2((C + 1) / (N + 1))."""
    return {"q": nr.raw_ratio(C, N, CAP), "L": nr.raw_log_ratio(C, N, CAP),
            "r": np.log2((np.asarray(C, float) + 1.0) / (np.asarray(N, float) + 1.0))}


def cell_sets(C, N):
    """Masks of the cells by the pooled counts of a program: empty, nuc_only, cyto_only, two_sided, non_empty."""
    c, n = C > 0, N > 0
    return {"empty": ~c & ~n, "nuc_only": ~c & n, "cyto_only": c & ~n, "two_sided": c & n, "non_empty": c | n}


def rest_counts(C, N, cells):
    """Cytoplasmic and nuclear transcripts of the cell outside the program (cells x programs)."""
    return cells["cyto"].values[:, None] - C, cells["nuc"].values[:, None] - N


def relative_ratio(C, N, Cr, Nr, cap=CAP):
    """Relative ratio d = (C / N) / (Cr / Nr): the ratio of the program divided by the ratio of the rest of the cell.
    Two-sided cells: min(d, cap). Rules as for q: nucleus-only 0, cytoplasm-only cap. nan for an empty cell and
    for a cell whose rest has no cytoplasmic or no nuclear transcript."""
    C, N, Cr, Nr = (np.asarray(x, dtype=float) for x in (C, N, Cr, Nr))
    ok = (Cr > 0) & (Nr > 0)
    two = (C > 0) & (N > 0) & ok
    d = np.full(C.shape, np.nan)
    d[two] = np.minimum((C[two] * Nr[two]) / (N[two] * Cr[two]), cap)
    d[(C == 0) & (N > 0) & ok] = 0.0
    d[(C > 0) & (N == 0) & ok] = cap
    return d


def fraction_difference(C, N, Cr, Nr):
    """Check of the form of d: C / (C + N) - Cr / (Cr + Nr); nan for an empty cell or an empty rest."""
    C, N, Cr, Nr = (np.asarray(x, dtype=float) for x in (C, N, Cr, Nr))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where((C + N > 0) & (Cr + Nr > 0), C / (C + N) - Cr / (Cr + Nr), np.nan)


# ---------------------------------------------------------------------------------------------------------------
# Activity and tiles
def activity(T, depth):
    """Activity of every program in every cell from T (cells x programs, transcripts of the program) and the depth
    (per cell, or cells x programs). share: T / depth. excess: (T - depth * pi) / sqrt(depth * pi * (1 - pi)), with
    pi the program's share of all transcripts; it does not favour shallow cells."""
    T, depth = np.asarray(T, dtype=float), np.asarray(depth, dtype=float)
    if depth.ndim == 1:
        depth = depth[:, None]
    pi = T.sum(axis=0) / depth.sum(axis=0)
    return {"share": T / depth, "excess": (T - depth * pi) / np.sqrt(depth * pi * (1 - pi))}


def active_cells(A, top=ACTIVE_TOP):
    """Cells with an activity strictly above the (1 - top) quantile of their program (cells x programs, bool)."""
    return A > np.quantile(A, 1 - top, axis=0)[None, :]


def active_cells_z(A, z=ACTIVE_Z):
    """Check of the active cells: cells with an excess activity of at least z (cells x programs, bool). The share
    of active cells then differs between programs."""
    return A >= z


def tile_codes(cells, size=TILE_UM):
    """Code of the spatial tile of every cell (squares of `size` um) and the number of tiles."""
    ix = np.floor(cells["global_x"].values / size).astype(np.int64)
    iy = np.floor(cells["global_y"].values / size).astype(np.int64)
    code = np.unique(ix * 100000 + iy, return_inverse=True)[1]
    return code, int(code.max()) + 1


# ---------------------------------------------------------------------------------------------------------------
# Neighbourhoods: a cell and its k nearest tumor cells of the analysis
def neighbour_matrix(cells, k=MAIN_NEIGHBOURS, include_self=True):
    """Sparse matrix cells x cells with a 1 for each of the k nearest tumor cells of a cell (and for the cell itself
    if include_self), and the distance to the k-th neighbour (um). W @ X sums X over the neighbourhood."""
    xy = cells[["global_x", "global_y"]].values
    dist, nb = cKDTree(xy).query(xy, k=k + 1)
    cols = nb if include_self else nb[:, 1:]
    n = len(xy)
    W = sparse.csr_matrix((np.ones(cols.size), (np.repeat(np.arange(n), cols.shape[1]), cols.ravel())), shape=(n, n))
    return W, dist[:, -1]


def pool_neighbours(W, X):
    """Sum of X (per cell, or cells x programs) over the neighbourhood of every cell."""
    return np.asarray(W @ np.asarray(X, dtype=np.float64))


def pooled_relative_ratio(C, N, Cr, Nr):
    """Relative ratio of pooled counts, (C / N) / (Cr / Nr) = (C * Nr) / (N * Cr), and the plain ratio C / N.
    nan where one of the four pooled counts is 0. Used for neighbourhoods and tiles; no cap and no rule value."""
    ok = (C > 0) & (N > 0) & (Cr > 0) & (Nr > 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(ok, (C * Nr) / (N * Cr), np.nan), np.where(ok, C / N, np.nan)


# ---------------------------------------------------------------------------------------------------------------
# Stress sources
def stress_flag(source):
    """'environmental' (positions, labels and expression of the cells around the tumor cell) or 'expression' (the
    tumor cell's own transcripts; a correlation with a program of the same genes may be circular). For a single
    axis or a composite."""
    return "environmental" if source in STRESS_ENV or source in COMPOSITES_ENV else "expression"


def read_stress_table(with_z=False):
    """The 26 single stress axes of the cached table for the samples of this analysis, indexed by 'sample|cell_id'.
    with_z: also the cached z columns (z_<axis>) of the members of the environmental composites."""
    cols = STRESS_AXES + ([f"z_{a}" for a in Z_MEMBERS] if with_z else [])
    tab = pd.read_csv(STRESS_TABLE, usecols=["key", "sample"] + cols)
    return tab[tab["sample"].isin(SAMPLES)].set_index("key")[cols]


def load_stress(stress_table, sample, cells):
    """Stress columns of the cells of one sample, in the order of the cell table (float). A few cells have no
    tumor_frac (no labelled cell within 50 um); the value stays nan and the cell is left out for that axis."""
    key = sample + "|" + cells["cell_id"].astype(str).values
    assert stress_table.index.isin(key).sum() == len(key), "a cell of the analysis has no row in the stress table"
    X = stress_table.reindex(key).reset_index(drop=True).astype(float)
    assert X[STRESS_EXPR].notna().all().all()
    return X


def standardise(X):
    """Columns standardised over the rows (missing values left out and kept)."""
    X = np.asarray(X, dtype=np.float64)
    return (X - np.nanmean(X, axis=0)) / np.maximum(np.nanstd(X, axis=0), 1e-8)


def stress_sources(axes, z):
    """The 36 stress sources of one sample from its 26 axes (DataFrame) and the z columns of the members of the
    environmental composites (DataFrame with columns z_<axis>): the 10 composites, then the 26 axes. An environmental
    composite is the mean of the sign-aligned member z, standardised within the sample (a missing member is left
    out); an expression-based composite has one member and is that axis."""
    out = {}
    Z = pd.DataFrame(standardise(z.values), columns=z.columns)
    for name, members in COMPOSITES_ENV.items():
        out[name] = np.nanmean(np.column_stack([sign * Z[f"z_{a}"].values for a, sign in members.items()]), axis=1)
    for name, members in COMPOSITES_EXPR.items():
        (a, sign), = members.items()
        out[name] = sign * axes[a].values
    return pd.concat([pd.DataFrame(out), axes[STRESS_AXES].reset_index(drop=True)], axis=1)


def neighbour_mean(W, X):
    """Mean of X (cells x columns) over the neighbourhood of W, missing values left out."""
    X = np.asarray(X, dtype=np.float64)
    ok = np.isfinite(X)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.asarray(W @ np.where(ok, X, 0.0)) / np.asarray(W @ ok.astype(np.float64))


def pooled_stress(W, stress):
    """The stress table of step 2: an environmental axis is the score of the cell (it is already a measure of the
    surroundings); an expression axis is the mean of the scores over the neighbourhood of W (the cell and its k
    nearest tumor cells), because the score of one cell is noisy (step 1c)."""
    out = stress.copy()
    out[STRESS_EXPR] = neighbour_mean(W, stress[STRESS_EXPR].values)
    return out


# ---------------------------------------------------------------------------------------------------------------
# Rank correlation of one score with many columns
def _ranks(X):
    return np.column_stack([rankdata(X[:, j]) for j in range(X.shape[1])])


def spearman_columns(y, X, z=None):
    """Spearman of the vector y with every column of X; with z the partial Spearman given z (ranks after a linear
    fit on the ranks of z). Rows with a missing y are left out; a column with missing values uses its own rows.
    Returns rho and the number of rows per column."""
    y, X = np.asarray(y, dtype=np.float64), np.asarray(X, dtype=np.float64)
    rho, n = np.full(X.shape[1], np.nan), np.zeros(X.shape[1], dtype=int)
    oky = np.isfinite(y) if z is None else np.isfinite(y) & np.isfinite(z)
    okX = np.isfinite(X)
    full = okX[oky].all(axis=0)
    groups = [(np.where(full)[0], oky)] + [(np.array([j]), oky & okX[:, j]) for j in np.where(~full)[0]]
    for cols, m in groups:
        if len(cols) == 0 or m.sum() < 4:
            continue
        ry, RX = rankdata(y[m]), _ranks(X[m][:, cols])
        ry, RX = ry - ry.mean(), RX - RX.mean(axis=0)
        if z is not None:
            rz = rankdata(z[m])
            rz = rz - rz.mean()
            if rz.std() > 0:
                ry, RX = ry - rz * (rz @ ry) / (rz @ rz), RX - np.outer(rz, (rz @ RX) / (rz @ rz))
        sy, sx = ry.std(), RX.std(axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            rho[cols] = np.where((sx > 0) & (sy > 0), (ry @ RX) / (len(ry) * sy * sx), np.nan)
        n[cols] = int(m.sum())
    return rho, n


# ---------------------------------------------------------------------------------------------------------------
# Nulls and statistics
def null_draw(C, N, p, rng):
    """Count-preserving null: the C + N transcripts of a cell and program are reassigned with probability p of the
    cytoplasm (p: scalar, per program, per cell or per cell and program)."""
    T = C + N
    C0 = rng.binomial(T, np.broadcast_to(p, T.shape))
    return C0, T - C0


def spearman(a, b):
    """Spearman correlation of two vectors (average ranks for ties); nan if one of them is constant or too short."""
    if len(a) < 3:
        return np.nan
    ra, rb = rankdata(a), rankdata(b)
    sa, sb = ra.std(), rb.std()
    if sa == 0 or sb == 0:
        return np.nan
    return float(((ra - ra.mean()) * (rb - rb.mean())).mean() / (sa * sb))


def partial_spearman(a, b, z):
    """Spearman of a and b given z: correlation of the ranks after a linear fit on the ranks of z."""
    if len(a) < 4:
        return np.nan
    ra, rb, rz = rankdata(a), rankdata(b), rankdata(z)
    rz = rz - rz.mean()
    if rz.std() == 0:
        return spearman(a, b)
    ea = ra - ra.mean() - rz * (rz @ (ra - ra.mean())) / (rz @ rz)
    eb = rb - rb.mean() - rz * (rz @ (rb - rb.mean())) / (rz @ rz)
    if ea.std() == 0 or eb.std() == 0:
        return np.nan
    return float((ea * eb).mean() / (ea.std() * eb.std()))


def masked_spearman(S, Y, mask):
    """Spearman of each column of S with the matching column of Y (or with the vector Y) over the cells of mask."""
    out = np.full(S.shape[1], np.nan)
    for j in range(S.shape[1]):
        m = mask[:, j]
        out[j] = spearman(S[m, j], Y[m, j] if Y.ndim == 2 else Y[m])
    return out


def pair_correlation(S, ok, idx):
    """Spearman between the columns idx of S for every pair, over the cells that are in `ok` for both columns."""
    k = len(idx)
    R = np.eye(k)
    for a in range(k):
        for b in range(a + 1, k):
            m = ok[:, idx[a]] & ok[:, idx[b]]
            R[a, b] = R[b, a] = spearman(S[m, idx[a]], S[m, idx[b]])
    return R


# ---------------------------------------------------------------------------------------------------------------
# Figures
def save_figure(fig, path):
    """Save at FIG_DPI and close."""
    fig.savefig(path, dpi=FIG_DPI, bbox_inches="tight")
    plt.close(fig)


def color_program_labels(ax, table):
    """Colour the tick labels that are program names by the functional category of the program."""
    cat = table.set_index("program")["category"]
    for t in list(ax.get_xticklabels()) + list(ax.get_yticklabels()):
        if t.get_text() in cat.index:
            t.set_color(CATEGORY_COLORS[cat[t.get_text()]])


def style_program_axis(ax, table, order, axis="y", fontsize=6.5):
    """Tick labels of the programs in figure order on one axis: colour = category, italic = secondary; a dotted line
    separates the block of the secondary programs. Returns the number of primary programs."""
    lab = table["program"].values[order]
    ticks = np.arange(len(order))
    if axis == "y":
        ax.set_yticks(ticks)
        ax.set_yticklabels(lab, fontsize=fontsize)
        labels = ax.get_yticklabels()
    else:
        ax.set_xticks(ticks)
        ax.set_xticklabels(lab, fontsize=fontsize, rotation=90)
        labels = ax.get_xticklabels()
    n_prim = int((table["tier"].values[order] == "primary").sum())
    for t, i in zip(labels, order):
        t.set_color(CATEGORY_COLORS[table["category"].values[i]])
        if table["tier"].values[i] == "secondary":
            t.set_style("italic")
    (ax.axhline if axis == "y" else ax.axvline)(n_prim - 0.5, color="k", lw=0.8, ls=":")
    return n_prim


def category_handles():
    """Legend handles of the functional categories."""
    return [Patch(color=CATEGORY_COLORS[c], label=c) for c in CATEGORIES]


# ---------------------------------------------------------------------------------------------------------------
# Figures of steps 2 and 3: heat map of programs x stress sources, tissue maps
def row_labels(table, order, low):
    """Row labels of a heat map of steps 2 and 3: the reference row, then the programs in figure order; * = marked."""
    names = table["program"].values[order]
    return [REF_ROW] + [p + (" *" if low.get(p, False) else "") for p in names]


def draw_heat(ax, M, cols, table, order, low, vlim, labels=True, sig=None, fs=6.5, annotate_ref=True):
    """Heat map of one set: cell-wide row on top, primary programs by category, secondary block. M: 51 x sources in the
    order of the table (row 0 = cell-wide)."""
    idx = np.concatenate([[0], 1 + order])
    A = M[idx][:, cols]
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#E6E6E6")
    im = ax.imshow(np.ma.masked_invalid(A), cmap=cmap, vmin=-vlim, vmax=vlim, aspect="auto")
    n_prim = int((table["tier"].values[order] == "primary").sum())
    ax.axhline(0.5, color="k", lw=1.2)
    ax.axhline(n_prim + 0.5, color="k", lw=0.8, ls=":")
    src = [SOURCES[c] for c in cols]
    n_env = sum(stress_flag(x) == "environmental" for x in src)
    ax.axvline(n_env - 0.5, color="k", lw=0.8)
    for j, x in enumerate(src):      # the bar: environmental or expression-based
        ax.add_patch(Rectangle((j - 0.5, -1.45), 1, 0.75, color=FLAG_COLORS[stress_flag(x)], clip_on=False, lw=0))
    ax.set_ylim(len(idx) - 0.5, -0.5)
    if annotate_ref:
        for j in range(A.shape[1]):
            if np.isfinite(A[0, j]):
                ax.text(j, 0, f"{A[0, j]:+.2f}".replace("+0", "+").replace("-0", "-"), ha="center", va="center", fontsize=fs - 1.5,
                        color="w" if abs(A[0, j]) > 0.6 * vlim else "k")
    if sig is not None:
        ii, jj = np.where(sig[idx][:, cols])
        ax.scatter(jj[ii > 0], ii[ii > 0], s=3, color="k", linewidths=0)
    ax.set_xticks(range(len(src)))
    ax.set_xticklabels(src, rotation=90, fontsize=fs)
    for t, x in zip(ax.get_xticklabels(), src):
        t.set_color(FLAG_COLORS[stress_flag(x)])
    ax.set_yticks(range(len(idx)))
    if labels:
        ax.set_yticklabels(row_labels(table, order, low), fontsize=fs)
        for t, i in zip(ax.get_yticklabels()[1:], order):
            t.set_color(CATEGORY_COLORS[table["category"].values[i]])
            if table["tier"].values[i] == "secondary":
                t.set_style("italic")
        ax.get_yticklabels()[0].set_fontweight("bold")
    else:
        ax.set_yticklabels([])
    return im


def legend_handles(marks=True):
    """Legend handles of the two flags of the stress sources, with the functional categories if marks."""
    h = [Patch(color=FLAG_COLORS["environmental"], label="environmental stress source"),
         Patch(color=FLAG_COLORS["expression"], label="expression-based stress source (may be circular)")]
    return h + category_handles() if marks else h


def slug(name):
    """A name as part of a file name: lower case, other characters as underscores."""
    return re.sub(r"[^a-z0-9]+", "_", name.lower()).strip("_")


def tissue_axis(ax):
    """Axis of a tissue map: equal scale, y downwards, no ticks."""
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_xticks([])
    ax.set_yticks([])
