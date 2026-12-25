# Nucleocytoplasmic discordance (NCD) at pathway level, within each sample: plan

Status (2026-11-28): steps 0 (gene programs), 1 (coverage and metric checks), 1b (relative ratio, active
cells, neighbourhoods, tiles), 1c (check of the stress scores) and 2 (correlation of the NCD with the stress
sources, within each sample) and 3 (pairs shared by the three samples) are implemented, run and audited. Step 2
gives program-specific correlations above its null in every sample; the pattern is stable within a sample and
differs between the samples under every cell universe tried (12.5). Step 3 finds a short list of shared pairs
(15 environmental pairs of 4 primary programs in the main set), not more than chance in the main set and more
than chance on all cells (12.6). All planned steps are run; the next direction is noted in section 11.

Maintenance rule: the sections hold the latest status and decisions only. Text that is superseded is deleted
from the sections; the history is in the Log.

Where to find what: purpose in 1, samples and cells in 2, gene programs in 3, the NCD score in 4, stress sources
in 5, the design of steps 2 and 3 in 6, steps, code and output in 7, figures in 8, risks in 9, decisions in 10, open
points in 11, results in 12 (summary at its top), Log at the end.

Relation to the other NCD documents: `ncd_raw_ratio_exploration.md` and `ncd_pseudo_ratio_exploration.md` are the
two earlier analyses (five samples pooled, single genes, clustering of cells). They are final (user, 2026-11-26).
This analysis is parallel to them; their substates are not used and not compared. A revised analysis after the
advisor's comments on this one (gene-level residual score, data-driven gene modules) has its own document,
`ncd_module_exploration.md`, and its own code and output folders; nothing here is changed by it.

## 1. Purpose

The earlier analyses scored single genes. There, 75 to 95 % of the gene-cell pairs are empty, and 78 to 93 % of
the non-empty pairs take a rule value (0 or 10), so a true ratio exists for very few pairs. The advisor proposes
(2026-11-26):

1. to analyse each of three representative samples on its own: breast (BC), ovarian (OC), cervical (CC);
2. to group genes into 30 to 50 programs (pathways), so that pooled counts leave few rule values;
3. no clustering of cells: one NCD score per program and cell, correlated with each stress score, shown as a
   heat map (programs x stress sources);
4. the same programs and stress sources in the three samples, to find program-stress pairs shared by them.

Question: within one sample, does the nucleocytoplasmic balance of a gene program in a tumor cell follow a stress
source, and which program-stress pairs appear in all three samples?

## 2. Samples and cells

- Samples: `Xenium_5K_BC`, `Xenium_5K_OC`, `Xenium_5K_CC`. Every step runs per sample. Nothing is pooled or
  standardised across samples.
- Cells: tumor cells with at least one nuclear transcript, the rule of the earlier analyses
  (`ncd_ratio_utils.load_counts`): BC 97,480, OC 155,852, CC 212,479.
- Genes: the 4972 protein-coding panel genes. No expression filter (user).
- Counts: `data/<sample>/processed_data/{cytoplasmic,nuclear}_expression_matrix.npz`, all decoded transcripts.

## 3. Gene programs

Rules:

- The programs are defined from the panel before any stress score is read. The list is frozen (user,
  2026-11-27, after the coverage of step 1): 46 primary and 4 secondary programs.
- One list for the three samples. A program is kept if it is relevant to any of the three cancers.
- Programs may overlap. The overlap is reported (Jaccard table), not removed.
- A program is a list of panel genes with a name and a source. Small related sets are merged, because the goal
  is enough pooled counts.
- Every program carries three labels (user, 2026-11-27):
  - tier: primary, or secondary = sparse secondary check. A secondary program is the small core set of a
    primary program. Its name is the name of the primary plus "(compact)", and it is a subset of the primary.
  - category: one of nine functional categories.
  - function: one line on what the genes do (`0_programs/programs.csv`, figure `program_table.png`).
- The primary programs carry the analysis. The secondary programs are shown apart and marked.

The list: 50 programs = 46 primary + 4 secondary (number of protein-coding panel genes in brackets; components
and functions in `0_programs/programs.csv`):

| Category | Primary programs |
|---|---|
| Cell cycle and genome integrity (7) | E2F targets (112), G2M checkpoint (117), Mitotic spindle (78), MYC targets = V1 + V2 (95), DNA repair (47), p53 pathway (87), Apoptosis (103) |
| Growth and developmental signalling (6) | mTORC1 signalling (94), PI3K/AKT/mTOR signalling (67), KRAS signalling up (108), TGF-beta signalling (36), WNT / Notch / Hedgehog (68), Stress-activated MAPK cascade (126) |
| Hormone response (2) | Estrogen response = early + late (137), Androgen response (41) |
| Immune and inflammatory signalling (7) | IL2/STAT5 signalling (123), IL6/JAK/STAT3 signalling (69), TNFA signalling via NFKB (110), Inflammatory response (141), Interferon response = alpha + gamma (120), Complement (103), MHC class I antigen presentation (91) |
| Stress response (7) | Hypoxia (96), Oxidative stress = Hallmark ROS + GO-BP response to oxidative stress (187), ER stress = Hallmark UPR + GO-BP response to ER stress (137), UV response up (77), UV response down (73), Heat shock (79), Stress-granule markers (129) |
| Metabolism (6) | Glycolysis (74), Oxidative phosphorylation (45), Fatty acid metabolism (47), Cholesterol homeostasis (35), Adipogenesis (72), Xenobiotic metabolism (94) |
| Tissue architecture (3) | EMT (100), Apical junction / surface (122), Angiogenesis (102) |
| RNA processing and translation (5) | RNA splicing (106), mRNA catabolism (86), RNA localisation (61), Ribosome biogenesis (72), Translation (152) |
| Protein homeostasis (3) | Protein secretion (37), Macroautophagy (130), Proteasomal degradation (158) |

The four pairs of a primary and a secondary program. The primary is the union of the small set and a larger
set, so the secondary is nested in it:

| Primary program (panel genes) | Components | Secondary program (panel genes) |
|---|---|---|
| Heat shock (79) | `stress_utils.HSP11` + Reactome "Cellular response to heat stress" + GO-BP "Response to heat" | Heat shock (compact) = `HSP11` (3: HSPA6, HSPA8, HSPD1; the other 8 genes are not on the panel) |
| Angiogenesis (102) | Hallmark "Angiogenesis" + GO-BP "Sprouting angiogenesis" | Angiogenesis (compact) = Hallmark "Angiogenesis" (20) |
| Stress-activated MAPK cascade (126) | GO-BP "Stress-activated protein kinase signalling cascade" + GO-BP "JNK cascade" | Stress-activated MAPK cascade (compact) = the first set (26) |
| Translation (152) | Reactome "Translation" + GO-BP "Regulation of translation" | Translation (compact) = Reactome "Translation" (39) |

The stress side is not changed by the heat shock programs: the stress composite "Heat shock" keeps the cached
`heat_shock` axis. There is no composite on the NCD side.

Left out as not meaningful for carcinoma cells: Spermatogenesis, Myogenesis, Allograft rejection, Coagulation,
Pancreas beta cells, Bile acid metabolism, Heme metabolism, KRAS down, Peroxisome.

Sources:

- MSigDB release 2026.2.Hs (`pathway_utils.MSIGDB_RELEASE`), collections Hallmark, Reactome and GO-BP, symbol
  GMT files downloaded once from the public Broad release folder and cached in `0_programs/msigdb/`. All
  MSigDB sets come from this one release.
- The panel keeps the symbols of the 10x panel, the release uses current HGNC symbols (DDX58 is RIGI). The
  remapping file of the release is applied to panel genes that are in no set under their own name: 33 genes
  (`0_programs/symbol_remap.csv`).
- `data/_utils/SG_markers.xlsx` (rule of the `sg_markers` stress axis, 129 panel genes) and `stress_utils.HSP11`.
- `data/_utils/all_pathways_filtered.gmt` is used only as a cross-check. GO-BP sets differ between releases:
  "RNA catabolic process" is not in this release ("mRNA catabolic process" is used), and "Stress-activated
  protein kinase signalling cascade" has 49 genes now (26 on the panel, against 153 in the older file).

Read in the later steps with `pathway_utils.load_programs(tier)` and `load_program_table()`.

## 4. NCD score

Per sample, cell and program: C = sum of the cytoplasmic counts of the program's genes, N = sum of the nuclear
counts, T = C + N. The score is computed from pooled counts. It is not a mean of gene-level ratios, which would
keep the rule values.

Decided (user, 2026-11-27): the metric is the plain ratio with Spearman correlation, and no log is taken. The
score has two parts, because the ratio of a program mostly follows the ratio of its cell (4.3):

| Part | Definition | Where |
|---|---|---|
| Cell-wide ratio | cytoplasmic / nuclear transcripts over all genes | one reference row in every heat map |
| Program-specific part | relative ratio of pooled counts, (sum C / sum N) / (sum C_rest / sum N_rest); rest = the transcripts outside the program; summed over a neighbourhood = the cell and its k nearest tumor cells (Dn) | main analysis, on the active cells of the program |
| The same over a 200 um tile (D) | summed over all tumor cells of the tile | secondary check |
| Single cell | q = min(C / N, 10) with the adjusted correlation: partial Spearman given the cytoplasmic share of the rest of the cell | secondary check |

The three metrics that were compared on (C, N):

| Metric | Definition | Rule values |
|---|---|---|
| q | min(C / N, 10) | empty 1, nucleus only 0, cytoplasm only 10 |
| L | log2 q, with the floor 1/10 | the same cells, at 0, -3.32 and +3.32 |
| r | log2((C + 1) / (N + 1)) | none, but an empty cell is 0 |

### 4.1 Why no log

1. With a rank statistic the log question disappears. L is an increasing function of q, so the Spearman
   correlation of L with any variable equals that of q. The only difference is ties: L ties ratios below 0.1
   with nucleus-only cells. The log would matter only for Pearson correlation, means and linear models, and the
   analysis uses none of them for its statements.
2. The rule values lose their weight. On two-sided cells q contains no rule value except the cap. Where
   one-sided cells are included, a rank statistic needs only their order: a nucleus-only cell ranks lowest
   (q = 0, which is C / N itself) and a cytoplasm-only cell ranks highest.
3. In expectation q removes the abundance of the program: (2, 1) and (20, 10) both give 2, while r gives 0.58 and
   0.93. In the data this advantage is small (4.2).
4. r has one formula and no cap, and values with little evidence are pulled to 0. It stays as a check.

### 4.2 Evidence from step 1

No stress score is used, so the choice is not tuned on the result. Medians over the 46 primary programs in the
order BC / OC / CC; details in 12.2.

| Check | Result | Reading |
|---|---|---|
| q against L | Spearman values equal within 0.0002 on two-sided cells and within 0.004 on non-empty cells | the log changes nothing; 0.3 to 0.5 % of the two-sided cells lie above the cap 10 and 0.1 to 0.5 % below 1/10 |
| Rule share | two-sided cells 81 % / 92 % / 72 % of all cells, against 0.4 to 1.3 % of the gene-cell pairs for single genes | grouping removes most rule values |
| Shape | skewness of q 2.7, of L and r below 0.1; 10 to 17 % of the two-sided cells have C = N | q is right-skewed; without consequence for a rank statistic, relevant for display |
| Abundance leak (null with the same ratio in every cell) | Spearman with T, non-empty cells: q +0.003 / +0.004 / -0.020, r -0.012 / -0.014 / +0.039; two-sided cells: q -0.013 / -0.012 / +0.080, r -0.027 / -0.028 / +0.120 | small for all; q a little smaller than r; on two-sided cells also q leaks, because the two-sided rule selects by T |
| Reliability (two halves of the transcripts) | q 0.28 / 0.24 / 0.21 on two-sided cells, r 0.29 / 0.25 / 0.22 | r is 0.01 to 0.04 higher; not a relevant difference |

q and L are the same score for this analysis. q and r differ little; q is kept because it is the plain ratio and
needs no pseudo-count.

### 4.3 The cell-wide lean, and why cells are pooled (steps 1 and 1b)

The ratio of a program mostly follows the ratio of the whole cell (12.2): a null that keeps only the cell-wide
lean reproduces the reliability of q and the correlation between programs. The user expects correlations with
stress for certain programs only, so the program-specific part is separated. Candidates tested in step 1b (12.3):

| Candidate | Result | Use |
|---|---|---|
| Cell-wide ratio, one row | keeps the lean visible; the advisor holds that it may be biology | reference row |
| Relative ratio d in single cells, (C / N) / (C_rest / N_rest) | removes the correlation between programs, but over-corrects: d falls with the ratio of the rest (Spearman -0.10 to -0.21), also in the null | not used |
| Adjusted correlation in single cells (q given the cytoplasmic share of the rest) | removes the lean by fitting it; noisy | secondary check |
| Relative ratio Dn pooled over the neighbourhood (cell and its 10, 20 or 50 nearest tumor cells) | clean: Spearman with the lean of the rest -0.05 to 0.00, reliability in the null 0.00 to 0.01 (the mean of five splits); hot-spot scale (radius 18 to 65 um) | main analysis |
| Relative ratio D pooled over 200 um tiles | clean: reliability 0.01 to 0.02 in the null; coarser than a hot spot | secondary check |

Why single cells are not used directly (user's question, 2026-11-27: "select the active cells, top quarter of
the cell activity, and evaluate the correlation there"). The idea is right; in one cell two things are counting
noise, because a program has only 6 to 12 transcripts there:

- Which cells are active: two halves of the transcripts of the same cells agree on the activity at 0.12 to
  0.19, and the active sets of two programs overlap as random sets would. The top quarter of single cells is not
  a substate.
- The ratio of the program: its program-specific part has a reliability of 0.05 to 0.08 above the null, and the
  division by the rest of the cell over-corrects, because with few transcripts the ratio is pulled towards 1.

Pooling a cell with its nearest tumor cells repairs both. The activity of the neighbourhood is reliable (0.43 /
0.52 / 0.63 with 20 cells) and shows hot spots on the tissue; the pooled ratio has 120 to 250 transcripts of a
program with 20 cells, so the division is exact. The neighbourhood works together with the selection of active
cells: the reliability of Dn is higher on the active cells than on all cells (12.3 D).

Tiles do the same pooling on a fixed grid of 200 um squares (every tumor cell in exactly one tile, tiles with at
least 20 tumor cells). They are as clean, but a tile is larger than a hot spot and mixes active and inactive
cells, and pooling only its active cells halves the reliability. The whole tile-based analysis is therefore a
secondary check (user, 2026-11-27).

Smaller programs are not a remedy (user's question, 2026-11-27): programs with fewer transcripts follow the lean
less only because they are noisier, and their program-specific reliability is lower (12.2). A program holds a
median of 3 % of the transcripts of a cell, so it is not the cell-wide ratio by composition; the lean is a
factor of the cell on every gene.

### 4.4 Display

For colour scales and tissue maps: the cytoplasmic fraction C / (C + N), which has the same ranks as q on
non-empty cells and needs no cap, or the ratio itself on a log axis, labelled as a display choice.

## 5. Stress sources

From the cached table `output/3_ncd/expression/stress/stress_axes/stress_scores.csv`, read through
`pathway_utils.read_stress_table` and `load_stress`. The table is not changed and no axis is redefined (user,
2026-11-27). Definitions in `stress_substate_exploration.md`; the axis lists are `pathway_utils.STRESS_ENV` and
`STRESS_EXPR`.

| Type | Sources | Flag |
|---|---|---|
| Single axes, 18 | vascular_dist, vascular_n100, crowding, n_cells_30um, tumor_frac, nontumor_dist, tcell_n50, tcell_dist, tcell_gzm_kernel, immune_n50, myeloid_n50, myeloid_dist, fibroblast_n50, fibroblast_dist, k_vascular, k_cytotoxic, k_myeloid, k_stromal | environmental |
| Single axes, 5 | hypoxia, heat_shock, tnfa_nfkb, ifng, sg_markers | expression |
| Single axes, 3 | hypoxia_tf, granule_count, granule_sg_transcripts | expression |
| Composites, 6 | Vascular deprivation, Crowding, Core isolation, Immune attack, Myeloid contact, Stromal contact | environmental |
| Composites, 4 | Hypoxia, Heat shock, Inflammatory (TNFA/NFKB), Interferon (IFNG) | expression |

The flag:

- Environmental: computed from the positions and labels of the cells around the tumor cell, or from the
  expression of neighbouring non-tumor cells. No transcript of the tumor cell enters.
- Expression: computed from the tumor cell's own transcripts (for the two granule axes, from the granules of
  the cell). A correlation with the NCD of a program that contains the same genes may be circular.
- Every heat map and related figure carries a bar that gives this flag for each stress source; the legend says
  that expression-based sources may be circular. No figure marks single program-source pairs (user).
- The genes shared by a program and a signature are given in tables only: step 0 writes a table programs x
  expression signatures with the number and the names of the shared genes, and the rho tables of step 2 carry
  a column `shared_genes`.

`hypoxia` and `hypoxia_tf` are two different measures:

- `hypoxia` is the score of the Hallmark hypoxia gene set (96 panel genes, the target genes that hypoxia
  induces) on the whole-cell expression of the cell (`sc.tl.score_genes`, relative to control genes). It is
  continuous, takes positive and negative values and has no zeros. It measures the transcriptional response to
  hypoxia. It is the member of the composite "Hypoxia".
- `hypoxia_tf` is the older "8-TF rule": the second-highest log expression among eight transcription factors
  (HIF1A, EPAS1, NFE2L2, CREB1, RELA, RELB, NFKB1, NFKB2). It is above 0 only if at least two of them are
  detected. It measures the presence of regulators, not of their targets, and four of the eight are NF-kB
  factors, so it is not specific to hypoxia. It is 0 in 86 % (BC), 79 % (OC) and 81 % (CC) of the cells of the
  analysis.
  `stress_substate_exploration.md` retired it as the hypoxia measure for this reason. It is kept as a single
  axis for continuity and enters no composite.
- Reading: `hypoxia` is the hypoxia source. `hypoxia_tf` is a sparse secondary axis and is also shown restricted
  to its non-zero cells.

The `heat_shock` axis is a score of 3 genes: of the 11 genes of `HSP11` only HSPA6, HSPA8 and HSPD1 are on the
panel (found in step 0). The composite "Heat shock" has this axis as its only member. It is the weakest source
and is kept as it is (user, 2026-11-27).

What step 1c found about the scores, without any NCD score (details in 12.4):

| | Environmental (18 axes) | Expression-based (8 axes) |
|---|---|---|
| Agreement of a cell with its 20 nearest tumor cells (Spearman), median [range] in BC / OC / CC | 0.91 [0.69, 0.98] / 0.96 [0.76, 1.00] / 0.96 [0.82, 0.99] | 0.21 [0.08, 0.32] / 0.19 [0.09, 0.49] / 0.20 [0.10, 0.55] |
| Zeros | six count or kernel axes have many (tcell_n50 40 / 86 / 72 %, tcell_gzm_kernel 59 / 83 / 77 %) | hypoxia_tf 86 / 79 / 81 %, the granule axes 31 to 56 %; the five signatures none |
| Reading | smooth and sound; used as they are | noisy in one cell; pooled over the neighbourhood in step 2 |

- The environmental sources are the main interest of the analysis (user): no transcript of the tumor cell enters
  them, so a correlation with the NCD of a program cannot be circular.
- An expression signature is close to the expression of the gene program with the same genes (Spearman 0.60 to
  0.88), and that expression is reliable only when pooled: two halves of the transcripts agree at 0.11 to 0.48 in
  one cell and at 0.34 to 0.94 over the cell and its 20 nearest tumor cells. The NCD of step 2 is pooled over the
  same 21 cells, so the expression-based scores are pooled as well (mean of the cell scores,
  `pathway_utils.pooled_stress`). The single-cell score stays as a check.
- 21 cells (7 / 2 / 12) have no `tumor_frac` (no labelled cell within 50 um). They are left out for that axis.

Further rules:

- Composites and single axes are shown in separate figures (user): one heat map for the 10 composites, one for
  the 26 axes.
- `cell_area` and `nucleus_ratio` are not stress sources here. They follow depth and the nuclear share of the
  counts (correlation 0.7, and 0.8 to 0.9) and are used as covariates.
- The composites are recomputed from z-scores within the sample, because the cached composites use z-scores
  over five samples; an expression-based composite is built from the pooled axis. A single axis needs no
  standardisation for a rank correlation.
- Several axes measure the same thing: 4 / 9 / 15 pairs have an absolute Spearman of 0.8 or more (12.4). All axes
  are kept; the composites merge most of these pairs.

## 6. Design of step 2: correlation with stress

Decided by the user on 2026-11-27 from the results of steps 1 and 1b (reasons in section 10). Everything is
computed within a sample.

Rows of every result: the cell-wide ratio (one reference row), the 46 primary programs grouped by category, the 4
secondary programs as a marked block. Columns: the 26 stress axes and the 10 composites (section 5), in separate
figures, each column flagged environmental or expression.

Main analysis, on neighbourhoods and active cells:

- Neighbourhood of a cell: the cell and its 20 nearest tumor cells of the analysis (user, 2026-11-27;
  `pathway_utils.MAIN_NEIGHBOURS`). Its radius is 38 / 27 / 26 um in BC / OC / CC (median distance to the 20th
  neighbour). Neighbourhoods of 10 and 50 cells are run as checks.
- Cell universe of a program, by activity and not by detection (user): the active cells are the top quarter of
  the neighbourhood activity of the program (excess of the program's transcripts in the neighbourhood over the
  count expected from its depth).
- NCD of a cell for a program: the relative ratio Dn of the counts pooled over its neighbourhood. Reference row:
  the cell-wide ratio pooled over the neighbourhood, on all cells. The activity and the NCD use the same 20
  neighbours.
- Stress of a cell (user, 2026-11-27, after step 1c):
  - the 18 environmental axes and the 6 environmental composites: the score of the cell itself. These sources are
    already measures of the surroundings, and they are the main interest, because no transcript of the tumor
    cell enters them;
  - the 8 expression-based axes and the 4 expression-based composites: the mean of the score over the same
    neighbourhood (the cell and its 20 nearest tumor cells; `pathway_utils.pooled_stress`), because the score of
    one cell is noisy (section 5).
  - Composites are built from z-scores within the sample; an expression-based composite from the pooled axis.
- Unit: the single cell. Every active cell of a program is one data point; no tile and no group of cells is a
  unit in the main analysis. Spatial blocks are used only for the intervals.
- Cells without a value: a cell whose neighbourhood has no ratio for a program is left out for that program.
  With 20 cells at least 99.98 % of the cells have a ratio for every primary program (secondary: Translation
  (compact) 100 %, Angiogenesis (compact) 99.7 %, Stress-activated MAPK cascade (compact) 99.5 %, Heat shock
  (compact) 93.2 %), so the earlier question of two-sided against one-sided cells no longer arises. The 21 cells
  without a `tumor_frac` are left out for that axis.
- Statistic: Spearman of Dn with the stress score over the active cells of the program. Interval: bootstrap over
  200 um spatial blocks, because neighbouring cells share most of their neighbourhood.

Marks: a program whose Dn has a low reliability on the active cells of the sample (less than 0.10 above the
null at 20 cells; column `low_reliability_<sample>` of `1b_relative/review.csv`) is marked in every figure of that
sample: 13 / 24 / 20 of the 46 primary programs in BC / OC / CC (with 10 cells 22 / 32 / 26, with 50 cells 7 / 12 /
14). The reliability is the mean of five random splits; with a single split the number of marked programs moved
by up to 7.

Secondary checks, shown next to the main results and not used for the statements:

- cutoffs 10 % and 50 % of the active cells (all cells: the parallel set below);
- active cells by a threshold instead of a fixed share (user, 2026-11-27): neighbourhood activity of at least 2
  (`pathway_utils.ACTIVE_Z`; the activity is the excess over the expected count on a z-like scale). The number of
  active cells then reflects the program (12.3 D);
- neighbourhoods of 10 and 50 cells;
- the expression-based stress scores of the single cell, not pooled; the environmental scores averaged over the
  neighbourhood;
- the tile-based analysis: relative ratio D of all tumor cells of a 200 um tile against the mean stress score of
  the tile, Spearman over the tiles;
- single cells: the adjusted correlation of q on the active cells;
- for stress sources with many zeros (tcell_n50, immune_n50, myeloid_n50, tcell_gzm_kernel, hypoxia_tf, the
  granule axes) the cells with a non-zero stress score only.

Parallel set, all cells (2026-11-28): the same analysis without the selection by activity is drawn like the main
set (full heat maps, intervals). Of the cell universes compared it agrees best between the samples, although
only modestly (12.5). The main set stays the top quarter of the activity.

Other cell universes, computed to answer whether a universe gives a pattern that is more alike between the
samples (user, 2026-11-28); each is a set of `rho.csv` and a panel of the check figures:

- `inactive50`: the half of the cells with the lower neighbourhood activity of the program;
- `interior50`: the half of the cells farther from the nearest non-tumor cell (less exposed to leakage);
- `deep50`: the half of the cells with the deeper neighbourhood (more transcripts, less counting noise);
- `rich100`: neighbourhoods with at least 100 transcripts of the program (a fixed count, the same in every
  sample).

Nulls (added in step 2): `null_main` and `null_all_cells`, the main set and the all-cells set with the
transcripts of every program redrawn so that the program has the ratio of the rest of its cell. Their rows show
what the method gives without a program-specific NCD (a floor of about 0.05 on the active cells and 0.03 on all
cells, 12.5).

Agreement of the pattern (step 2 reports the pattern only; the list of shared pairs is step 3): Spearman of rho
over the primary programs x stress sources between two samples, next to the same between two random halves of
the 200 um blocks of one sample. The second number says how stable the pattern is within a sample.

Step 3, pairs shared by the three samples (rule fixed by the user, 2026-11-28):

- Shared pair: the same sign in BC, OC and CC, an interval that excludes 0 in each sample, and |rho| of at least
  0.05 in each sample. The stricter 0.10 is reported next to it. Applied to the main set and to the parallel set
  on all cells (the two sets with intervals).
- Support: for every shared pair the number of the other 12 sets of step 2 in which it keeps its sign with |rho|
  of at least 0.05 in the three samples.
- Chance: the number of shared pairs when the program rows are shuffled within every sample (2000 times; the
  sources and their correlation stay), and the rule without intervals applied to the nulls of step 2.
- Findings: the shared pairs of a program are grouped by source family (a composite and its member axes),
  because the axes of a family measure the same thing; a finding is counted once.
- Statements rest on the primary programs and the environmental sources; pairs of marked programs, of secondary
  programs and with expression-based sources are listed and flagged.

## 7. Steps, code and output

- Code: `code/3_ncd/pathway/`, a sibling of `shared/`, `pseudo_ratio/` and `raw_ratio/` (path
  depth `../../../`).
- Output: `output/3_ncd/pathway/<step>/`, with subfolders `BC/`, `OC/`, `CC/` for the per-sample
  results.
- The helper modules in `shared/` are imported and not changed, so the two finished analyses stay untouched.
  `ncd_ratio_utils.step_dir` does not know this folder; a new `pathway_utils.py` holds the output paths.

Rule of work (user): one step at a time. A step is implemented, run and audited; its results are shown to the
user; the next step is implemented only after the explicit go-ahead of the user on the reviewed results.

| Step | Script | Content | Output (tables; figures in section 8) | State |
|---|---|---|---|---|
| 0 | `0_programs.py` (5 s; the first run needs the network) | build the programs from the sources of section 3, with tier, category and function | `0_programs/` | run, reviewed by the user, refined and audited 2026-11-27 |
| 1 | `1_coverage.py` (12 min; `--quick` 1 min) | pooled counts per cell and program; coverage (empty, one-sided, two-sided cells, T, the same for single genes, by depth); metric checks (rule share, shape, abundance leak under two nulls, split-half reliability, also given the cell-wide lean); q between programs and against the cell | `1_coverage/`; per sample the pooled counts that the later steps read | run and audited 2026-11-27 |
| 1b | `1b_relative.py` (29 min; `--quick` 3 min; reads the pooled counts of step 1) | diagnostic without stress: A relative ratio d in single cells and the lean; B activity of a program in a cell and in a neighbourhood (20 cells), active cells, hot spots; C pooling over 200 um tiles; D relative ratio pooled over neighbourhoods of 10, 20 and 50 cells, on all cells and on active cells (top 10, 25, 50 %, and activity of at least 2) | `1b_relative/` | run and audited 2026-11-27 |
| 1c | `1c_stress_check.py` (1 min; `--quick` 15 s; reads the cached stress table and the pooled counts of step 1) | check of the 26 stress axes on their own: zeros and ties, agreement of a cell with its neighbours, the expression-based axes in one cell and pooled over the 20-cell neighbourhood, redundant pairs of axes, spread of the stress scores among the active cells. No NCD score is correlated with stress; the cached table is not changed | `1c_stress/` | run and audited 2026-11-27 |
| 2 | `2_correlation.py` (18 min; `--quick` 3.5 min; reads the pooled counts, the stress table, the marks of step 1b and the shared genes of step 0) | section 6: per sample the main set (neighbourhood of 20 cells, active cells) and the parallel set on all cells, both with intervals from spatial blocks; 10 checks, 4 other cell universes and 2 nulls; agreement of the pattern between and within the samples | `2_correlation/`: `rho.csv` (every set, row and source, with intervals, numbers of cells, the mark and `shared_genes`), `set_agreement.csv`, `sample_agreement.csv`, `top_pairs.csv`; per sample the folders `heatmaps/`, `checks/`, `active_cells/`, `top_pairs/` | run and audited 2026-11-27; revised and audited 2026-11-28 |
| 3 | `3_cross_sample.py` (75 s; `--quick` 35 s; reads `2_correlation/rho.csv`, and for the figures of the shared pairs the pooled counts and the stress table) | section 6: pairs shared by the three samples in the main set and on all cells, at 0.05 and 0.10; support in the other sets; chance by permutation and by the nulls; findings by source family | `3_cross_sample/`: `shared_pairs.csv`, `pair_counts.csv`, `chance.csv`, `shared_findings.csv`, `by_program.csv`, `by_source.csv`; folders `heatmaps/` and `shared_pairs/<set>/` | run and audited 2026-11-28 |

All steps run locally. No HGCC, no Makefile target. Conventions as in the earlier analyses: run from the
script's folder, `--quick` mode, `summary.txt` per step. The files of every output folder are listed in
`output/3_ncd/pathway/README.md`, the commands in `code/3_ncd/README.md`.

`pathway_utils.py` holds what the steps share: constants (samples, MSigDB release, categories, tile size,
activity cutoff and threshold, neighbourhood sizes, the stress axes with their flag), the programs of step 0 (`load_programs(tier)`, `load_program_table`, `figure_order`), pooled
counts (`program_counts` from the matrices, `load_program_counts` from the cache of step 1), scores and cell sets
(`scores`, `cell_sets`, `rest_counts`, `relative_ratio`, `fraction_difference`), `activity`, `active_cells`,
`active_cells_z`, `tile_codes`, neighbourhoods (`neighbour_matrix`, `pool_neighbours`, `pooled_relative_ratio`), stress sources
(`read_stress_table`, `load_stress`, `standardise`, `stress_sources`, `neighbour_mean`, `pooled_stress`, `stress_flag`), the null and the rank
statistics (`null_draw`, `spearman`, `spearman_columns`, `partial_spearman`, `masked_spearman`, `pair_correlation`) and the figure helpers (for steps 2 and 3: `draw_heat`, `row_labels`, `legend_handles`, `slug`,
`tissue_axis`).

Reused from the earlier analyses, unchanged:

- `shared/ncd_ratio_utils.py`: `load_counts`, `coding_genes`, `raw_ratio`, `raw_log_ratio`, `short`, `FIG_DPI`,
  `SEED`, `CAP`.
- `expression/stress_utils.py`: `HSP11`, `HYPOXIA_TF8` (step 0); the axis catalogue `AXES`, `axis_set`,
  `EXPR_SIG`, `EXPR_OTHER` (`pathway_utils`, from step 1c on). For step 2: the composite definitions
  `COMPOSITES_ENV` and `COMPOSITES_EXPR`.

## 8. Figures

Rules: every step ships its figures together with its tables, also when the result is negative. Every saved
figure has at least 300 dpi (`pathway_utils.save_figure`; checked for every figure on 2026-11-27). The figures are not
limited to the program x stress heat map. Every figure with stress sources carries the environmental /
expression bar of section 5. Every figure with programs shows the primary programs grouped by functional category
and the secondary programs in a separate, marked block.

| Step | Figures |
|---|---|
| 0 | table of the programs with category, tier, genes and function (`program_table.png`); panel size of each program by category, secondary programs hatched (`program_sizes.png`); overlap between the primary programs, ordered by category (`program_overlap.png`); number of primary programs per gene (`gene_membership.png`) |
| 1 | `coverage_stacked.png` (empty, nucleus-only, cytoplasm-only, two-sided per program and sample); `coverage_heatmap.png` (two-sided share, programs x samples); `transcripts_per_cell.png`; `gene_vs_program.png` (gain from grouping); `score_distributions.png` and `score_quantiles.png` (q, L, r); `metric_leak.png`; `metric_reliability.png`; `depth_selection.png`; per sample `program_correlation.png` (data, null with the cell-wide lean, difference) and `tissue_maps.png` |
| 1b | `lean_removed.png`; `reliability.png` (cells, neighbourhoods and tiles, data and null); `neighbourhood_size.png` (reliability by neighbourhood size); `active_depth.png`; `hotspot_enrichment.png`; per sample `program_correlation_relative.png`, `active_overlap.png`, `active_maps.png` and `active_maps_neighbourhood.png` (active cells of six programs on the tissue), `neighbourhood_maps_k10.png`, `_k20.png` and `_k50.png` (relative ratio of the neighbourhood on the active cells), `tile_maps.png` (relative ratio of the tiles) |
| 1c | `stress_axes.png` (zeros, agreement with the neighbours, single-cell against pooled score; axes x samples); `expression_pooling.png` (reliability of the expression signatures in one cell and pooled); `active_spread.png` (spread of each stress score among the active cells); per sample `axis_correlation.png` (Spearman between the axes) and `expression_maps.png` (three signatures on the tissue, single cell and pooled). Label colour = environmental or expression-based |
| 2 | `sample_agreement.png` (agreement of the pattern between two samples and between two halves of one sample, per cell universe). Per sample, in four folders: `heatmaps/main_composites.png`, `main_axes.png`, `all_cells_composites.png`, `all_cells_axes.png` (cell-wide row on top with its values printed, programs by category, secondary block, `*` = low reliability, dot = interval excludes 0, bar and label colour = environmental or expression-based); `checks/composites.png` and `axes.png` (main set, checks, other universes and nulls side by side), `checks/agreement.png` (rho of each set against rho of the main set); `active_cells/<nn>_<program>.png` (one map per program, 50 per sample: active cells of the main set in red, the other tumor cells light grey; numbered in the row order of the heat maps) and `active_cells/overview.png` (all 50 on one page); `top_pairs/deciles.png` (relative ratio by tenth of the stress source for the six strongest environmental pairs) and `top_pairs/<rank>_<program>__<source>.png` (one figure per pair: the relative ratio on the active cells next to the stress source, both on the tissue) |
| 3 | `heatmaps/<set>_composites.png` and `<set>_axes.png` (BC, OC, CC side by side with one row and column order, shared pairs outlined: black at 0.05, yellow at 0.10; for the main set and for all cells); `shared_pairs_dots_<set>.png` (every shared pair: size = absolute rho, colour = sign, one column per sample; environmental and expression-based sources in separate panels); `sample_scatter.png` (rho of one sample against another, shared pairs ringed); `chance.png` (observed number against the permutations); `sign_consistency.png` (programs x sources: in how many samples a pair holds, with its sign); `shared_pairs/<set>/<nn>_<program>__<source>.png` (one figure per finding with an environmental source and a primary program: per sample the relative ratio by tenth of the stress source, the NCD map and the stress map next to each other) |

## 9. Risks

- The program-specific signal is small. On the active cells the reliability of the neighbourhood ratio is 0.08
  to 0.15 above the null (median, by sample and size), and 7 to 32 of the 46 primary programs are below 0.10. Most
  cells of the heat maps of step 2 are expected near 0; this is the pattern the user expects (certain pairs only),
  but a pair of a marked program is weak evidence.
- Neighbouring cells share most of their neighbourhood, so the cells are not independent units. The intervals
  come from a bootstrap over spatial blocks; the number of cells overstates the evidence.
- A larger neighbourhood is more reliable but blurs a hot spot: 50 cells reach a radius of 43 to 65 um.
- The samples differ in which programs carry signal, and step 2 shows that the pattern of correlations differs
  between the samples under every cell universe tried while it is stable within a sample (12.5). Few pairs, if
  any, will be shared by all three; a sample-specific artefact (leakage, tissue composition) cannot be told from
  sample-specific biology by this design.
- Geometry: the nucleus is a 2D outline, and the cell-wide lean follows the nucleus share of the cell area
  (Spearman -0.42 to -0.50). The cell-wide row is read with this in mind.
- Circularity: a correlation with an expression-based source is not evidence on its own when the program shares
  genes with it (tables of section 5). Pooling the expression-based scores over the neighbourhood makes this
  stronger: the stress score, the activity that selects the cells and the NCD then come from the same transcripts
  of the same 21 cells, and the active cells of the matching program cover only the upper part of the stress
  range (12.4). The statements rest on the environmental columns.
- Several environmental axes measure the same thing (pairs with an absolute Spearman of 0.8 or more, 12.4), so
  neighbouring columns of the axis heat map are not independent evidence; the composites merge them.
- Leakage: EMT and the inflammatory programs are active at the edge of the tumor nests and may contain
  transcripts of neighbouring stromal or immune cells, which lie in the cytoplasm by position.
- Many pairs (46 primary programs x 36 stress sources x 3 samples): the claim rests on the agreement of the three
  samples, not on single intervals.

## 10. Decisions and their rationale

| Decision | Value | Why | Alternatives considered |
|---|---|---|---|
| Samples | BC, OC, CC, each on its own | advisor: sample-specific for now | five samples pooled (earlier analyses) |
| Cells | tumor cells with at least one nuclear transcript | same rule as the earlier analyses; a cell without nuclear transcripts is a segmentation artefact | all tumor cells |
| Genes | 4972 protein-coding genes, no expression filter | user: the grouping, not a filter, reduces the rule values | the 2967 filtered genes |
| Unit | gene program, pooled counts C and N | advisor: fewer empty and one-sided values | single genes; mean of gene-level ratios |
| Programs | Hallmark plus curated additions, overlapping, one list for the three samples: 46 primary and 4 secondary | user; inclusive across the cancers | Hallmark only; the existing 106-set GMT |
| Labels | every program has a tier (primary, or secondary = sparse secondary check), a functional category and a function line | user, 2026-11-27 | five coarse groups without tier |
| Small sets | Heat shock, Angiogenesis, Stress-activated MAPK cascade, Translation: the primary program is the small set plus a larger set; the small set stays as a secondary program | user, 2026-11-27: small programs defeat the purpose of grouping, but the core sets are kept as checks | small sets only; larger sets only |
| Gene sets | one MSigDB release (2026.2.Hs), symbols remapped to the panel | one version for all sets; renamed genes are not lost | the older panel-restricted GMT of `data/_utils` |
| Stress sources | 26 axes and 10 composites, in separate figures | user | composites only; environmental only |
| Circularity | each source flagged environmental or expression in the figures; shared genes in tables only | user: the flag is sufficient in a figure | marks on single pairs; genes removed per pair; disjoint programs |
| Metric | q with Spearman correlation, no log | user, 2026-11-27, on the evidence of step 1: q and L give the same ranks; q and r differ little (4.2) | L (same ranks); r (kept as check) |
| Program list | frozen: 46 primary, 4 secondary | user, 2026-11-27: every primary program is two-sided in at least 41 % of the cells of every sample (at least 87,000 cells) | enlarging DNA repair, Cholesterol homeostasis, TGF-beta signalling (below 50 % in CC only) |
| Program size | not reduced | user asked whether fewer genes give a more specific score; step 1: smaller programs are noisier and not more specific (4.3) | smaller, more coherent programs |
| Two parts of the score | one cell-wide row; a program-specific part for the programs | user, 2026-11-27: expects correlations for certain program-stress pairs only; the plain ratio of every program is mostly the cell-wide lean (12.2) | the plain ratio q of every program |
| Program-specific part | relative ratio of pooled counts | step 1b: clean on pooled cells (neighbourhoods and tiles); the relative ratio in single cells over-corrects (4.3) | relative ratio d in single cells; difference of fractions |
| Unit of step 2 | the neighbourhood (a cell and its k nearest tumor cells) on the active cells of the program is the main analysis; the tile-based analysis and single cells are secondary checks | user, 2026-11-27, after asking why the active cells are not simply selected: the neighbourhood makes that selection workable (activity and ratio are counting noise in one cell), is at the scale of a hot spot, and its reliability on active cells (0.08 to 0.15 above the null) matches that of 200 um tiles (0.07 to 0.16); a tile mixes active and inactive cells | tiles as the main analysis (agreed earlier the same day, replaced); single cells with the adjusted correlation |
| Neighbourhood size | 20 nearest tumor cells for the main analysis; 10 and 50 as checks | user, 2026-11-27, on the numbers of step 1b (12.3 D), fixed before any stress score is read: 33 / 22 / 26 of the 46 primary programs are 0.10 or more above the null (24 / 14 / 20 with 10 cells), and the radius of 26 to 38 um is still a few cell diameters; 50 cells are more reliable (39 / 34 / 32) but reach the width of a small tumor nest (43 to 65 um) and blur thin structures such as the EMT rim. The user chose on the numbers of a single split (34 / 27 / 25 with 20 cells, 29 / 13 / 22 with 10, 38 / 35 / 31 with 50); the mean of five splits gives the same order | 10 cells; 50 cells |
| Cell universe | by activity, not detection; active cells = top quarter of the neighbourhood activity, 10 % and 50 % as checks | user, 2026-11-27: detection covers 72 to 92 % of the cells and cannot mimic a substate; step 1b: the activity of a single cell is counting noise (reliability 0.12 to 0.19), that of the neighbourhood is reliable (0.43 / 0.52 / 0.63 with 20 cells) and forms hot spots | two-sided or non-empty cells; activity of the single cell |
| Active cells, check with a threshold | neighbourhood activity of at least 2, next to the top quarter | user, 2026-11-27: a fixed quarter gives every program the same number of active cells, also a program without hot spots; with the threshold the share of active cells reflects the program | a correlation weighted by the activity |
| Unit of the correlation | the single cell; NCD and activity from the same 20 neighbours; no tile or group as a unit in the main analysis | user, 2026-11-27 (confirmed) | tiles or neighbourhoods as units |
| Two-sided or one-sided cells | not a criterion any more; cells without a neighbourhood ratio are left out | with 20 cells pooled at least 99.98 % of the cells have a ratio for every primary program | two-sided cells for the headline (first plan) |
| Stress score of a cell | environmental sources: the score of the cell; expression-based sources: mean over the same 20-cell neighbourhood; the single-cell expression score is a check | user, 2026-11-27, on step 1c: an expression score of one cell agrees with its neighbours at only 0.07 to 0.54 and is weakened by counting noise, while the NCD is pooled over 21 cells; the environmental sources are already smooth and are the main interest (free of the cell's expression) | single-cell scores for all sources; a recomputation of the signatures from pooled transcripts |
| Stress definitions | unchanged; no source added | user, 2026-11-27: the environmental sources are sound; the `heat_shock` axis keeps its 3 genes | a heat shock score from the 79-gene program; new expression sources (oxidative stress, ER stress); hypoxia from the neighbouring non-tumor cells |
| Parallel cell universe | all cells, drawn like the main set; the main set is unchanged | user, 2026-11-28, asked for a universe with a more reproducible pattern across the samples and approved this choice: of seven universes all cells agree best between the samples (BC-CC 0.19, OC-CC 0.27 against 0.09 and 0.12), but the gain is modest, BC-OC stays at 0, and the null on all cells agrees about as much (12.5) | top half, inactive half, interior half, deep half, transcript-rich neighbourhoods (all computed, in the check figures) |
| Figures of step 2 | a map of the active cells for every program (active in colour, other tumor cells light grey); one figure per top pair with the NCD map next to the stress map | user, 2026-11-28 | six programs per figure (step 1b); several pairs in one figure |
| Shared-pair rule (step 3) | same sign in the three samples, interval excludes 0 in each, \|rho\| of at least 0.05 in each; 0.10 reported next to it | user, 2026-11-28, on Claude's proposal: the null rows of step 2 reach 0.04 to 0.05 at their 95th percentile, so 0.05 is the level below which a correlation is not distinguishable from what the method gives without a program-specific NCD | sign and interval only; 0.10 as the primary rule |
| Programs in step 2 | all 46 primary and 4 secondary; programs with low program-specific reliability marked in every figure | user, 2026-11-27: nothing is dropped, weak rows are visible as such | only the programs with signal |
| No clustering | correlation per program and stress source | advisor | substates (earlier analyses) |
| Figures | with every step, at least 300 dpi, more than the heat map | user | |
| Way of work | one step at a time, explicit go-ahead of the user after each reviewed step | user | |
| Folders | `code/3_ncd/pathway/`, `output/3_ncd/pathway/` | next to the two other NCD analyses; shared helpers reused unchanged | a new top-level folder in `code/3_ncd/` |

## 11. Open points

All planned steps (0 to 3) are run. No decision is open for them; the user reviews step 3.

Future direction (user, 2026-11-28; not part of steps 0 to 3, nothing is implemented): a weak or absent
correlation in these samples is not a concern at this stage, for three reasons the user gave. The stress
definitions, the environmental ones in particular, and the cell universe are still coarse. An environmental
score describes the surroundings of a tumor cell and does not guarantee a response of the cell. A tumor may be
"cold" to an environmental stress. A later analysis is to look at finer groups of tumor cells and check their
real response, measured by the NCD, to the environmental stress in more detail; it may find a heterogeneous
response that a correlation over all (active) cells does not capture. It needs its own plan and the user's
go-ahead.

Defaults that were set in section 6 and can be revisited:

- The cut of the mark for low reliability (default: less than 0.10 above the null on active cells, per sample).
- The activity cutoff (default 25 %; 10 % and 50 % as checks) and the value of the threshold check (default 2).
- The pooled expression score is the mean of the cached cell scores over the neighbourhood; the signatures are not
  recomputed from pooled transcripts.

Known issue outside this analysis: `stress_utils.block_resample` pools the samples; this analysis does not use
it.

## 12. Results

What is known after steps 0, 1, 1b, 1c, 2 and 3:

- 50 gene programs: 46 primary (35 to 187 panel genes) and 4 secondary, each with a category and a function.
- Grouping works: a median primary program is two-sided in 81 / 92 / 72 % of the cells (BC / OC / CC), against
  about 1 % of the gene-cell pairs.
- q and L are the same score under Spearman; no log is needed.
- The ratio of a program is mostly the cell-wide lean, which follows the geometry of the segmentation.
- The program-specific part is real but small, and concentrated in a few programs (EMT, Translation, TNFA
  signalling via NFKB, mTORC1 signalling, ER stress, Hypoxia, IL2/STAT5 signalling, E2F targets, Estrogen response
  lead).
- Activity marks hot spots only at the level of a neighbourhood, not of a single cell.
- Pooling a cell with its nearest tumor cells gives a clean program-specific ratio at the scale of a hot spot;
  it is the unit of step 2. Tiles of 200 um give the same picture more coarsely and are a secondary check.
- Stress scores (step 1c): the 18 environmental axes are smooth and sound; the 8 expression-based axes are noisy
  in one cell and are pooled over the same neighbourhood in step 2.
- Step 2: the NCD of the programs correlates with stress sources well above the null, for certain programs and
  sources only (14 / 20 / 15 of the 46 primary programs have an environmental pair with |rho| of 0.10 or more).
  The largest values are 0.2 to 0.4. Which programs respond differs between the samples: the pattern is stable
  within a sample (two halves agree at 0.72 to 0.92) and nearly unrelated between samples (-0.03 to 0.27),
  whatever the cell universe.
- Step 3: 15 pairs of a primary program and an environmental source are shared by the three samples in the main
  set (4 programs: Androgen response, EMT, Angiogenesis, IL2/STAT5 signalling; 2 pairs at 0.10), about as many
  as when the programs are shuffled between samples (11.5). On all cells 24 pairs are shared (5 programs),
  more than chance (7.8). Three findings hold in both sets: EMT with core isolation (negative), Angiogenesis with
  stromal contact (positive), IL2/STAT5 signalling with vascular deprivation (positive). The first two are at
  the tumor boundary, where leakage of stromal transcripts is most likely.

### 12.1 Step 0: gene programs (2026-11-27)

What was run: `0_programs.py`, MSigDB 2026.2.Hs, 4972 protein-coding panel genes. Output in
`output/3_ncd/pathway/0_programs/`. Figures: `program_table.png`, `program_sizes.png`,
`program_overlap.png`, `gene_membership.png`.

- 50 programs: 46 primary and 4 secondary. List, categories and sizes in section 3.
- Primary programs: median 94 panel genes, range 35 to 187. Seven have fewer than 50: Cholesterol homeostasis
  35, TGF-beta signalling 36, Protein secretion 37, Androgen response 41, Oxidative phosphorylation 45, DNA
  repair 47, Fatty acid metabolism 47.
- Secondary programs: Heat shock (compact) 3 genes (4 % of its primary), Angiogenesis (compact) 20 (20 %),
  Stress-activated MAPK cascade (compact) 26 (21 %), Translation (compact) 39 (26 %).
- 2251 panel genes (45.3 %) are in at least one primary program; 1136 in exactly one, 1115 in two or more; the
  largest number is 11 (IL6).
- Overlap between primary programs is moderate. Largest Jaccard values: E2F targets / G2M checkpoint 0.29 (51
  genes), MHC class I antigen presentation / Proteasomal degradation 0.21 (43), Hypoxia / Glycolysis 0.19 (27),
  TNFA signalling via NFKB / Inflammatory response 0.18 (39), mRNA catabolism / Translation 0.16 (33). Every
  other pair is at 0.15 or below. Most of the overlap lies inside the categories (`program_overlap.png`).
- Genes shared with the expression-based stress signatures (`shared_with_signatures.csv`): Hypoxia, TNFA
  signalling via NFKB and Stress-granule markers are the gene sets of the `hypoxia`, `tnfa_nfkb` and
  `sg_markers` axes; Interferon response contains all 106 `ifng` genes; Heat shock contains the 3 genes of the
  `heat_shock` axis. Next largest: Glycolysis 27 of 74 genes with `hypoxia`, Inflammatory response 39 of 141
  with `tnfa_nfkb`, IL6/JAK/STAT3 signalling 21 of 69 with `ifng`.
- Symbols: 33 panel genes are matched through a newer symbol. With them the Hallmark sets hold up to 2 panel
  genes more than the sets of `data/_utils` (which missed EPRS, WARS, H2AFX).

Audit: the panel genes of all 50 programs were recomputed from the downloaded files by a separate check (no
difference), as were the 1225 Jaccard values (no difference). Every secondary program is a subset of its
primary. No gene of `HSP11` other than the 3 is on the panel under an older or newer symbol.

### 12.2 Step 1: coverage and metric checks (2026-11-27)

What was run: `1_coverage.py` on all cells (BC 97,480, OC 155,852, CC 212,479), 5 draws of each null, seed 0,
12 min. No stress score is read. Output in `output/3_ncd/pathway/1_coverage/`. C and N are the
pooled cytoplasmic and nuclear counts of a program in a cell, T = C + N. Unless stated, numbers are the median
over the 46 primary programs, in the order BC / OC / CC.

Coverage (`coverage.csv`, `coverage_stacked.png`, `coverage_heatmap.png`):

| | BC | OC | CC |
|---|---|---|---|
| Two-sided cells, median [range] | 0.81 [0.57, 0.98] | 0.92 [0.66, 1.00] | 0.72 [0.41, 0.93] |
| One-sided cells, median [range] | 0.17 [0.02, 0.33] | 0.07 [0.00, 0.29] | 0.24 [0.07, 0.41] |
| Empty cells, median [range] | 0.02 [0.00, 0.10] | 0.00 [0.00, 0.05] | 0.04 [0.00, 0.20] |
| Mean transcripts of the program per cell | 9.4 | 12.4 | 6.4 |
| Two-sided share for single genes of the programs (all pairs) | 0.008 | 0.013 | 0.004 |
| Two-sided of the non-empty: programs / single genes | 0.83 / 0.10 | 0.93 / 0.12 | 0.75 / 0.09 |
| Programs with more than 20 % one-sided cells | 20 | 3 | 28 |

- Grouping does what it was meant to do: a real ratio exists for 72 to 92 % of the cells, against about 1 % of
  the gene-cell pairs.
- Primary programs below 0.5 two-sided in a sample: DNA repair (0.58 / 0.88 / 0.41), Cholesterol homeostasis
  (0.61 / 0.75 / 0.42), TGF-beta signalling (0.69 / 0.81 / 0.47); all three only in CC. No program is below 0.25.
  The two-sided share follows the mean number of transcripts closely (`transcripts_per_cell.png`).
- Secondary programs: Translation (compact) 0.82 / 0.99 / 0.72, as good as a primary program. The other three are
  sparse as intended: Angiogenesis (compact) 0.25 / 0.61 / 0.17, Stress-activated MAPK cascade (compact) 0.26 /
  0.34 / 0.14, Heat shock (compact) 0.17 / 0.51 / 0.07.
- Selection by depth (`depth_selection.png`): in the lowest depth decile 33 % (BC), 67 % (OC) and 28 % (CC) of
  the cells are two-sided, in the highest 98 % and more (medians of the primary programs). The two-sided cells have 1.16 / 1.04 / 1.17 times the
  median depth of all cells.

Metrics (`metric_*.csv`, `score_distributions.png`, `metric_leak.png`, `metric_reliability.png`): table in 4.2.
In addition: 0.3 to 0.5 % of the two-sided cells have a ratio above the cap 10, and 0.1 to 0.5 % below 1/10.

The cell-wide lean (`metric_reliability.csv`, `covariates.csv`, `<sample>/program_correlation.png`):

| | BC | OC | CC |
|---|---|---|---|
| Reliability of q, two-sided cells: data / null with the cell-wide lean only | 0.28 / 0.27 | 0.24 / 0.24 | 0.21 / 0.20 |
| The same, non-empty cells | 0.32 / 0.30 | 0.25 / 0.25 | 0.22 / 0.19 |
| Reliability of q given the cell-wide lean, two-sided: data [range] / null | 0.093 [0.063, 0.168] / 0.028 | 0.066 [0.044, 0.169] / 0.027 | 0.083 [0.051, 0.124] / 0.027 |
| Spearman of q with the cytoplasmic share of the rest of the cell | +0.59 | +0.57 | +0.46 |
| Spearman of q with the nucleus share of the cell area | -0.50 | -0.46 | -0.42 |
| Spearman of q with log depth | -0.04 | +0.07 | +0.06 |
| Spearman of q between two programs: data / null | 0.39 / 0.42 | 0.36 / 0.37 | 0.27 / 0.29 |

- The null with the cell-wide lean redraws C of every program from the cell's cytoplasmic share over all genes.
  It reproduces nearly all of the reliability of q and all of the correlation between programs. The ratio of a
  program is therefore mostly the ratio of the cell, and that follows the geometry of the segmentation
  (nucleus share of the cell area).
- A part specific to the program exists: given the cell-wide lean the two halves still agree (0.07 to 0.09,
  null 0.03). It is largest for Translation (0.13), E2F targets (0.13), MYC targets (0.12), G2M checkpoint
  (0.12), mTORC1 signalling (0.11), ER stress (0.11), EMT (0.11) and Estrogen response (0.11; 0.17 in BC).
- Pairs of programs that correlate more than the null are the pairs that share genes (E2F targets / G2M
  checkpoint, MHC class I antigen presentation / Proteasomal degradation, Oxidative phosphorylation / Fatty
  acid metabolism: +0.13 to +0.32) and the immune programs among each other.

Answer to the questions of the step:

- Do the programs leave few rule values? Yes for empty cells (0 to 4 %). One-sided cells remain: 7 to 24 %.
- Which metric? q and L are the same under a rank statistic; q and r differ little. q is kept (4.2).
- New: the unadjusted correlation with stress will mostly measure how the cell-wide lean follows stress, the
  same for every program. Program-specific statements need a program-specific part of the score (4.3; tested in step 1b, 12.3).

Audit: C, N and the four shares of four programs in CC were recomputed from the stored matrices by a separate
check (identical); the shares sum to 1; the Spearman values of q and L with T were recomputed with scipy
(identical to the table). Under the null with one ratio the reliability of every metric is 0.00, as it must be.

Limits: the split into halves and the nulls are random (seed 0; the nulls are means of 5 draws). The tissue maps show four programs only.

### 12.3 Step 1b: relative ratio, active cells, neighbourhoods, tiles (2026-11-27)

What was run: `1b_relative.py` on the pooled counts of step 1 (all cells), 3 draws of the null, 20 random splits
for the tiles, 5 random splits for the neighbourhoods, neighbourhoods of 10, 20 and 50 cells (20 where one size is
shown), one random stream per sample and purpose, 29 min. No stress score is read. Output in
`output/3_ncd/pathway/1b_relative/`. Null of this step: C of a program is redrawn with the
cytoplasmic share of the rest of its cell, so the program has exactly the ratio of the rest. Numbers are medians
over the 46 primary programs in the order BC / OC / CC unless stated.

A. Relative ratio d in single cells (`lean.csv`, `reliability_cells.csv`, `lean_removed.png`):

| Two-sided cells | BC | OC | CC |
|---|---|---|---|
| Spearman with the cytoplasmic share of the rest: q, data | +0.59 | +0.57 | +0.46 |
| The same: d, data / null | -0.19 / -0.13 | -0.10 / -0.05 | -0.21 / -0.16 |
| Spearman with the nucleus share of the cell area: q / d | -0.50 / +0.13 | -0.46 / +0.06 | -0.42 / +0.14 |
| Split-half reliability of d, data / null | 0.125 / 0.047 | 0.069 / 0.017 | 0.119 / 0.044 |
| Spearman of d between two programs, data / null | +0.035 / +0.022 | +0.011 / +0.008 | +0.036 / +0.027 |

- d removes the correlation between programs (0.39 / 0.36 / 0.27 for q) and most of the lean, but it
  over-corrects: it falls with the ratio of the rest of the cell, in the null as well. A stress source that
  follows the cell-wide lean would give d a spurious correlation of the opposite sign.
- What is specific to the program: 0.078 / 0.050 / 0.077 above the null (median). The same size as the adjusted
  reliability of step 1 (12.2). Largest, mean of the samples: Translation 0.12, mTORC1 signalling 0.11, E2F
  targets 0.11, EMT 0.11, MYC targets 0.10, ER stress 0.10, Estrogen response 0.10.
- Programs that still correlate are those that share genes or function (E2F targets / G2M checkpoint +0.36 to
  +0.46 above the null, MHC class I antigen presentation / Proteasomal degradation +0.35 to +0.38, Oxidative
  phosphorylation / Fatty acid metabolism, the inflammatory programs).
- The difference of fractions behaves like d (slightly worse) and is not used.

B. Active cells (`activity.csv`, `active_cutoffs.csv`, `active_maps*.png`, `hotspot_enrichment.png`):

| Top quarter of the activity | cell: share | cell: excess | neighbourhood: excess |
|---|---|---|---|
| Reliability of the activity (two halves of the transcripts) | 0.14 / 0.12 / 0.19 | 0.14 / 0.13 / 0.19 | 0.43 / 0.52 / 0.63 |
| Depth of the active cells / all cells | 0.85 / 0.92 / 0.90 | 1.00 / 1.01 / 1.01 | 1.01 / 1.03 / 0.98 |
| Active cells that are two-sided | 0.90 / 0.98 / 0.90 | 0.93 / 0.98 / 0.92 | 0.84 / 0.95 / 0.81 |
| Active cells among the 20 nearest tumor cells / chance | 1.07 / 1.18 / 1.20 | 1.06 / 1.18 / 1.21 | (2.7 to 3.0, by construction) |

The neighbourhood is the cell and its 20 nearest tumor cells.

- The activity of a program in a single cell is mostly counting noise: two halves of the transcripts agree at
  0.12 to 0.19. The active sets of two programs overlap as independent sets would (median Jaccard 0.145 /
  0.148 / 0.142; independent 0.143). The share favours shallow cells; the excess does not.
- The activity of a neighbourhood (the cell and its 20 nearest tumor cells pooled) is reliable. Largest, mean of
  the samples: E2F targets 0.85, TNFA signalling via NFKB 0.83, G2M checkpoint 0.83, Hypoxia 0.79, EMT 0.77,
  Interferon response 0.76, mTORC1 signalling 0.75, MYC targets 0.72. Smallest: Macroautophagy 0.25, MHC class I
  antigen presentation 0.28, Stress-activated MAPK cascade 0.28, Adipogenesis 0.28. 38 programs are above 0.4, 23
  above 0.5.
  On the tissue these are hot spots: EMT at the edge of the tumor nests, Hypoxia in their cores, Interferon
  response in patches (`active_maps_neighbourhood.png`).
- Cell-level hot spots exist for the same programs (Hypoxia 1.74 times chance, TNFA signalling via NFKB 1.50,
  Interferon response 1.49, EMT 1.45).
- Restricting to active cells does not raise the reliability of d (0.13 / 0.07 / 0.11 with the cell activity,
  0.13 / 0.07 / 0.12 with the neighbourhood activity), with any cutoff (10, 25, 50 %); it lowers the null
  (0.02 / 0.00 / 0.01).

C. Tiles of 200 um (`tiles.csv`, `tile_maps.png`): 1011 / 702 / 1186 tiles with at least 20 tumor cells, holding
95.1 / 99.6 / 99.1 % of the cells (median 82 / 227 / 157 cells per tile).

| Reliability between two halves of the cells of a tile (mean of 20 splits) | BC | OC | CC |
|---|---|---|---|
| Relative ratio D, all cells: data / null | 0.094 / 0.007 | 0.154 / 0.005 | 0.094 / 0.021 |
| Range over the programs | 0.00 to 0.34 | -0.03 to 0.59 | -0.01 to 0.27 |
| D above the null, median of the programs | 0.08 | 0.16 | 0.07 |
| Programs less than 0.10 above the null | 28 | 11 | 28 |
| Relative ratio D, active cells only: data / null | 0.045 / 0.008 | 0.080 / -0.003 | 0.044 / 0.008 |
| Plain ratio Q: data / null | 0.41 / 0.41 | 0.46 / 0.44 | 0.61 / 0.62 |

- With pooled cells the relative ratio is clean (null near 0) and the plain ratio is the lean alone (data equal
  to the null).
- The program-specific part is larger than in single cells for the leading programs. Above the null, mean of
  the samples: RNA splicing 0.28, Translation 0.28, EMT 0.23, ER stress 0.23, TNFA signalling via NFKB 0.22,
  mTORC1 signalling 0.22, Hypoxia 0.21, E2F targets 0.20, IL2/STAT5 signalling 0.19, Estrogen response 0.18.
  Near 0: MHC class I antigen presentation 0.01, TGF-beta signalling 0.04, Cholesterol homeostasis, Protein
  secretion and DNA repair 0.05. 13 programs are 0.15 or more above the null (mean of the samples), 19 below 0.10.
- The samples differ: Translation 0.13 / 0.59 / 0.21, Estrogen response 0.33 / 0.13 / 0.15, G2M checkpoint
  0.07 / 0.51 / 0.06.
- The ranking of the programs in tiles agrees with the ranking in single cells (Spearman 0.73).
- Pooling only the active cells halves the reliability (fewer cells per tile).

D. Neighbourhoods (`neighbourhood.csv`, `neighbourhood_lean.csv`, `neighbourhood_sizes.csv`,
`neighbourhood_size.png`, `neighbourhood_maps_k<k>.png`). A neighbourhood is a cell and its k nearest tumor cells
of the analysis; Dn is the relative ratio of the counts pooled over it. Active cells are the top quarter of the
neighbourhood activity of the same size. Reliabilities are the mean of five random splits of the transcripts.
Each cell of the table is BC / OC / CC.

| | 10 cells | 20 cells | 50 cells |
|---|---|---|---|
| Radius (distance to the k-th neighbour, median), um | 26 / 19 / 18 | 38 / 27 / 26 | 65 / 44 / 43 |
| Transcripts of a program per neighbourhood | 103 / 130 / 63 | 202 / 251 / 122 | 499 / 624 / 300 |
| Reliability of the neighbourhood activity | 0.34 / 0.40 / 0.52 | 0.43 / 0.52 / 0.63 | 0.58 / 0.67 / 0.77 |
| Reliability of Dn, all cells | 0.097 / 0.064 / 0.076 | 0.116 / 0.080 / 0.091 | 0.150 / 0.113 / 0.115 |
| Reliability of Dn, active cells | 0.118 / 0.084 / 0.095 | 0.130 / 0.107 / 0.106 | 0.160 / 0.140 / 0.138 |
| The same in the null | 0.006 / -0.001 / 0.000 | 0.013 / 0.000 / 0.004 | 0.011 / 0.003 / 0.013 |
| Active cells, above the null, median of the programs | 0.102 / 0.081 / 0.096 | 0.115 / 0.099 / 0.103 | 0.153 / 0.139 / 0.127 |
| Largest program, active cells | 0.29 / 0.30 / 0.21 | 0.33 / 0.37 / 0.26 | 0.48 / 0.51 / 0.37 |
| Primary programs 0.10 or more above the null | 24 / 14 / 20 | 33 / 22 / 26 | 39 / 34 / 32 |
| Active cells by threshold (activity of at least 2): share of the cells, median [range over the programs and samples] | 9 / 11 / 13 % [5, 33] | 11 / 14 / 17 % [6, 38] | 16 / 19 / 23 % [7, 42] |
| The same: reliability of Dn, data / null | 0.131 / 0.088 / 0.112, null 0.00 to 0.01 | 0.138 / 0.112 / 0.117, null 0.00 to 0.02 | 0.162 / 0.144 / 0.141, null 0.01 to 0.02 |
| Spearman of Dn with the lean of the rest | -0.04 / -0.04 / -0.01 | -0.04 / -0.04 / 0.00 | -0.05 / -0.04 / 0.00 |

- Dn is clean at every size: it does not follow the lean of the rest, its reliability in the null is 0.00 to
  0.01, and two programs do not correlate (median 0.01 with 20 cells). Almost every neighbourhood has a ratio: with
  20 cells at least 99.98 % of the cells for every primary program (secondary programs: 93.2 % for Heat shock
  (compact), 99.5 % and more for the others).
- The plain ratio pooled over the neighbourhood is the lean alone (reliability 0.45 to 0.68, the null 0.44 to
  0.66).
- Selecting the active cells helps here, unlike in single cells: with 20 cells the reliability is 0.116 / 0.080 /
  0.091 on all cells, 0.123 / 0.089 / 0.093 on the top half, 0.130 / 0.107 / 0.106 on the top quarter and 0.140 /
  0.113 / 0.120 on the top tenth.
- The threshold check gives sets of 6 to 38 % of the cells with 20 cells (median 11 / 14 / 17 %), smaller than a
  quarter for most programs, and a reliability a little above that of the top quarter (0.138 / 0.112 / 0.117).
  The two definitions do not differ in what they show; the threshold lets the size of the set follow the program.
- Reliability rises with the size without a plateau; the radius rises from about one to about three or four
  cell diameters.
- The same programs lead at every size (Spearman of the programs against 20 cells: 0.97 for 10 cells, 0.93 for
  50 cells). With 20 cells, above the null, mean of the samples: Translation 0.23, EMT 0.22, TNFA signalling via
  NFKB 0.21, mTORC1 signalling 0.20, ER stress 0.19, Hypoxia 0.18, IL2/STAT5 signalling 0.18, Estrogen response
  0.17, Interferon response 0.16, MYC targets 0.15. Smallest: MHC class I antigen presentation 0.05, mRNA
  catabolism 0.06, TGF-beta signalling 0.07.
- Programs below 0.10 above the null (the mark of step 2): 22 / 32 / 26 with 10 cells, 13 / 24 / 20 with 20 cells,
  7 / 12 / 14 with 50 cells; in all three samples 16, 8 and 2 programs; in none 9, 15 and 25. Marked in all three
  samples with 20 cells: DNA repair, Stress-activated MAPK cascade, MHC class I antigen presentation, Cholesterol
  homeostasis, Xenobiotic metabolism, mRNA catabolism, RNA localisation, Proteasomal degradation.
- These counts depend on the random split: a single split moved the reliability of one program by up to 0.06 and
  the number of marked programs by up to 7 (found in the audit), which is why five splits are averaged.
- Against tiles: the neighbourhood reaches the reliability of the 200 um tiles (0.08 / 0.16 / 0.07 above the
  null) at a fraction of their width, and it can be combined with the active cells.

Answer to the questions of the step:

- Can the lean be removed? Yes: with the relative ratio on pooled cells (neighbourhoods or tiles), or with the
  adjusted correlation in single cells. The division in single cells (d) over-corrects.
- Can activity define the cell universe? Not from a single cell. From the neighbourhood, yes, and the
  neighbourhood ratio is more reliable on the active cells.
- Is there program-specific NCD to correlate with stress? Yes, but it is small and concentrated in about ten
  programs; for 11 (OC) to 28 (BC, CC) programs it is less than 0.10 above the null in tiles.

Audit: by separate checks in the three samples, for part D with an own neighbour search at 10, 20 and 50 cells
(radius, numbers of cells with a ratio and of active cells, transcripts per neighbourhood: identical; Spearman
of Dn with the lean: equal within 0.00001); the Spearman of d with the share of the rest (four programs;
equal within 0.000003), the active sets of the cell activity and of the neighbourhood activity with an own
neighbour search (identical numbers of cells), the neighbour enrichment, and the number of tiles (identical).

Limits: reliability in cells splits the transcripts, reliability in tiles splits the cells; the two are not
on one scale. A single split of the tiles moves the reliability of one program by up to 0.1, which is why 20
splits are averaged. The neighbour enrichment of the neighbourhood activity is high by construction and is not
evidence. EMT at the edge of the nests may contain transcripts of neighbouring stromal cells. One tile size was
tried. The mark for low reliability is a cut at 0.10 on a noisy number; a program near the cut may change sides. The reliability of a neighbourhood splits the transcripts, so it measures counting noise, not whether
neighbouring cells are independent.

### 12.4 Step 1c: check of the stress scores (2026-11-27)

What was run: `1c_stress_check.py` on the cached stress table and the pooled counts of step 1 (all cells), 33 s.
The 26 single axes are looked at on their own; no NCD score is correlated with a stress score, and the cached
table is not changed. Output in `output/3_ncd/pathway/1c_stress/`. Neighbourhood: the cell and its 20
nearest tumor cells (radius 38 / 27 / 26 um). Values in the order BC / OC / CC.

A. Every axis (`axes.csv`, `stress_axes.png`). Agreement = Spearman of the score of a cell with the mean score of
its 20 nearest tumor cells.

| Axes | Agreement with the neighbours | Zeros |
|---|---|---|
| Environmental, 18: median [range] | 0.91 [0.69, 0.98] / 0.96 [0.76, 1.00] / 0.96 [0.82, 0.99] | tcell_gzm_kernel 59 / 83 / 77 %, tcell_n50 40 / 86 / 72 %, myeloid_n50 20 / 58 / 59 %, immune_n50 11 / 54 / 49 %, fibroblast_n50 38 / 36 / 48 %, vascular_n100 15 / 39 / 38 %; the four marker kernels 4 to 40 %; the others none |
| `hypoxia` | 0.18 / 0.49 / 0.55 | none |
| `tnfa_nfkb` | 0.32 / 0.44 / 0.49 | none |
| `ifng` | 0.31 / 0.27 / 0.39 | none |
| `sg_markers` | 0.19 / 0.15 / 0.20 | none |
| `heat_shock` | 0.08 / 0.19 / 0.10 | none |
| `hypoxia_tf` | 0.13 / 0.09 / 0.15 | 86 / 79 / 81 % |
| `granule_count`, `granule_sg_transcripts` | 0.28 / 0.19 / 0.21, 0.24 / 0.15 / 0.20 | 31 / 48 / 47 %, 43 / 55 / 56 % |

- The environmental axes are counts, distances and kernels over the surroundings, so they are smooth by
  construction; the least smooth is `crowding` (0.69 / 0.76 / 0.87). Their zeros are real (no such cell within the
  radius); Spearman handles the ties, and the check on non-zero cells and the distance versions of the same
  sources cover them. `tumor_frac` takes one value (1) in 4 / 17 / 34 % of the cells.
- 21 cells (7 / 2 / 12) have no `tumor_frac`; no other value is missing.

B. Expression-based axes in one cell and pooled (`expression_pooling.csv`, `expression_pooling.png`,
`expression_maps.png`). The reliability of a cached score cannot be split into halves, so a proxy is used: the
expression of the gene program with the same genes (its share of the transcripts of the cell), split into two
halves of the transcripts.

| Axis (program, panel genes) | Spearman of the axis with the program | Reliability in one cell -> pooled over 21 cells | Spearman of the single-cell score with the pooled score |
|---|---|---|---|
| `hypoxia` (Hypoxia, 96) | 0.75 / 0.88 / 0.81 | 0.18 -> 0.59 / 0.37 -> 0.84 / 0.48 -> 0.94 | 0.31 / 0.56 / 0.60 |
| `tnfa_nfkb` (TNFA signalling via NFKB, 110) | 0.84 / 0.86 / 0.86 | 0.25 -> 0.74 / 0.27 -> 0.82 / 0.40 -> 0.90 | 0.41 / 0.51 / 0.55 |
| `ifng` (Interferon response, 120) | 0.82 / 0.60 / 0.81 | 0.26 -> 0.74 / 0.24 -> 0.73 / 0.31 -> 0.81 | 0.41 / 0.38 / 0.48 |
| `sg_markers` (Stress-granule markers, 129) | 0.75 / 0.80 / 0.80 | 0.14 -> 0.36 / 0.11 -> 0.37 / 0.15 -> 0.48 | 0.32 / 0.30 / 0.33 |
| `heat_shock` (Heat shock (compact), 3) | 0.88 / 0.84 / 0.80 | 0.17 -> 0.34 / 0.17 -> 0.57 / 0.16 -> 0.37 | 0.25 / 0.33 / 0.24 |

- In one cell an expression signature is mostly counting noise; pooled over the neighbourhood it is two to three
  times as reliable. `sg_markers` and `heat_shock` stay the weakest also when pooled.
- Pooling removes most zeros: `hypoxia_tf` is 0 in 14 / 3 / 5 % of the cells when pooled, the granule axes in
  none.
- The pooled score is a different variable from the single-cell score (Spearman 0.24 to 0.60), so the
  single-cell version is kept as a check in step 2.

C. Redundant axes (`redundant_pairs.csv`, `<sample>/axis_correlation.png`; axes in the form of step 2). Pairs
with an absolute Spearman of 0.8 or more: 4 / 9 / 15.

- In all three samples: fibroblast_n50 / fibroblast_dist (-0.87 / -0.90 / -0.90), immune_n50 / myeloid_n50
  (+0.85 / +0.93 / +0.87), granule_count / granule_sg_transcripts (+0.93 / +0.91 / +0.91).
- In OC and CC: tumor_frac with fibroblast_n50 (-0.88 / -0.91) and fibroblast_dist (+0.82 / +0.86), myeloid_n50 /
  myeloid_dist (-0.85), vascular_n100 with vascular_dist (-0.85 / -0.86) and k_vascular (+0.83 / +0.86).
- Only in CC seven more (among them crowding / n_cells_30um, tumor_frac / nontumor_dist, k_vascular /
  k_stromal); only in BC tcell_n50 / tcell_dist (-0.86); only in OC immune_n50 / myeloid_dist (-0.81).
- Most pairs are members of one composite. Across composites: tumor boundary and fibroblasts are the same axis in
  OC and CC, and immune and myeloid counts go together in all samples.

D. Does the selection of active cells truncate a stress source (`active_spread.csv`, `active_spread.png`)? Spread
of the stress score among the active cells of a program (top quarter, 20 cells) against all cells, as the ratio
of the SD of the ranks; 46 primary programs.

- Environmental axes: median 0.99 / 0.99 / 0.96, range 0.86 to 1.08 in BC, 0.61 to 1.14 in OC, 0.58 to 1.20 in
  CC. Below 0.8 are 0 / 24 / 60 of the 828 pairs per sample, mostly T-cell counts in the active cells of
  Androgen response, Glycolysis, Hypoxia and mTORC1 signalling (hot spots without T cells) and the boundary axes
  in the active cells of EMT (CC).
- Expression-based axes (pooled): median 0.98 / 0.99 / 0.95, but the active cells of the matching program cover
  only a part of the range: Hypoxia x `hypoxia` 0.29 (OC) and 0.42 (CC), TNFA signalling via NFKB x `tnfa_nfkb`
  0.33 to 0.36, Interferon response x `ifng` 0.33 (BC) and 0.41 (CC). There the activity that selects the cells
  and the stress score are the same quantity.

Answer to the question of the step: the environmental scores need no change. The expression-based scores are
too noisy in one cell for an NCD that is pooled over 21 cells, and are pooled over the same neighbourhood in step
2 (decision of the user, section 10). No definition is changed.

Audit: for four axes in the three samples the share of zeros, the agreement with the neighbours, the pooled score
and its zeros were recomputed by a separate check with an own reading of the stress table and an own neighbour
search (equal within 0.0000001); the number of cells without `tumor_frac` is identical.

Limits: the reliability in part B is a proxy from the matching gene program, not the reliability of the cached
score itself; `hypoxia_tf` and the granule axes have no matching program. The pooled scores of neighbouring cells
share most of their cells, so their smoothness is by construction and is not reported.

### 12.5 Step 2: correlation of the NCD with the stress sources (2026-11-27, revised 2026-11-28)

What was run: `2_correlation.py` on all cells, 18 min; 500 resamples of the 200 um blocks for the intervals of
the main set and of the all-cells set; one draw of the null. Output in
`output/3_ncd/pathway/2_correlation/`. Every number is in `rho.csv` (17 sets per sample, 51 rows x 36
sources; fewer rows for `nonzero` and the nulls; 88,983 rows). Values in the order BC / OC / CC.

Sets (definitions in section 6): main; the parallel set all cells; checks top 10 %, top 50 %, activity threshold,
10 and 50 neighbours, other stress form, non-zero stress, single cell, tiles; the universes `inactive50`,
`interior50`, `deep50`, `rich100`; the nulls `null_main` and `null_all_cells`. Active cells per program in the
main set: 24,370 / 38,963 / 53,120.

Size of the correlations, program rows of the main set (|rho| over the 46 primary programs x 36 sources):

| | BC | OC | CC |
|---|---|---|---|
| Data: median / 95th percentile / largest | 0.035 / 0.126 / 0.220 | 0.046 / 0.184 / 0.391 | 0.032 / 0.148 / 0.231 |
| Null: median / 95th percentile / largest | 0.016 / 0.048 / 0.077 | 0.015 / 0.047 / 0.107 | 0.013 / 0.039 / 0.067 |
| Environmental pairs (1104): interval excludes 0 | 474 | 639 | 544 |
| The same with \|rho\| of 0.05 / 0.10 / 0.15 or more | 354 / 115 / 14 | 495 / 189 / 83 | 336 / 134 / 46 |
| Expression-based pairs (552): interval excludes 0, and \|rho\| of 0.10 or more | 76 | 111 | 84 |
| Primary programs with an environmental pair of 0.10 or more | 14 | 20 | 15 |
| Median width of the interval | 0.07 (all samples) | | |

- Most cells of the heat maps are near 0 and a limited set of programs carries the pairs: the pattern the user
  expected (certain program-stress pairs only).
- The null is not exactly 0. Its rows correlate with those of the data at 0.33 / 0.41 / 0.40 (on all cells 0.43
  / 0.51 / 0.55), so a small part of the pattern (up to about 0.05, at most 0.11) arises without any program-specific NCD, from how cells of unequal
  lean are pooled. A pair below 0.05 is not evidence; the intervals alone are too generous, because 43 to 58 % of
  all pairs exclude 0.
- Largest environmental pairs (interval excludes 0; none of these programs carries the mark):
  - BC: mTORC1 signalling x n_cells_30um -0.22 and x Crowding -0.21; ER stress x n_cells_30um -0.19; EMT x
    Stromal contact +0.18 and x fibroblast_n50 +0.18; Estrogen response x k_vascular -0.17; RNA splicing x
    Myeloid contact +0.16.
  - OC: EMT x fibroblast_n50 +0.34, x Stromal contact +0.34, x tumor_frac -0.32; WNT / Notch / Hedgehog x
    tumor_frac -0.30, x k_vascular +0.29, x Vascular deprivation -0.28; Angiogenesis x tumor_frac -0.26.
  - CC: Interferon response x n_cells_30um -0.22 and x Crowding -0.21; TNFA signalling via NFKB x fibroblast_n50
    -0.21; KRAS signalling up x fibroblast_n50 -0.21 and x tumor_frac +0.19; PI3K/AKT/mTOR signalling x
    n_cells_30um -0.19.
- Programs with the most environmental pairs of 0.10 or more: BC Macroautophagy 14, TNFA signalling via NFKB 12,
  Androgen response 11, RNA splicing 11, ER stress 10; OC Angiogenesis 24, WNT / Notch / Hedgehog 24, EMT 22, UV
  response down 14, ER stress 14; CC KRAS signalling up 20, TNFA signalling via NFKB 17, ER stress 16, Ribosome
  biogenesis 14. ER stress is in the list of every sample.
- Expression-based sources give values of the same size (largest: OC WNT / Notch / Hedgehog x hypoxia -0.39,
  Fatty acid metabolism x hypoxia +0.31; CC PI3K/AKT/mTOR signalling x hypoxia -0.23; BC RNA splicing x
  heat_shock +0.18). The largest ones are not the pairs of a program with its own signature. They stay flagged.
- Secondary programs: in OC Angiogenesis (compact) reaches 0.50 and the block has a median of 0.10; in BC and CC
  they behave like the primary programs.

The cell-wide ratio (reference row, all cells) against the composites:

| | Vascular deprivation | Crowding | Core isolation | Immune attack | Myeloid contact | Stromal contact |
|---|---|---|---|---|---|---|
| BC | +0.10 | -0.11 | +0.04 | -0.04 | -0.04 | -0.21 |
| OC | +0.01 | -0.11 | -0.01 | -0.05 | -0.06 | +0.06 |
| CC | +0.22 | -0.54 | +0.13 | -0.25 | -0.14 | -0.19 |

- The cell-wide lean follows crowding in every sample (strongly in CC: -0.54), which is what the geometry of the
  segmentation predicts (crowded cells have a smaller cytoplasm in the section). It is larger than any program
  row in CC. This is why the program rows use the relative ratio.

Checks against the main set (`set_agreement.csv`, `checks/*.png`; Spearman of rho over the 1800 program rows x
sources, and the share of pairs with the same sign):

| Check | Spearman with the main set | Same sign | Reading |
|---|---|---|---|
| 10 neighbours / 50 neighbours | 0.97 / 0.99 / 0.98 and 0.96 / 0.98 / 0.97 | 0.90 to 0.96 | the size does not change the picture; rho grows with the size (median 0.027 / 0.035 / 0.046 at 10, 20, 50 cells in BC) |
| Top 10 % / top 50 % / threshold | 0.93 to 0.97 | 0.87 to 0.93 | the definition of the active cells does not change the picture |
| All cells | 0.85 / 0.84 / 0.74 | 0.76 to 0.84 | similar but weaker; the selection matters most in CC |
| Other stress form | 0.95 / 0.97 / 0.96 (environmental columns 0.99 / 1.00 / 0.99) | 0.95 to 0.98 | environmental columns are the same with the score of the cell or its neighbourhood mean; expression columns are smaller with the single-cell score (median 0.026 / 0.036 / 0.023 over all columns) |
| Tiles | 0.79 / 0.75 / 0.73 | 0.77 to 0.79 | a different unit gives the same picture with larger values (median 0.06 / 0.11 / 0.07) and far fewer data points |
| Single cell, adjusted | 0.83 / 0.92 / 0.63 | 0.68 to 0.87 | same direction, values near 0.01: in one cell the program-specific part is mostly noise |
| Non-zero stress (7 axes) | 0.72 / 0.43 / 0.48 | 0.66 to 0.81 | the zero-heavy axes depend on their zeros in OC and CC; read them with the distance versions |
| Inactive half | 0.66 / 0.60 / 0.49 | 0.65 to 0.74 | the cells outside the hot spots carry a related but different pattern |
| Interior half / deep half / at least 100 transcripts | 0.80 / 0.79 / 0.70, 0.78 / 0.77 / 0.63 and 0.79 / 0.82 / 0.73 | 0.72 to 0.83 | close to the all-cells set, of which they are large parts |

Answer to the question of the step: within a sample the nucleocytoplasmic balance of certain gene programs
follows certain stress sources, above the null, with environmental sources as well as expression-based ones.
The values are small to moderate (0.1 to 0.4).

Cell universes and the agreement between the samples (`sample_agreement.csv`, `sample_agreement.png`). The user
asked (2026-11-28) whether another cell universe gives a pattern that is more alike between the samples.
Spearman of rho over the 46 primary programs x 24 environmental sources:

| Universe | BC-OC | BC-CC | OC-CC | Two halves of one sample (BC / OC / CC) |
|---|---|---|---|---|
| Main: top quarter of the activity | -0.03 | 0.09 | 0.12 | 0.72 / 0.84 / 0.79 |
| Top half | -0.01 | 0.17 | 0.15 | 0.78 / 0.90 / 0.84 |
| All cells | 0.00 | 0.19 | 0.27 | 0.82 / 0.92 / 0.92 |
| Inactive half | -0.06 | 0.07 | 0.29 | 0.72 / 0.77 / 0.88 |
| Interior half | 0.03 | 0.11 | 0.32 | 0.75 / 0.89 / 0.89 |
| Deep half | 0.01 | 0.16 | 0.28 | 0.84 / 0.82 / 0.87 |
| At least 100 transcripts | -0.03 | 0.22 | 0.24 | 0.85 / 0.91 / 0.84 |
| Null of the main set | 0.01 | 0.05 | 0.09 | 0.20 / 0.24 / 0.34 |
| Null on all cells | 0.08 | 0.16 | 0.14 | 0.31 / 0.32 / 0.47 |

- Within a sample the pattern is stable: two random halves of the blocks agree at 0.72 to 0.92. The difference
  between the samples is not noise.
- No universe makes the samples agree. BC and OC stay at 0 (at most 0.03); BC-CC reaches 0.22 and OC-CC 0.32.
- All cells is the best universe overall, but the gain is modest and partly the method: the null on all cells
  agrees between samples at 0.08 to 0.16 (0.16 to 0.23 in a second draw), close to the data for BC-CC.
- Without the marked programs (18 / 22 / 18 programs common to a pair): main 0.09 / 0.02 / 0.21, all cells 0.12 /
  0.18 / 0.33. With the expression-based sources: main 0.00 / 0.17 / 0.23, all cells 0.03 / 0.21 / 0.37.
- Reading: the cell universe is not what limits the agreement. The samples have different patterns, from
  different biology or from sample-specific artefacts (leakage, tissue composition); this design cannot separate
  the two. Shared pairs, if any, will be few (step 3).

The parallel set on all cells (`heatmaps/all_cells_*.png`):

| | BC | OC | CC |
|---|---|---|---|
| Data, primary programs: median / 95th percentile / largest \|rho\| | 0.031 / 0.124 / 0.198 | 0.037 / 0.139 / 0.376 | 0.034 / 0.128 / 0.262 |
| Null on all cells: the same | 0.011 / 0.034 / 0.070 | 0.009 / 0.028 / 0.057 | 0.009 / 0.028 / 0.044 |
| Environmental pairs (1104): interval excludes 0 and \|rho\| of 0.10 or more | 96 | 85 | 118 |
| Primary programs with such a pair | 12 | 12 | 12 |

- Its rho follows that of the main set at 0.85 / 0.84 / 0.74. The values are a little smaller, the intervals
  narrower (median width 0.05 / 0.04 / 0.04), and the floor of the null is lower (about 0.03).
- Largest environmental pairs: BC mTORC1 signalling x k_myeloid -0.20 and x n_cells_30um -0.19, Estrogen response
  x k_vascular -0.18; OC EMT x Stromal contact +0.23 and x fibroblast_dist -0.23; CC Ribosome biogenesis x
  Stromal contact +0.26 and x Vascular deprivation -0.24.
- The mark for low reliability was derived on the active cells (step 1b); on these heat maps it is the same
  mark, not one recomputed for all cells.

Audit (2026-11-28): the sets that existed before the revision are unchanged (rho, numbers of cells and intervals
identical in all 61,551 rows; `top_pairs.csv` identical). By a separate check with an own neighbour search and
scipy, rho of 4 programs x 8 sets (main, all cells, top 10 %, threshold and the four universes) x 6 sources in
the three samples was recomputed (equal within 0.00000002, numbers of cells identical). The intervals use ranks
taken once; a full bootstrap with new ranks in every resample gave the same intervals for three pairs (limits
within 0.01; checked on 2026-11-27). All 196 figures are at 300 dpi. One defect was found and fixed: the set name
`null` was read back from `rho.csv` as a missing value by pandas; the nulls are now `null_main` and
`null_all_cells`.

Limits: neighbouring cells share most of their neighbourhood, so the cells are not independent; the intervals
account for this through the blocks, the numbers of cells do not. The null is one draw. EMT with the stromal
sources is the strongest pair in OC and BC and is also where leakage of stromal transcripts into the cytoplasm of
boundary cells is most likely (section 9); it needs a look before it is read as biology. Several environmental
axes are redundant (12.4), so neighbouring columns repeat one finding. Many pairs are tested; the claim is to
rest on the agreement of the samples (step 3).

### 12.6 Step 3: pairs shared by the three samples (2026-11-28)

What was run: `3_cross_sample.py`, 75 s, on `2_correlation/rho.csv`; 2000 permutations. Output in
`output/3_ncd/pathway/3_cross_sample/`. Rule in section 6. Counts are for the 46 primary programs
unless stated.

| | Main set, 0.05 | Main set, 0.10 | All cells, 0.05 | All cells, 0.10 |
|---|---|---|---|---|
| Environmental pairs (1104) that pass in BC / OC / CC alone | 354 / 495 / 336 | 115 / 189 / 134 | 308 / 397 / 351 | 96 / 85 / 118 |
| Shared by two samples: BC-OC / BC-CC / OC-CC | 91 / 65 / 104 | 18 / 16 / 30 | 58 / 89 / 130 | 7 / 5 / 34 |
| **Shared by the three samples** | **15** (4 programs) | **2** (1 program) | **24** (5 programs) | **1** |
| The same with shuffled programs: mean, 95th percentile, p | 11.5, 26, 0.29 | 0.7, 4, 0.16 | 7.8, 20, 0.028 | 0.1, 0, 0.045 |
| Expression-based pairs (552) shared by the three samples | 17 (10 programs) | 2 | 30 (10 programs) | 2 |
| The same with shuffled programs: mean, p | 14.5, 0.32 | 0.9, 0.36 | 10.7, 0.001 | 0.4, 0.15 |
| Shared pairs in the null of step 2 (rule without intervals) | 0 | 0 | 0 | 0 |

- A third to a half of the pairs pass in one sample, 6 to 12 % in two, and 1 to 2 % in all three.
- The nulls of step 2 give no shared pair, so the shared pairs are not what the method produces without a
  program-specific NCD.
- Main set: the number of shared pairs is what unrelated programs would give (15 against 11.5). Each shared pair
  is real within its samples, but the list as a whole is not evidence that the samples share a pattern.
- All cells: the number is above chance (24 against 7.8, p = 0.028; expression-based 30 against 10.7). This
  agrees with step 2, where all cells was the most reproducible universe.

Findings with an environmental source (shared pairs grouped by source family; direction in the sense of the
composite; smallest |rho| of the three samples for the best source; `*` = program marked in at least one sample;
support = sets of step 2, of 12, in which the weakest source of the finding keeps sign and size):

| Set | Program | Source family | Direction | Smallest \|rho\| | Shared sources of the family | Support |
|---|---|---|---|---|---|---|
| main | Androgen response * | Vascular deprivation | + | 0.114 (passes 0.10) | 4 of 4 | 7 |
| main | Androgen response * | Stromal contact | - | 0.091 | 3 of 4 | 6 |
| main | EMT | Core isolation | - | 0.075 | 2 of 3 | 10 |
| main | EMT | Immune attack | + | 0.061 | 2 of 6 | 4 |
| main | Angiogenesis * | Stromal contact | + | 0.054 | 1 of 4 | 7 |
| main | Androgen response * | Immune attack | - | 0.052 | 1 of 6 (tcell_dist) | 3 |
| main | IL2/STAT5 signalling * | Vascular deprivation | + | 0.052 | 2 of 4 | 8 |
| all cells | RNA splicing * | Vascular deprivation | - | 0.107 (passes 0.10) | 4 of 4 | 3 |
| all cells | RNA splicing * | Stromal contact | + | 0.099 | 1 of 4 (k_stromal) | 4 |
| all cells | EMT | Core isolation | - | 0.093 | 3 of 3 | 5 |
| all cells | EMT | Stromal contact | + | 0.072 | 3 of 4 | 3 |
| all cells | IL2/STAT5 signalling * | Vascular deprivation | + | 0.065 | 3 of 4 | 6 |
| all cells | Ribosome biogenesis * | Stromal contact; Vascular deprivation | +; - | 0.059 | 2 of 4; 3 of 4 | 3 |
| all cells | Angiogenesis * | Stromal contact | + | 0.056 | 3 of 4 | 5 |
| all cells | RNA splicing *; EMT | Immune attack; Myeloid contact | +; + | 0.056; 0.051 | 1 of 6; 1 of 4 | 4; 5 |

- In both sets: EMT x Core isolation (and tumor_frac), Angiogenesis x Stromal contact, IL2/STAT5 signalling x
  Vascular deprivation (and k_vascular).
- Rho of the shared pairs in BC / OC / CC (main set): Androgen response x Vascular deprivation +0.11 / +0.17 /
  +0.11; EMT x Core isolation -0.13 / -0.32 / -0.07; Angiogenesis x Stromal contact +0.05 / +0.23 / +0.06;
  IL2/STAT5 signalling x Vascular deprivation +0.07 / +0.05 / +0.12. The values are small; OC carries the
  largest ones for EMT and Angiogenesis.
- Only the four EMT pairs of the main set belong to a program without the mark in every sample.
- Secondary programs: Angiogenesis (compact) is shared with five source families in both sets, at 0.10 for most
  (positive with stromal, myeloid and immune contact, negative with core isolation and vascular deprivation;
  for example Stromal contact +0.13 / +0.35 / +0.12). It is a small set of genes typical of stromal and
  endothelial cells, and the pattern is that of the tumor boundary.
- Expression-based findings of the main set (flagged; shared genes with the signature in brackets): TNFA
  signalling via NFKB x Interferon (IFNG) + 0.105, passes 0.10 [17]; ER stress x Inflammatory (TNFA/NFKB) - 0.088
  [4], support 9; EMT x Hypoxia - 0.062 [11]; Inflammatory response x Interferon (IFNG) + 0.054 [25]; six more
  below 0.06 (`shared_findings.csv`).
- Cell-wide ratio (reference row), shared: Crowding -0.11 / -0.11 / -0.54 with both member axes, and
  granule_count +0.36 / +0.35 / +0.05.

Reading:

- A few program-stress pairs recur in the three samples, with small values. The most robust one is EMT with core
  isolation (unmarked program, both sets, 10 of 12 supporting sets): the EMT program leans to the cytoplasm in
  tumor cells near the edge of a nest.
- The two boundary findings (EMT, Angiogenesis, and the compact Angiogenesis set) are also what leakage of
  transcripts from neighbouring stromal cells into the cytoplasm of boundary tumor cells would produce (section
  9). This analysis cannot tell the two apart.
- The vascular findings (Androgen response, IL2/STAT5 signalling, RNA splicing) are not boundary patterns of
  that kind, but all three programs are marked in at least one sample.
- In the main set the list is not longer than chance. The claim that the samples share a pattern rests on the
  all-cells set only, and there on a modest excess.

Audit: the counts of shared pairs were computed independently with plain pandas from `rho.csv` before the script
was written (15 / 2 / 17 / 2 in the main set, 24 / 1 / 30 / 2 on all cells; identical). The heat-map helper moved
from `2_correlation.py` to `pathway_utils.py`; step 2 was rerun and its `rho.csv` is identical. All figures are at
300 dpi.

Limits: three samples of three cancer types; the rule needs all three, so a pair true in two cancers is not in
the list (`pair_counts.csv` gives the two-sample numbers). The permutation keeps the sources fixed and shuffles
programs; it answers whether matching the programs between samples matters, not whether a single pair is real.
The mark for low reliability and the support count use the sets of step 2 as they are.

## Log

- 2026-11-26 (document created): requirements of the advisor (sample-specific, pathway-level, no clustering,
  correlation with stress, shared programs and stress sources). Decisions of the user: two-sided cells for the
  headline, 26 axes plus 10 composites with a flag for the expression-based ones, shared genes marked only,
  Hallmark plus curated programs. Claude's proposals: 46 candidate programs, q with Spearman correlation as the
  score, folders. No code, no results.
- 2026-11-26 (review by the user, no code): (1) the sections keep the latest state only; (2) figures with every
  step, at least 300 dpi, not limited to the heat map (new section 8); (3) composites and single axes in
  separate figures; (4) the figures flag each stress source as environmental or expression, single pairs are
  not marked, shared genes go to tables; (5) `hypoxia` against `hypoxia_tf` explained in section 5; (6) one
  step at a time with the user's explicit go-ahead after each reviewed step; (7) the headline cell set is open
  again: two-sided and non-empty are computed side by side and the user decides on preliminary results.
  Defaults set for Heat shock and Translation, sets fetched with gseapy, programs under 30 panel genes flagged.
  No open point blocks step 0; it waits for the user's go-ahead.
- 2026-11-27 (step 0 implemented, run and audited): go-ahead of the user for step 0, with two heat shock
  programs (compact = `HSP11`, full = `HSP11` + Reactome + GO-BP sets); the stress side stays unchanged (the
  user first asked that a composite use the full program, then withdrew it: there is no composite on the NCD
  side). Code: `2_ncd/pathway/pathway_utils.py`, `0_programs.py`. Sets from MSigDB 2026.2.Hs by direct download
  (gseapy's `Msigdb` needs lxml, which is not in the environment). Changes against the plan: "RNA catabolism"
  became "mRNA catabolism" (the set is not in this release); symbols remapped for 33 panel genes. Found: only 3
  of the 11 `HSP11` genes are on the panel, so the compact program and the `heat_shock` stress axis rest on 3
  genes. Results in 12.1, open points for the review in 11. Step 1 is not started.
- 2026-11-27 (review of step 0 by the user, step 0 refined, run and audited): the user agreed to the larger
  sets for Angiogenesis, Stress-activated MAPK cascade and Translation and asked to keep the small sets, and
  the 3-gene heat shock set, as sparse secondary checks; every program is to be labelled by function and
  flagged primary or secondary. Implemented: 50 programs (46 primary, 4 secondary, each secondary nested in
  its primary, which is the union of the small and the larger set), nine functional categories in place of the
  five groups, a function line per program, new figure `program_table.png`, overlap and membership statistics
  on the primary programs, `pathway_utils.load_programs(tier)` and `load_program_table()`. "Heat shock (full)"
  is now "Heat shock". Results in 12.1. Step 1 waits for the user's go-ahead.
- 2026-11-27 (step 1 implemented, run and audited): go-ahead of the user for step 1. Code: `1_coverage.py`,
  additions to `pathway_utils.py` (pooled counts, scores, cell sets). Added to the plan: a second null (same
  ratio in every cell) for the abundance leak, and the reliability of q given the cell-wide lean. Findings:
  72 to 92 % of the cells are two-sided for the median primary program (about 1 % of the pairs for single
  genes); q and L are identical under Spearman; q and r differ little, so the earlier argument that the
  abundance leak decides against r is withdrawn (section 4); the ratio of a program is mostly the cell-wide
  lean. Results in 12.2, decisions A to E with recommendations in 11. Step 2 is not started.
- 2026-11-27 (discussion of step 1 with the user, step 1b implemented, run and audited): the user asked whether
  programs with fewer genes would be more specific, whether the adjustment answers the cell-wide lean, and
  noted that a coverage of 81 % cannot mimic a substate. Claude's answer from the step 1 tables: smaller
  programs follow the lean less only because they are noisier, their program-specific reliability is lower; the
  lean is a factor of the cell on every gene; coverage measures detection, a substate needs activity. Decided
  by the user: the cell universe is defined by activity, not detection; a diagnostic step 1b before step 2.
  Step 1b (`1b_relative.py`): relative ratio, activity in cells and neighbourhoods (the neighbourhood activity
  was added during the step, after the cell activity proved to be noise), tiles. Deviation from the plan: the
  null and split functions of step 1 were not moved, `1_coverage.py` is unchanged. Results in 12.3, candidates
  in 4.3, decisions 1 to 7 with recommendations in 11 (they replace A to E of step 1). Step 2 is not designed
  in detail and not started.
- 2026-11-27 (decisions for step 2, and audit of steps 0, 1 and 1b): the user agreed to all seven recommendations
  of step 1b: cell-wide row plus a program-specific part (relative ratio on pooled cells, adjusted correlation in
  single cells); tiles as the main analysis and single cells as the second view; active cells = top quarter of
  the neighbourhood activity with 10 % and 50 % as checks; all 50 programs kept and those with low reliability
  marked; q with Spearman and no log; program list frozen; the shared-pair threshold set with the design.
  Sections 4, 6, 7, 8, 9, 10 and 11 rewritten to this state. Audit: `pathway_utils.py` reorganised (imports at
  the top, one block of constants, the helpers that two steps had in duplicate moved into it); unused names
  removed; in `1b_relative.py` the two halves for the reliability of the activity made exact (the depth of a
  half is the program's half plus a half of the rest), one random stream per sample and purpose, and the tile
  reliability taken as the mean of 20 splits instead of one. All steps rerun with the final code: the tables of
  steps 0 and 1 are identical to those before; in step 1b the tables without random draws are identical, the
  others moved within noise (medians by at most 0.02; the activity reliability rose by 0.02; the number of
  programs 0.15 or more above the null in tiles is 13, not 18 as from the single split). Independent checks of
  the three steps passed (12.1 to 12.3). Three duplicate files that Dropbox had created in `1_coverage_quick/`
  were removed after comparison with the originals. New `output/1_exploration/ncd/pathway/README.md`. All 72
  figures are at 300 dpi. One decision blocks step 2 (section 11).
- 2026-11-27 (the neighbourhood becomes the unit of step 2): the user asked how the tiles are defined, why the
  active cells (top quarter of the cell activity) are not simply selected, and whether the 10 nearest tumor
  cells are relevant. Answer (4.3): the selection is the right idea, but activity and ratio of one program are
  counting noise in one cell; the neighbourhood repairs both at the scale of a hot spot. Decided by the user:
  the main analysis of step 2 is on neighbourhoods and active cells; the whole tile-based analysis is secondary;
  several neighbourhood sizes (10, 20, 50) are tested. `1b_relative.py` got part D (neighbourhood ratio at the
  three sizes) and `pathway_utils.py` the neighbourhood helpers; parts A to C are unchanged (tables compared).
  Results in 12.3 D; sections 4, 6, 7, 8, 9, 10 and 11 rewritten. This replaces the decision of the same day
  that tiles are the main analysis, and with it the open point on how activity enters the tile analysis. One
  choice remains before step 2: the neighbourhood size (Claude recommends 20).
- 2026-11-27 (neighbourhood size chosen): the user chose 20 nearest tumor cells for the main analysis of step 2,
  with 10 and 50 cells as checks, and did not give the go-ahead for step 2 yet (review of step 1b first).
  Recorded as `pathway_utils.MAIN_NEIGHBOURS`; the mark `low_reliability_<sample>` of `1b_relative/review.csv` is
  now taken at 20 cells (12 / 19 / 21 primary programs in BC / OC / CC), nothing else of step 1b changed. No open
  decision blocks step 2.
- 2026-11-27 (cell universe confirmed, stress scores checked, second audit of steps 0, 1 and 1b): the user
  confirmed for step 2 that the unit is the single cell, that the activity and the NCD use the same 20
  neighbours, that the top quarter is taken over all tumor cells of the analysis within the sample and per
  program, and that two-sided against one-sided cells is no longer a criterion. Decided by the user: a threshold
  on the activity (at least 2) as one more check of the active cells; the eight expression-based stress scores
  are pooled over the same 20-cell neighbourhood because they are noisy in one cell, while the environmental
  sources, the main interest, stay as they are; no stress definition is changed. New step 1c
  (`1c_stress_check.py`, results in 12.4) puts the numbers of the stress check into a script and tables; it
  found 21 cells without `tumor_frac` (an earlier oral statement that no value is missing was wrong). Audit of
  the code: `pathway_utils.py` got the stress helpers, `ACTIVE_Z` and `active_cells_z`; `N_NEIGHBOURS` was
  removed, so that step 1b shows 20 cells wherever one size is shown (part B, `reliability.png`, correlation
  between programs, cutoffs; tissue maps now for all three sizes); part D got the cell set `active_z2`. Finding
  of the audit: the reliability of the neighbourhood ratio came from one random split, and a rerun with another
  split moved the number of programs 0.10 or more above the null by up to 7 (OC, 20 cells: 27, then 20); part D
  now averages five splits (33 / 22 / 26 with 20 cells; marked programs 13 / 24 / 20, before 12 / 19 / 21). The
  order of the sizes and the choice of 20 cells are not affected. All steps rerun with the final code: the tables
  of steps 0 and 1 and parts A and C of step 1b are identical to those before; part B changed as intended (20
  cells). Separate checks of steps 1b (part D at 20 cells) and 1c passed; all 110 figures (57 of the full runs)
  are at 300 dpi; the file lists of the README match the folders. Stale text removed from the sections (figure
  count, `hypoxia_tf` zeros on the cells of the analysis, a reference to an old decision letter, settled open
  points). No open decision blocks step 2; it waits for the user's review of steps 1b and 1c and their go-ahead.
- 2026-11-27 (step 2 implemented, run and audited): the user asked how many sets of correlations step 2
  computes and approved the plan: one main set and 10 checks per sample, full-size heat maps for the main set
  only (two per sample), checks as small multiples, intervals for the main set. Clarified before the run: the
  activity is the excess of the program's transcripts over the expected count in units of its binomial standard
  deviation (2 = a count about 13 to 18 % above expectation for a median program); the mean of the cell scores
  over the neighbourhood is close to, not identical with, a score from pooled transcripts (0.89 to 0.99 on the
  same quantity). Code: `2_correlation.py`; `pathway_utils.py` got the composites (`stress_sources`,
  `standardise`), `spearman_columns` and `ZERO_HEAVY`. Added to the plan: a null set (program with the ratio of
  the rest), which shows a floor of about 0.05. Results in 12.5. Step 3 is not started; it needs the user's
  go-ahead and the size threshold of the shared-pair rule (proposal in section 11).
- 2026-11-28 (step 2 revised and audited at the user's request): (1) a map of the active cells for every program
  and sample (`active_cells/`); (2) search for a cell universe with a pattern that is more alike between the
  samples: four universes added (`inactive50`, `interior50`, `deep50`, `rich100`), the agreement between and
  within samples tabulated (`sample_agreement.csv`); no universe makes the samples agree, all cells is the best
  and is drawn as a parallel set with its own intervals and null (plan approved by the user); (3) one figure per
  top pair with the NCD map next to the stress map (`top_pairs/`). Output of a sample sorted into `heatmaps/`,
  `checks/`, `active_cells/`, `top_pairs/`. Audit: unchanged sets identical; defect fixed (set name `null` read
  as missing by pandas, renamed `null_main`); a garbled sentence in the decision row on the neighbourhood size and
  the helper list of section 7 corrected. Run time now 18 min. Step 3 still needs the user's go-ahead and the
  size threshold.
- 2026-11-28 (step 3 implemented, run and audited): go-ahead of the user; shared-pair rule fixed at |rho| of 0.05
  in each sample (0.10 reported). Code: `3_cross_sample.py`; the heat-map helpers moved to `pathway_utils.py`
  (step 2 rerun, table identical). Results in 12.6: 15 shared environmental pairs in the main set (not more than
  chance), 24 on all cells (more than chance); three findings in both sets. Future direction recorded in section
  11 (user): finer groups of tumor cells and their real response to environmental stress; a weak correlation at
  this stage is not a concern because the stress definitions and the cell universe are coarse and a tumor may
  be cold to a stress.
- 2026-11-29 (pointer only): the advisor commented on this analysis (pooled raw counts let one gene dominate,
  ignore the baseline of each gene and cancel opposite directions). The revision is a separate analysis in
  `ncd_module_exploration.md`; this document, its code and its output are unchanged.
- 2026-12-25: project folder reorganised around NCD (user). `code/1_exploration/` is now `code/3_ncd/` and `output/1_exploration/` is now `output/3_ncd/`, one subfolder per analysis; the paths in this document are updated, the earlier Log entries keep the paths of their time. Old-to-new path map: `plans/README.md`.
