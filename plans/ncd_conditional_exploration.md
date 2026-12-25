# Cytoplasmic activity given the nucleus (framework F1): definition, step 0 and conclusion

Created 2026-12-24. Status (2026-12-25): **closed by the user after step 0.** The score is defined and
checked (sections 2 and 3), step 0 is run on the five samples (sections 4 and 5), and the direction is not
taken further for subtyping (section 6). The embedding, the substates, the stress link and the phase reading
were planned and are not run (section 7).

Maintenance rule: the sections hold the latest status and decisions only; superseded text is deleted and the
history is in the Log.

**Summary.**

1. The score is the cytoplasmic expression of a gene in a cell minus its prediction from the nuclear state
   of the same cell. It was taken up because the ratio-based and residual-based NCD scores remove expression
   (`ncd_diagnosis.md`), and this one keeps it.
2. Gene by gene the score is cytoplasmic expression: the nucleus explains under 1 % of a typical gene (5.2).
3. On the leading directions of cytoplasmic expression the nucleus explains 23 to 41 %, about half of their
   reliable part (5.3).
4. What remains are the same programs at lower reliability, and the signal of neighbouring cells at the
   tumor border. No structure appears that cytoplasmic expression does not have (5.3).
5. The tissue pattern of the programs sits in the nuclear part. The score keeps a third to three quarters
   of the tissue structure of cytoplasmic expression (5.4).
6. Conclusion: for subtyping the score is cytoplasmic expression with part of its signal taken out. It
   cannot improve on it (section 6).

## 1. Question and scope

- Framework F1 of `subcellular_framework_brainstorm.md` (its section 3), taken up by the user on 2026-12-24.
  Belief of the user: this definition may improve the subtyping of tumor cells.
- Questions: do tumor cells form substates by the cytoplasmic expression that their nucleus does not
  explain? Are they shared by the samples, repeatable and patterned on the tissue?
- Question of step 0, set by the user: is the score more than cytoplasmic expression? If not, the direction
  stops.
- Structure of the cytoplasmic-expression analysis (`subtype_exploration.md`, section 5.1): single gene,
  single cell, five samples, per-sample transform.
- Framework F2 (state discordance) is not a second score. It is a reading of the same decomposition at
  program level (3.7).

Decisions of the user (2026-12-24 and 2026-12-25):

| Point | Decision |
|---|---|
| Nuclear side of the score | The whole nuclear state of the cell: principal components of its nuclear expression (2.3). The line on the nuclear value of the same gene is reported beside it as a check |
| Genes of the nuclear state | A list per sample by nuclear abundance, plus all target genes (2.3) |
| Target genes | The 634 target genes of the cytoplasmic analysis (`output/3_ncd/expression/enrichment/overlap_genes_3plus_samples.npy`) |
| Scaling | The cytoplasmic value is the input of the cytoplasmic analysis, unchanged. The score is not scaled again after the regression (3.9) |
| Samples | BC, OC, CC, LC, Prostate |
| Unit | Single cell, single gene |
| Comparison | None with the substates from cytoplasmic or nuclear expression. They are not used anywhere in this analysis |
| After step 0 | The direction is closed |

Cells: the tumor cells with at least one nuclear transcript, 596,389 of 623,838 (the cell universe of the NCD
analyses). A cell without nuclear transcripts has no nuclear state.

## 2. Definition

Name of the score: nucleus-conditional cytoplasmic activity, symbol r.

### 2.1 Notation

| Symbol | Meaning |
|---|---|
| s, i, g | sample, tumor cell, target gene (g in G, 634 genes) |
| h | gene of the nuclear state (h in H_s, a list per sample; 2.3) |
| c_ig, n_ig | cytoplasmic and nuclear transcripts of gene g in cell i |
| C_i, N_i | cytoplasmic and nuclear depth of the cell: all decoded transcripts of the compartment, full panel |
| I_s | the cells of sample s in this analysis (at least one nuclear transcript) |

### 2.2 Cytoplasmic value

The transform of the subtype analysis (`2_embedding.py`, `build_compartment`), computed on **all** tumor cells
of the sample, as there:

```
x_ig = log(1 + 1e4 * c_ig / C_i)
x_ig = a_gs + b_gs * log10(C_i + 1) + e_ig            least squares over all tumor cells of s
y_ig = e_ig / sd_s(e_g)                               clipped at 10
```

- y is exactly the input of the cytoplasmic-expression analysis: X of the per-sample objects
  `adata_cytoplasmic_embedded.h5ad`, and of the sample-corrected pooled object. Step 0 asserts this (largest
  difference 3e-6; 5.1).
- The cells without a nuclear transcript (2.7 to 8.3 % per sample) are dropped after the transform. Over the
  cells I_s the mean of y_g is therefore close to 0 and its variance close to 1, not exactly.
- The size factor is the depth of the compartment, so y is a composition: the share of gene g among the
  cytoplasmic transcripts of the cell. A shift of all genes towards the cytoplasm does not change it.

### 2.3 Nuclear state

```
u_ih = the same transform on n_ih and N_i, for h in H_s, over the cells I_s
p_i  = W_s' u_i                                       first K principal components within sample s (K = 50)
z_i  = (1, p_i1, ..., p_iK, log10(N_i + 1), log10(C_i + 1))'          K + 3 numbers per cell
```

- **Genes H_s**: the 3000 panel genes with the highest mean nuclear count over the cells I_s, plus every
  target gene not among them (3048 to 3082 genes). The list is per sample because the nuclear state is built
  and used within a sample only.
- **Why not the 2967 genes of the NCD analyses.** That list is the protein-coding genes in the top 3000 by
  mean count per tumor cell, cytoplasm plus nucleus, in at least 3 of 5 samples (`1_filter.py`). It was made
  to give candidates for a ratio shared by the samples. Checked 2026-12-25 on `0_counts/gene_table.csv`:
  - it holds 92 to 95 % of the nuclear transcripts of the coding genes in every sample, and shares 2916
    genes with the same rule applied to nuclear counts, so in numbers it is close to a nuclear list;
  - it leaves out 21 of the 634 target genes (one is not protein-coding, 20 fail the 3-of-5 rule, for
    example NKX3-1), so for these the nuclear value of the gene itself would be missing from the nuclear
    state;
  - its two restrictions have no reason here: the 3-of-5 rule removes genes that are strong in one or two
    tumors (NKX3-1, GATA3, DSG3), which are part of the nuclear state of those tumors, and the restriction
    to coding genes was made for the ratio.
- **log10(C_i + 1) in z.** It is not part of the nuclear state. It is there so that the score stays
  uncorrelated with the cytoplasmic depth (3.6).

### 2.4 Prediction and score

```
y_ig    = z_i' beta_gs + r_ig                         one regression per gene and sample
beta_gs = (Z_s' Z_s)^-1 Z_s' y_g                      Z_s = the rows z_i', i in I_s
```

Cross-fitting: the cells of a sample are split into 5 folds of 200 um spatial blocks. k(i) is the fold of
cell i, and beta_gs^(-k) is fitted without fold k.

```
yhat_ig = z_i' beta_gs^(-k(i))                        the nuclear-predicted part
r_ig    = y_ig - yhat_ig                              the score; centred per gene within the sample
R2_gs   = 1 - sum_i r_ig^2 / sum_i (y_ig - mean_s(y_g))^2      sums over I_s
```

- Every cell and gene has an exact split y_ig = yhat_ig + r_ig (up to the centring constant).
- **The score is r itself. It is not scaled again** (3.9). The variance of r_g within a sample is 1 - R2_gs:
  a gene keeps the weight of the part that the nucleus does not explain.
- Check version: z_i = (1, u_ig, log10(C_i + 1))', the nuclear value of the same gene.

### 2.5 Program level

For a program P (its genes within G; the 23 programs of `subtype_utils.build_programs`):

```
Y_iP = mean over g in P of y_ig       Yhat_iP = mean of yhat_ig       R_iP = Y_iP - Yhat_iP
```

## 3. Derivation: what the score is and is not

### 3.1 Latent decomposition

nu_i is the true nuclear state of the cell, eta_ig its true cytoplasmic activity for gene g.

```
eta_ig = m_g(nu_i) + delta_ig,     E[delta_ig | nu_i] = 0
y_ig   = eta_ig + eps_ig           eps = counting noise of the cytoplasm
r_ig   = delta_ig + eps_ig + [ m_g(nu_i) - yhat_ig ]
```

The score has three parts:

- **delta**, the discordance: the cytoplasmic level that transcription does not set (export, stability,
  localisation). This is the target.
- **eps**, the counting noise of the cytoplasm.
- **L_ig = m_g(nu_i) - yhat_ig**, the leftover: transcription that the measured nucleus failed to show, and
  any non-linear part of m_g.

### 3.2 Variance budget of a gene

In units of the variance of y_g over the cells I_s (close to 1; 2.2):

```
1 = R2_g + Var(delta_g) + Var(L_g) + Var(eps_g)
```

Each term is measured in step 0 (5.2, 5.5). A half is drawn on all panel genes of the compartment, and the depth of a
half is its own total.

- **Counting noise**, from two halves of the cytoplasmic transcripts:

```
cA_ig ~ Binomial(c_ig, 1/2),   cB_ig = c_ig - cA_ig          then yA, yB by 2.2
rho_y  = cor(yA_g, yB_g)       rel_y = 2 rho_y / (1 + rho_y)       Var(eps_g) ~ 1 - rel_y
rA, rB = residuals of yA, yB on the same z_i
rho_r  = cor(rA_g, rB_g)       rel_r = 2 rho_r / (1 + rho_r)
```

  rel_y is the ceiling: no predictor can explain more of y. The reliable part of the score is
  Var(delta_g) + Var(L_g) = rel_y - R2_g, and rel_r ~ (rel_y - R2_g) / (1 - R2_g).
- **Leftover**, from two halves of the nuclear transcripts. The nuclear state is rebuilt from
  nA_ih ~ Binomial(n_ih, 1/2). If the nuclear state has reliability lambda at full depth, to first order

```
R2_g(full) = lambda * R2_g(true)          R2_g(half) = lambda / (2 - lambda) * R2_g(true)
lambda     = 2 - R2_g(full) / R2_g(half)
Var(L_g)   ~ R2_g(full) * (1 - lambda) / lambda
```

  R2(half) close to R2(full) gives lambda close to 1: the nucleus is measured well enough, and the reliable
  part of the score is discordance. This formula treats the nuclear state as one predictor; it is a first
  estimate, not an exact correction.

### 3.3 Geometric form

Without cross-fitting, with Y the cells x genes matrix of one sample:

```
R = (I - H_Z) Y,         H_Z = Z (Z'Z)^-1 Z'
R'R / n = Y'Y / n - Y' H_Z Y / n
```

- The score matrix is the cytoplasmic matrix with the cell directions spanned by the nuclear state removed.
- Its gene-gene covariance is the cytoplasmic covariance minus the covariance that runs through the nucleus.
  The embedding differs from the cytoplasmic one by exactly this term.

### 3.4 Against the ratio

For one gene with standardised y and u and correlation rho:

```
log-ratio type      d = y - u         Var(d) = 2 (1 - rho)       cor(d, u) = -sqrt((1 - rho) / 2)
residual            r = y - rho u     Var(r) = 1 - rho^2         cor(r, u) = 0
rho = argmin over b of Var(y - b u)
```

- A ratio subtracts the nucleus with weight 1, whatever its information. At rho near 0 the score correlates
  -0.71 with the nuclear value: nuclear counting noise with the opposite sign. These are the mirrors of the
  raw-ratio analysis (`ncd_diagnosis.md`, 1.3).
- The residual subtracts the nucleus with weight rho. With an uninformative nucleus it becomes y, not y - u.
  Expression is not removed; only its nucleus-explained part is.

### 3.5 Why the whole nuclear state

With u = nu + xi (xi the noise of the nuclear value) and lambda_u = Var(nu) / Var(u):

```
b(observed) = lambda_u * b(true)
```

- One gene in one nucleus has lambda_u near 0, so the same-gene line removes almost nothing and the score
  stays close to cytoplasmic expression.
- The components p_i pool the nuclear transcripts of many genes (median nuclear depth of the full panel 74
  to 568 per cell), so their reliability is far higher. They also let the nuclear level of other genes of a
  program speak for gene g.

### 3.6 Lean and depth

- Both depths, log10(N_i + 1) and log10(C_i + 1), are in z_i, so the score is uncorrelated with both (exactly
  in sample, to sampling error with cross-fitting).
- The cytoplasmic depth has to be in z although it was regressed out in y (2.2). A regression in two stages
  is not the joint regression: the nuclear prediction z_i' beta correlates with the cytoplasmic depth (large
  cells are deep in both compartments), and subtracting it would bring the depth back into the score.
- With the composition property of 2.2, the cell-wide lean does not enter the score.

### 3.7 F2 in this notation

F2 reads the pair (Yhat_iP, R_iP) of 2.5, both standardised within the sample:

| Yhat_iP (what the nucleus says) | R_iP (cytoplasm beyond it) | Reading |
|---|---|---|
| high | negative | entering |
| high | near 0 or positive | sustained |
| low | positive | resolving, or stabilised mRNA |
| low | near 0 or negative | off |

It uses the pooled nuclear prediction, not the raw nuclear count of the program, which is too noisy in one
cell. It was not run; what step 0 says about it is in 6.3.

### 3.8 Null

Cytoplasmic counts are redrawn from the nuclear prediction, so that delta = 0 and the score is counting
noise and leftover only. The expected count is predicted on the scale of the share c / C; a prediction of y
turned back into a count is biased, because y is a log value.

```
q_ig    = c_ig / C_i                                    share of gene g among the cytoplasmic transcripts
qhat_ig = max(z_i' gamma_gs, 0)                         least squares, cross-fitted as in 2.4
mu_ig   = C_i * qhat_ig * k_gs                          k_gs set so that sum_i mu_ig = sum_i c_ig
c*_ig   ~ Poisson(mu_ig)                                then 2.2 to 2.4 on c* (depth C_i unchanged)
```

Checked in 5.6: a first null, not exact.

### 3.9 Why the operations are in this order

Checked on 2026-12-25 on a question of the user.

| Operation | Effect | Reason |
|---|---|---|
| Depth correction of each compartment within the sample, before the regression | Needed; valid because both depths are also in z | For the nucleus it prepares the components. For the cytoplasm it is part of y. A regression in two stages is not the joint one, so the cytoplasmic depth is repeated in z (3.6) |
| z-scoring of y before the regression | None on the result | Least squares is linear in the response: the residual of y_g / sd is the residual of y_g, divided by sd. It sets the unit (the unexplained share of a variance of 1). The clip at 10 is the one non-linear part; it is kept so that y is the input of the cytoplasmic analysis |
| z-scoring of the nuclear genes before the components | A choice | Every gene gets the same weight in the components, as in the nuclear run of the subtype analysis. The fit does not depend on the scale of the components |
| No z-scoring of the score after the regression | Small | The factor would be 1 / sqrt(1 - R2_gs) per gene and sample. It would raise the weight of the genes that the nucleus explains best, and 3.3 would no longer hold exactly |

- Size of the last row, from step 0: the factor is at most 1.04 to 1.09 for 99 % of the genes and 1.09 to
  1.23 at its largest. The genes concerned are the markers of the programs that the nucleus also shows
  (IFIT1, IFIT3, CXCL10; NDRG1; BIRC5, MYBL2; MALL, HOPX; ANXA2, GADD45A, SERPINA3). Scaling would put back
  part of what the conditioning took out.
- This is not the scaling that the diagnosis found to remove expression (`ncd_diagnosis.md`, 1.4). That one
  divided each gene and cell by its own expected deviation, which depends on the count of the cell. A factor
  per gene and sample does not change the differences between cells.

## 4. Step 0: procedure, code and output

`code/3_ncd/conditional/0_score.py` with `conditional_utils.py` (paths resolved from its own
location; loader, transform, nuclear state, cross-fitted prediction). Local, `AIVC-env`, 5.5 min for the five
samples. Run from its folder: `python 0_score.py` (`--quick`: 15,000 cells per sample into `0_score_quick/`;
`--samples` for a subset). Log in `conditional/logs/`. It imports `stress_utils.spatial_blocks` and
`block_folds` and `subtype_utils.load_programs_raw` and `build_programs` without changing them. The run is
deterministic (fixed seed); a second run gave the same numbers.

**Procedure per sample**

1. Counts: cytoplasmic and nuclear matrices of all tumor cells and all panel genes.
2. y by 2.2 on all tumor cells. Assert: equal to X of
   `output/3_ncd/expression/<sample>/adata_cytoplasmic_embedded.h5ad` (largest absolute difference below 1e-3).
   Then the cells I_s.
3. Gene list H_s and the nuclear state by 2.3; 100 components, of which the first 10, 20 and 50 are subsets.
4. Folds: 200 um blocks, 5 folds, fixed seed.
5. Score by 2.4 with K = 50, cross-fitted; R2 also for K = 10, 20, 100, for the in-sample fit and for the
   same-gene line.
6. Halves of the cytoplasm (reliability of y and of r) and a half of the nucleus (lambda, leftover) by 3.2,
   one draw each.
7. Null by 3.8, one draw; mean count, detection rate and R2 per gene against the data.
8. Shared directions:
   - the first 30 principal components of y: share of variance explained by the nucleus, reliability from
     the halves, the ten genes with the largest loading, the program whose score follows the component most
     closely;
   - the first 30 components of r: reliability, largest cosine with a component of y, genes and program;
   - the program scores of 2.5: share explained by the nucleus, reliability of Y_P and of R_P, and the
     share of the variance of Y_P, Yhat_P and R_P that lies between the 200 um blocks (tissue structure);
   - neighbours: the 30 nearest cells in the space of the first 30 components, on 20,000 cells, under y and
     under r and between the halves.

**Output** in `output/3_ncd/conditional/0_score/` (emptied at the start of a run)

| Path | Content |
|---|---|
| `summary.txt` | The numbers of section 5 per sample |
| `tables/gene_table.csv` | One row per gene and sample: counts and detection in both compartments, R2 (K = 10, 20, 50, 100; in sample; same-gene line), reliability of y and r, R2 with half of the nucleus, lambda, leftover, the factor of 3.9, depth correlations of the score, null columns |
| `tables/sample_table.csv` | One row per sample: the summary numbers |
| `tables/component_table.csv`, `score_component_table.csv` | The components of y and of r |
| `tables/program_table.csv` | The programs |
| `cells/cells_<sample>.npz` | Cell ids, coordinates, fold, and y, yhat, r at program level for every cell |
| `cells/nuclear_genes_<sample>.npy` | H_s |
| `figures/budget.png` | Variance budget of the genes (nucleus, reliable remainder, counting noise) |
| `figures/r2_by_K.png`, `components.png`, `programs.png`, `neighbours.png` | R2 against K; components of y and of r; programs; shared neighbours |
| `figures/maps/maps_<sample>.png` | Tissue maps of y, yhat and r: the three genes with the highest R2 and the Interferon, Hypoxia and Stress response programs |

The score matrices (cells x 634) are not stored.

## 5. Results of step 0 (2026-12-25)

Values in sample order BC / OC / CC / LC / Prostate. Score: K = 50, cross-fitted.

### 5.1 Checks of the implementation

- y equals the stored input of the cytoplasmic analysis: largest difference 1.9e-06 to 2.9e-06.
- Cells: 97,480 / 155,852 / 212,479 / 43,054 / 87,524 (596,389). Nuclear state on 3082 / 3054 / 3048 / 3058 /
  3060 genes (82 / 54 / 48 / 58 / 60 target genes added to the top 3000).
- The score is free of both depths: largest absolute correlation over the genes 0.005 or less.
- Cross-fitting matters little: median R2 in sample 0.003 to 0.016, out of fold 0.002 to 0.013.
- K: R2 no longer rises after K = 20 to 50 (`r2_by_K.png`). K = 50 stands.

### 5.2 Gene level: the score is cytoplasmic expression

| | BC | OC | CC | LC | Prostate |
|---|---|---|---|---|---|
| R2 of a gene, median | 0.0015 | 0.0039 | 0.0047 | 0.0127 | 0.0037 |
| R2, 99th percentile / maximum | 0.070 / 0.156 | 0.156 / 0.315 | 0.130 / 0.209 | 0.163 / 0.335 | 0.150 / 0.292 |
| Gene with the largest R2 | BIRC5 | IFIT1 | HOPX | CXCL10 | SERPINA3 |
| Genes with R2 above 0.1 | 5 | 17 | 9 | 24 | 15 |
| R2 with the same-gene line, median | 0.0010 | 0.0006 | 0.0013 | 0.0013 | 0.0007 |
| Reliability of y, median gene | 0.178 | 0.087 | 0.142 | 0.141 | 0.119 |
| Reliability of r, median gene | 0.172 | 0.080 | 0.136 | 0.126 | 0.111 |
| Share of the reliable variance of y explained by the nucleus, all genes | 0.039 | 0.134 | 0.080 | 0.156 | 0.099 |

- For a typical gene the nucleus explains under 1.3 % of the cytoplasmic value (under 0.5 % in four
  samples). Over all genes it explains 4 to 16 % of the reliable variance. Gene by gene, r is y.
- A single gene in a single cell is mostly counting noise under both (median reliability 0.09 to 0.18;
  `budget.png`).

### 5.3 Shared directions: the nucleus takes about a third, and nothing new appears

**Components of y.** Variance-weighted over the first 10 components:

| | BC | OC | CC | LC | Prostate |
|---|---|---|---|---|---|
| Explained by the nucleus | 0.229 | 0.356 | 0.344 | 0.414 | 0.354 |
| Reliability | 0.618 | 0.672 | 0.653 | 0.812 | 0.670 |
| Explained share of the reliable part | 0.371 | 0.530 | 0.526 | 0.510 | 0.528 |
| Component 1: explained by the nucleus | 0.45 | 0.59 | 0.58 | 0.71 | 0.70 |
| Component 5 / component 10 | 0.17 / 0.06 | 0.30 / 0.08 | 0.26 / 0.08 | 0.41 / 0.28 | 0.17 / 0.11 |

- The first component of y is the one the nucleus explains best: cell cycle in BC and OC (BIRC5, TOP2A),
  the MALL / HOPX / CDKN1A axis in CC, MALL / NDRG1 in LC, ANXA2 / GADD45A / ZFAND5 in Prostate. The
  interferon and hypoxia components follow (0.19 to 0.51). The share falls with the rank of the component
  (`components.png`).

**Programs.** Share of the program score Y_P explained by the nucleus:

| Program | BC | OC | CC | LC | Prostate |
|---|---|---|---|---|---|
| S-phase | 0.32 | 0.42 | 0.22 | 0.26 | 0.12 |
| G2/M | 0.28 | 0.42 | 0.20 | 0.22 | 0.09 |
| Interferon | 0.12 | 0.42 | 0.24 | 0.39 | 0.03 |
| Hypoxia | 0.02 | 0.18 | 0.12 | 0.10 | 0.18 |
| Complement / acute phase | 0.12 | 0.03 | 0.03 | 0.20 | 0.38 |
| Stress response | 0.05 | 0.05 | 0.08 | 0.04 | 0.21 |
| EMT/stroma | 0.01 | 0.07 | 0.12 | 0.19 | 0.18 |
| ER stress | 0.01 | 0.02 | 0.01 | 0.07 | 0.01 |
| Myeloid border | 0.01 | 0.02 | 0.01 | 0.15 | 0.06 |

Median over the 23 programs: 0.02 / 0.05 / 0.05 / 0.10 / 0.06 (all programs in `program_table.csv`).

**Components of the score r.**

| | BC | OC | CC | LC | Prostate |
|---|---|---|---|---|---|
| Components of y with reliability above 0.5 (of 30) | 6 | 7 | 6 | 16 | 6 |
| Components of r with reliability above 0.5 (of 30) | 4 | 3 | 2 | 10 | 3 |
| Reliability of the first component, y / r | 0.82 / 0.69 | 0.85 / 0.66 | 0.84 / 0.61 | 0.89 / 0.83 | 0.88 / 0.69 |
| First 10 components of y and of r: principal cosines above 0.9 | 9 | 8 | 9 | 7 | 8 |

- The leading components of r are the leading components of y again, weaker. The cell-cycle component is
  still component 1 in BC, OC and CC (cosine 0.89 to 0.97 with component 1 of y). Interferon, the
  DNA-replication genes (MCM, PCNA), hypoxia and complement follow.
- No reliable component of r is without a counterpart in y. The first 10 components of the two span almost
  the same space.
- The border signal gains rank. The stroma component (COL5A1, POSTN, MMP14, THY1) is component 2 in BC and
  OC and component 1 in LC; the myeloid component (CD68, MSR1, CYBB) is component 4 in LC. The nucleus
  explains little of them, as expected for transcripts of neighbouring cells.
- Reliability of the program-level score R_P: 0.35 to 0.61 for S-phase, 0.21 to 0.59 for Interferon, 0.27
  to 0.63 for EMT/stroma, about 0.2 for most others. It is below that of Y_P for the programs the nucleus
  explains (S-phase: 0.44 to 0.72) and about equal for the others.
- Neighbours (`neighbours.png`): two halves of the same cells share 0.6 to 1.9 % of their 30 neighbours
  under y and under r (0.15 % at random). The neighbours of a single cell are almost all counting noise
  under both, so this measure does not separate the two scores. y and r from the same transcripts share 12
  to 36 %.

### 5.4 Tissue structure: it sits in the nuclear part

Share of the variance of a program-level value that lies between the 200 um blocks of the tissue:

| | BC | OC | CC | LC | Prostate |
|---|---|---|---|---|---|
| Cytoplasmic value Y_P, median of the 23 programs | 0.033 | 0.030 | 0.037 | 0.070 | 0.041 |
| Nuclear prediction Yhat_P, median | 0.163 | 0.261 | 0.264 | 0.317 | 0.289 |
| Score R_P, median | 0.024 | 0.010 | 0.013 | 0.031 | 0.017 |
| Interferon: Y_P / Yhat_P / R_P | 0.09 / 0.17 / 0.04 | 0.46 / 0.50 / 0.14 | 0.18 / 0.31 / 0.04 | 0.24 / 0.32 / 0.06 | 0.06 / 0.34 / 0.04 |
| Hypoxia: Y_P / Yhat_P / R_P | 0.04 / 0.31 / 0.02 | 0.14 / 0.41 / 0.02 | 0.12 / 0.42 / 0.03 | 0.10 / 0.32 / 0.04 | 0.13 / 0.49 / 0.02 |
| Stress response: Y_P / Yhat_P / R_P | 0.04 / 0.19 / 0.02 | 0.03 / 0.29 / 0.01 | 0.05 / 0.26 / 0.02 | 0.05 / 0.36 / 0.03 | 0.15 / 0.43 / 0.02 |

- The nuclear part is 2 to 10 % of the variance of a typical program score and carries most of its tissue
  structure. The score keeps a between-block share of 0.010 to 0.031 against 0.030 to 0.070 for
  cytoplasmic expression: a third (OC, CC) to three quarters (BC) of it.
- The programs with the clearest tissue pattern lose the most: Interferon in OC from 0.46 to 0.14, Hypoxia
  from 0.10 to 0.14 down to 0.02 to 0.04 in the four samples that have it, Stress response in Prostate from
  0.15 to 0.02.
- The nuclear prediction has a higher share than y in every program because it is a smooth function of the
  pooled nuclear state and holds no counting noise of the gene.
- The maps (`maps/`) show the same. In OC, CC and LC the hypoxia and interferon patterns of y are in the
  map of the nuclear prediction, and the score map is close to unstructured. Single genes with a strong
  local source (IFIT1 and IFIT3 in OC, CXCL10 in CC) keep their hot spot in the score, because the
  prediction reaches only part of its height. The maps of BC and Prostate were not inspected by eye; their
  numbers are in the table.

### 5.5 How well the nucleus is measured

- Reliability of the nuclear state, lambda (all genes): 0.725 / 0.784 / 0.768 / 0.798 / 0.784. The leftover
  is 25 to 38 % of R2.
- With a nucleus measured without noise the explained share of the leading components would be about a
  third higher (first 10 components: roughly 0.3 to 0.5 of the variance, 0.5 to 0.7 of the reliable part).
  This is an extrapolation from one half-split with the one-predictor formula of 3.2, not a measurement.
- So part of the cell-cycle and interferon signal that remains in r is transcription that the measured
  nucleus did not show. The data cannot separate it from discordance.

### 5.6 Null

- Mean count per gene: correlation with the data 0.9998 or more (fixed by construction).
- Detection rate per gene: differs from the data by up to 0.05 to 0.11. The data are more dispersed than a
  Poisson draw.
- Sum of R2 over the genes, null against data: 1.27 / 1.10 / 1.16 / 1.30 / 1.10. The null is more
  predictable than the data, which hold variation beyond the nuclear prediction and Poisson noise.
- A first null only. It was not developed further because the direction stops here.

## 6. Why the score is not taken further for subtyping

### 6.1 The argument

Subtyping uses the shared directions of the gene matrix, not single genes. The score can improve it only if
removing the nuclear part uncovers structure that cytoplasmic expression hides, or makes existing structure
clearer. Step 0 shows neither.

1. **At the level where the definition acts on single genes, nothing changes.** r and y differ by under 1 %
   of the variance of a typical gene (5.2). The same-gene line, the literal "cytoplasm against nucleus of
   the gene", explains 0.1 %.
2. **At the level of the shared directions, the definition only subtracts.** By 3.3 the covariance of the
   score is the cytoplasmic covariance minus the part that runs through the nucleus. In the data that part
   is 23 to 41 % of the first ten components and about half of their reliable part (5.3). It is taken from
   the directions that define the known substates: cell cycle, interferon, hypoxia, and the differentiation
   and stress axes of CC, LC and Prostate.
3. **Nothing new takes its place.** Every reliable component of the score has a counterpart in cytoplasmic
   expression, the first ten components of the two span almost the same space, and the number of reliable
   components falls (6 to 7 down to 2 to 4; LC 16 down to 10). The score is a weaker copy.
4. **What gains weight is the border artefact.** Transcripts of neighbouring cells are in the cytoplasm
   only, so the nucleus cannot explain them. The stroma component moves to rank 1 or 2 in three samples.
   A clustering would give the border substates more room and the program substates less.
5. **The tissue pattern goes out with the nuclear part.** The advisor judges an analysis by substates with
   a spatial pattern. The score keeps a third to three quarters of the tissue structure of cytoplasmic
   expression, and the least for the programs that have a pattern (5.4).
6. **The remainder cannot be read as discordance.** The measured nucleus has a reliability of 0.73 to 0.80,
   so a quarter to a third of the nuclear part is still in the score (5.5), together with any non-linear
   part. A substate of the score marked by cell-cycle or interferon genes would be transcription that the
   nucleus measurement missed as likely as export or stability.

Together: for subtyping, the score is cytoplasmic expression with part of its signal removed and its main
artefact made relatively larger. The best outcome of an embedding would be the substates of cytoplasmic
expression again, less clearly. That does not justify the HGCC run or the annotation work.

### 6.2 Limits of this conclusion

- It rests on principal components, program scores and tissue structure of the score, not on a clustering.
  The embedding was not run.
- The substates from cytoplasmic or nuclear expression were not used (rule of the user), so "the known
  substates" refers to the programs behind them, not to labels.
- The prediction is linear. A non-linear prediction would explain more of y, not less, and would leave less
  in the score.
- One draw of each half-split; the reliabilities carry sampling error that was not quantified. The numbers
  did not change between two runs with the same seed.

### 6.3 What carries over

- **The nucleus holds more of the cytoplasmic state than the earlier analysis showed.** A nuclear state
  from about 3000 genes predicts 45 to 71 % of the first cytoplasmic component and about half of the
  reliable part of the first ten. The earlier result that nuclear expression of the 634 genes does not
  recover the cytoplasmic substates cell by cell (`subtype_exploration.md`, 6b) is in good part nuclear
  counting noise on a cytoplasm-enriched gene set. This weakens the premise that the cytoplasm holds a
  large state that the nucleus does not show.
- **The tissue pattern of the programs is recovered best from the pooled nuclear state** (5.4), a denoised
  readout of transcription.
- **F2 is weakened with F1.** The phases need a program-level residual that is discordance. Its reliability
  in one cell is 0.2 to 0.6, it has little tissue structure, and part of it is leftover (5.5). F2 was not
  run.
- **A discordance signal, if it exists, is small against expression in single cells**, as in the earlier
  NCD analyses (`ncd_diagnosis.md`). The reliable variance that the nucleus does not explain is large (84
  to 96 % of the reliable gene-level variance), but step 0 gives no evidence that it is organised
  differently from expression.

## 7. Steps that were planned and are not run

| Step | What it would have been |
|---|---|
| 1 Embedding (HGCC) | Pooled PCA, kNN and UMAP on the stacked per-sample scores; Louvain sweep; data, null and two transcript halves |
| 2 Substates | Resolution, differential expression, labels by program, sample mixing, UMAPs, tissue maps, heat maps |
| 3 Stress | Substates and scores against the 26 stress axes, the 10 composites and the stress subtypes |
| 4 Phases (F2) | The pair (Yhat, R) for the stress programs; classes with their noise-only rate |
| 5 Summary | Summary figures |

No script exists for them. The code and output of step 0 are kept as the record of this direction.

## Log

- 2026-12-24: document created. F1 taken up by the user. Decisions of the user: whole nuclear state as the
  nuclear side (same-gene line as a check), the 634 target genes, five samples pooled, no comparison with the
  substates from cytoplasmic or nuclear expression. F2 folded in as the program-level reading of the same
  decomposition (step 4; my proposal, the user left the choice open). Definition, derivation and steps
  written; no code.
- 2026-12-25: definition checked on the user's questions. (1) The 2967 genes of the NCD analyses are a
  whole-cell abundance list shared by 3 of 5 samples; replaced as the proposal for the nuclear state by a
  per-sample list by nuclear abundance plus all target genes (2.3). (2) y is now computed
  on all tumor cells, so that it is exactly the input of the cytoplasmic analysis; before, it was fitted on
  the cells with a nuclear transcript only. (3) Error corrected: the cytoplasmic depth is added to z; with
  the two-stage order the score was not free of it, against the statement in 3.6. (4) The second z-scoring
  of the score is dropped; the score is centred per gene and sample and embedded as it is (now 3.9).
- 2026-12-25: the user confirmed the per-sample gene list of the nuclear state. First estimate of the effect
  of the second z-scoring from the existing pooled objects, with a stand-in nuclear state: R2 per gene is small (median 0.002 to
  0.010, at most 0.14 to 0.28), the factor is at most 1.08 to 1.18, and the genes concerned are the markers
  of the programs that the nucleus also shows. Recommendation: no second z-scoring.
- 2026-12-25: the user accepted the score without the second z-scoring. Document brought up to date:
  decisions table and derivation rewritten to the current definition; step 0 specified in full.
  Step 0 is ready to implement on the user's go-ahead.
- 2026-12-25: step 0 implemented and run (`0_score.py`, 5.5 min; go-ahead of the user). Changes against the
  specification: the null predicts the share c / C instead of turning the predicted y back into a count
  (now 3.8); the score matrices are not stored; top genes and closest program of every component added; output
  in subfolders `tables/`, `cells/`, `figures/`. Results now in section 5. Proposed reading: the score is
  cytoplasmic expression with the nucleus-shared part weakened, no new structure; recommendation to stop
  before step 1. Not yet decided by the user.
- 2026-12-25: tissue-structure measure added to step 0 (share of the variance of the program-level values
  between 200 um blocks) and the script rerun; all other numbers unchanged. The user closed the direction
  after step 0. Document rewritten as the record: definition and derivation (2, 3), step 0 (4), results (5),
  the reasons not to take the score further for subtyping (6), and the steps that are not run (7). Removed
  as superseded: the expected outcome written before the run, the estimate of the scaling factor from a
  stand-in nuclear state (replaced by the numbers of step 0), and the plan of the later steps.
- 2026-12-25: project folder reorganised around NCD (user). `code/1_exploration/` is now `code/3_ncd/` and `output/1_exploration/` is now `output/3_ncd/`, one subfolder per analysis; the paths in this document are updated, the earlier Log entries keep the paths of their time. Old-to-new path map: `plans/README.md`.
