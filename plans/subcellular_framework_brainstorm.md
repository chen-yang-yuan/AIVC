# Alternative frameworks from the subcellular data (brainstorm)

Created 2026-12-06. Status (2026-12-16): **ideas only; nothing implemented, not pursued for now.**

- The advisor wants neither a new framework nor the cell-baseline task of the NCD module analysis for now
  (2026-12-16). He first wanted to understand why the patterns of the raw-ratio analysis are not recovered
  in the later analyses.
- That diagnosis and the advisor's diagnostic check are in `ncd_diagnosis.md`. It is the reason to look at
  other frameworks: the NCD scores remove expression, and what remains is the cell-wide lean and a
  program-specific part too small to measure in one cell.
- This document holds the frameworks other than the NCD ratio that were brainstormed on 2026-12-06. A
  candidate that goes ahead becomes its own analysis with its own plan document.

This document is not part of the NCD module analysis.

## 1. Why other frameworks

- The cytoplasmic-expression analysis gave substates shared by the samples, a link to tumor stress, and a
  pattern that the nucleus does not reproduce cell by cell.
- The advisor prefers nucleocytoplasmic discordance (NCD) as the story: a readout of how the cell responds
  to stress, and a target that can be predicted from snRNA-seq without circularity (outline
  `AIVC_ideas_2026-11-12.docx`).
- Four NCD scores were tried (`ncd_diagnosis.md`, 1.2). The best signal beyond expression and the lean is a moderate correlation
  of some programs with some stress sources. It needs grouped genes and pooled neighbours, and it is not
  shared by the samples.
- Question of the user (2026-12-06): is there a framework that is more exciting than compartment expression
  as a story, and still gives clear substates and a stronger link to stress? Expectation of the user: the
  score has to stay close to cytoplasmic expression to be strong, and be framed as an indicator of cellular
  activity. The diagnosis gives the same answer (`ncd_diagnosis.md`, 1.8).

## 2. Candidates kept

### F1. Cytoplasmic activity given the nucleus (two layers of cell state)

Uses the expression layer (layer 1 of `ncd_diagnosis.md`, 1.3) in the cytoplasm, openly, with the nucleus as reference.

- **Score.** For a program and a cell: the cytoplasmic program score (the transform of the subtype analysis)
  minus what the nuclear state of the same cell predicts. The prediction is fitted across the cells of a
  sample, with cross-fitting. Simple version: a straight line on the nuclear score of the same program.
  Fuller version: the nuclear principal components of the whole panel.
- **Why it stays strong.** With correlations of 0.1 to 0.5 between the compartments, the simple version keeps
  75 to 99 % of the variance of the cytoplasmic score (1 minus the squared correlation). It is NCD in the
  literal sense, the cytoplasm that the nucleus does not explain, without a ratio.
- **Story.** The nucleus shows what the cell transcribes. The cytoplasm shows the mRNA available for
  translation. The score is the layer between them (export, stability, localisation). The virtual cell
  predicts the cytoplasmic layer from nuclear expression plus context and is applied to snRNA-seq atlases.
  This is the last section of the advisor's outline, and it is not circular.
- **Existing support.**
  - Nuclear and cytoplasmic labels of the same cell agree at chance (adjusted Rand index 0.05).
  - The Stress response substate and, largely, ER stress vanish in the nucleus.
  - Cytoplasmic and nuclear components together predict the environmental axes better than either (0.098
    against 0.072 and 0.052).
  - Per-gene correlations between the compartments, corrected for noise, are 0.46 to 0.66 at tile level
    (`fig1_exploration.md`), so part of the discordance is real.
- **Risks.**
  - The nucleus is measured with noise, so the score also holds transcription that the nucleus failed to
    show. Controls: the ceiling from predicting one cytoplasmic transcript half from the other, and the
    thinned-cytoplasm control that is still open.
  - A reviewer may say it is cytoplasmic expression. The answer has to be the measured share that the
    nucleus explains, and the gain in the stress link over nuclear and whole-cell expression.
  - Transcripts of neighbouring cells at borders are found only in the cytoplasm and would count as
    discordance (Stroma border, Myeloid border).
  - The cytoplasmic advantage so far sits mainly in cells with few nuclear transcripts.

### F2. State discordance: entering, sustained, resolving

The discrete form of F1 and its figure for the advisor. It uses the expression layer in both compartments.

- **Score.** For each stress-related program (hypoxia, interferon, unfolded protein response, heat shock,
  TNFA/NFKB, p53), a cell is high or low in the nucleus and high or low in the cytoplasm.

  | Nucleus | Cytoplasm | Reading |
  |---|---|---|
  | high | low | entering: transcription is on, the mature pool is not there yet |
  | high | high | sustained |
  | low | high | resolving, or mRNA stabilised without new transcription |
  | low | low | off |

- **Why it could be clear.** The classes are substates by construction. There is a spatial prediction that
  uses no expression: entering cells at the rim of a hypoxic or immune zone, sustained cells in its core.
- **Risks.**
  - Much of the disagreement is counting noise. A noise-only rate from two halves of one compartment is
    needed; only the excess counts. The mirrors of the raw-ratio analysis are the warning: cells of a
    program split by where a few transcripts fell (`ncd_diagnosis.md`, 1.3).
  - Fixed tissue may show little of a time course.
  - Nuclear against cytoplasmic counts have been used as RNA velocity for imaging data in cultured cells
    (to my knowledge Xia et al., PNAS 2019, MERFISH; not verified). The literature must be checked before
    novelty is claimed.

### F3. Mechanistic gene classes in place of hallmark programs

Aims at the program-specific shift (layer 3) with more transcripts per feature.

- **Score.** The share of a large gene class among the cytoplasmic transcripts of a cell against its share
  among the nuclear transcripts. The cell baseline is built in.
- **Classes to consider.** 5'TOP mRNAs (ribosomal proteins, translation factors); short-lived
  immediate-early mRNAs; mRNAs translated at the ER (signal peptide) against cytosolic ones; published lists
  of mRNAs enriched in stress granules and in P-bodies; long, intron-rich genes; targets of mRNA decay.
- **Why it could be stronger.** A class can have many more transcripts per cell than the 6 to 12 of a
  program (to be counted on the panel). Each class has a direct mechanistic reading (translation shutdown,
  integrated stress response, decay). It is the closest to the advisor's NCD.
- **Risks.** It is still a ratio. The first module search found few modules beyond the lean (BC 2 to 3, OC 1,
  CC 0; `ncd_module_exploration_archive.md`). Class sizes on the panel are not counted yet.

## 3. Candidates dropped or deferred (user, 2026-12-06)

| Candidate | Idea | Decision |
|---|---|---|
| F4. Organisation of cytoplasmic RNA | Cell-wide scores from the transcript coordinates: condensation (share of cytoplasmic transcripts in granules), radial position, polarity toward the nearest stroma, vessel or immune cell | Dropped: a different story |
| F5. Stress gradients | Cells ordered along an environmental axis and binned; counts pooled within a bin; a score drawn as a curve | Deferred: it gives no substates. It may later serve to show a link found with F1 or F3 |
| The lean as an activity score | | Not recommended: it follows the nucleus share of the cell area, and its stress links vanish with cell geometry |
| Pooling neighbours for program ratios | | Not recommended: reliability about 0.1 at 20 cells, and the spatial pattern is built in |

## 4. Comparison of the kept candidates

| | Close to cytoplasmic expression | Reliable in one cell | Gives substates | NCD story | Main risk |
|---|---|---|---|---|---|
| F1 given the nucleus | yes | expected | expected | the layer the nucleus does not explain | "it is cytoplasmic expression" |
| F2 state discordance | yes | partly | by construction | strong, with a time reading | noise in the classes |
| F3 gene classes | no | unknown | unknown | strongest | may fail like the programs |

## 5. Feasibility checks (order agreed 2026-12-06; not started, not pursued for now)

1. **F1 and F2, first check.** On the existing compartment matrices, per sample (BC, OC, CC):
   - agreement of the score between transcript halves;
   - share of the cytoplasmic score that the nucleus explains, beside the ceiling from the other cytoplasmic
     half;
   - substates from the F1 scores, and the F2 classes with their noise-only rate;
   - link to the stress axes and stress subtypes, beside cytoplasm alone and nucleus alone.
2. **F3, short reliability check.** Class sizes on the panel, transcripts per cell and class, and agreement
   between transcript halves in single cells. If it holds, the classes could be one more feature set of the
   cell-baseline task.

The claim to defend with F1: the cytoplasmic state that the nucleus does not explain is linked to stress, with
the explained share reported openly.

## 6. Open points

- F1 to F3 and the cell-baseline task of the NCD module analysis: not pursued for now (advisor, 2026-12-16).
  Whether they are taken up is the advisor's decision after the diagnostic check (`ncd_diagnosis.md`).
- If F1 or F2 is taken up: they use the cytoplasmic program scores. The rule that the substates from
  cytoplasmic expression stay out applies to the NCD module analysis; whether the new analysis may use those
  scores and the transform of the subtype analysis is to be confirmed when it is planned. Also open then:
  which programs F1 uses (the 46 curated programs of the pathway analysis, or the programs behind the
  cytoplasmic substates).

## Log

- 2026-12-06: document created. Five candidates brainstormed. User: F4 dropped (different story), F5 deferred
  (no substates); F1 and F2 are the first feasibility check, F3 a short reliability check.
- 2026-12-16: the advisor wants neither a new framework nor the cell-baseline task for now. A diagnosis of
  the NCD framework and the advisor's diagnostic check were written into this document as its sections 1
  and 2.
- 2026-12-16: split (user). The diagnosis and the diagnostic check moved to `ncd_diagnosis.md`; this
  document holds the frameworks again, renumbered 1 to 5.
