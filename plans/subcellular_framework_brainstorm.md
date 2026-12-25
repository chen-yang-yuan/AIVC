# The NCD project: applications and alternative frameworks (brainstorm)

Created 2026-12-06. Status (2026-12-25): **ideas only, except F1.** F1 was taken up by the user
(2026-12-24) with F2 as its program-level reading and closed after its first step (2026-12-25): for
subtyping it is cytoplasmic expression with part of its signal removed. Record and reasons in
`ncd_conditional_exploration.md`. F3 is not started.

- The document has two parts.
  - Section 1 is the big picture (added 2026-12-20, user): what the project could achieve with a proper NCD
    measurement. It assumes that such a measurement exists and does not say how to define it.
  - Sections 2 to 6 are the frameworks other than the NCD ratio, brainstormed on 2026-12-06: candidate
    definitions of the measurement.
- The diagnostic work on the NCD scores so far is complete (`ncd_diagnosis.md`, 2026-12-20): the ratio-based
  and the residual-based scores remove expression, and what remains is the cell-wide lean and a
  program-specific part too small to measure in one cell. This is the reason to look at other frameworks.
- The advisor wanted neither a new framework nor the cell-baseline task of the NCD module analysis until the
  diagnosis was done (2026-12-16). The user now moves to new frameworks and starts with the big picture
  (2026-12-20). Which application and which framework are taken up is not decided.
- A candidate that goes ahead becomes its own analysis with its own plan document.

This document is not part of the NCD module analysis.

## 1. The big picture: what a proper NCD measurement could be used for

### 1.1 Premise and how to read this section

- **Premise.** There is an NCD measurement for a gene (or gene group) in a tumor cell (or group of cells) that
  is reliable and is more than expression and more than the cell-wide lean. How to obtain it is the subject
  of sections 2 to 6, not of this section.
- **Purpose.** To see what the project can deliver, before the technical work on the definition. The
  applications also say what the measurement has to be able to do (1.10).
- **Done so far.** Two applications: substates of tumor cells, and their link to tumor stress (group A).
- **Labels.** Groups A to E and G to J. The letter F is left out; F1 to F5 are the framework candidates of
  sections 3 and 4.
- **Origin.** "User" marks the four ideas of the user (2026-12-20: B1, C1, D1, H1). "New" marks ideas added
  in the brainstorm.
- **Ratings.** Interest and feasibility in 1.9 are my opinion, not results. Statements about the literature
  are from memory and not verified.
- **Data at hand.** Five FFPE Xenium 5K carcinoma samples (BC, OC, CC, LC, Prostate; 623,838 tumor cells),
  each one patient; transcript coordinates with nucleus and cell boundaries; all cell types of the section,
  annotated; 26 stress axes and 10 composites; RNA granules detected with mcDETECT; H&E for OC only.

### 1.2 Group A. Cells (done so far)

- **A1. Tumor substates** (done). Cells clustered by their NCD profile; UMAP, tissue maps, labels.
- **A2. Link to tumor stress** (done). Substates and scores against the stress axes and stress subtypes.
- With a proper measurement both are repeated. They stay the entry point of the story, and every group below
  can be linked back to them.

### 1.3 Group B. Genes: which genes are regulated between nucleus and cytoplasm, and by what

- **B1. Genes grouped by their NCD pattern** (user).
  - Question: which genes change their NCD together, over the cells and over the tissue?
  - Result if positive: a small number of gene groups ("NCD modules"), each with a tissue map and a
    function. Genes of a group are exported, retained or degraded together. A group need not be an
    expression program: genes can be co-expressed and still differ in NCD, and the reverse.
  - Data: the gene by cell NCD matrix, or NCD pooled over spatial bins (a gene by bin matrix needs no
    single-cell reliability).
  - Risk: groups that only repeat co-expression. The control is the same grouping on expression.
- **B2. What the genes of a group share** (new).
  - Question: is a group explained by features of the mRNA? Length, number of introns, AU-rich elements,
    signal peptide (translation at the ER), 5'TOP, half-life, motifs of RNA-binding proteins.
  - Result if positive: a group gets a mechanism ("long genes with many introns are retained under
    hypoxia"), not only a function.
  - Data: public annotations per gene. Cheap once B1 exists.
- **B3. Candidate regulators** (new).
  - Question: which factors go with the NCD of a group? The expression of export factors (XPO1, NXF1), decay
    factors and RNA-binding proteins in the same cell against the NCD of each group.
  - Result if positive: regulator and target-group pairs, repeated in several samples. A link to therapy:
    export inhibitors exist (selinexor against XPO1, to my knowledge).
  - Risk: correlation only; the factor must be on the panel and expressed.
- **B4. Fixed and variable genes** (new).
  - Question: which genes have the same NCD in every cell (set by the gene), and which genes vary by cell
    state (regulated)?
  - Result if positive: a catalogue per gene: mean NCD and its variance beyond noise, compared between the
    five cancers. The variable genes are the natural targets of every other application.
  - Data: all at hand. Published nuclear and cytoplasmic fractions of cell lines are an outside check of the
    mean (see J1).
- **B5. Buffering of transcription noise** (new).
  - Question: is the cytoplasmic level of nuclear-retained genes more even between like cells than their
    nuclear level? Nuclear retention has been described as a buffer of bursty transcription (to my
    knowledge, in cultured cells and liver; not verified).
  - Result if positive: the first test of this in human tumor tissue, and classes of genes that tumors
    buffer or fail to buffer.
  - Risk: counting noise has to be separated from biological variation.
- **B6. Availability of genes that matter for therapy** (new).
  - Question: for genes whose protein is a drug target or decides the response (antigen presentation HLA and
    B2M, CD274, receptors, death receptors): are there cells that transcribe the gene and keep it in the
    nucleus?
  - Result if positive: maps of "transcribed but not available" for a short gene list. A concrete message
    for readers outside the field.
  - Data: a targeted look at a few genes; pooled over a neighbourhood if needed.

### 1.4 Group C. Time: dynamics read from a snapshot

- **C1. NCD combined with expression** (user).
  - Question: a gene can be high in the cytoplasm with low NCD, or high with high NCD. Do the combinations
    mark phases of regulation?
  - Reading (hypothesis): nucleus high and cytoplasm low is the start of a response; both high is sustained;
    nucleus low and cytoplasm high is the end of a response, or stabilised mRNA.
  - Result if positive: per gene and cell a phase; per program the share of cells in each phase, on the
    tissue. Time information from fixed tissue.
  - Relation: framework F2 (section 3) is one definition of this.
- **C2. Order of genes within a response** (new).
  - Question: within one stress response, which genes lead and which follow? Early genes should be in the
    "start" phase in cells where late genes are still off.
  - Result if positive: an order of the genes of a program (immediate-early, then secondary), checked
    against the known order of induction after hypoxia, interferon or heat shock.
- **C3. Direction of the cell** (new).
  - Question: is a cell moving into a state or out of it? The nucleus leads the cytoplasm, so the difference
    points to the next state, as unspliced against spliced reads do in RNA velocity.
  - Result if positive: arrows on the embedding and on the tissue: where substates are being entered and
    left.
  - Risk: nuclear against cytoplasmic counts have been used as RNA velocity for imaging data in cultured
    cells (to my knowledge Xia et al., PNAS 2019, MERFISH; not verified). The novelty would be tumor tissue
    and the link to stress. The literature must be checked.
- **C4. Space as time** (new).
  - Question: along a path from the edge to the core of a stress zone, is there a fixed sequence: nucleus
    first, cytoplasm later?
  - Result if positive: a spatial lag between the nuclear and the cytoplasmic front of a program. It is a
    test of C1 that needs no single-cell score, only cells pooled by distance.
  - Risk: fixed tissue may be close to steady state.
- **C5. Cell cycle** (new).
  - Question: how does NCD change through the cell cycle? In mitosis the nuclear envelope is gone.
  - Result if positive: a built-in positive control (a known change that the measurement must show), and the
    cell cycle as a covariate to remove elsewhere.
  - Data: the S-phase and G2M substates of the expression analysis.

### 1.5 Group D. Tissue: structures above the single cell

- **D1. Tumor objects** (user).
  - Question: can an aggregate of tumor tissue (a nest, gland or island) be classified by its NCD pattern?
    For example high NCD in the outer layer and low inside, or the reverse.
  - Result if positive: classes of objects by their profile from rim to core, for chosen genes or groups.
    Linked to features of the object: size, contact with stroma, immune cells inside and around, distance
    to vessels and necrosis.
  - Data: objects from the tumor-cell coordinates (connected groups of tumor cells); the depth of a cell
    inside its object. Pooling by depth layer gives many transcripts per unit.
  - Risk: few objects per sample in some tissues; the cell geometry (flat cells at the rim) must be
    controlled.
- **D2. NCD domains** (new).
  - Question: are there regions of the tissue with a coherent NCD state, and do they differ from the regions
    defined by expression?
  - Result if positive: a map of NCD domains per sample, and their overlap with expression domains and with
    the pathologist's regions. Regions that expression does not show are the finding.
- **D3. Length scale** (new).
  - Question: is NCD set by the cell or by the neighbourhood? Over what distance are cells alike?
  - Result if positive: one number per gene group (correlation length), compared with that of expression. A
    short length says cell-autonomous, a long length says environment.
- **D4. Interfaces** (new).
  - Question: is NCD different at the invasive front, at immune borders, around vessels and at the edge of
    necrosis?
  - Result if positive: profiles of NCD against the distance to each interface. Border artefacts
    (transcripts of the neighbouring cell) are the known risk.
- **D5. Sample-level summaries** (new).
  - Question: can a tumor be described by a few NCD numbers (share of each substate or object class,
    diversity)?
  - Result if positive: features per tumor for a comparison between patients. Five patients are too few
    here; it prepares H2.

### 1.6 Group E. Response to the environment

- **E1. Dose-response curves** (new; the deferred F5).
  - Question: how does NCD change along a stress gradient (hypoxia, crowding, immune contact)? Gradual, or
    with a threshold?
  - Result if positive: a curve per gene group and stress source, with the curve of expression beside it.
    NCD that changes before or after expression is the finding.
  - Data: cells binned along an axis and pooled; needs no single-cell reliability.
- **E2. Responders and non-responders** (new; the finer-response direction of the user, 2026-11-28).
  - Question: under the same stress, some cells respond with NCD and some do not. What sets them apart?
    Position, substate, cell cycle, clone, neighbours.
  - Result if positive: finer groups of tumor cells defined by their response, not by their state.
- **E3. Signals from neighbours** (new).
  - Question: does a ligand expressed by neighbouring cells (interferon, TNF, TGF-beta) go with the NCD of
    its target genes in the tumor cell?
  - Result if positive: ligand and target pairs where the first response is seen in the nucleus. It joins
    cell-cell communication with C1.
- **E4. Kind of stress** (new).
  - Question: do different stresses leave different NCD signatures? Can the kind of stress be read from the
    NCD of a cell?
  - Result if positive: a classifier of the stress source from NCD, compared with one from expression. It
    answers what NCD adds.
- **E5. Tumor against normal** (new).
  - Question: which NCD patterns are particular to tumor cells? The non-malignant epithelium and the other
    cell types of the same section are the reference.
  - Result if positive: a short list of gene groups whose NCD differs in tumor cells under the same
    environment.

### 1.7 Group G. Other layers of the same cell

- **G1. RNA granules** (new).
  - Question: are nuclear retention and storage in cytoplasmic granules two layers of one response? Do the
    same genes and the same cells show both?
  - Data: the granules detected with mcDETECT in the outcome pipeline (coverage 22 to 60 % of the tumor
    cells).
  - Note: the organisation of cytoplasmic RNA as a framework was dropped (F4). Here the granules are only a
    second readout beside NCD.
- **G2. Morphology** (new).
  - Question: does NCD go with the shape and size of nucleus and cell, and with the H&E image (OC)?
  - Result if positive: a link from NCD to what a pathologist sees. It prepares H3.
  - Risk: the cell-wide lean follows the nucleus share of the cell area. That part is geometry.
- **G3. Clones** (new).
  - Question: is NCD set by the genotype or by the environment? Copy-number clones inferred from the 5K
    panel, then NCD within and between clones at equal stress.
  - Feasibility: uncertain; clone calling on this panel is not tested.

### 1.8 Groups H to J. Generalisation, validation, resource

- **H1. Model for data without compartments** (user).
  - Question: can NCD be predicted from expression alone, and so be added to snRNA-seq and scRNA-seq data?
  - Result if positive: a trained model with held-out samples and held-out cancers as the test. It is the
    virtual cell of the project plan, and it is not circular if NCD is more than expression.
  - Note: for snRNA-seq the input is the nuclear profile, which the data here measure directly. For
    scRNA-seq the input is the whole cell.
- **H2. Use on public atlases and cohorts** (new).
  - Question: is predicted NCD linked to stage, therapy response or survival?
  - Result if positive: the clinical value of the project. Depends on H1.
  - Data: public snRNA-seq tumor atlases. The lung series (AAH, AIS, LUAD; with clinical information) and
    the second Xenium 5K set of the project plan would allow a look at progression with measured NCD; both
    are not present yet.
- **H3. Prediction from H&E** (new).
  - Question: can the NCD state be read from the image? Depends on G2; OC only.
- **H4. Virtual stress** (new).
  - Question: what does the model predict for a cell moved into another environment? The counterfactual of
    the AIVC design, with NCD as the outcome.
- **H5. Bridge between snRNA-seq and scRNA-seq** (new).
  - Question: can the model convert a nuclear profile into a cytoplasmic or whole-cell profile?
  - Result if positive: a practical tool for joining nuclear and whole-cell data sets, apart from the tumor
    story.
- **I1. Shared and cancer-specific** (new).
  - Question: which gene groups, phases and object classes repeat in the five cancers?
  - Result if positive: the shared ones are the main claims; the others are reported as specific.
- **I2. Replication** (new).
  - Question: do the findings hold in public Xenium 5K data of other tumors, and on other platforms with
    subcellular resolution (CosMx, MERFISH)?
- **J1. Validation of the measurement** (new).
  - Question: does the measurement show what is known? Mean NCD per gene against published fractionation
    data; mitosis (C5); known retained or cytoplasmic mRNAs. The panel lacks MALAT1, NEAT1 and XIST.
  - Role: not a finding, but needed before any application is believed.
- **J2. Resource** (new).
  - An atlas of NCD per gene, cell type and cancer for all cells of the sections, and the method as a tool
    for other subcellular data.

### 1.9 Overview

Interest and feasibility are my opinion (high, medium, low). "Unit" is the smallest unit in which the
measurement has to be reliable. "Current scores" is the fit of the ratio-based and residual-based scores
developed so far (direct, modified, doubtful, no), explained below the table.

| Id | Application | Origin | Unit | Interest | Feasibility | Current scores |
|---|---|---|---|---|---|---|
| A1 | Tumor substates | done | cell | medium | high | no (done) |
| A2 | Link to stress | done | cell | medium | high | no (done) |
| B1 | Gene groups by NCD pattern | user | gene over bins or cells | high | high | doubtful |
| B2 | Features shared by a group | new | gene | medium | high | direct |
| B3 | Candidate regulators | new | cell or bin | high | medium | no |
| B4 | Fixed and variable genes | new | gene | medium | high | direct (fixed part) |
| B5 | Buffering of noise | new | gene over cells | medium | medium | modified |
| B6 | Availability of therapy genes | new | cell or neighbourhood | high | medium | no |
| C1 | NCD with expression, phases | user | cell | high | medium | no |
| C2 | Order of genes | new | gene over cells | high | medium | no |
| C3 | Direction of the cell | new | cell | high | low | no |
| C4 | Space as time | new | distance bin | high | medium | modified |
| C5 | Cell cycle | new | cell group | low | high | modified (lean) |
| D1 | Tumor objects | user | layer of an object | high | medium | modified |
| D2 | NCD domains | new | spatial bin | medium | high | modified |
| D3 | Length scale | new | spatial bin | medium | high | modified |
| D4 | Interfaces | new | distance bin | medium | medium | doubtful |
| D5 | Sample-level summaries | new | sample | low | low | no |
| E1 | Dose-response curves | new | stress bin | medium | high | modified |
| E2 | Responders and non-responders | new | cell | high | low | no |
| E3 | Signals from neighbours | new | cell or neighbourhood | medium | medium | no |
| E4 | Kind of stress | new | cell or neighbourhood | medium | medium | no |
| E5 | Tumor against normal | new | cell type | medium | medium | doubtful |
| G1 | RNA granules | new | cell | medium | medium | no |
| G2 | Morphology | new | cell | medium | medium | no |
| G3 | Clones | new | clone | medium | low | no |
| H1 | Model without compartments | user | cell | high | medium | no |
| H2 | Atlases and cohorts | new | cell | high | low | no |
| H3 | Prediction from H&E | new | cell | low | low | no |
| H4 | Virtual stress | new | cell | medium | low | no |
| H5 | Bridge snRNA-seq to scRNA-seq | new | cell | medium | medium | no |
| I1 | Shared and cancer-specific | new | any | medium | high | direct (gene level) |
| I2 | Replication | new | any | medium | medium | direct (gene level) |
| J1 | Validation | new | gene | needed | high | direct |
| J2 | Resource | new | gene and cell type | low | high | direct (gene level) |

**Fit of the current scores** (added 2026-12-20, user). The last column says whether the scores developed so
far could succeed in the application, that is, show an informative signal. It is my assessment from the
results at hand; none of it is tested.

- The scores at hand and what is known about them:
  - *Gene baseline* (the fixed cytoplasm / nucleus split of a gene over all tumor cells of a sample). Well
    measured: tens of millions of transcripts per sample; it differs widely between genes (SD 0.7 to 0.8) and
    agrees between the samples (Spearman 0.82 to 0.84; `ncd_module_gene_baseline.md`, 13.1).
  - *Cell-wide lean* (the split over all genes of a cell). Reliable in one cell; it follows the nucleus share
    of the cell area (about -0.8), and its stress links vanish with cell geometry.
  - *Program score in one cell* (plain ratio, raw ratio, residual with gene baseline). Mostly the lean (74 to
    90 % of its reproducible part); 0.03 to 0.05 of split-half correlation remains beyond it
    (`ncd_diagnosis.md`, 3.7).
  - *Single gene in one cell.* A real ratio in under 1 % of the cells; the raw-ratio pattern of a gene is the
    pattern of which cells express it.
  - *Relative ratio of a program on pooled cells* (program against the rest of the panel; removes the lean).
    Clean in the null. Reliability above the null: 0.07 to 0.16 (median of the programs) in neighbourhoods
    of 20 cells and in 200 um tiles; 0.2 to 0.3 for about ten leading programs (RNA splicing, Translation,
    EMT, ER stress, TNFA / NFKB, mTORC1, Hypoxia, E2F targets), up to 0.59 in one sample
    (`ncd_pathway_exploration.md`, 12.3). It correlates with stress sources above the null (|rho| 0.1 to
    0.4), with a pattern that differs between the samples (its 12.5, 12.6).
- **Direct: the gene level (B4 fixed part, B2, J1, I1, I2, J2).** These use the gene baseline, the quantity
  that the residual scores subtract. The catalogue of the mean NCD per gene, its check against published
  fractionation data, its explanation by mRNA features, and its comparison between cancers and data sets
  need no new score. They say which genes are nuclear or cytoplasmic, not how cells differ. The variable
  part of B4 (variance beyond noise per gene) is not in reach for single genes.
- **Modified: a program over a large bin of cells (E1, C4, D1, D2, D3).** The modification is the unit: the
  relative ratio of counts pooled over a stress bin, a distance bin, a layer of the objects of one class, or
  a tile. A bin can hold thousands of cells, far more than a tile (median 82 to 227). Expected to work for
  the leading programs only, and per sample rather than shared. Limits:
  - D1 as a profile per class of objects, with the classes defined by something else (size, stroma
    contact). Classifying a single object by its own NCD profile needs a reliable score per object and
    layer; only large objects could give it.
  - D2 and D3 exist in a first form: the tile maps of the pathway analysis. Domains would be coarse (200 um).
  - Cell geometry changes along every one of these axes (rim, crowding). The relative ratio removes the
    lean of the cell, not a geometry effect that differs by gene.
- **Modified, other (B5, C5).** B5 takes the retained genes from the gene baseline and then compares the
  variability of nuclear and cytoplasmic counts; the score is used only to choose the genes. C5 uses the
  lean, which is reliable in one cell; the result is confounded with the size of nucleus and cell, which
  also change through the cycle.
- **Doubtful (B1, D4, E5).**
  - B1: a gene by bin matrix of the relative ratio. One gene has far fewer transcripts than a program. The
    first module search on units of 20 neighbours found few modules beyond the lean (BC 2 to 3, OC 1, CC
    0). Larger bins raise the reliability and lower the number of units; only the abundant genes (1319 in
    all three samples) are candidates.
  - D4: distance bins as in E1, but transcripts of neighbouring cells at a border count as cytoplasmic.
  - E5: cell types differ in geometry and in the lean as a whole (as CC differs from BC and OC), so a
    difference between tumor and normal cells is hard to read.
- **No: every application whose unit is the single cell (A1, A2, C1 to C3, E2 to E4, G1 to G3, H1 to H5), and
  B3, B6, D5.**
  - A1, A2: done. The substates are levels of the lean; their stress links are cell geometry.
  - C1 to C3: the phases need the nuclear and cytoplasmic level of a gene or program in one cell. With the
    current scores the combinations are set by where a few transcripts fell (the mirrors of the raw-ratio
    analysis).
  - E2: responders in single cells cannot be told from counting noise.
  - H1 and its dependants: the reliable target in one cell is the lean, and predicting the lean is
    predicting the cell geometry. The program-specific part is too noisy as a training target.
  - G2: the link of the lean to morphology is known and is geometry.
  - B3 and B6: a regulator against the NCD of a group in single cells would return the lean; one gene in
    one cell, or in a small neighbourhood, has too few transcripts.
- **Summary.** The current scores fit two corners: the gene over all cells (direct), and a leading program
  over a large bin of cells (with the bin as the modification). Together they cover the first steps of
  storyline S1 (1.11) and the dose-response curves. They do not fit any application that needs a state per
  cell, which includes the substates, the time reading and the model.

### 1.10 What the applications ask of the measurement

This is the bridge to sections 2 to 6.

- **Many applications do not need a score in one cell.** B1, B2, B4, C2, C4, D1 to D4 and E1 pool cells: over
  spatial bins, layers of an object, distance or stress bins. The diagnosis found the program-specific part
  too small in one cell. Pooled over 20 neighbours or a 200 um tile it is measurable for about ten programs
  (1.9); bins of thousands of cells along a stress axis or a layer of objects are untested.
- **Some need one cell.** A1, C1, C3, E2 and the model H1 with its dependants. For these the measurement has
  to stay close to expression (frameworks F1 and F2), or the model is trained on pooled units.
- **Every application needs the cell-wide lean and the geometry handled.** Pooling does not remove them: the
  rim of an object and a crowded region have their own cell shapes.
- **The unit decides the definition.** A measurement for a gene over a bin of cells can be a plain ratio of
  pooled counts. A measurement for a cell needs more. The choice of application comes first.

### 1.11 Possible storylines

Ways to combine the applications into one paper. The recommendation is my opinion.

- **S1. Genes, then tissue, then model** (recommended). B4 and B1 give the regulated genes and their groups
  (with B2, B3 for mechanism). D1 or D2 and E1 show the groups on the tissue and against stress. H1 carries
  the groups to snRNA-seq. Most steps use pooled units, so the story does not depend on a single-cell score.
- **S2. Time from a snapshot.** C1, C2, C4 with F2 as the definition: stress responses in tumor tissue have
  phases, seen as a lag between nucleus and cytoplasm in cells and in space. The most novel story if it
  holds; the risk is steady-state tissue and counting noise.
- **S3. Cell response.** A1, A2, E2, H1: substates and responders in single cells. Closest to the work so
  far and to the advisor's outline; it needs the single-cell score that has not been found.
- S1 and S2 can share the first steps (B4, J1) and be decided after them.
- The first steps of S1 (B4, B2, J1) and E1 are in reach of the current scores (1.9); S2 and S3 are not.

### 1.12 Open points of this section

- Which applications to keep, and which storyline. Not decided; for the user and the advisor.
- No order of work is set, and no feasibility check is planned for the applications.
- The literature for C3 (velocity from compartments), B5 (noise buffering) and B3 (export inhibitors) is not
  checked.

## 2. Why other frameworks

- The cytoplasmic-expression analysis gave substates shared by the samples, a link to tumor stress, and a
  pattern that the nucleus does not reproduce cell by cell.
- The advisor prefers nucleocytoplasmic discordance (NCD) as the story: a readout of how the cell responds
  to stress, and a target that can be predicted from snRNA-seq without circularity (outline
  `references/AIVC_ideas_2026-11-12.docx`).
- Four NCD scores were tried (`ncd_diagnosis.md`, 1.2). The best signal beyond expression and the lean is a moderate correlation
  of some programs with some stress sources. It needs grouped genes and pooled neighbours, and it is not
  shared by the samples.
- Question of the user (2026-12-06): is there a framework that is more exciting than compartment expression
  as a story, and still gives clear substates and a stronger link to stress? Expectation of the user: the
  score has to stay close to cytoplasmic expression to be strong, and be framed as an indicator of cellular
  activity. The diagnosis gives the same answer (`ncd_diagnosis.md`, 1.8).

## 3. Candidates kept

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
It is one definition for the applications of group C (1.4).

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
  CC 0; `old/ncd_module_exploration_archive.md`). Class sizes on the panel are not counted yet.

## 4. Candidates dropped or deferred (user, 2026-12-06)

| Candidate | Idea | Decision |
|---|---|---|
| F4. Organisation of cytoplasmic RNA | Cell-wide scores from the transcript coordinates: condensation (share of cytoplasmic transcripts in granules), radial position, polarity toward the nearest stroma, vessel or immune cell | Dropped: a different story |
| F5. Stress gradients | Cells ordered along an environmental axis and binned; counts pooled within a bin; a score drawn as a curve | Deferred: it gives no substates. It may later serve to show a link found with F1 or F3. As an application it is E1 (1.6) |
| The lean as an activity score | | Not recommended: it follows the nucleus share of the cell area, and its stress links vanish with cell geometry |
| Pooling neighbours for program ratios | | Not recommended: reliability about 0.1 at 20 cells, and the spatial pattern is built in |

## 5. Comparison of the kept candidates

| | Close to cytoplasmic expression | Reliable in one cell | Gives substates | NCD story | Main risk |
|---|---|---|---|---|---|
| F1 given the nucleus | yes | expected | expected | the layer the nucleus does not explain | "it is cytoplasmic expression" |
| F2 state discordance | yes | partly | by construction | strong, with a time reading | noise in the classes |
| F3 gene classes | no | unknown | unknown | strongest | may fail like the programs |

## 6. Feasibility checks (order agreed 2026-12-06; not started)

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

## 7. Open points

- The applications of section 1: which to keep and which storyline (1.12). The choice comes before the
  choice of a framework, because the unit of the application decides the definition (1.10).
- F1 was taken up (user, 2026-12-24) and closed after its step 0 (user, 2026-12-25); record in
  `ncd_conditional_exploration.md`. Result: gene by gene the score is cytoplasmic expression; the nuclear
  state explains 23 to 41 % of the first ten cytoplasmic components; the rest are the same programs at
  lower reliability plus the border signal; the tissue pattern sits in the nuclear part. The statements on
  F1 in section 3 ("why it stays strong", "existing support") were written before this result.
- F2 was not run. It is weakened by the same result: its program-level residual has a reliability of 0.2
  to 0.6 in one cell, little tissue structure, and holds transcription that the measured nucleus missed.
- For the next framework: the pooled nuclear state holds much more of the cytoplasmic state than the
  comparison on the 634 genes showed (its section 6.3).
- F3 and the cell-baseline task of the NCD module analysis: not started.

## Log

- 2026-12-06: document created. Five candidates brainstormed. User: F4 dropped (different story), F5 deferred
  (no substates); F1 and F2 are the first feasibility check, F3 a short reliability check.
- 2026-12-16: the advisor wants neither a new framework nor the cell-baseline task for now. A diagnosis of
  the NCD framework and the advisor's diagnostic check were written into this document as its sections 1
  and 2.
- 2026-12-16: split (user). The diagnosis and the diagnostic check moved to `ncd_diagnosis.md`; this
  document holds the frameworks again, renumbered 1 to 5.
- 2026-12-20: section 1 added (user): the big picture, applications of a proper NCD measurement. Four ideas
  of the user (B1 gene groups, C1 NCD with expression, D1 tumor objects, H1 model for data without
  compartments) and 29 added in the brainstorm, in groups A to E and G to J; what they ask of the
  measurement (1.10) and three possible storylines (1.11). Ideas only; nothing chosen. The framework
  sections are renumbered 2 to 7. Title changed to cover both parts.
- 2026-12-20: fit of the current scores added to 1.9 (user): a column in the overview and the reasons below
  it. My assessment, not tested: direct at the gene level (gene baseline: B4 fixed part, B2, J1, I1, I2, J2);
  with modification for a leading program over a large bin of cells (E1, C4, D1, D2, D3) and for B5, C5;
  doubtful for B1, D4, E5; no for every application whose unit is the single cell.
- 2026-12-24: F1 taken up by the user, with F2 as the program-level reading of the same decomposition.
  Definition, derivation and steps in `ncd_conditional_exploration.md`; the open points of F1 and F2 in
  section 7 are settled there.
- 2026-12-25: F1 closed by the user after step 0 of `ncd_conditional_exploration.md` (no gain over
  cytoplasmic expression for subtyping; reasons in its section 6). F2 not run and weakened by the same
  result. F3 not started.
- 2026-12-25: project folder reorganised around NCD (user). `code/1_exploration/` is now `code/3_ncd/` and `output/1_exploration/` is now `output/3_ncd/`, one subfolder per analysis; the paths in this document are updated, the earlier Log entries keep the paths of their time. Old-to-new path map: `plans/README.md`.
