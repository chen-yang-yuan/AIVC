"""Diagnostic check of the NCD framework, step 0: representative genes per sample and category
(plans/ncd_diagnosis.md, section 2.2).

Samples OC and CC, each on its own. Categories: the labels "Interferon" and "Differentiation / stress (EMP1, MXD1)"
of the raw-ratio annotation (depth version). A gene qualifies in a sample if
  1. it is a marker shifted to the cytoplasm of the label (markers_<label>.csv, direction "up"),
  2. it belongs to the pathway (PATHWAYS below),
  3. it has at least MIN_PER_CELL transcripts per tumor cell in the sample.
The qualifying genes are ranked by the strength of the marker in the sample: mean L in the cells of the label of
that sample minus mean L in its other tumor cells (L = log2 raw ratio with the rules of the raw-ratio analysis,
0 for a pair without transcripts). The first SET_SIZE are the gene set, the first N_SINGLE are drawn one by one.

Run from this folder:  python 0_genes.py        (local, about 1 min; step 0 of the check)
Writes output/1_exploration/ncd/diagnostic/0_genes/: candidates.csv, gene_sets.csv, summary.txt.
Reads only: the count matrices, the label and marker tables of raw_ratio/5_annotation/depth/, the programs of the
pathway analysis and the curated programs of subtype_utils.
"""
import os
import shutil
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "module", "shared"))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
import residual_utils as ru          # noqa: E402
import subtype_utils as su           # noqa: E402

SAMPLES = ["Xenium_5K_OC", "Xenium_5K_CC"]
MIN_PER_CELL = 0.02      # transcripts per tumor cell in the sample
SET_SIZE = 8             # genes of a gene set (at most)
SET_MIN = 5              # fewer qualifying genes are reported, the set is not filled up
N_SINGLE = 3             # genes drawn one by one

NCD = os.path.join(ru.ROOT, "output", "1_exploration", "ncd")
ANNOTATION = os.path.join(NCD, "raw_ratio", "5_annotation", "depth")
PROGRAM_GENES = os.path.join(NCD, "pathway", "0_programs", "program_genes.csv")
OUT = os.path.join(NCD, "diagnostic", "0_genes") + os.sep

# category -> label of the raw-ratio annotation, its marker table, and the gene sets that define the pathway
# ("pathway": programs of the pathway analysis; "curated": programs of subtype_utils.CURATED_PROGRAMS)
CATEGORIES = {
    "interferon": {
        "label": "Interferon",
        "markers": "markers_interferon.csv",
        "pathway": ["Interferon response"],
        "curated": ["Interferon"],
    },
    "differentiation_stress": {
        "label": "Differentiation / stress (EMP1, MXD1)",
        "markers": "markers_differentiation_stress_emp1_mxd1.csv",
        "pathway": ["p53 pathway", "TNFA signalling via NFKB", "Heat shock", "Apoptosis", "Hypoxia"],
        "curated": ["Stress response"],
    },
}


def pathway_membership():
    """gene -> list of the gene sets it belongs to, as 'pathway: <name>' or 'curated: <name>'."""
    pg = pd.read_csv(PROGRAM_GENES)
    pathway = {p: set(g["gene"].astype(str)) for p, g in pg.groupby("program")}
    curated = {p: set(map(str, genes)) for p, genes in su.CURATED_PROGRAMS.items()}
    for spec in CATEGORIES.values():
        missing = [p for p in spec["pathway"] if p not in pathway] + [p for p in spec["curated"] if p not in curated]
        assert not missing, f"gene sets not found: {missing}"
    return pathway, curated


def main():
    if os.path.isdir(OUT):
        shutil.rmtree(OUT)
    os.makedirs(OUT)
    pathway, curated = pathway_membership()
    labels = pd.read_csv(os.path.join(ANNOTATION, "annotation", "cell_substates.csv.gz"),
                         usecols=["sample", "cell_id", "label"], dtype=str)

    rows, lines = [], []
    lines.append("Diagnostic check, step 0: representative genes (plans/ncd_diagnosis.md, 2.2)")
    lines.append(f"Rule: cytoplasm-shifted marker of the label (raw ratio, depth), in the pathway, at least "
                 f"{MIN_PER_CELL} transcripts per tumor cell; ranked by marker strength in the sample; "
                 f"first {SET_SIZE} = gene set, first {N_SINGLE} drawn singly.")
    for sample in SAMPLES:
        s = ru.short(sample)
        Xc, Xn, cells, genes = ru.load_counts(sample)
        pos = {g: i for i, g in enumerate(genes)}
        base = ru.gene_baseline(Xc, Xn)      # per gene: transcripts per cell (per_cell), cytoplasmic share (pi)
        lab = labels[labels["sample"] == s].set_index("cell_id")["label"].reindex(cells)
        assert not lab.isna().any(), f"{s}: a cell of the analysis has no label of the raw-ratio annotation"
        lines.append("")
        lines.append(f"== {s}: {len(cells)} tumor cells with a nuclear transcript ==")
        for cat, spec in CATEGORIES.items():
            in_label = (lab.values == spec["label"])
            n_label = int(in_label.sum())
            m = pd.read_csv(os.path.join(ANNOTATION, "markers", spec["markers"]))
            m = m[m["direction"] == "up"].reset_index(drop=True)
            table = []
            for rank, r in m.iterrows():
                g = str(r["gene"])
                member = [f"pathway: {p}" for p in spec["pathway"] if g in pathway[p]] + \
                         [f"curated: {p}" for p in spec["curated"] if g in curated[p]]
                j = pos[g]
                c = np.asarray(Xc[:, j].todense()).ravel()
                n = np.asarray(Xn[:, j].todense()).ravel()
                L, _ = ru.plain_ratio(c, n)
                t = c + n
                table.append({
                    "sample": s, "category": cat, "gene": g, "marker_rank": rank + 1,
                    "marker_shift_pooled": float(r["specific_shift"]),
                    "in_pathway": bool(member), "gene_sets": "; ".join(member),
                    "per_cell": float(base["per_cell"].values[j]), "detection_rate": float((t > 0).mean()),
                    "pi_g": float(base["pi"].values[j]),
                    "mean_L_label": float(L[in_label].mean()), "mean_L_other": float(L[~in_label].mean()),
                    "strength": float(L[in_label].mean() - L[~in_label].mean()),
                    "detection_label": float((t[in_label] > 0).mean()),
                    "detection_other": float((t[~in_label] > 0).mean()),
                })
            table = pd.DataFrame(table)
            table["abundant"] = table["per_cell"] >= MIN_PER_CELL
            table["qualifies"] = table["in_pathway"] & table["abundant"]
            order = table[table["qualifies"]].sort_values("strength", ascending=False).index
            table["rank_in_sample"] = np.nan
            table.loc[order, "rank_in_sample"] = np.arange(1, len(order) + 1)
            table["selected"] = table["rank_in_sample"] <= SET_SIZE
            table["drawn_singly"] = table["rank_in_sample"] <= N_SINGLE
            rows.append(table)

            sel = table[table["selected"]].sort_values("rank_in_sample")
            lines.append("")
            lines.append(f"-- {s}, {cat}: label '{spec['label']}', {n_label} cells "
                         f"({100 * n_label / len(cells):.2f} % of the tumor cells) --")
            lines.append(f"markers shifted to the cytoplasm: {len(table)}; in the pathway: {int(table['in_pathway'].sum())}; "
                         f"of them with at least {MIN_PER_CELL} per cell: {int(table['qualifies'].sum())}")
            if len(sel) < SET_MIN:
                lines.append(f"NOTE: only {len(sel)} qualifying genes (fewer than {SET_MIN}); the set is not filled up")
            lines.append(sel[["rank_in_sample", "gene", "marker_rank", "strength", "per_cell", "detection_rate", "pi_g",
                              "detection_label", "detection_other", "drawn_singly", "gene_sets"]]
                         .to_string(index=False, float_format=lambda x: f"{x:.3f}"))
            out = table[table["in_pathway"] & ~table["abundant"]]
            if len(out):
                lines.append("in the pathway, below the threshold: " +
                             ", ".join(f"{g} ({p:.3f})" for g, p in zip(out["gene"], out["per_cell"])))
            more = table[table["qualifies"] & ~table["selected"]].sort_values("rank_in_sample")
            if len(more):
                lines.append("qualifying, not selected (rank above the set size): " + ", ".join(more["gene"]))

    cand = pd.concat(rows, ignore_index=True)
    cand.to_csv(OUT + "candidates.csv", index=False)
    sets = cand[cand["selected"]].sort_values(["sample", "category", "rank_in_sample"])
    sets = sets[["sample", "category", "rank_in_sample", "gene", "drawn_singly", "strength", "per_cell", "pi_g"]].copy()
    sets["rank_in_sample"] = sets["rank_in_sample"].astype(int)
    sets.to_csv(OUT + "gene_sets.csv", index=False)
    with open(OUT + "summary.txt", "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
