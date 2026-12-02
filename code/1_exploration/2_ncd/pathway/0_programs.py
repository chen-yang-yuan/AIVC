"""Pathway-level NCD analysis, step 0: the gene programs (plans/ncd_pathway_exploration.md, sections 3 and 7).

The programs are defined from the panel before any count or stress score is read. A program is the union of its
components (MSigDB sets or local gene lists, table PROGRAMS below) restricted to the protein-coding panel genes
(ncd_ratio_utils.coding_genes, 4972 genes). Programs may overlap; the overlap is reported, not removed. The same
list is used in the three samples.

Labels of a program (user, 2026-11-27)
  tier       primary, or secondary = sparse secondary check. A secondary program is the small core set of a primary
             program (name of the primary + " (compact)") and is a subset of it.
  category   one of nine functional categories (CATEGORIES).
  function   one line on what the genes do.
Statistics that would count a gene twice (programs per gene, genes in no other program, largest overlaps) are
computed on the primary programs.

Sources
  MSigDB release pathway_utils.MSIGDB_RELEASE, symbol GMT files of the collections h.all (Hallmark),
  c2.cp.reactome and c5.go.bp, and the symbol remapping file of the release, downloaded once from the public Broad
  release folder and cached in 0_programs/msigdb/ (a re-run keeps the cache, so the network is needed only the
  first time).
  data/_utils/SG_markers.xlsx: stress-granule markers, rule of the sg_markers stress axis (fraction above 0.4).
  stress_utils.HSP11: the heat shock genes of the heat_shock stress axis (3 of the 11 are on the panel).

Run from this folder (AIVC-env, a few seconds; the first run needs the network):  python 0_programs.py
Output: output/1_exploration/ncd/pathway/0_programs/ (emptied first, except msigdb/)
  programs.gmt                 program, description (tier | category | function), panel genes; read by the later steps
  programs.csv                 one row per program: tier, primary program, category, function, components, sizes
  components.csv               every component: size in the source and on the panel
  program_genes.csv            long table: program, gene, components that contribute the gene
  jaccard.csv                  programs x programs Jaccard index of the panel genes (all programs)
  overlap_pairs.csv            all pairs of programs with shared genes, sorted by Jaccard; nested = compact and its primary
  gene_membership.csv          every panel gene: number and names of its primary programs, its secondary programs
  shared_with_signatures.csv   programs x expression-based stress signatures: number and names of shared genes
  symbol_remap.csv             panel genes that MSigDB lists under a newer symbol (applied before the restriction)
  check_against_utils.csv      components also in data/_utils/all_pathways_filtered.gmt: panel genes here and there
  summary.txt
  program_table.png, program_sizes.png, program_overlap.png, gene_membership.png   (300 dpi)
"""
import argparse
import os
import shutil
import time
import urllib.request
import warnings

warnings.filterwarnings("ignore")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch, Rectangle

import pathway_utils as pu
import ncd_ratio_utils as nr
import stress_utils as st

STEP = "0_programs"
COLLECTIONS = ["h.all", "c2.cp.reactome", "c5.go.bp"]
H, R, G = "HALLMARK_", "REACTOME_", "GOBP_"
N_PRIMARY, N_SECONDARY = 46, 4
CATEGORIES, CATEGORY_COLORS = pu.CATEGORIES, pu.CATEGORY_COLORS

# (program, category index, function, components). A program is the union of its components on the panel.
PRIMARY = [
    ("E2F targets", 0, "cell-cycle genes switched on by E2F: DNA replication and S phase", [H + "E2F_TARGETS"]),
    ("G2M checkpoint", 0, "progression through G2 and entry into mitosis", [H + "G2M_CHECKPOINT"]),
    ("Mitotic spindle", 0, "assembly of the mitotic spindle, microtubules and cytoskeleton in division", [H + "MITOTIC_SPINDLE"]),
    ("MYC targets", 0, "genes activated by MYC: growth, ribosome and RNA production", [H + "MYC_TARGETS_V1", H + "MYC_TARGETS_V2"]),
    ("DNA repair", 0, "repair of DNA damage", [H + "DNA_REPAIR"]),
    ("p53 pathway", 0, "p53 signalling and its targets: arrest and death after damage", [H + "P53_PATHWAY"]),
    ("Apoptosis", 0, "programmed cell death, caspase pathway", [H + "APOPTOSIS"]),
    ("mTORC1 signalling", 1, "genes up on mTORC1 activation: nutrient sensing and growth", [H + "MTORC1_SIGNALING"]),
    ("PI3K/AKT/mTOR signalling", 1, "PI3K, AKT and mTOR growth and survival pathway", [H + "PI3K_AKT_MTOR_SIGNALING"]),
    ("KRAS signalling up", 1, "genes up on KRAS activation", [H + "KRAS_SIGNALING_UP"]),
    ("TGF-beta signalling", 1, "genes up in response to TGF-beta", [H + "TGF_BETA_SIGNALING"]),
    ("WNT / Notch / Hedgehog", 1, "developmental pathways WNT / beta-catenin, Notch and Hedgehog",
     [H + "WNT_BETA_CATENIN_SIGNALING", H + "NOTCH_SIGNALING", H + "HEDGEHOG_SIGNALING"]),
    ("Stress-activated MAPK cascade", 1, "kinase cascades switched on by stress, JNK in the first place",
     [G + "STRESS_ACTIVATED_PROTEIN_KINASE_SIGNALING_CASCADE", G + "JNK_CASCADE"]),
    ("Estrogen response", 2, "genes of the early and late response to estrogen",
     [H + "ESTROGEN_RESPONSE_EARLY", H + "ESTROGEN_RESPONSE_LATE"]),
    ("Androgen response", 2, "genes of the response to androgens", [H + "ANDROGEN_RESPONSE"]),
    ("IL2/STAT5 signalling", 3, "genes up on IL2 stimulation through STAT5", [H + "IL2_STAT5_SIGNALING"]),
    ("IL6/JAK/STAT3 signalling", 3, "genes up on IL6 stimulation through JAK and STAT3", [H + "IL6_JAK_STAT3_SIGNALING"]),
    ("TNFA signalling via NFKB", 3, "genes induced by TNF through NF-kB", [H + "TNFA_SIGNALING_VIA_NFKB"]),
    ("Inflammatory response", 3, "genes of the inflammatory response", [H + "INFLAMMATORY_RESPONSE"]),
    ("Interferon response", 3, "genes induced by interferon alpha and gamma",
     [H + "INTERFERON_ALPHA_RESPONSE", H + "INTERFERON_GAMMA_RESPONSE"]),
    ("Complement", 3, "complement system", [H + "COMPLEMENT"]),
    ("MHC class I antigen presentation", 3, "processing of antigen by ubiquitination and the proteasome and presentation on MHC class I",
     [R + "CLASS_I_MHC_MEDIATED_ANTIGEN_PROCESSING_PRESENTATION"]),
    ("Hypoxia", 4, "genes induced by low oxygen, mostly HIF targets", [H + "HYPOXIA"]),
    ("Oxidative stress", 4, "response to reactive oxygen species and oxidative damage",
     [H + "REACTIVE_OXYGEN_SPECIES_PATHWAY", G + "RESPONSE_TO_OXIDATIVE_STRESS"]),
    ("ER stress", 4, "unfolded protein response and response to stress of the endoplasmic reticulum",
     [H + "UNFOLDED_PROTEIN_RESPONSE", G + "RESPONSE_TO_ENDOPLASMIC_RETICULUM_STRESS"]),
    ("UV response up", 4, "genes up after UV radiation", [H + "UV_RESPONSE_UP"]),
    ("UV response down", 4, "genes down after UV radiation", [H + "UV_RESPONSE_DN"]),
    ("Heat shock", 4, "response to heat: heat shock proteins, chaperones, HSF1 pathway",
     ["HSP11", R + "CELLULAR_RESPONSE_TO_HEAT_STRESS", G + "RESPONSE_TO_HEAT"]),
    ("Stress-granule markers", 4, "transcripts enriched in stress granules (gene list of the sg_markers stress axis)", ["SG_MARKERS"]),
    ("Glycolysis", 5, "glycolysis and gluconeogenesis", [H + "GLYCOLYSIS"]),
    ("Oxidative phosphorylation", 5, "mitochondrial respiratory chain and ATP synthesis", [H + "OXIDATIVE_PHOSPHORYLATION"]),
    ("Fatty acid metabolism", 5, "breakdown and synthesis of fatty acids", [H + "FATTY_ACID_METABOLISM"]),
    ("Cholesterol homeostasis", 5, "cholesterol synthesis and uptake", [H + "CHOLESTEROL_HOMEOSTASIS"]),
    ("Adipogenesis", 5, "lipid storage and adipocyte differentiation genes", [H + "ADIPOGENESIS"]),
    ("Xenobiotic metabolism", 5, "detoxification of drugs and foreign compounds", [H + "XENOBIOTIC_METABOLISM"]),
    ("EMT", 6, "epithelial-mesenchymal transition: matrix, adhesion and migration genes", [H + "EPITHELIAL_MESENCHYMAL_TRANSITION"]),
    ("Apical junction / surface", 6, "cell-cell junctions and apical surface of epithelial cells",
     [H + "APICAL_JUNCTION", H + "APICAL_SURFACE"]),
    ("Angiogenesis", 6, "formation and sprouting of blood vessels", [H + "ANGIOGENESIS", G + "SPROUTING_ANGIOGENESIS"]),
    ("RNA splicing", 7, "splicing of pre-mRNA, spliceosome", [G + "RNA_SPLICING"]),
    ("mRNA catabolism", 7, "degradation of mRNA: decay, deadenylation, nonsense-mediated decay", [G + "MRNA_CATABOLIC_PROCESS"]),
    ("RNA localisation", 7, "transport and positioning of RNA, nuclear export included", [G + "RNA_LOCALIZATION"]),
    ("Ribosome biogenesis", 7, "production of ribosomes: rRNA processing and assembly", [G + "RIBOSOME_BIOGENESIS"]),
    ("Translation", 7, "protein synthesis and its regulation: initiation, elongation, translational control",
     [R + "TRANSLATION", G + "REGULATION_OF_TRANSLATION"]),
    ("Protein secretion", 8, "secretory pathway: ER, Golgi and vesicle transport", [H + "PROTEIN_SECRETION"]),
    ("Macroautophagy", 8, "autophagosome formation and lysosomal degradation", [G + "MACROAUTOPHAGY"]),
    ("Proteasomal degradation", 8, "ubiquitin-dependent protein degradation by the proteasome",
     [G + "PROTEASOME_MEDIATED_UBIQUITIN_DEPENDENT_PROTEIN_CATABOLIC_PROCESS"]),
]
# sparse secondary checks: primary program -> (function of the compact program, components)
SECONDARY = {
    "Stress-activated MAPK cascade": ("core set: the GO term 'stress-activated protein kinase signalling cascade' alone",
                                      [G + "STRESS_ACTIVATED_PROTEIN_KINASE_SIGNALING_CASCADE"]),
    "Heat shock": ("core set: the heat shock protein genes of the heat_shock stress axis (HSP11)", ["HSP11"]),
    "Angiogenesis": ("core set: the Hallmark angiogenesis genes alone", [H + "ANGIOGENESIS"]),
    "Translation": ("core set: the Reactome translation machinery alone", [R + "TRANSLATION"]),
}
# Expression-based stress signatures (stress_utils, 6_stress_substates.ipynb) for the table of shared genes
SIGNATURES = {"hypoxia": H + "HYPOXIA", "tnfa_nfkb": H + "TNFA_SIGNALING_VIA_NFKB", "ifng": H + "INTERFERON_GAMMA_RESPONSE"}


def program_table():
    """All programs in display order: by category, a secondary program right after its primary."""
    rows = []
    for name, ci, function, comps in sorted(PRIMARY, key=lambda r: r[1]):   # stable: order of PRIMARY within a category
        rows.append({"program": name, "tier": "primary", "primary_program": "", "category": CATEGORIES[ci],
                     "function": function, "components": comps})
        if name in SECONDARY:
            f2, c2 = SECONDARY[name]
            rows.append({"program": name + " (compact)", "tier": "secondary", "primary_program": name,
                         "category": CATEGORIES[ci], "function": f2, "components": c2})
    t = pd.DataFrame(rows)
    assert (t["tier"] == "primary").sum() == N_PRIMARY and (t["tier"] == "secondary").sum() == N_SECONDARY
    assert t["program"].is_unique and set(SECONDARY) <= set(t["program"])
    return t


def download(url, path):
    print(f"  download {url}", flush=True)
    req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
    with urllib.request.urlopen(req, timeout=120) as r, open(path + ".part", "wb") as f:
        f.write(r.read())
    os.replace(path + ".part", path)


def fetch_msigdb(cache):
    """The three collections of the fixed release: set name -> genes. Downloaded into `cache` if not there."""
    os.makedirs(cache, exist_ok=True)
    sets, origin = {}, {}
    for coll in COLLECTIONS:
        path = os.path.join(cache, f"{coll}.v{pu.MSIGDB_RELEASE}.symbols.gmt")
        if not os.path.exists(path):
            download(pu.MSIGDB_URL.format(rel=pu.MSIGDB_RELEASE, coll=coll), path)
        for name, (_, genes) in pu.read_gmt(path).items():
            sets[name] = genes
            origin[name] = coll
    return sets, origin


def symbol_remap(cache, panel, universe):
    """Panel symbols that MSigDB lists under a newer symbol: panel gene -> MSigDB symbol.
    The panel keeps the symbols of the 10x panel; the release uses the current HGNC symbols (DDX58 is RIGI there).
    The remapping file of the release (alias -> current symbol) is applied to the panel genes that are in no set
    of the three collections under their own name, if the current symbol is in a set and is not itself a panel gene."""
    path = os.path.join(cache, f"Human_Gene_Symbol_with_Remapping_MSigDB.v{pu.MSIGDB_RELEASE}.chip")
    if not os.path.exists(path):
        download(pu.MSIGDB_CHIP_URL.format(rel=pu.MSIGDB_RELEASE), path)
    chip = pd.read_csv(path, sep="\t", usecols=[0, 1], dtype=str).dropna()
    current = dict(zip(chip.iloc[:, 0], chip.iloc[:, 1]))
    panel_set = set(panel)
    remap = {}
    for g in panel:
        new = current.get(g, g)
        if g not in universe and new != g and new in universe and new not in panel_set:
            remap[g] = new
    assert len(set(remap.values())) == len(remap), "two panel genes map to one MSigDB symbol"
    return remap


def sg_markers():
    """Stress-granule markers by the rule of the sg_markers stress axis (fraction above 0.4, on the 5001-gene panel)."""
    panel = set(np.load(pu.UTILS_PATH + "shared_genes.npy", allow_pickle=True).astype(str))
    t = pd.read_excel(pu.UTILS_PATH + "SG_markers.xlsx")
    genes = [g for g in t[t["Fraction of RNA molecules in SGs"] > 0.4]["gene"].astype(str) if g in panel]
    assert len(genes) == 129, f"{len(genes)} stress-granule markers on the panel, 129 expected"
    return genes


def main():
    argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    t0 = time.time()
    out = pu.step_dir(STEP)
    cache = out + "msigdb/"
    if os.path.isdir(out):
        for f in os.listdir(out):
            if f != "msigdb":
                p = os.path.join(out, f)
                shutil.rmtree(p) if os.path.isdir(p) else os.remove(p)
    os.makedirs(out, exist_ok=True)

    panel = [str(g) for g in nr.coding_genes()]
    panel_set = set(panel)
    msig, origin = fetch_msigdb(cache)
    universe = set().union(*[set(v) for v in msig.values()])
    remap = symbol_remap(cache, panel, universe)            # panel gene -> newer symbol used by MSigDB
    to_panel = {new: old for old, new in remap.items()}
    msig = {k: [to_panel.get(g, g) for g in v] for k, v in msig.items()}   # sets in the symbols of the panel
    pd.DataFrame({"panel_gene": list(remap), "msigdb_symbol": list(remap.values())}).to_csv(out + "symbol_remap.csv", index=False)
    local = {"SG_MARKERS": sg_markers(), "HSP11": list(st.HSP11)}
    source = {**msig, **local}
    programs = program_table()
    all_comps = sorted({c for comps in programs["components"] for c in comps})
    missing = [c for c in all_comps if c not in source]
    assert not missing, f"sets not in MSigDB {pu.MSIGDB_RELEASE}: {missing}"

    # members
    members, long_rows, n_source = {}, [], []
    for _, r in programs.iterrows():
        by_gene = {}
        for c in r["components"]:
            for g in source[c]:
                if g in panel_set:
                    by_gene.setdefault(g, []).append(c)
        genes = [g for g in panel if g in by_gene]          # panel order
        members[r["program"]] = genes
        n_source.append(len(set().union(*[set(source[c]) for c in r["components"]])))
        long_rows += [{"program": r["program"], "tier": r["tier"], "gene": g, "components": ";".join(by_gene[g])} for g in genes]
    names = list(programs["program"])
    sets = {p: set(members[p]) for p in names}
    primary = list(programs.loc[programs["tier"] == "primary", "program"])
    secondary = list(programs.loc[programs["tier"] == "secondary", "program"])
    parent = dict(zip(programs["program"], programs["primary_program"]))
    for p in secondary:
        assert sets[p] <= sets[parent[p]], f"{p} is not a subset of {parent[p]}"

    membership = pd.DataFrame({"gene": panel})
    membership["n_primary_programs"] = [sum(g in sets[p] for p in primary) for g in panel]
    membership["primary_programs"] = ["; ".join(p for p in primary if g in sets[p]) for g in panel]
    membership["secondary_programs"] = ["; ".join(p for p in secondary if g in sets[p]) for g in panel]
    once = set(membership.loc[membership["n_primary_programs"] == 1, "gene"])

    programs["genes_in_source"] = n_source
    programs["panel_genes"] = [len(sets[p]) for p in names]
    programs["share_on_panel"] = (programs["panel_genes"] / programs["genes_in_source"]).round(3)
    programs["genes_in_no_other_primary"] = [len(sets[p] & once) if t == "primary" else np.nan
                                             for p, t in zip(names, programs["tier"])]
    programs["share_of_primary"] = [round(len(sets[p]) / len(sets[parent[p]]), 3) if parent[p] else np.nan for p in names]
    programs["below_30_genes"] = programs["panel_genes"] < pu.MIN_PANEL_GENES
    components_text = programs["components"].map(" + ".join)

    comp_rows = [{"component": c, "collection": origin.get(c, "local"), "genes_in_source": len(set(source[c])),
                  "panel_genes": len(set(source[c]) & panel_set),
                  "programs": "; ".join(p for p, cs in zip(names, programs["components"]) if c in cs)} for c in all_comps]

    # overlap
    n = len(names)
    J = np.eye(n)
    pair_rows = []
    for i in range(n):
        for j in range(i + 1, n):
            a, b = sets[names[i]], sets[names[j]]
            inter = len(a & b)
            J[i, j] = J[j, i] = inter / len(a | b)
            if inter:
                tiers = {programs["tier"][i], programs["tier"][j]}
                pair_rows.append({"program_a": names[i], "program_b": names[j], "genes_a": len(a), "genes_b": len(b),
                                  "shared": inter, "jaccard": round(J[i, j], 4),
                                  "share_of_smaller": round(inter / min(len(a), len(b)), 3),
                                  "both_primary": tiers == {"primary"},
                                  "nested": parent[names[i]] == names[j] or parent[names[j]] == names[i]})
    pairs = pd.DataFrame(pair_rows).sort_values(["jaccard", "shared"], ascending=False)

    # genes shared with the expression-based stress signatures (gene lists as the stress analysis used them)
    hallmark_utils = pu.read_gmt(pu.UTILS_PATH + "hallmark_pathways_filtered.gmt")
    sig = {k: [g for g in hallmark_utils[v][1] if g in panel_set] for k, v in SIGNATURES.items()}
    sig["heat_shock"] = [g for g in st.HSP11 if g in panel_set]
    sig["sg_markers"] = [g for g in local["SG_MARKERS"] if g in panel_set]
    sig["hypoxia_tf"] = [g for g in st.HYPOXIA_TF8 if g in panel_set]
    sig_order = ["hypoxia", "heat_shock", "tnfa_nfkb", "ifng", "sg_markers", "hypoxia_tf"]
    shared_rows = []
    for p, tier in zip(names, programs["tier"]):
        for s in sig_order:
            both = [g for g in sig[s] if g in sets[p]]
            shared_rows.append({"program": p, "tier": tier, "signature": s, "signature_genes": len(sig[s]),
                                "program_genes": len(sets[p]), "shared": len(both),
                                "share_of_program": round(len(both) / len(sets[p]), 3),
                                "share_of_signature": round(len(both) / len(sig[s]), 3), "shared_genes": ";".join(both)})
    shared = pd.DataFrame(shared_rows)

    # cross-check with the sets of data/_utils (built with msigdbr, restricted to the 5001-gene panel)
    utils = pu.read_gmt(pu.UTILS_PATH + "all_pathways_filtered.gmt")
    check_rows = []
    for c in all_comps:
        if c in utils:
            here, there = set(source[c]) & panel_set, set(utils[c][1]) & panel_set
            check_rows.append({"component": c, "panel_genes_here": len(here), "panel_genes_utils": len(there),
                               "shared": len(here & there), "only_here": ";".join(sorted(here - there)),
                               "only_utils": ";".join(sorted(there - here))})
    check = pd.DataFrame(check_rows)

    # write
    table = programs.drop(columns="components")
    table.insert(5, "components", components_text)
    with open(out + "programs.gmt", "w") as f:
        for _, r in table.iterrows():
            f.write("\t".join([r["program"], f"{r['tier']} | {r['category']} | {r['function']}"] + members[r["program"]]) + "\n")
    table.to_csv(out + "programs.csv", index=False)
    pd.DataFrame(comp_rows).to_csv(out + "components.csv", index=False)
    pd.DataFrame(long_rows).to_csv(out + "program_genes.csv", index=False)
    pd.DataFrame(J, index=names, columns=names).round(4).to_csv(out + "jaccard.csv")
    pairs.to_csv(out + "overlap_pairs.csv", index=False)
    membership.to_csv(out + "gene_membership.csv", index=False)
    shared.to_csv(out + "shared_with_signatures.csv", index=False)
    check.to_csv(out + "check_against_utils.csv", index=False)

    figures(out, table, J, names, membership)

    # summary
    prim = table[table["tier"] == "primary"]
    in_any = int((membership["n_primary_programs"] > 0).sum())
    lines = [f"Pathway-level NCD analysis, step 0: gene programs ({time.strftime('%Y-%m-%d')})",
             f"MSigDB release {pu.MSIGDB_RELEASE}; panel: {len(panel)} protein-coding genes; {len(remap)} panel genes matched "
             f"through a newer symbol (symbol_remap.csv)",
             f"Programs: {n} = {len(primary)} primary + {len(secondary)} secondary (sparse secondary checks)",
             f"Primary programs, panel genes: min {prim['panel_genes'].min()}, median {int(prim['panel_genes'].median())}, "
             f"max {prim['panel_genes'].max()}; below 50 genes: "
             + "; ".join(f"{r['program']} ({r['panel_genes']})" for _, r in prim[prim["panel_genes"] < 50].sort_values("panel_genes").iterrows()),
             f"Panel genes in at least one primary program: {in_any} ({in_any / len(panel):.1%}); in two or more: "
             f"{int((membership['n_primary_programs'] > 1).sum())}; largest number of primary programs for one gene: "
             f"{membership['n_primary_programs'].max()}",
             "", "Primary programs by category (panel genes, genes in the source sets, genes in no other primary program; function):"]
    for c in CATEGORIES:
        lines.append(f"  {c}")
        for _, r in prim[prim["category"] == c].iterrows():
            lines.append(f"    {r['program']:<34}{r['panel_genes']:>5}{r['genes_in_source']:>6}{int(r['genes_in_no_other_primary']):>5}   {r['function']}")
    lines += ["", "Secondary programs, sparse secondary checks (panel genes, share of the primary program; function):"]
    for _, r in table[table["tier"] == "secondary"].iterrows():
        lines.append(f"    {r['program']:<40}{r['panel_genes']:>5}{r['share_of_primary']:>7.2f}   {r['function']}")
    lines += ["", "Largest overlaps between primary programs (Jaccard, shared genes):"]
    lines += [f"  {r['program_a']} / {r['program_b']}: {r['jaccard']:.2f}, {r['shared']}" for _, r in pairs[pairs["both_primary"]].head(12).iterrows()]
    lines += ["", "Genes shared with the expression-based stress signatures (5 largest shares of the program per signature):"]
    for s in sig_order:
        top = shared[(shared["signature"] == s) & (shared["shared"] > 0)].sort_values("share_of_program", ascending=False).head(5)
        lines.append(f"  {s} ({len(sig[s])} genes): " + "; ".join(f"{r['program']} {r['shared']}/{r['program_genes']}" for _, r in top.iterrows()))
    if len(check):
        same = int(((check["only_here"] == "") & (check["only_utils"] == "")).sum())
        lines += ["", f"Cross-check with data/_utils/all_pathways_filtered.gmt: {len(check)} components in both, {same} with "
                      f"identical panel genes; median Jaccard "
                      f"{np.median(check['shared'] / (check['panel_genes_here'] + check['panel_genes_utils'] - check['shared'])):.3f}"]
    lines.append(f"\nRun time {time.time() - t0:.0f} s")
    with open(out + "summary.txt", "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)


def category_legend(ax, **kw):
    handles = pu.category_handles()
    handles += [Patch(facecolor="white", edgecolor="k", label="primary program"),
                Patch(facecolor="white", edgecolor="k", hatch="////", label="secondary (sparse check)")]
    return ax.legend(handles=handles, fontsize=7, frameon=False, **kw)


def figures(out, table, J, names, membership):
    n = len(table)
    sec = (table["tier"] == "secondary").values
    colors = [CATEGORY_COLORS[c] for c in table["category"]]

    # table of the programs
    fig, ax = plt.subplots(figsize=(13, 0.27 * n + 1.3))
    ax.set_xlim(0, 1)
    ax.set_ylim(n + 0.5, -1.6)
    ax.axis("off")
    cols = [(0.012, "Category"), (0.215, "Program"), (0.455, "Tier"), (0.55, "Genes"), (0.575, "Function")]
    for x, h in cols:
        ax.text(x, -0.9, h, fontsize=9, fontweight="bold", va="center", ha="right" if h == "Genes" else "left")
    ax.plot([0, 1], [-0.35, -0.35], color="k", lw=0.8)
    last = None
    for i, r in table.reset_index(drop=True).iterrows():
        c = CATEGORY_COLORS[r["category"]]
        ax.add_patch(Rectangle((0, i - 0.5), 0.006, 1, color=c))
        if r["category"] != last:
            ax.text(0.012, i, r["category"], fontsize=8, va="center", color=c, fontweight="bold")
            if last is not None:
                ax.plot([0, 1], [i - 0.5, i - 0.5], color="0.8", lw=0.5)
            last = r["category"]
        grey = "0.45" if r["tier"] == "secondary" else "k"
        ax.text(0.215 + (0.012 if r["tier"] == "secondary" else 0), i, r["program"], fontsize=8, va="center", color=grey,
                style="italic" if r["tier"] == "secondary" else "normal")
        ax.text(0.455, i, r["tier"], fontsize=8, va="center", color=grey)
        ax.text(0.55, i, str(r["panel_genes"]), fontsize=8, va="center", ha="right", color=grey)
        ax.text(0.575, i, r["function"], fontsize=7.5, va="center", color=grey)
    ax.set_title(f"Gene programs of the pathway-level NCD analysis: {int((~sec).sum())} primary and {int(sec.sum())} secondary "
                 "(sparse secondary checks); genes = protein-coding panel genes", fontsize=10, loc="left")
    fig.tight_layout()
    pu.save_figure(fig, out + "program_table.png")

    # sizes
    fig, ax = plt.subplots(figsize=(11.5, 12))
    y = np.arange(n)[::-1]
    bars = ax.barh(y, table["panel_genes"], color=colors, edgecolor="k", linewidth=0.3)
    for b, s in zip(bars, sec):
        if s:
            b.set_hatch("////")
            b.set_alpha(0.55)
    for yi, v in zip(y, table["panel_genes"]):
        ax.text(v + 2, yi, str(v), va="center", fontsize=7)
    ax.axvline(pu.MIN_PANEL_GENES, color="k", ls="--", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(table["program"], fontsize=8)
    for t, s in zip(ax.get_yticklabels(), sec):
        if s:
            t.set_style("italic")
            t.set_color("0.4")
    ax.set_xlabel("protein-coding panel genes")
    ax.set_title(f"Gene programs: genes on the panel (dashed line: {pu.MIN_PANEL_GENES})", fontsize=10)
    category_legend(ax, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_ylim(-0.7, n - 0.3)
    fig.tight_layout()
    pu.save_figure(fig, out + "program_sizes.png")

    # overlap of the primary programs, ordered by category
    idx = np.where(~sec)[0]
    lab = [names[i] for i in idx]
    cat = table["category"].values[idx]
    Jp = J[np.ix_(idx, idx)].copy()
    np.fill_diagonal(Jp, np.nan)
    fig, ax = plt.subplots(figsize=(11.5, 10))
    im = ax.imshow(Jp, cmap="Reds", vmin=0, vmax=max(0.3, np.nanmax(Jp)))
    ax.set_xticks(range(len(lab)))
    ax.set_yticks(range(len(lab)))
    ax.set_xticklabels(lab, rotation=90, fontsize=6.5)
    ax.set_yticklabels(lab, fontsize=6.5)
    for t in list(ax.get_xticklabels()) + list(ax.get_yticklabels()):
        t.set_color(CATEGORY_COLORS[cat[lab.index(t.get_text())]])
    start = 0
    for c in CATEGORIES:
        k = int((cat == c).sum())
        ax.add_patch(Rectangle((start - 0.5, start - 0.5), k, k, fill=False, edgecolor=CATEGORY_COLORS[c], lw=1.5))
        start += k
    ax.set_title("Overlap between the primary programs (Jaccard index of the panel genes); squares = functional categories", fontsize=10)
    fig.colorbar(im, ax=ax, shrink=0.5, label="Jaccard")
    ax.legend(handles=pu.category_handles(), fontsize=7, frameon=False,
              loc="upper left", bbox_to_anchor=(1.02, 0.2))
    fig.tight_layout()
    pu.save_figure(fig, out + "program_overlap.png")

    # membership
    counts = membership["n_primary_programs"].value_counts().sort_index()
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.bar(counts.index, counts.values, color="#4C72B0")
    for x, v in zip(counts.index, counts.values):
        ax.text(x, v, str(v), ha="center", va="bottom", fontsize=7)
    ax.set_xticks(counts.index)
    ax.set_xlabel("number of primary programs that contain the gene")
    ax.set_ylabel("protein-coding panel genes")
    ax.set_title("Primary programs per gene", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    pu.save_figure(fig, out + "gene_membership.png")


if __name__ == "__main__":
    main()
