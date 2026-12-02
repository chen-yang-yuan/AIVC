"""NCD raw-ratio analysis, step 6 (6R): link of the NCD substates to tumor stress, for the labels of step 5R (V-null
500) under BOTH per-sample corrections (zscore, depth) (plans/ncd_raw_ratio_exploration.md, section 6.6; results in
11.5). Mirror of ../pseudo_ratio/6_stress.py: the same parts, statistics, rules, figures and files, on the labels and
the embedding of the raw-ratio analysis (score L, the log2 of the raw ratio; nr.use_score). Differences from that
script: no label of this analysis is left out of the association measures (user, 2026-11-23: the label "RNA splicing
genes cytoplasmic (low depth)" stays in; stress_link_utils.EXCLUDED names no label of this analysis and still
applies to the "Low depth" substate of the reference labels), and no correction is chosen or recommended: zscore
and depth are parallel approaches. The labels of the pseudo-count analysis are not read and are not a reference.

The two corrections go through exactly the same steps and write the same files.
The analysis follows the stress analysis of the cytoplasmic substates (1_cytoplasmic/6_stress_substates.ipynb,
plans/stress_substate_exploration.md): same stress axes, groups, stress subtypes, statistics and figures. The
per-cell stress table of that analysis is read and not recomputed (output/1_exploration/stress/stress_axes/).

Cells: the cells of the NCD analysis (tumor cells with a nuclear transcript), matched to the stress table. The
pooled z values and the groups of the stress table are used as they are. All labels of step 5R are analysed; the
labels that follow expression level are kept and marked by their type (label_type).

Parts per correction (helpers in stress_link_utils.py; statistics in 1_cytoplasmic/stress_utils.py):
  A profile            per label and axis the median pooled z and the share in the High group; per axis the R2 of
                       the labels beyond sample (block-bootstrap CI), the same beyond sample, depth and nuclear
                       share (slopes per sample), and the Kruskal-Wallis epsilon2
  B groups vs labels   per axis Cramer's V and AMI of the High / Low (Close / Away) group with the labels and with
                       the clusters; per label and axis the log2 odds ratio pooled, Mantel-Haenszel and per sample.
                       Reproducible: |log2 OR| > 0.5, CI excludes 0, same sign in at least 3 samples (a sample
                       counts only with at least MIN_CELLS_SIGN cells of the label). Reproducible within sample:
                       also the Mantel-Haenszel log2 OR of the same sign and above 0.5 in absolute value
  stress subtypes      labels against the environmental and the expression stress subtypes: contingency, log2
                       enrichment with the same two rules (within sample: the enrichment against the expectation
                       summed over the samples), Cramer's V and AMI with CI
  D class scores       Spearman correlation of the class scores of step 5 with every axis (pooled, partial on sample)
  C information        ridge on the PCs, out-of-fold over spatial-block folds and over the samples: R2 and AUROC per
                       axis for the PCs of the NCD embedding, of nuclear expression, of cytoplasmic expression, of
                       nuclear expression + NCD, and of nuclear + cytoplasmic expression (benchmark of the gain);
                       the same with the axes standardised within sample; by decile of depth; Moran's I of every
                       axis on the three neighbour graphs
Reference: parts A, B and the stress subtypes for the cytoplasmic and the nuclear expression substates of the same
cells, through the same code (tables only). Comparison: the two corrections and the two references side by side.

The spatial blocks of the bootstrap are drawn within each sample (stress_link_utils.block_resamples).

Local (about 20 min). Reads the labels of 5_annotation.py, the PCs and the graph of 4_embedding.py, the counts
(class scores) and the pooled expression objects (reference PCs and graphs).

Output, output/1_exploration/ncd/raw_ratio/6_stress/:
  <correction>/   profile.csv, correspondence_axes.csv, correspondence_labels.csv, contingency_stress_env.csv,
                  contingency_stress_expr.csv, stress_subtype_correspondence.csv, stress_subtype_summary.csv,
                  signal_strength.csv, class_correlation.csv, information.csv, information_within_sample.csv,
                  information_by_depth.csv, information_summary.csv, morans_i.csv, summary.txt;
                  profile_heatmap.png, odds_ratio_heatmap.png, dotplot_label_axes.png, boxplot_axes_by_label.png,
                  stacked_groups_by_label.png, stress_subtype_enrichment.png, stress_subtype_composition.png,
                  sankey_labels_vs_stress.png, forest_reproducible.png, class_axis_heatmap.png, information.png,
                  information_gain_and_morans_i.png, information_by_depth.png, spatial_<label>_vs_<axis>.png,
                  spatial_labels_vs_stress_<sample>.png
  reference/      <cytoplasmic|nuclear>_<table>.csv for the tables of parts A, B and the stress subtypes
  comparison/     comparison.csv, axes_both.csv, information_both.csv, reproducible_pairs_both.csv, comparison.png
  summary.txt

Usage (from this folder):  python3 6_stress.py
--correction zscore|depth runs one correction only; comparison/ and summary.txt are written when both run.
--quick: 20,000 random cells per sample and 10 resamples, output in 6_stress_quick/ (development check, not a result).
"""
import argparse
import os
import sys
import shutil
import time

import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "shared"))   # shared NCD helpers
import ncd_ratio_utils as nr

nr.use_score("raw_ratio")   # before the helper modules are imported: they take the lists and folders of the active score
import annotation_utils as au
import review_utils as ru
import stress_link_utils as sl

LIST = au.LIST
st = sl.st


def read_labels(corr, base, sel):
    """Label, cluster and the table of the labels of step 5 for one correction, in the cell order of step 4."""
    d = nr.step_dir(au.STEP) + f"{corr}/annotation/"
    cs = pd.read_csv(d + "cell_substates.csv.gz")
    if sel is not None:
        cs = cs.iloc[sel].reset_index(drop=True)
    assert (cs["sample"].values == base["sample"].values).all() and (cs["cell_id"].astype(str).values == base["cell_id"].astype(str).values).all(), \
        "cell order of step 5 differs from step 4"
    lt = pd.read_csv(d + "label_table.csv")
    order = au.label_order(lt.rename(columns={"label": "cluster"}))
    return cs["label"].values.astype(object), cs["cluster"].values, lt, order


def class_scores(corr, ctx):
    """Class scores per cell as in step 5 (same classes; checked against its label means)."""
    d = nr.step_dir(au.STEP) + f"{corr}/annotation/"
    tabs = [pd.read_csv(d + "cluster_annotation.csv"), pd.read_csv(d + "label_table.csv")]
    found = sorted({x for t in tabs for c in ("class_up", "class_down") for x in t[c] if isinstance(x, str) and x})
    names = list(dict.fromkeys([k for k in ctx["classes"] if k.startswith("curated: ") or "name-based" in k] + found))
    X = au.corrected_scores(ctx["parts"], corr)
    scores = au.class_scores(X, ctx["genes"], ctx["classes"], names)
    del X
    ref = pd.read_csv(d + "class_scores_by_label.csv", index_col=0)
    assert list(scores.columns) == list(ref.columns), "classes differ from step 5"
    lab = pd.read_csv(d + "cell_substates.csv.gz", usecols=["label"])["label"].values
    diff = float(np.abs(scores.groupby(lab).mean().loc[ref.index] - ref).values.max())
    assert diff < 1e-6, f"class scores differ from step 5 ({diff})"
    return scores if ctx["sel"] is None else scores.iloc[ctx["sel"]].reset_index(drop=True)


def run_correction(corr, ctx, D, ref, out, log):
    t0 = time.time()
    os.makedirs(out)
    title = f"NCD labels, {corr}"
    lab, clu, lt, order = read_labels(corr, ctx["base"], ctx["sel"])
    types = dict(zip(lt["label"], lt["type"]))
    sl.register_labels(order, au.label_colors(order))

    res = sl.analyse_labels(lab, clu, D, order, types)
    sl.write_label_tables(res, out)
    sl.label_figures(res, lab, D, out, title)
    print(f"  {corr}: labels against stress, {time.time() - t0:.0f} s", flush=True)

    scores = class_scores(corr, ctx)
    cc, partial = sl.class_correlation(scores, D)
    cc.to_csv(out + "class_correlation.csv", index=False)
    sl.class_figure(partial, scores.columns, title, out + "class_axis_heatmap.png")
    del scores

    task = ru.task_dir(ctx["root"], LIST, corr, "data")
    pcs, conn = np.load(task + "pca.npy"), sparse.load_npz(task + "connectivities.npz").tocsr()
    if ctx["sel"] is not None:
        pcs, conn = pcs[ctx["sel"]], conn[ctx["sel"]][:, ctx["sel"]]
    pcs = st.standardize(pcs.astype(np.float64))
    info, ws, by_depth = sl.information({"ncd": pcs, "nuc_ncd": np.hstack([ref["pcs_nuc"], pcs])}, D)
    info, ws, by_depth = (pd.concat([a, b], ignore_index=True) for a, b in zip((info, ws, by_depth), ref["information"]))
    moran = pd.concat([sl.morans(conn, D, "ncd"), ref["morans"]], ignore_index=True)
    del pcs, conn
    summ = sl.information_summary(info, ws, moran)
    info.to_csv(out + "information.csv", index=False)
    ws.to_csv(out + "information_within_sample.csv", index=False)
    by_depth.to_csv(out + "information_by_depth.csv", index=False)
    moran.to_csv(out + "morans_i.csv", index=False)
    summ.to_csv(out + "information_summary.csv")
    sl.information_figures(summ, by_depth, f"NCD score, {corr}", out)

    L = sl.summarize(res, title, len(lab), len(D["sample_levels"]))
    top = cc.reindex(cc["rho_partial"].abs().sort_values(ascending=False).index).head(12)
    L += ["", "Class scores against the axes, largest partial Spearman correlations (class_correlation.csv):"]
    L += [f"  {r['class']} x {r.axis} [{r.axis_set}]: {r.rho_partial:+.3f}" for _, r in top.iterrows()]
    L += ["", "Information in the PCs (information_summary.csv); median over the axes of a set, max in brackets:"]
    for vname, axset in sl.AXSETS:
        s = summ.loc[axset]
        L.append(f"  {vname}: R2 spatial-block folds " + ", ".join(f"{sl.FEATURES[f]} {s[f'r2_cv_{f}'].median():.3f} ({s[f'r2_cv_{f}'].max():.3f})" for f in sl.FEATURES))
        L.append(f"  {vname}: R2 within-sample z   " + ", ".join(f"{sl.FEATURES[f]} {s[f'r2_ws_{f}'].median():.3f} ({s[f'r2_ws_{f}'].max():.3f})" for f in sl.FEATURES))
        L.append(f"  {vname}: nuclear + cytoplasmic minus nuclear (benchmark), pooled z {s['gain_cv_nuc_cyto_over_nuc'].median():+.4f} "
                 f"({s['gain_cv_nuc_cyto_over_nuc'].max():+.4f}), "
                 f"within-sample z {s['gain_ws_nuc_cyto_over_nuc'].median():+.4f} ({s['gain_ws_nuc_cyto_over_nuc'].max():+.4f})")
        L.append(f"  {vname}: nuclear + NCD minus nuclear, pooled z {s['gain_cv_nuc_ncd_over_nuc'].median():+.4f} ({s['gain_cv_nuc_ncd_over_nuc'].max():+.4f}), "
                 f"within-sample z {s['gain_ws_nuc_ncd_over_nuc'].median():+.4f} ({s['gain_ws_nuc_ncd_over_nuc'].max():+.4f}); axes with a gain in all "
                 f"samples: {int((s['n_samples_nuc_ncd_above_nuc'] == len(D['sample_levels'])).sum())} of {len(axset)}")
        L.append(f"  {vname}: Moran's I " + ", ".join(f"{g[2:]} graph {s[g].median():.3f} ({s[g].max():.3f})" for g in summ.columns if g.startswith("I_")))
    open(out + "summary.txt", "w").write("\n".join(L) + "\n")
    log += [f"\n{'=' * 30} {title} {'=' * 30}"] + L
    print(f"  {corr}: done, {time.time() - t0:.0f} s", flush=True)
    return {"res": res, "summ": summ}


def compare(results, ref, n_samples, out, log):
    os.makedirs(out)
    labs = {**{c: results[c]["res"] for c in results}, **{k: ref["labels"][k] for k in ("cyto", "nuc")}}
    axes_both = pd.DataFrame({"axis_set": [sl.AXIS_SET[a] for a in sl.AX_ORDER]}, index=pd.Index(sl.AX_ORDER, name="axis"))
    for k, r in labs.items():
        axes_both[f"r2_{k}"] = r["profile"]["r2_beyond_sample"]
        axes_both[f"r2_ci_low_{k}"], axes_both[f"r2_ci_high_{k}"] = r["profile"]["r2_ci_low"], r["profile"]["r2_ci_high"]
        axes_both[f"r2_depth_{k}"] = r["profile"]["r2_beyond_sample_depth_nuclear_share"]
        axes_both[f"V_{k}"], axes_both[f"AMI_{k}"] = r["corr_axis"]["cramers_v_label"], r["corr_axis"]["ami_label"]
        for flag, col in (("reproducible", "repro_pairs"), ("reproducible_within_sample", "repro_pairs_within")):
            axes_both[f"{col}_{k}"] = r["corr_label"].groupby("axis")[flag].sum().reindex(sl.AX_ORDER).values
    axes_both.to_csv(out + "axes_both.csv")

    first = results[nr.CORRECTIONS[0]]["summ"]
    info_both = first[["axis_set"] + [f"{p}_{f}" for f in ("nuc", "cyto") for p in ("r2_cv", "r2_ws", "r2_loso", "auroc_cv")] + ["I_nuc", "I_cyto"]].copy()
    info_both["r2_cv_nuc_cyto"], info_both["r2_ws_nuc_cyto"] = first["r2_cv_nuc_cyto"], first["r2_ws_nuc_cyto"]
    info_both["gain_cv_nuc_cyto"], info_both["gain_ws_nuc_cyto"] = first["gain_cv_nuc_cyto_over_nuc"], first["gain_ws_nuc_cyto_over_nuc"]
    for c in results:
        s = results[c]["summ"]
        for p in ("r2_cv", "r2_ws", "r2_loso", "auroc_cv"):
            info_both[f"{p}_ncd_{c}"], info_both[f"{p}_nuc_ncd_{c}"] = s[f"{p}_ncd"], s[f"{p}_nuc_ncd"]
        info_both[f"gain_cv_{c}"], info_both[f"gain_ws_{c}"] = s["gain_cv_nuc_ncd_over_nuc"], s["gain_ws_nuc_ncd_over_nuc"]
        info_both[f"n_samples_gain_{c}"], info_both[f"I_ncd_{c}"] = s["n_samples_nuc_ncd_above_nuc"], s["I_ncd"]
    info_both.to_csv(out + "information_both.csv")

    cols = ["axis", "axis_set", "label", "label_type", "high_group", "log2_or_pooled", "ci_low", "ci_high", "log2_or_mh", "n_samples_same_sign", "reproducible",
            "reproducible_within_sample"]
    a, b = (results[c]["res"]["corr_label"][cols] for c in nr.CORRECTIONS)
    pairs = a.merge(b, on=["axis", "axis_set", "label", "high_group"], how="outer", suffixes=[f"_{c}" for c in nr.CORRECTIONS])
    rz, rd = (pairs[f"reproducible_within_sample_{c}"].eq(True).values for c in nr.CORRECTIONS)   # a label of one correction only: NaN
    pairs["reproducible_in"] = np.where(rz & rd, "both", np.where(rz, nr.CORRECTIONS[0], nr.CORRECTIONS[1]))
    pairs = pairs[rz | rd]
    pairs.to_csv(out + "reproducible_pairs_both.csv", index=False)

    rows = {}
    for k, r in labs.items():
        cl, row = r["corr_label"], {"cells analysed": int(r["keep"].sum()), "labels": len(r["label_order"])}
        rep = cl[cl["reproducible"]]
        rws = rep[rep["reproducible_within_sample"]]
        for vname, axset in sl.AXSETS:
            ca, pr = r["corr_axis"].loc[axset], r["profile"].loc[axset]
            row.update({f"{vname}: median V": ca["cramers_v_label"].median(), f"{vname}: max V": ca["cramers_v_label"].max(),
                        f"{vname}: median AMI": ca["ami_label"].median(), f"{vname}: max AMI": ca["ami_label"].max(),
                        f"{vname}: median R2 beyond sample": pr["r2_beyond_sample"].median(), f"{vname}: max R2 beyond sample": pr["r2_beyond_sample"].max(),
                        f"{vname}: median R2 beyond sample, depth, nuclear share": pr["r2_beyond_sample_depth_nuclear_share"].median(),
                        f"{vname}: max R2 beyond sample, depth, nuclear share": pr["r2_beyond_sample_depth_nuclear_share"].max(),
                        f"{vname}: reproducible pairs": int(rep["axis"].isin(axset).sum()),
                        f"{vname}: reproducible pairs within sample": int(rws["axis"].isin(axset).sum()),
                        f"{vname}: reproducible pairs within sample with abs(log2 OR) > 1": int((rws["axis"].isin(axset) & (rws["log2_or_pooled"].abs() > 1)).sum()),
                        f"{vname}: labels with a reproducible pair within sample": int(rws.loc[rws["axis"].isin(axset), "label"].nunique())})
            if k in results:
                for t in (au.MARKED, au.EXPRESSION):
                    row[f"{vname}: reproducible pairs within sample, {t}"] = int((rws["axis"].isin(axset) & (rws["label_type"] == t)).sum())
        for s in r["stress_summ"].itertuples():
            row.update({f"{s.stress_labelling}: V": s.cramers_v, f"{s.stress_labelling}: AMI": s.ami, f"{s.stress_labelling}: reproducible pairs": s.n_reproducible,
                        f"{s.stress_labelling}: reproducible pairs within sample": s.n_reproducible_within_sample})
        feat = {"cyto": "cyto", "nuc": "nuc"}.get(k, "ncd")
        s = results[k]["summ"] if k in results else first
        for vname, axset in sl.AXSETS:
            row.update({f"{vname}: median R2 from the PCs, block folds": s.loc[axset, f"r2_cv_{feat}"].median(),
                        f"{vname}: max R2 from the PCs, block folds": s.loc[axset, f"r2_cv_{feat}"].max(),
                        f"{vname}: median R2 from the PCs, within-sample z": s.loc[axset, f"r2_ws_{feat}"].median(),
                        f"{vname}: median Moran's I": s.loc[axset, f"I_{feat}"].median()})
            if k != "nuc":      # gain in R2 when the PCs of this column are added to the nuclear PCs
                g = s.loc[axset, "gain_cv_nuc_ncd_over_nuc" if k in results else "gain_cv_nuc_cyto_over_nuc"]
                gw = s.loc[axset, "gain_ws_nuc_ncd_over_nuc" if k in results else "gain_ws_nuc_cyto_over_nuc"]
                row.update({f"{vname}: median gain over nuclear expression when added to it": g.median(),
                            f"{vname}: max gain over nuclear expression when added to it": g.max(),
                            f"{vname}: median gain over nuclear expression, within-sample z": gw.median()})
            if k in results:
                row[f"{vname}: axes with a gain in all samples"] = int((s.loc[axset, "n_samples_nuc_ncd_above_nuc"] == n_samples).sum())
        rows[sl.LABELLING_NAMES[k]] = row
    comp = pd.DataFrame(rows)
    comp.index.name = "measure"
    comp.to_csv(out + "comparison.csv")
    sl.comparison_figure(axes_both, info_both, out + "comparison.png")

    show = lambda v: "" if pd.isna(v) else (f"{int(v):,}" if float(v).is_integer() else f"{v:.4f}")
    log += [f"\n{'=' * 30} comparison {'=' * 30}", "The labellings side by side (comparison.csv); the expression substates of the same cells are the reference.",
            comp.apply(lambda c: c.map(show)).to_string(),
            "\n(Label, axis) pairs reproducible within sample under the two corrections (reproducible_pairs_both.csv): "
            f"{pairs['reproducible_in'].value_counts().to_dict()}"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--correction", choices=nr.CORRECTIONS + ["both"], default="both")
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    corrs = nr.CORRECTIONS if args.correction == "both" else [args.correction]
    rng = np.random.default_rng(nr.SEED)
    out = nr.step_dir(sl.STEP, args.quick)
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out + "reference/")
    sl.force_dpi()

    root = nr.step_dir("4_embedding")
    base = au.read_data_cells(root, corrs[0])[["sample", "cell_id", "log_depth", "nuclear_share"]]
    n_ncd, sel = len(base), None
    if args.quick:
        sel = np.sort(np.concatenate([rng.choice(idx, min(nr.QUICK_CELLS, len(idx)), replace=False) for idx in base.groupby("sample").indices.values()]))
        base = base.iloc[sel].reset_index(drop=True)
    stress, pos, n_all = sl.load_stress(base)
    levels = [nr.short(s) for s in nr.SAMPLES]
    sample_codes = pd.Categorical(base["sample"], categories=levels).codes.astype(int)
    assert (sample_codes >= 0).all()
    Z = stress[[f"z_{a}" for a in sl.AX]].values.astype(np.float64)
    cov = base[["log_depth", "nuclear_share"]].values.astype(np.float64)
    D = {"stress": stress, "Z": Z, "Z_filled": np.where(np.isfinite(Z), Z, np.nanmedian(Z, axis=0)), "Z_ws": st.within_sample_z(stress, sl.AX, sample_codes),
         "sample_codes": sample_codes, "sample_levels": levels, "covariates": st.standardize(cov), "log_depth": cov[:, 0],
         "decile": pd.qcut(pd.Series(cov[:, 0]).rank(method="first"), 10, labels=False).values,
         "boot_idx": sl.block_resamples(stress["block"].values, sample_codes, sl.B_BOOT_QUICK if args.quick else sl.B_BOOT, rng),
         "folds": st.block_folds(stress["block"].values, sl.N_FOLDS, rng)}
    log = [f"NCD raw-ratio analysis, step 6 (6R): link of the NCD substates of {ru.LIST_NAMES[LIST]} (score L) to tumor stress, under both corrections",
           f"{len(base):,} cells of the NCD analysis{f' (quick run, of {n_ncd:,})' if args.quick else ''}, all found among the {n_all:,} tumor cells "
           "of the stress table; "
           f"{stress['block'].nunique():,} spatial blocks; {len(D['boot_idx'])} resamples within sample. zscore and depth are parallel approaches; no choice is made here.",
           "Stress subtypes of these cells: " + "; ".join(f"{k} {stress[k].value_counts().to_dict()}" for k in sl.STRESS_LABELLINGS)]
    print(f"stress table matched, {time.time() - t0:.0f} s", flush=True)

    # reference: the expression substates of the same cells, and the information in their PCs
    ref = {"labels": {}, "information": None, "morans": []}
    feats = {}
    for comp in ("nuc", "cyto"):
        lab, clu = sl.reference_labels(comp, stress["key"].values)
        r = sl.analyse_labels(lab, clu, D, [l for l in au.su.LABEL_ORDER if l in set(lab)])
        sl.write_label_tables(r, out + "reference/", sl.REF_NAME[comp] + "_")
        ref["labels"][comp] = r
        feats[comp], graph = sl.reference_embedding(comp, pos, n_all, stress["key"].values)
        ref["morans"].append(sl.morans(graph, D, comp))
        del graph
        log += [f"\n{'=' * 30} reference: {sl.REF_NAME[comp]} substates {'=' * 30}"] + sl.summarize(r, f"{sl.REF_NAME[comp]} substates", len(lab), len(levels))
        print(f"reference {comp} done, {time.time() - t0:.0f} s", flush=True)
    ref["information"] = sl.information({**feats, "nuc_cyto": np.hstack([feats["nuc"], feats["cyto"]])}, D)
    ref["morans"] = pd.concat(ref["morans"], ignore_index=True)
    ref["pcs_nuc"] = feats["nuc"]
    del feats
    print(f"reference information done, {time.time() - t0:.0f} s", flush=True)

    genes, parts = au.load_scores()
    gene_audit = pd.read_csv(nr.step_dir("3_audit") + "gene_audit.csv").set_index("gene")
    ctx = {"root": root, "base": base, "sel": sel, "genes": genes, "parts": parts, "classes": ru.gene_classes(LIST, genes, gene_audit)}
    results = {c: run_correction(c, ctx, D, ref, f"{out}{c}/", log) for c in corrs}
    if len(results) == 2:
        compare(results, ref, len(levels), out + "comparison/", log)
        open(out + "summary.txt", "w").write("\n".join(log) + "\n")
    print("\n".join(log))
    print(f"\n{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
