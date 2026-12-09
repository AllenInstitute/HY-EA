"""Cross-modal agreement of behavior-induced responses (snRNA-seq vs Behavior + MERFISH), as enrichment over chance.

Builds per-supertype calls from the upstream result files, then, for each behavior, reports the
observed/expected overlap of responsive supertypes, the odds ratio (conditional MLE, exact CI),
Fisher's exact P, and exact permutation P with the snRNA-seq calls permuted within subclass and
within quintiles of nuclei count (controls for shared subclass structure and for detection power
rising with cell number in both modalities).

snRNA-seq calls : activity score (Glass's delta; call.csv) and Fos pseudobulk edgeR
MERFISH calls   : Fos, cell-level Wilcoxon on subsampled cells (wilcox_rf_filtered_sub; padj < 0.01, log2FC > 1)
                  and Fos pseudobulk edgeR (padj < 0.05, log2FC > 1)
Universes       : label intersection (the original 238 Stat_supertype.mat x MERFISH labels, untested counted as
                  not activated, as before) and
                  jointly assessable (tested in both modalities; Fos dropped by the FindMarkers fold-change
                  prefilter, |log2FC| < 0.1, or by the snRNA-seq expression filter counts as not activated)
Definitions     : activation (UP vs not) and activation_or_inhibition (UP or DOWN vs NS; supertypes responding
                  in opposite directions in the two modalities are counted in 'both_opposite_direction')

Usage: python cross_modal_enrichment.py
Output: cross_modal_enrichment_results.xlsx (sheets: enrichment, supertype_calls)
"""
import os

import numpy as np
import pandas as pd
import scipy.io as sio
from scipy import stats
from scipy.stats.contingency import odds_ratio
from statsmodels.stats.contingency_tables import StratifiedTable

ROOT = "path/to/2023_HY-EA"  # NOTE: set to your project folder (it holds submission_2/ and submission_4/)
S4 = f"{ROOT}/submission_4"
MERFISH_LABELS = f"{ROOT}/submission_2/Figures/scratch/Data/cell_type_info/AIT21_Mfish.MERFISH_supertype_rf_filtered.csv"
SN_LABELS = f"{S4}/Analysis/DEG/F_xlarge_HVG/Stat_supertype.mat"
SN_EDGER = f"{S4}/Analysis/DEG/F_xlarge_HVG/pseudobulk_edgeR_st_LRT_GOI_IEG.csv"
SN_EDGER_SUMMARY = f"{S4}/Analysis/DEG/F_xlarge_HVG/pseudobulk_edgeR_st_LRT_summary.csv"
AS_DIR = (f"{S4}/Analysis/Activity_score/AS_v2/results/All/AS_PCA_all/"
          "cell_original_supertype_glass1_numst20_numb15_as-st_rf_F_xlarge_HVG_gs-rPRG_T_rPRG_H_dPRG_T")
MER_WILCOX = f"{S4}/Analysis/DEG/MERFISH/AIT21_Mfish.MERFISH_supertype_wilcox_rf_filtered_sub"
MER_EDGER = f"{S4}/Analysis/DEG/MERFISH/AIT21_Mfish.MERFISH_supertype_edgeR_rf_filtered"
OUT = "cross_modal_enrichment_results.xlsx"

GENE = "Fos"
CONTRASTS = {  # name: (MERFISH pair, snRNA edgeR contrast, activity-score contrast)
    "Attack_M": ("1_2", "Attack_M vs Control_M", "Attack-M vs. Control-M"),
    "Sexual_M": ("1_3", "Sexual_M vs Control_M", "Sexual-M vs. Control-M"),
}
N_BOOT = 20_000
SEED = 20261025
NA = "NT"  # not tested (not assessable); "NA" would be read back as missing by pandas
DEFINITIONS = {"activation": ("UP",), "activation_or_inhibition": ("UP", "DOWN")}  # calls that count as a response


def call(padj, lfc, thr_p, thr_lfc=1.0):
    if padj < thr_p and lfc > thr_lfc:
        return "UP"
    if padj < thr_p and lfc < -thr_lfc:
        return "DOWN"
    return "NS"


def universe():
    """MERFISH supertypes covered by snRNA-seq (Stat_supertype.mat labels or any pseudobulk edgeR run), plus the
    original 238-label intersection (Stat_supertype.mat x MERFISH) used by the first Fig. S19 comparison."""
    mer = set(pd.read_csv(MERFISH_LABELS)["x"].astype(str))
    sn = {str(x) for x in sio.loadmat(SN_LABELS, simplify_cells=True, variable_names=["DE_cl_id_label"])["DE_cl_id_label"]}
    edger = set(pd.read_csv(SN_EDGER_SUMMARY).cell_type)
    return sorted(mer & (sn | edger)), mer & sn


def sn_activity_score(labels, contrast):
    c = pd.read_csv(f"{AS_DIR}/call.csv").set_index("unit_label")[contrast].reindex(labels)
    return c.fillna(NA).replace({"NT": NA})


def sn_fos_edger(labels, contrast):
    """Fos call per supertype; NA if edgeR was not run; Fos absent (filtered as lowly expressed) -> NS."""
    pb = pd.read_csv(SN_EDGER)
    fos = pb[(pb.gene == GENE) & (pb.contrast == contrast)].set_index("cell_type")
    run = set(pd.read_csv(SN_EDGER_SUMMARY).query("contrast == @contrast").cell_type)
    out, expressed = {}, {}
    for lab in labels:
        expressed[lab] = lab in fos.index
        if lab not in run:
            out[lab] = NA
        elif lab in fos.index:
            r = fos.loc[lab]
            out[lab] = ("UP" if r.log2FC > 0 else "DOWN") if bool(r.sig) else "NS"
        else:
            out[lab] = "NS"
    return pd.Series(out), pd.Series(expressed)


def mer_fos_wilcox(labels, pair):
    out = {}
    for lab in labels:
        fn = f"{MER_WILCOX}/{lab}_{pair}.csv"
        if not os.path.exists(fn):
            out[lab] = NA
            continue
        df = pd.read_csv(fn, index_col=0)
        # Fos absent = removed by FindMarkers' logfc.threshold (|log2FC| < 0.1; min.pct = 0), i.e. tested, not changed
        out[lab] = call(df.at[GENE, "p_val_adj"], df.at[GENE, "avg_log2FC"], 0.01) if GENE in df.index else "NS"
    return pd.Series(out)


def mer_fos_edger(labels, pair):
    df = pd.read_csv(f"{MER_EDGER}/DE_edgeR_supertype_{pair}_LRT.csv",
                     usecols=["cell_type", "gene", "avg_logFC", "p_val_adj"])
    fos = df[df.gene == GENE].set_index("cell_type")
    return pd.Series({lab: call(fos.at[lab, "p_val_adj"], fos.at[lab, "avg_logFC"], 0.05) if lab in fos.index else NA
                      for lab in labels})


def nuclei_count(labels, contrast, edger_contrast):
    """snRNA-seq nuclei (test + control) from the activity-score run, else from the pseudobulk edgeR summary."""
    r = pd.read_csv(f"{AS_DIR}/all_results.csv").query("contrast == @contrast").set_index("unit_label")
    s = pd.read_csv(SN_EDGER_SUMMARY).query("contrast == @edger_contrast").set_index("cell_type")
    return (r.n_test + r.n_ctrl).reindex(labels).fillna((s.n_cells_test + s.n_cells_ref).reindex(labels))


def build_calls():
    labels, original = universe()
    tables = []
    for name, (pair, edger_contrast, as_contrast) in CONTRASTS.items():
        fos_sn, fos_expr = sn_fos_edger(labels, edger_contrast)
        t = pd.DataFrame({
            "contrast": name,
            "supertype": labels,
            # "0337 MEA-BST Sox6 Gaba_1" -> "MEA-BST Sox6 Gaba" (matches the subclass list without its ID)
            "subclass": pd.Series(labels).str.replace(r"^\d+ ", "", regex=True)
                                         .str.replace(r"_\d+$", "", regex=True).values,
            "in_label_intersection_238": [lab in original for lab in labels],
            "snRNA_nuclei": nuclei_count(labels, as_contrast, edger_contrast).values,
            "snRNA_activity_score": sn_activity_score(labels, as_contrast).values,
            "snRNA_Fos_edgeR": fos_sn.values,
            "snRNA_Fos_expressed": fos_expr.values,
            "MERFISH_Fos_wilcox_sub": mer_fos_wilcox(labels, pair).values,
            "MERFISH_Fos_edgeR": mer_fos_edger(labels, pair).values,
        })
        tables.append(t)
    return pd.concat(tables, ignore_index=True)


def stratified_null(x, y, strata):
    """Exact null distribution of the overlap when x is permuted within strata (convolution of hypergeometrics)."""
    pmf = np.array([1.0])
    for s in pd.unique(strata):
        idx = strata == s
        n, k, m = int(idx.sum()), int(x[idx].sum()), int(y[idx].sum())
        lo, hi = max(0, k + m - n), min(k, m)
        part = np.zeros(hi + 1)
        part[lo:] = stats.hypergeom.pmf(np.arange(lo, hi + 1), n, m, k)
        pmf = np.convolve(pmf, part)
    return pmf


def null_summary(pmf, a):
    expected = float(np.arange(len(pmf)) @ pmf)
    p_one = float(pmf[a:].sum()) if a < len(pmf) else 0.0
    p_two = float(pmf[pmf <= pmf[a] * (1 + 1e-7)].sum()) if a < len(pmf) else 0.0
    return expected, min(p_one, 1.0), min(p_two, 1.0)


def bootstrap_oe(a, b, c, d, rng):
    n = a + b + c + d
    A, B, C, _ = rng.multinomial(n, np.array([a, b, c, d]) / n, size=N_BOOT).T
    expected = (A + B) * (A + C) / n
    with np.errstate(divide="ignore", invalid="ignore"):
        oe = np.where(expected > 0, A / expected, np.nan)
    return np.nanpercentile(oe, [2.5, 97.5])


def mantel_haenszel(x, y, strata):
    tabs = []
    for s in pd.unique(strata):
        idx = strata == s
        xs, ys = x[idx], y[idx]
        t = np.array([[np.sum(xs & ys), np.sum(~xs & ys)], [np.sum(xs & ~ys), np.sum(~xs & ~ys)]], dtype=float)
        if t.sum() >= 2:
            tabs.append(t)
    st = StratifiedTable(tabs)
    lo, hi = st.oddsratio_pooled_confint()
    return st.oddsratio_pooled, lo, hi


def enrichment(df, sn_col, mer_col, called, rng):
    sn, mer = df[sn_col].values, df[mer_col].values
    x, y = np.isin(sn, called), np.isin(mer, called)
    a, b, c, d = int(np.sum(x & y)), int(np.sum(~x & y)), int(np.sum(x & ~y)), int(np.sum(~x & ~y))
    n = a + b + c + d
    expected = (a + b) * (a + c) / n
    table = [[a, b], [c, d]]
    orr = odds_ratio(table, kind="conditional")
    ci = orr.confidence_interval(confidence_level=0.95)
    oe_lo, oe_hi = bootstrap_oe(a, b, c, d, rng)

    sub = df["subclass"].values
    sub_E, sub_p1, sub_p2 = null_summary(stratified_null(x, y, sub), a)
    mh, mh_lo, mh_hi = mantel_haenszel(x, y, sub)
    size_bin = pd.qcut(np.log10(df["snRNA_nuclei"]), 5, labels=False).fillna(-1).values
    size_E, size_p1, size_p2 = null_summary(stratified_null(x, y, size_bin), a)

    return {
        "N": n, "both": a, "MERFISH_only": b, "snRNA_only": c, "neither": d,
        "both_opposite_direction": int(np.sum(x & y & (sn != mer))),
        "snRNA_called": a + c, "MERFISH_called": a + b,
        "snRNA_UP": int(np.sum(sn == "UP")), "snRNA_DOWN": int(np.sum(sn == "DOWN")),
        "MERFISH_UP": int(np.sum(mer == "UP")), "MERFISH_DOWN": int(np.sum(mer == "DOWN")),
        "pct_snRNA_calls_also_MERFISH": 100 * a / (a + c),
        "pct_MERFISH_calls_also_snRNA": 100 * a / (a + b),
        "MERFISH_base_rate_pct": 100 * (a + b) / n,
        "snRNA_base_rate_pct": 100 * (a + c) / n,
        "expected_both": expected, "obs_over_exp": a / expected,
        "obs_over_exp_CI_low": oe_lo, "obs_over_exp_CI_high": oe_hi,
        "OR_condMLE": orr.statistic, "OR_CI_low": ci.low, "OR_CI_high": ci.high,
        "Fisher_P_two_sided": stats.fisher_exact(table, alternative="two-sided").pvalue,
        "Fisher_P_one_sided": stats.fisher_exact(table, alternative="greater").pvalue,
        "n_subclasses": len(pd.unique(sub)),
        "subclass_perm_expected": sub_E, "subclass_perm_obs_over_exp": a / sub_E,
        "subclass_perm_P_two_sided": sub_p2, "subclass_perm_P_one_sided": sub_p1,
        "subclass_MH_OR": mh, "subclass_MH_OR_CI_low": mh_lo, "subclass_MH_OR_CI_high": mh_hi,
        "size_perm_expected": size_E, "size_perm_obs_over_exp": a / size_E,
        "size_perm_P_two_sided": size_p2, "size_perm_P_one_sided": size_p1,
    }


def main():
    rng = np.random.default_rng(SEED)
    calls = build_calls()
    rows = []
    for name in CONTRASTS:
        t = calls[calls.contrast == name]
        for sn_col in ["snRNA_activity_score", "snRNA_Fos_edgeR"]:
            for mer_col in ["MERFISH_Fos_wilcox_sub", "MERFISH_Fos_edgeR"]:
                universes = {
                    "label_intersection": t["in_label_intersection_238"].values,
                    "jointly_assessable": ((t[sn_col] != NA) & (t[mer_col] != NA)).values,
                }
                if sn_col == "snRNA_Fos_edgeR":
                    universes["jointly_assessable_Fos_expressed_snRNA"] = (
                        universes["jointly_assessable"] & t["snRNA_Fos_expressed"].values)
                for uname, mask in universes.items():
                    for dname, called in DEFINITIONS.items():
                        rows.append({"contrast": name, "snRNA_calls": sn_col, "MERFISH_calls": mer_col,
                                     "universe": uname, "definition": dname,
                                     **enrichment(t[mask], sn_col, mer_col, called, rng)})
    res = pd.DataFrame(rows)
    with pd.ExcelWriter(OUT) as xw:
        res.to_excel(xw, sheet_name="enrichment", index=False)
        calls.to_excel(xw, sheet_name="supertype_calls", index=False)

    show = ["contrast", "snRNA_calls", "MERFISH_calls", "universe", "definition", "N", "both", "MERFISH_only",
            "snRNA_only", "neither", "both_opposite_direction", "expected_both", "obs_over_exp", "OR_condMLE", "OR_CI_low", "OR_CI_high",
            "Fisher_P_two_sided", "subclass_perm_obs_over_exp", "subclass_perm_P_two_sided", "subclass_MH_OR",
            "size_perm_obs_over_exp", "size_perm_P_two_sided"]
    with pd.option_context("display.width", 250, "display.max_columns", None, "display.max_rows", None,
                           "display.float_format", "{:.3g}".format):
        print(res[show].to_string(index=False))
    print(f"\nWrote {OUT}")


if __name__ == "__main__":
    main()
