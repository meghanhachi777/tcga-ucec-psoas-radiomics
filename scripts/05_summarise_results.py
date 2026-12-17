#!/usr/bin/env python3
"""Step 5 - Patient-level summaries (manuscript Tables 6 and 7, Supplementary Tables S3 and S4,
low-attenuation results and the post hoc screen).

Usage
-----
    python scripts/05_summarise_results.py --features results/features/screen_pass_pyradiomics_2D_features.csv \
        --register data/registers/reconstruction_roi_eligibility_register_v3.csv --out results/summary

--features accepts the file written by step 4, or the released tables
(results/features/six_patient_pyradiomics_2D_features_v1.csv plus
 results/features/additional_patients_pyradiomics_2D_features_v1.csv, passed together).

Definitions
-----------
Symmetric relative difference, per ROI pair and feature f:
    d_f = 100 * |f_thick - f_thin| / ((|f_thick| + |f_thin|) / 2)       (bounded at 200 %)
Mean attenuation: thick - thin (HU). Intensity variance: 100 * (thick - thin) / thin (%).
Aggregation order (fixed): median over the ROI pairs of a patient -> median over the features
of a class -> median, minimum and maximum over patients.
Low attenuation: thin-minus-thick difference in the percentage of ROI pixels below 0 HU,
median within patient, then across patients.
Post hoc screen: an ROI fails when more than 1 % of its thick-reconstruction pixels are below
-30 HU (descriptive rule chosen after inspection of the data).
"""
import argparse, os
import numpy as np, pandas as pd

CLASSES = ["firstorder", "glcm", "gldm", "glrlm", "glszm", "ngtdm"]
PILOT = "six_patient_exploratory_pilot"


def pair_table(f):
    feats = [c for c in f.columns if c.startswith("original_")]
    key = ["patient", "roi", "z_mm"]
    t = f[f.reconstruction == "thin"].set_index(key)
    k = f[f.reconstruction == "thick"].set_index(key)
    t, k = t.align(k, join="inner", axis=0)
    d = pd.DataFrame({c: 100 * (k[c] - t[c]).abs() / ((k[c].abs() + t[c].abs()) / 2) for c in feats})
    d["mean_diff_hu"] = k.original_firstorder_Mean - t.original_firstorder_Mean
    d["variance_change_pct"] = 100 * (k.original_firstorder_Variance - t.original_firstorder_Variance) / t.original_firstorder_Variance
    d["thickness_ratio"] = (k.thickness_mm / t.thickness_mm).round(2)
    for c in CLASSES:
        d[f"class_{c}"] = d[[x for x in feats if x.split("_")[1] == c]].median(axis=1)
    return d, feats


def patient_summary(d, feats):
    pp = d.groupby(level="patient").median(numeric_only=True)
    out = pd.DataFrame({"mean_diff_hu": pp.mean_diff_hu, "variance_change_pct": pp.variance_change_pct})
    for c in CLASSES:
        out[c] = pp[[x for x in feats if x.split("_")[1] == c]].median(axis=1)
    out.insert(0, "roi_pairs", d.groupby(level="patient").size())
    return out, pp[feats]


def describe(s):
    return f"{s.median():.2f} ({s.min():.2f} to {s.max():.2f})"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--features", nargs="+", required=True)
    ap.add_argument("--register", default="data/registers/reconstruction_roi_eligibility_register_v3.csv")
    ap.add_argument("--out", default="results/summary")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    f = pd.concat([pd.read_csv(x) for x in a.features], ignore_index=True)
    reg = pd.read_csv(a.register)
    pilot_patients = set(reg.loc[reg.cohort_origin == PILOT, "patient"])

    d9, feats = pair_table(f)
    d6 = d9[d9.index.get_level_values("patient").isin(pilot_patients)]
    s6, pf6 = patient_summary(d6, feats)
    s9, pf9 = patient_summary(d9, feats)
    s9.to_csv(os.path.join(a.out, "S3a_patient_level_summaries_nine_patients.csv"))
    tab6 = pd.DataFrame({"original_pilot": {c: describe(s6[c]) for c in s6.columns[1:]},
                         "expanded_post_hoc": {c: describe(s9[c]) for c in s9.columns[1:]}})
    tab6.to_csv(os.path.join(a.out, "table6_thick_vs_thin.csv"))
    print(f"Table 6  (pilot: {len(s6)} patients, {len(d6)} ROI pairs; expanded: {len(s9)} patients, {len(d9)} ROI pairs)")
    print(tab6.to_string())

    s4 = pd.DataFrame({"feature_class": [x.split("_")[1] for x in feats],
                       "original_six_median_pct": pf6.median(), "original_six_min_pct": pf6.min(), "original_six_max_pct": pf6.max(),
                       "expanded_nine_median_pct": pf9.median(), "expanded_nine_min_pct": pf9.min(), "expanded_nine_max_pct": pf9.max()},
                      index=feats)
    s4.to_csv(os.path.join(a.out, "S4_per_feature_symmetric_relative_difference.csv"), index_label="feature")
    print(f"\npilot features < 10 %: {(s4.original_six_median_pct < 10).sum()}; > 100 %: {(s4.original_six_median_pct > 100).sum()}")

    g = d9.groupby("thickness_ratio")
    tab7 = pd.DataFrame({"roi_pairs": g.size(), "patients": d9.reset_index().groupby("thickness_ratio").patient.nunique(),
                         "variance_change_pct": g.variance_change_pct.median(),
                         **{c: g[f"class_{c}"].median() for c in CLASSES}}).round(1)
    tab7.to_csv(os.path.join(a.out, "table7_by_thickness_ratio.csv"))
    print("\nTable 7 (medians across ROI pairs)\n" + tab7.to_string())

    reg["d_below0_pp"] = 100 * (reg.thin_fraction_below_0 - reg.thick_fraction_below_0)
    pil = reg[reg.cohort_origin == PILOT]
    flagged = pil.original_qc_status.str.startswith("priority")
    a6 = pil.groupby("patient").d_below0_pp.median()
    b6 = pil[~flagged].groupby("patient").d_below0_pp.median()
    n9 = reg[reg.uniform_qc_result == "screen_pass"].groupby("patient").d_below0_pp.median()
    lines = [f"Pilot: thin-minus-thick pixels below 0 HU, patient median {a6.median():.2f} pp "
             f"(range {a6.min():.2f} to {a6.max():.2f}); positive in {(a6 > 0).sum()} of {len(a6)}",
             f"Pilot without the {flagged.sum()} priority-review ROI pairs: median {b6.median():.2f} pp",
             f"Nine patients: median {n9.median():.2f} pp; positive in {(n9 > 0).sum()} of {len(n9)}",
             f"Post hoc screen: {(reg.uniform_qc_result == 'screen_pass').sum()} of {len(reg)} ROIs pass; "
             f"pilot thick pixels below -30 HU {100 * pil.thick_fraction_below_minus30.min():.1f}-"
             f"{100 * pil.thick_fraction_below_minus30.max():.1f} %; failures "
             f"{sorted((100 * reg.loc[reg.uniform_qc_result == 'screen_fail', 'thick_fraction_below_minus30']).round(1).tolist())} %",
             f"Secondary indicator (> 2 % thick pixels below 0 HU) in pilot ROIs: {(pil.thick_fraction_below_0 > 0.02).sum()} "
             f"({100 * pil.loc[pil.thick_fraction_below_0 > 0.02, 'thick_fraction_below_0'].min():.1f}-"
             f"{100 * pil.thick_fraction_below_0.max():.1f} %)"]
    open(os.path.join(a.out, "low_attenuation_and_screen.txt"), "w").write("\n".join(lines) + "\n")
    print("\n" + "\n".join(lines))


if __name__ == "__main__":
    main()
