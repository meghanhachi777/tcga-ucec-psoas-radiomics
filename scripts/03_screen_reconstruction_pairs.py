#!/usr/bin/env python3
"""Step 3 - Screen same-study series pairs for same-acquisition slice-thickness pairs.

Usage
-----
    python scripts/03_screen_reconstruction_pairs.py --index data/dicom_index.csv \
        --pairs data/curation/same_study_pairs.csv --out results/audit

Screening sequence (manuscript Methods, "Screening for same-acquisition reconstruction pairs")
--------------------------------------------------------------------------------------------
1. Both series axial (plane = series majority over all images; localisers excluded).
2. Usable stack geometry: no duplicate slice positions within a series.
3. Near-identical spatial extent: IoU(B1, B2) >= 0.90, where B is the smallest axis-aligned
   box in patient coordinates containing the centres of the four corner pixels of every image,
       IoU = Vol(B1 n B2) / (Vol(B1) + Vol(B2) - Vol(B1 n B2)).
   0.90 is a RETROSPECTIVE reproducibility threshold. The cut-off used in the original
   screening was not recorded; 0.90 reproduces its classification exactly (retained pairs
   0.92-1.00, no other pair above 0.82).
4. Same acquisition: equal, non-empty AcquisitionNumber, and the earliest AND the latest
   AcquisitionTime of the two series each agree within 1 s. Helical scanners stamp every image
   with its own time, so comparing one image per series can differ by the scan duration
   (9-19 s here) although the acquisition is the same; the interval comparison avoids that.
5. Slice thickness differs and ConvolutionKernel is identical.

Output: reconstruction_pair_screening.csv (one row per candidate pair, every criterion and the
stage reached) and a printed summary of the counts reported in the manuscript.
"""
import argparse, itertools, os
import numpy as np, pandas as pd

IOU_THRESHOLD = 0.90
TIME_TOLERANCE_S = 1.0


def series_info(s):
    maj = s.plane.mode()[0]
    w = s[s.plane == maj]
    iop = w[[f"iop{i}" for i in range(6)]].to_numpy(float)
    ipp = w[["ipp_x", "ipp_y", "ipp_z"]].to_numpy(float)
    ps = w[["pixel_spacing_row", "pixel_spacing_col"]].to_numpy(float)
    rc = w[["Rows", "Columns"]].to_numpy(float)
    corners = []
    for o, p, (sr, sc), (nr, nc) in zip(iop, ipp, ps, rc):
        for i in (0, nc - 1):            # column index, along the row direction cosine
            for j in (0, nr - 1):        # row index, along the column direction cosine
                corners.append(p + o[:3] * i * sc + o[3:] * j * sr)
    corners = np.asarray(corners)
    t = pd.to_datetime(w.AcquisitionDate.str.strip() + w.AcquisitionTime.str.strip().str.split(".").str[0],
                       format="%Y%m%d%H%M%S", errors="coerce")
    frac = pd.to_numeric("0." + w.AcquisitionTime.str.split(".").str[1].fillna("0"), errors="coerce").fillna(0)
    t = t + pd.to_timedelta(frac, unit="s")
    return dict(plane=maj, lo=corners.min(0), hi=corners.max(0),
                duplicate_positions=int(w.duplicated(["ipp_x", "ipp_y", "ipp_z"]).sum()),
                thickness=float(w.SliceThickness.astype(float).mode()[0]), kernel=w.ConvolutionKernel.mode()[0],
                acq_number=w.AcquisitionNumber.mode()[0], acq_start=t.min(), acq_end=t.max())


def iou(a, b):
    inter = np.prod(np.clip(np.minimum(a["hi"], b["hi"]) - np.maximum(a["lo"], b["lo"]), 0, None))
    va, vb = np.prod(a["hi"] - a["lo"]), np.prod(b["hi"] - b["lo"])
    return float(inter / (va + vb - inter))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--index", default="data/dicom_index.csv")
    ap.add_argument("--pairs", default="data/curation/same_study_pairs.csv")
    ap.add_argument("--out", default="results/audit")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    idx = pd.read_csv(a.index, dtype=str, keep_default_na=False)
    for c in ["ipp_x", "ipp_y", "ipp_z", "pixel_spacing_row", "pixel_spacing_col"] + [f"iop{i}" for i in range(6)]:
        idx[c] = pd.to_numeric(idx[c], errors="coerce")
    pairs = pd.read_csv(a.pairs, dtype=str)
    cache = {u: series_info(g) for u, g in idx.groupby("SeriesInstanceUID")}

    rows = []
    for _, p in pairs.iterrows():
        x, y = cache.get(p.series_a), cache.get(p.series_b)
        if x is None or y is None:
            rows.append(dict(patient=p.patient, series_a=p.series_a, series_b=p.series_b, stage="headers_missing"))
            continue
        ok_t = all(pd.notna(v) for v in (x["acq_start"], y["acq_start"], x["acq_end"], y["acq_end"]))
        dt = max(abs((x["acq_start"] - y["acq_start"]).total_seconds()),
                 abs((x["acq_end"] - y["acq_end"]).total_seconds())) if ok_t else np.nan
        r = dict(patient=p.patient, series_a=p.series_a, series_b=p.series_b, plane_a=x["plane"], plane_b=y["plane"],
                 thickness_a=x["thickness"], thickness_b=y["thickness"], kernel_a=x["kernel"], kernel_b=y["kernel"],
                 duplicate_positions_a=x["duplicate_positions"], duplicate_positions_b=y["duplicate_positions"],
                 bbox_iou=iou(x, y), acquisition_number_match=(x["acq_number"] != "" and x["acq_number"] == y["acq_number"]),
                 acquisition_number_a=x["acq_number"], acquisition_number_b=y["acq_number"],
                 acquisition_time_difference_s=dt)
        r["c1_both_axial"] = x["plane"] == "AX" and y["plane"] == "AX"
        r["c2_geometry_ok"] = r["c1_both_axial"] and x["duplicate_positions"] == 0 and y["duplicate_positions"] == 0
        r["c3_iou_ge_0p90"] = r["c2_geometry_ok"] and r["bbox_iou"] >= IOU_THRESHOLD
        r["c4_same_acquisition"] = r["c3_iou_ge_0p90"] and r["acquisition_number_match"] and dt <= TIME_TOLERANCE_S
        r["c5_thickness_differs_kernel_same"] = (r["c4_same_acquisition"] and x["thickness"] != y["thickness"]
                                                 and x["kernel"] == y["kernel"])
        r["stage"] = next((k for k in ["c5_thickness_differs_kernel_same", "c4_same_acquisition", "c3_iou_ge_0p90",
                                       "c2_geometry_ok", "c1_both_axial"] if r[k]), "excluded_at_c1")
        rows.append(r)
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(a.out, "reconstruction_pair_screening.csv"), index=False)

    n = lambda m: f"{int(m.sum())} pairs in {d.loc[m, 'patient'].nunique()} patients"
    print(f"same-study candidate pairs          : {n(pd.Series(True, index=d.index))}")
    print(f"  non-axial series in pair          : {int((~d.c1_both_axial).sum())}")
    print(f"  duplicate slice positions         : {int((d.c1_both_axial & ~d.c2_geometry_ok).sum())}")
    miss = (d.acquisition_number_a == "") | (d.acquisition_number_b == "")
    print(f"  acquisition number differs        : {int((~d.acquisition_number_match & ~miss).sum())} (missing: {int(miss.sum())})")
    print(f"  same thickness and same kernel    : {int(((d.thickness_a == d.thickness_b) & (d.kernel_a == d.kernel_b)).sum())}")
    print(f"IoU >= {IOU_THRESHOLD:.2f}                       : {n(d.c3_iou_ge_0p90)}")
    s3 = d[d.c3_iou_ge_0p90]
    print(f"  IoU range retained {s3.bbox_iou.min():.4f}-{s3.bbox_iou.max():.4f}; "
          f"highest IoU among other axial pairs {d.loc[d.c2_geometry_ok & ~d.c3_iou_ge_0p90, 'bbox_iou'].max():.4f}")
    m = s3[s3.acquisition_number_match]
    late = m[m.acquisition_time_difference_s > TIME_TOLERANCE_S].acquisition_time_difference_s.sort_values()
    print(f"  acquisition number matched        : {len(m)}; of these {len(late)} differ by > 1 s: "
          f"{[round(v) for v in late]} s")
    print(f"same acquisition                    : {n(d.c4_same_acquisition)}")
    s4 = d[d.c4_same_acquisition & ~d.c5_thickness_differs_kernel_same]
    cat = np.where(s4.thickness_a == s4.thickness_b, np.where(s4.kernel_a == s4.kernel_b, "same thickness and kernel", "kernel differs only"),
                   "thickness and kernel both differ")
    print(f"  same acquisition but slice thickness not isolated: {len(s4)} {pd.Series(cat).value_counts().to_dict()}")
    print(f"thickness differs, kernel identical : {n(d.c5_thickness_differs_kernel_same)}")


if __name__ == "__main__":
    main()
