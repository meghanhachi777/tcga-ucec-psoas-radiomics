#!/usr/bin/env python3
"""Step 4 - Psoas reference-tissue ROI masks, low-attenuation counts and PyRadiomics features.

Single axial slice, native Hounsfield units, no resampling or normalisation. The frozen ROI
geometry (centre pixel, radius, slice position) is rasterised; nothing is chosen by the code.

Modes
-----
  all       Measure all 28 documented ROIs (56 observations): pixel counts and counts below
            0 HU and -30 HU; PyRadiomics features for screen-passing ROIs (24 ROI pairs).
  validate  Re-extract the 40 pilot observations and compare every feature with the
            published pilot table; exits non-zero unless all 93 features of all 40
            observations agree to a relative difference <= 1e-6 and pixel counts match.

Usage
-----
    python scripts/04_extract_psoas_features.py validate --index data/dicom_index.csv
    python scripts/04_extract_psoas_features.py all      --index data/dicom_index.csv --out results/features

Mask rule: pixel (row, col) is inside when (col - cx)^2 + (row - cy)^2 <= r^2, with r the
frozen pixel radius where one was frozen (three patients), otherwise radius_mm / pixel spacing.
The image passed to PyRadiomics is a one-slice volume with spacing (col, row, 1.0).
Requires pyradiomics==3.0.1 (see requirements-radiomics.txt).
"""
import argparse, json, os, sys
import numpy as np, pandas as pd, pydicom, SimpleITK as sitk

KEY = ["patient", "roi", "z_mm"]
CONFIG = "config/pyradiomics_2D_psoas_config_v1.yaml"
GEOMETRY = "data/roi_geometry/roi_geometry_frozen_all28.csv"
PILOT_REF = "results/features/six_patient_pyradiomics_2D_features_v1.csv"


def disk_mask(shape, cx, cy, r_px):
    rr, cc = np.ogrid[:shape[0], :shape[1]]
    return ((cc - cx) ** 2 + (rr - cy) ** 2) <= r_px ** 2 + 1e-9


def locate(index, series_uid, z_mm, tol=0.01):
    s = index[index.SeriesInstanceUID == series_uid]
    if s.empty:
        raise SystemExit(f"series {series_uid} is not in the DICOM index; download it from TCIA and re-index")
    d = (s.ipp_z - z_mm).abs()
    if d.min() > tol:
        raise SystemExit(f"no slice within {tol} mm of z={z_mm} in {series_uid} (closest {d.min():.3f} mm)")
    return s.loc[d.idxmin(), "path"]


def get_extractor(config):
    import logging, radiomics
    from radiomics import featureextractor
    logging.getLogger("radiomics").setLevel(logging.ERROR)
    if not radiomics.__version__.lstrip("v").startswith("3.0.1"):
        sys.exit(f"pyradiomics 3.0.1 required, found {radiomics.__version__}")
    return featureextractor.RadiomicsFeatureExtractor(config)


def measure(path, g, extractor=None):
    ds = pydicom.dcmread(path)
    hu = ds.pixel_array.astype(np.float64) * float(getattr(ds, "RescaleSlope", 1)) + float(getattr(ds, "RescaleIntercept", 0))
    sr, sc = [float(v) for v in ds.PixelSpacing]
    r_px = float(g.radius_pixels) if pd.notna(g.radius_pixels) else float(g.radius_mm) / sr
    m = disk_mask(hu.shape, int(g.center_x), int(g.center_y), r_px)
    v = hu[m]
    out = dict(series_uid=str(ds.SeriesInstanceUID), slice_z_mm=float(ds.ImagePositionPatient[2]),
               thickness_mm=float(ds.SliceThickness), pixel_spacing_row_mm=sr, pixel_spacing_col_mm=sc,
               radius_px_used=r_px, roi_pixels=int(m.sum()), mean_hu=float(v.mean()), sd_hu=float(v.std(ddof=1)),
               count_below_0=int((v < 0).sum()), count_below_minus30=int((v < -30).sum()))
    if extractor is not None:
        img = sitk.GetImageFromArray(hu[np.newaxis]); img.SetSpacing((sc, sr, 1.0))
        msk = sitk.GetImageFromArray(m[np.newaxis].astype(np.uint8)); msk.SetSpacing((sc, sr, 1.0))
        out.update({k: float(x) for k, x in extractor.execute(img, msk).items() if k.startswith("original_")})
    return out


def run(geo, index, extractor, features_for):
    rows = []
    for _, g in geo.iterrows():
        for recon, uid in [("thin", g.thin_series_uid), ("thick", g.thick_series_uid)]:
            path = locate(index, uid, g.z_mm)
            ext = extractor if features_for(g) else None
            rows.append(dict(patient=g.patient, roi=g.roi, z_mm=g.z_mm, reconstruction=recon, cohort=g.cohort,
                             uniform_qc_result=g.uniform_qc_result, **measure(path, g, ext)))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["validate", "all"])
    ap.add_argument("--index", default="data/dicom_index.csv")
    ap.add_argument("--out", default="results/features")
    a = ap.parse_args()
    index = pd.read_csv(a.index, dtype=str, keep_default_na=False)
    index["ipp_z"] = pd.to_numeric(index.ipp_z, errors="coerce")
    geo = pd.read_csv(GEOMETRY)
    ext = get_extractor(CONFIG)
    os.makedirs(a.out, exist_ok=True)

    if a.mode == "validate":
        ref = pd.read_csv(PILOT_REF)
        feats = [c for c in ref.columns if c.startswith("original_")]
        d = run(geo[geo.cohort == "six_patient_exploratory_pilot"], index, ext, lambda g: True)
        m = d.merge(ref, on=KEY + ["reconstruction"], suffixes=("", "_ref"), validate="one_to_one")
        rel = np.max([np.abs(m[f] - m[f + "_ref"]) / np.maximum(np.abs(m[f + "_ref"]), 1e-12) for f in feats], axis=0)
        ok = (len(m) == 40 and bool((m.roi_pixels == m.roi_pixels_ref).all()) and bool((m.series_uid == m.series_uid_ref).all())
              and bool((rel <= 1e-6).all()))
        rep = dict(passed=ok, observations=int(len(m)), features=len(feats), max_relative_difference=float(rel.max()))
        json.dump(rep, open(os.path.join(a.out, "validation_report.json"), "w"), indent=1)
        print(rep)
        sys.exit(0 if ok else 1)

    d = run(geo, index, ext, lambda g: g.uniform_qc_result == "screen_pass")
    low = d[[c for c in d.columns if not c.startswith("original_")]]
    low.to_csv(os.path.join(a.out, "all28_ROI_low_HU_counts.csv"), index=False)
    f = d[d.uniform_qc_result == "screen_pass"]
    f.to_csv(os.path.join(a.out, "screen_pass_pyradiomics_2D_features.csv"), index=False)
    print(f"observations measured: {len(d)}; feature rows (screen-passing ROIs): {len(f)}")


if __name__ == "__main__":
    main()
