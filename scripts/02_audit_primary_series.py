#!/usr/bin/env python3
"""Step 2 - Header audit of the 61 primary series (manuscript Table 3).

Reads every image of each primary series from the DICOM index, verifies slice
orientation per image, and summarises acquisition characteristics.

Usage
-----
    python scripts/02_audit_primary_series.py --index data/dicom_index.csv \
        --primary data/curation/primary_series_final.csv --out results/audit

Outputs
-------
    primary_series_header_audit.csv   one row per series (plane, thickness, spacing, kVp, ...)
    table3_acquisition_summary.txt    the values reported in Table 3

Notes
-----
* Orientation is the dominant axis of the cross product of the two direction cosines in
  ImageOrientationPatient, evaluated for EVERY image. Images whose plane differs from the
  series majority (embedded localisers) are excluded from the summaries and counted.
* The script also reports the plane of the first image of each series only, which is how
  the original check misclassified TCGA-D1-A160.
* An empty ContrastBolusAgent does not establish that no contrast was given, so the
  summary reports the presence of an entry, not contrast status.
"""
import argparse, os
import pandas as pd

MODEL_ALIASES = {"Definition AS+": "SOMATOM Definition AS+"}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--index", default="data/dicom_index.csv")
    ap.add_argument("--primary", default="data/curation/primary_series_final.csv")
    ap.add_argument("--out", default="results/audit")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    idx = pd.read_csv(a.index, dtype=str, keep_default_na=False)
    for c in ["ipp_z", "pixel_spacing_row"]:
        idx[c] = pd.to_numeric(idx[c], errors="coerce")
    prim = pd.read_csv(a.primary, dtype=str, keep_default_na=False)
    rows = []
    for _, p in prim.iterrows():
        s = idx[idx.SeriesInstanceUID == p.series_uid]
        if s.empty:
            raise SystemExit(f"series {p.series_uid} ({p.patient}) not in the index")
        s = s.sort_values("path")
        maj = s.plane.mode()[0]
        w = s[s.plane == maj]
        thk = w.SliceThickness.mode()[0]
        mode = lambda c: w[c].mode()[0]
        rows.append(dict(patient=p.patient, series_uid=p.series_uid, description=mode("SeriesDescription"),
                         images=len(s), localiser_images_excluded=len(s) - len(w),
                         plane_all_images=maj, plane_first_image_only=s.plane.iloc[0],
                         slice_thickness_mm=float(thk), images_at_majority_thickness=int((w.SliceThickness == thk).sum()),
                         pixel_spacing_mm=float(w.pixel_spacing_row.mode()[0]), kvp=float(mode("KVP")),
                         manufacturer=mode("Manufacturer"), model=mode("ManufacturerModelName"),
                         patient_position=mode("PatientPosition"), contrast_agent_entry=mode("ContrastBolusAgent"),
                         coverage_mm=float(w.ipp_z.max() - w.ipp_z.min())))
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(a.out, "primary_series_header_audit.csv"), index=False)

    man = d.manufacturer.replace({"GE MEDICAL SYSTEMS": "GE", "SIEMENS": "Siemens", "TOSHIBA": "Toshiba"})
    models = d.model.replace(MODEL_ALIASES)
    med = lambda c: f"median {d[c].median():g} (range {d[c].min():g}-{d[c].max():g})"
    lines = [f"Primary series: {len(d)} in {d.patient.nunique()} patients; images {d.images.sum()}",
             f"Plane (all images): {d.plane_all_images.value_counts().to_dict()}",
             f"Plane (first image only): {d.plane_first_image_only.value_counts().to_dict()}",
             f"Series with embedded localiser images: {(d.localiser_images_excluded > 0).sum()}",
             f"Series with mixed slice thickness: {(d.images_at_majority_thickness < d.images - d.localiser_images_excluded).sum()}",
             f"Manufacturer: {man.value_counts().to_dict()}",
             f"Distinct scanner models: {models.nunique()} ({d.model.nunique()} distinct model strings)",
             f"Slice thickness (mm): {med('slice_thickness_mm')}",
             f"In-plane pixel spacing (mm): {med('pixel_spacing_mm')}",
             f"Craniocaudal coverage (mm): {med('coverage_mm')}",
             f"Tube voltage (kVp): {d.kvp.value_counts().to_dict()}",
             f"Patient position: {d.patient_position.value_counts().to_dict()}",
             f"Contrast-agent entry present: {(d.contrast_agent_entry != '').sum()} of {len(d)} "
             f"({d.loc[d.contrast_agent_entry != '', 'contrast_agent_entry'].nunique()} distinct spellings)"]
    txt = "\n".join(lines)
    open(os.path.join(a.out, "table3_acquisition_summary.txt"), "w").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
