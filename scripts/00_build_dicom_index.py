#!/usr/bin/env python3
"""Step 0 - Index downloaded DICOM files by header, independent of folder layout.

TCIA downloads can be organised in several ways (NBIA Data Retriever "descriptive" or
"classic" directory types, or any later re-arrangement). Every later step locates images
through this index, by SeriesInstanceUID and slice position, never by folder name.

Usage
-----
    python scripts/00_build_dicom_index.py --roots /path/to/TCGA-UCEC [/another/root ...] \
        --out data/dicom_index.csv

One row per image file, with the header fields used downstream. Only headers are read.
macOS resource-fork files ("._*") are skipped. Expect about one minute per 10,000 images.
"""
import argparse, os
import numpy as np, pandas as pd, pydicom

FIELDS = ["PatientID", "StudyInstanceUID", "SeriesInstanceUID", "FrameOfReferenceUID", "SeriesDescription",
          "Modality", "Manufacturer", "ManufacturerModelName", "ConvolutionKernel", "KVP", "SliceThickness",
          "PatientPosition", "ContrastBolusAgent", "AcquisitionNumber", "AcquisitionDate", "AcquisitionTime",
          "ReconstructionDiameter", "Rows", "Columns", "RescaleSlope", "RescaleIntercept"]


def plane_of(iop):
    n = np.cross(np.asarray(iop[:3], float), np.asarray(iop[3:], float))
    return ["SAG", "COR", "AX"][int(np.argmax(np.abs(n)))]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--roots", nargs="+", required=True)
    ap.add_argument("--out", default="data/dicom_index.csv")
    a = ap.parse_args()
    rows, bad = [], 0
    for root in a.roots:
        for dp, _, files in os.walk(root):
            for f in files:
                if not f.lower().endswith(".dcm") or f.startswith("._"):
                    continue
                path = os.path.join(dp, f)
                try:
                    h = pydicom.dcmread(path, stop_before_pixels=True)
                except Exception:
                    bad += 1
                    continue
                r = {k: (str(h.get(k)).strip() if h.get(k) is not None else "") for k in FIELDS}
                iop, ipp, ps = h.get("ImageOrientationPatient"), h.get("ImagePositionPatient"), h.get("PixelSpacing")
                if iop is not None:
                    r.update(plane=plane_of(iop), **{f"iop{i}": float(v) for i, v in enumerate(iop)})
                if ipp is not None:
                    r.update(ipp_x=float(ipp[0]), ipp_y=float(ipp[1]), ipp_z=float(ipp[2]))
                if ps is not None:
                    r.update(pixel_spacing_row=float(ps[0]), pixel_spacing_col=float(ps[1]))
                r["path"] = os.path.abspath(path)
                rows.append(r)
    df = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    df.to_csv(a.out, index=False)
    print(f"indexed {len(df)} images in {df.SeriesInstanceUID.nunique()} series "
          f"({df.PatientID.nunique()} patients); unreadable files skipped: {bad}")


if __name__ == "__main__":
    main()
