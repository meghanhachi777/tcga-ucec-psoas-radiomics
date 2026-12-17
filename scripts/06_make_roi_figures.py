#!/usr/bin/env python3
"""Step 6 - Figure 3 (A179 ROI and histograms) and Supplementary Figure S1 (all 20 pilot ROI pairs).

Regenerated from the frozen ROI geometry and the DICOM slices, with the same mask rule as
step 4; every panel is checked against the published pilot feature table (pixel count, mean).

Usage
-----
    python scripts/06_make_roi_figures.py --index data/dicom_index.csv --out results/figures
"""
import argparse, os
import numpy as np, pandas as pd, pydicom
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

KEY = ["patient", "roi", "z_mm"]
WL, WW, HALF = 40, 400, 28          # display window level/width (HU); crop half-width (pixels)
plt.rcParams.update({"font.family": "serif", "font.size": 8, "pdf.fonttype": 42, "axes.linewidth": 0.6})


def disk_mask(shape, cx, cy, r_px):
    rr, cc = np.ogrid[:shape[0], :shape[1]]
    return ((cc - cx) ** 2 + (rr - cy) ** 2) <= r_px ** 2 + 1e-9


def load(index, uid, g):
    s = index[index.SeriesInstanceUID == uid]
    path = s.loc[(s.ipp_z - g.z_mm).abs().idxmin(), "path"]
    ds = pydicom.dcmread(path)
    hu = ds.pixel_array.astype(float) * float(getattr(ds, "RescaleSlope", 1)) + float(getattr(ds, "RescaleIntercept", 0))
    r = float(g.radius_pixels) if pd.notna(g.radius_pixels) else float(g.radius_mm) / float(ds.PixelSpacing[0])
    return hu, disk_mask(hu.shape, int(g.center_x), int(g.center_y), r), float(ds.SliceThickness)


def outline(ax, m, y0, x0, color="#d62728"):
    s = set(zip(*np.nonzero(m)))
    for y, x in s:
        for dy, dx, xs, ys in [(-1, 0, (x - .5, x + .5), (y - .5, y - .5)), (1, 0, (x - .5, x + .5), (y + .5, y + .5)),
                               (0, -1, (x - .5, x - .5), (y - .5, y + .5)), (0, 1, (x + .5, x + .5), (y - .5, y + .5))]:
            if (y + dy, x + dx) not in s:
                ax.plot(np.array(xs) - x0, np.array(ys) - y0, color=color, lw=0.7, solid_capstyle="butt")


def show(ax, hu, m, cx, cy):
    ax.imshow(hu[cy - HALF:cy + HALF + 1, cx - HALF:cx + HALF + 1], cmap="gray", vmin=WL - WW / 2, vmax=WL + WW / 2,
              interpolation="nearest")
    outline(ax, m, cy - HALF, cx - HALF)
    ax.set_xticks([]); ax.set_yticks([])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--index", default="data/dicom_index.csv")
    ap.add_argument("--geometry", default="data/roi_geometry/roi_geometry_frozen_all28.csv")
    ap.add_argument("--reference", default="results/features/six_patient_pyradiomics_2D_features_v1.csv")
    ap.add_argument("--out", default="results/figures")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    index = pd.read_csv(a.index, dtype=str, keep_default_na=False)
    index["ipp_z"] = pd.to_numeric(index.ipp_z, errors="coerce")
    geo = pd.read_csv(a.geometry)
    geo = geo[geo.cohort == "six_patient_exploratory_pilot"]
    ref = pd.read_csv(a.reference).set_index(KEY + ["reconstruction"])

    def panel(g, recon):
        hu, m, thk = load(index, g.thin_series_uid if recon == "thin" else g.thick_series_uid, g)
        r = ref.loc[(g.patient, g.roi, g.z_mm, recon)]
        assert m.sum() == r.roi_pixels and abs(hu[m].mean() - r.original_firstorder_Mean) < 1e-9, (g.patient, g.roi, recon)
        return hu, m, thk

    # Figure 3: TCGA-D1-A179, image right, z = -347.0 mm
    g = geo[(geo.patient == "TCGA-D1-A179") & (geo.roi == "image_right") & (geo.z_mm == -347.0)].iloc[0]
    fig, axes = plt.subplots(2, 2, figsize=(5.2, 4.6), gridspec_kw=dict(height_ratios=[1.15, 1]))
    for j, recon in enumerate(["thin", "thick"]):
        hu, m, thk = panel(g, recon)
        v = hu[m]
        show(axes[0, j], hu, m, int(g.center_x), int(g.center_y))
        axes[0, j].set_title(f"{thk:g} mm reconstruction", fontsize=8)
        ax = axes[1, j]
        ax.hist(v, bins=np.arange(-100, 211, 10), color="#4c72b0", edgecolor="white", lw=0.4)
        ax.axvline(v.mean(), color="#d62728", ls="--", lw=0.9)
        ax.text(0.03, 0.95, f"mean {v.mean():.1f} HU\nSD {v.std(ddof=1):.1f} HU\n{len(v)} pixels",
                transform=ax.transAxes, va="top", fontsize=7)
        ax.set_xlim(-100, 210); ax.set_xlabel("Attenuation (HU)"); ax.set_ylabel("Pixels" if j == 0 else "")
        ax.spines[["top", "right"]].set_visible(False)
    top = max(x.get_ylim()[1] for x in axes[1]); [x.set_ylim(0, top) for x in axes[1]]
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out, f"Figure3_A179_ROI_histograms.{ext}"), dpi=300)
    plt.close(fig)

    # Figure S1: all 20 pilot ROI pairs, two parts of ten
    pairs = geo.sort_values(["patient", "z_mm", "roi"], ascending=[True, False, True]).reset_index(drop=True)
    label = {"image_left": "image left", "image_right": "image right", "candidate_A": "candidate A"}
    for part in range(2):
        fig, axes = plt.subplots(5, 4, figsize=(6.3, 8.3))
        for i, (_, g) in enumerate(pairs.iloc[part * 10:(part + 1) * 10].iterrows()):
            for j, recon in enumerate(["thin", "thick"]):
                ax = axes[i // 2, (i % 2) * 2 + j]
                hu, m, thk = panel(g, recon)
                show(ax, hu, m, int(g.center_x), int(g.center_y))
                ax.set_title(f"{thk:g} mm", fontsize=7, pad=2)
            axes[i // 2, (i % 2) * 2].text(1.04, 1.22, f"{g.patient.replace('TCGA-', '')}, {label[g.roi]}, z = {g.z_mm:g} mm",
                                           transform=axes[i // 2, (i % 2) * 2].transAxes, ha="center", fontsize=7)
        fig.subplots_adjust(left=0.02, right=0.98, top=0.95, bottom=0.01, wspace=0.06, hspace=0.42)
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(a.out, f"FigureS1_pilot_ROI_pairs_part{part + 1}.{ext}"), dpi=300)
        plt.close(fig)
    print("written:", sorted(os.listdir(a.out)))


if __name__ == "__main__":
    main()
