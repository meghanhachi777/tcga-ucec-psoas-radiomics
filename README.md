# TCGA-UCEC psoas reference-tissue radiomics

Code and derived data for the manuscript

> **CT Slice-Thickness–Associated Radiomic Variability in Psoas Reference Tissue: An Exploratory
> Analysis of the TCGA-UCEC Collection**

The study audits the CT holdings of the public TCGA-UCEC collection, screens it for pairs of
thin and thick reconstructions of the same acquisition, and describes how 93 PyRadiomics
features of a psoas reference tissue differ between those reconstructions in a six-patient
exploratory pilot and a nine-patient post hoc sensitivity analysis.

**Scope.** This is a descriptive reconstruction-sensitivity analysis. It is not tumour
radiomics, not a test–retest repeatability study and not a predictive model. The regions of
interest (ROIs) were placed by the study author and have **not** been validated by a qualified
imaging specialist; see "Limitations" below.

---

## Repository layout

```
scripts/                 analysis pipeline, steps 00-07 (run in order)
config/                  PyRadiomics configuration (bin width 25 HU, original image, no resampling)
data/
  manifests/             TCIA NBIA digest (2018-10-24), full-collection manifest, and
                         required_series.tcia (the 171 series this pipeline needs)
  curation/              curation outputs (Table 2) and the final list of 61 primary series
  roi_geometry/          frozen ROI geometry: per-patient protocol files and one consolidated
                         table of all 28 documented ROIs (roi_geometry_frozen_all28.csv)
  registers/             ROI screening register (v3)
results/
  audit/                 Table 3 header audit; reconstruction-pair screening (Table 4)
  features/              PyRadiomics feature tables, low-attenuation counts, validation report
  summary/               Tables 6 and 7, Supplementary Tables S3a and S4, low-attenuation results
  supplementary/         Supplementary Tables S1-S4 as submitted
  figures/               Figures 1, 3 and S1
  legacy_original_screening/   tables from the first pair screening (see "Correction" below)
```

DICOM images are **not** included. They are public on The Cancer Imaging Archive (TCIA).

## Pipeline

| Step | Script | Produces | Manuscript |
|---|---|---|---|
| 00 | `00_build_dicom_index.py` | header index of every downloaded image (`data/dicom_index.csv`) | — |
| 01 | `01_curate_series.py` | curation cascade, curated series, primary series, same-study pairs | Table 2, Fig. 1a |
| 02 | `02_audit_primary_series.py` | per-image header audit of the 61 primary series | Table 3 |
| 03 | `03_screen_reconstruction_pairs.py` | same-acquisition slice-thickness pairs | Table 4, Fig. 1b, Table S1 |
| 04 | `04_extract_psoas_features.py` | masks, low-HU counts, 93 features; `validate` mode | Methods, Table S2 |
| 05 | `05_summarise_results.py` | patient-level summaries | Tables 6, 7, S3, S4 |
| 06 | `06_make_roi_figures.py` | Figure 3 and Figure S1 from frozen geometry | Fig. 3, Fig. S1 |
| 07 | `07_make_curation_flow_figure.py` | Figure 1 | Fig. 1 |

Every step locates images through the header index, by `SeriesInstanceUID` and slice position,
so the folder layout of the TCIA download does not matter.

## How to reproduce

1. **Download the images.** Open `data/manifests/required_series.tcia` in the
   [NBIA Data Retriever](https://wiki.cancerimagingarchive.net/x/2QKPBQ) and download to any
   folder (about 26,000 images).
2. **Install.** Steps 00–03 and 05–07 need `requirements-analysis.txt`. Step 04 needs
   PyRadiomics 3.0.1, which does not build against NumPy 2; use a separate environment as
   described in `requirements-radiomics.txt`.
3. **Run.**
   ```bash
   pip install -r requirements-analysis.txt
   PY_RAD=.venv-radiomics/bin/python bash run_all.sh /path/to/download
   ```
   `04_extract_psoas_features.py validate` stops the run unless it reproduces the published pilot
   feature table (40 observations, 93 features; tolerance 1e-6 relative).

The pipeline was run end to end from a clean copy of this repository before release; every
table and figure listed above was reproduced exactly (largest relative feature difference
5.5e-15). Software used for the published analysis: Python 3.12.10 (pandas 3.0.5, NumPy 2.4.6,
pydicom 3.0.2, SimpleITK 2.5.6) for curation and tabulation; Python 3.11.18 with PyRadiomics
3.0.1, NumPy 1.26.4, SimpleITK 2.5.7, PyWavelets 1.9.0 and pydicom 3.0.2 for features.

## Key definitions

**Curation (step 01)**, applied sequentially: CT; at least 40 images; no reformat, scout, MIP,
fusion or other derived series; not a chest-only reconstruction; pelvic coverage by
`Body Part Examined = UTERUS` or a study description naming pelvic coverage. 912 → 267 series
in 61 patients.

**Orientation (step 02)** is checked on *every* image (dominant axis of the normal to the two
direction cosines). Reading only the first image misclassified one axial series that begins
with an embedded localiser.

**Reconstruction-pair screening (step 03)**, applied to the 128 same-study pairs of curated series:

1. both series axial and without duplicate slice positions;
2. near-identical spatial extent: IoU(B₁, B₂) = Vol(B₁ ∩ B₂) / Vol(B₁ ∪ B₂) **≥ 0.90**, where *B* is
   the smallest axis-aligned box in patient coordinates containing the corner-pixel centres of
   every image. 0.90 is a **retrospective reproducibility threshold**: the cut-off used in the
   original screening was not recorded, and 0.90 reproduces its classification exactly (retained
   pairs 0.92–1.00, no other pair above 0.82);
3. same acquisition: identical `AcquisitionNumber`, and the earliest **and** latest
   `AcquisitionTime` of the two series each agree within 1 s;
4. slice thickness differs, `ConvolutionKernel` identical.

Result: 49 pairs pass step 2, 25 pass step 3, and **18 pairs in 10 patients** pass step 4
(14 GE STANDARD, 4 Siemens B40f).

**Features (step 04):** single axial slice, native HU, no resampling or normalisation, fixed bin
width 25 HU, original image only, first-order (18), GLCM (24), GLDM (14), GLRLM (16), GLSZM (16),
NGTDM (5) = 93 features. Circular ROI mask: pixel included when
(col − cx)² + (row − cy)² ≤ r², with the frozen pixel radius (7 px, three patients) or 6 mm.

**Summaries (step 05):** symmetric relative difference
d = 100·|f_thick − f_thin| / ((|f_thick| + |f_thin|)/2); median over a patient's ROI pairs →
median over the features of a class → median, minimum and maximum over patients.

## Correction to the first pair screening

The screening as first run compared the `AcquisitionTime` of **one image per series**. Helical
scanners stamp each image with its own time, so for seven Siemens pairs that comparison gave
9–19 s (about one scan's duration), although their full acquisition-time ranges coincide within
0.31 s. Four of these are slice-thickness pairs with an identical kernel (three in TCGA-D1-A0ZU,
one in TCGA-D1-A17K). The released script compares the full time ranges and finds 18 pairs in 10
patients instead of 14 in 9. The four added pairs were identified after the radiomic analyses
and have no ROIs, so no radiomic result changes. The first screening's tables are kept in
`results/legacy_original_screening/` for transparency.

## Limitations

Six patients (pilot) and nine (sensitivity analysis), all with analysed pairs from GE scanners
with one kernel; ROIs placed by one person without expert anatomical validation, blinding or a
second observer; pilot selection not prospectively specified; the numeric ROI screen
(> 1 % of thick-reconstruction pixels below −30 HU) was chosen after inspection of the data;
single-slice texture at one bin width. See the manuscript for details.

## Data sources and citation

Imaging: The Cancer Imaging Archive, TCGA-UCEC collection
(https://doi.org/10.7937/K9/TCIA.2016.GKJ0ZWAC), CC BY 3.0. Please cite the collection and TCIA
(Clark et al., J Digit Imaging 2013;26:1045–1057) when reusing the derived tables.
Ethics: the PUCP Research Ethics and Scientific Integrity Office determined that the project
does not require ethics committee review (Certificate 045-2026-NR-OETIIC/PUCP).

Code: MIT License (see `LICENSE`). Please cite the article (and `CITATION.cff`) if you use it.
