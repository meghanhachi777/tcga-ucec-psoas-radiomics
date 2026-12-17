#!/usr/bin/env bash
# Runs the full pipeline.
#   bash run_all.sh /path/to/downloaded/TCGA-UCEC [/another/dicom/folder ...]
# Arguments are folders holding the DICOM files downloaded with data/manifests/required_series.tcia
# (any folder layout). Feature extraction needs PyRadiomics 3.0.1; if it lives in a separate
# environment, point PY_RAD at that interpreter, e.g.
#   PY_RAD=.venv-radiomics/bin/python bash run_all.sh ~/tcia/TCGA-UCEC
set -euo pipefail
[ $# -ge 1 ] || { echo "usage: bash run_all.sh DICOM_FOLDER [DICOM_FOLDER ...]"; exit 1; }
PY="${PY:-python}"
PY_RAD="${PY_RAD:-$PY}"
"$PY" scripts/00_build_dicom_index.py --roots "$@" --out data/dicom_index.csv
"$PY" scripts/01_curate_series.py --digest data/manifests/TCIA_TCGA-UCEC-2018-10-24-nbia-digest.xlsx.zip --out data/curation
"$PY" scripts/02_audit_primary_series.py --index data/dicom_index.csv --out results/audit
"$PY" scripts/03_screen_reconstruction_pairs.py --index data/dicom_index.csv --out results/audit
"$PY_RAD" scripts/04_extract_psoas_features.py validate --index data/dicom_index.csv --out results/features
"$PY_RAD" scripts/04_extract_psoas_features.py all --index data/dicom_index.csv --out results/features
"$PY" scripts/05_summarise_results.py --features results/features/screen_pass_pyradiomics_2D_features.csv --out results/summary
"$PY" scripts/06_make_roi_figures.py --index data/dicom_index.csv --out results/figures
"$PY" scripts/07_make_curation_flow_figure.py
echo "Done. Compare results/summary and results/audit with the manuscript tables."
