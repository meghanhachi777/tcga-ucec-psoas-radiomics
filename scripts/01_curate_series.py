#!/usr/bin/env python3
"""Step 1 - Curate the TCGA-UCEC CT series list from the TCIA NBIA digest.

Reproduces the sequential curation cascade (manuscript Table 2) and the
same-study candidate pairs used for reconstruction-pair screening.

Usage
-----
    python scripts/01_curate_series.py \
        --digest data/manifests/TCIA_TCGA-UCEC-2018-10-24-nbia-digest.xlsx.zip --out data/curation

Outputs (in --out)
------------------
    curation_cascade.csv     sequential exclusion counts (Table 2)
    ct_series_curated.csv    267 pelvis-covering CT series in 61 patients, with selection score
    primary_series.csv       one primary series per patient BEFORE header verification
                             (two were later replaced; see data/curation/primary_series_final.csv)
    same_study_pairs.csv     all pairs of curated series sharing a StudyInstanceUID (128)

Rules (applied in this order, each to the survivors of the previous step)
-------------------------------------------------------------------------
1. Modality is CT.
2. At least 40 images in the series (removes scouts, topograms and localisers).
3. Series description does not mark a reformat, scout, MIP, fusion, bone/lung or other
   derived series.
4. Series description does not mark a chest-only reconstruction.
5. Pelvic coverage: Body Part Examined == UTERUS, or the study description names pelvic
   coverage. Either signal alone fails on a different subset of cases, so both are used.
"""
import argparse, io, itertools, os, re, zipfile
import pandas as pd

PELVIS = re.compile(r"pelv|\bap\b|a[_/ ]?p\b|ap[_ ]?routine|\bcap\b|trunk|torso|whole ?body|\bwb\b", re.I)
DERIVED = re.compile(r"topogram|scout|localizer|\bloc\b|3 ?pl|smart ?prep|mip|fusion|\bcor\b|coronal|"
                     r"\bsag\b|sagittal|dose ?report|screen ?save|calibration|asset|bone|lung", re.I)
CHEST = re.compile(r"chest|thorax|\bpe\b|pulm", re.I)


def read_digest(path):
    if path.endswith(".zip"):
        z = zipfile.ZipFile(path)
        name = [n for n in z.namelist() if n.endswith(".xlsx") and not os.path.basename(n).startswith(("._", "~"))][0]
        return pd.read_excel(io.BytesIO(z.read(name)))
    return pd.read_excel(path)


def recon_mm(desc):
    m = re.search(r"\b(\d+\.\d+)\b", desc)
    return float(m.group(1)) if m else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--digest", required=True)
    ap.add_argument("--out", default="data/curation")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    df = read_digest(a.digest)
    df["sdesc"] = df["Series Description"].fillna("")
    df["stdesc"] = df["Study Description"].fillna("")

    steps = [("All series in the digest", pd.Series(True, index=df.index)),
             ("Modality is CT", df["Modality"].eq("CT")),
             ("At least 40 images per series", df["Image Count"] >= 40),
             ("Not a reformat, scout or derived series", ~df["sdesc"].str.contains(DERIVED, na=False)),
             ("Not a chest-only reconstruction", ~df["sdesc"].str.contains(CHEST, na=False)),
             ("Pelvic coverage confirmed", df["Body Part Examined"].eq("UTERUS")
              | df["stdesc"].str.contains(PELVIS, na=False))]
    keep = pd.Series(True, index=df.index)
    rows = []
    for name, rule in steps:
        before = int(keep.sum())
        keep &= rule
        rows.append(dict(criterion=name, excluded=(before - int(keep.sum())) if rows else None,
                         remaining=int(keep.sum()), patients=df.loc[keep, "Patient ID"].nunique()))
    cascade = pd.DataFrame(rows).astype({"excluded": "Int64"})
    cascade.to_csv(os.path.join(a.out, "curation_cascade.csv"), index=False)
    print(cascade.to_string(index=False))

    u = df[keep].copy()
    u["recon_mm"] = u["sdesc"].map(recon_mm)
    # transparent score: more slices, thinner reconstruction, explicit uterine tag
    u["score"] = (u["Image Count"].clip(upper=500) / 10 - u["recon_mm"].fillna(5.0) * 2
                  + u["Body Part Examined"].eq("UTERUS") * 20)
    flags = dict(
        flag_rt_planning=u["stdesc"].str.contains(r"rad ?onc", case=False, na=False)
        | u["sdesc"].str.contains(r"= ?NONE ?=", na=False),
        flag_chest_study=u["stdesc"].str.contains(r"chest|thorax", case=False, na=False)
        & ~u["stdesc"].str.contains(r"abd|pelv|\bcap\b|a/p", case=False, na=False),
        flag_petct=u["stdesc"].str.contains(r"pet", case=False, na=False),
        flag_abdomen_only=u["stdesc"].str.contains(r"abdom", case=False, na=False)
        & ~u["stdesc"].str.contains(r"pelv|\bap\b|a/p|\bcap\b", case=False, na=False))
    for k, v in flags.items():
        u[k] = v
    u["needs_review"] = u[list(flags)].any(axis=1)
    cols = ["Patient ID", "Study Instance UID", "Series Instance UID", "Series Description", "Study Description",
            "Manufacturer", "Manufacturer Model Name", "Image Count", "recon_mm", "Body Part Examined",
            "Study Date", "score", "needs_review"] + list(flags)
    u = u.sort_values(["Patient ID", "needs_review", "score"], ascending=[True, True, False])
    u[cols].to_csv(os.path.join(a.out, "ct_series_curated.csv"), index=False)
    u.groupby("Patient ID").head(1)[cols].to_csv(os.path.join(a.out, "primary_series.csv"), index=False)

    pairs = []
    for (pid, study), g in u.groupby(["Patient ID", "Study Instance UID"]):
        for x, y in itertools.combinations(g.to_dict("records"), 2):
            pairs.append(dict(patient=pid, study_uid=study, series_a=x["Series Instance UID"],
                              series_b=y["Series Instance UID"], desc_a=x["sdesc"], desc_b=y["sdesc"]))
    pairs = pd.DataFrame(pairs)
    pairs.to_csv(os.path.join(a.out, "same_study_pairs.csv"), index=False)
    print(f"\ncurated series: {len(u)} in {u['Patient ID'].nunique()} patients; "
          f"same-study candidate pairs: {len(pairs)} in {pairs.patient.nunique()} patients")


if __name__ == "__main__":
    main()
