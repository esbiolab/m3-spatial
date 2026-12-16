"""Eligibility of CRC and gastric specimens for the paired malignant versus nonmalignant epithelial comparison.

input : work/Figure2/_data/04_epithelial_cancer_normal_pseudobulk_metadata.tsv; sample/sample_meta.csv;
        clinical/M3_specimen_clinical.xlsx
output: work/Figure2/_data/eligible_samples.csv
"""
import os
from pathlib import Path

import openpyxl
import pandas as pd

ROOT = Path(os.environ["M3_ROOT"])
OUT = ROOT / "work/Figure2/_data"
OUT.mkdir(parents=True, exist_ok=True)

pb = pd.read_csv(OUT / "04_epithelial_cancer_normal_pseudobulk_metadata.tsv", sep="\t")
meta = pd.read_csv(ROOT / "sample/sample_meta.csv")
counts = pb.pivot(index="sample_id", columns="cell_type", values="n_cells").reset_index()
counts = counts.rename(columns={"Cancer": "n_Cancer", "Epi_Normal": "n_Epi_Normal"})
df = counts.merge(meta, on="sample_id", validate="one_to_one")
df = df[df.cancer_type.isin(["CRC", "STAD"])].copy()

wb = openpyxl.load_workbook(ROOT / "clinical/M3_specimen_clinical.xlsx", read_only=True, data_only=True)
rows = wb["specimen"].iter_rows(values_only=True)
header = next(rows)
site = pd.DataFrame(rows, columns=header)[["sample_id", "sampling_type"]]
df = df.merge(site, on="sample_id", how="left", validate="one_to_one")

# specimens whose nonmalignant epithelium was not confirmed on pathology review
PATHOLOGY_EXCLUDED = ["SXP_25020032_S_1", "SXP_25020047_S_1", "SXP_25030018_S_1", "SXP_25010012_S_1",
                      "SXP_25010013_S_1", "SXP_25030070_S_1", "SXP_25050050_S_1", "SXP_25050069_S_1"]
CRC_SITES = {"Colon", "Ascending colon", "Sigmoid colon", "Transverse colon", "Rectum", "Cecum"}

def reasons(r):
    out = []
    if r.treatment_status != "pre_treatment": out.append("not_pre_treatment")
    if r.meta != "primary": out.append("not_primary")
    site_ok = str(r.sampling_type).strip() in CRC_SITES if r.cancer_type == "CRC" else str(r.sampling_type).strip() == "Stomach"
    if not site_ok: out.append("not_target_organ")
    if min(r.n_Cancer, r.n_Epi_Normal) < 100: out.append("fewer_than_100_cells")
    if r.sample_id in PATHOLOGY_EXCLUDED: out.append("pathology_review")
    return ";".join(out)

df["exclusion_reason"] = df.apply(reasons, axis=1)
df["include_primary"] = df.exclusion_reason == ""
cols = ["sample_id", "patient_id", "cancer_type", "include_primary", "exclusion_reason", "n_Cancer", "n_Epi_Normal",
        "sampling_type", "meta", "treatment_status"]
df[cols].sort_values(["cancer_type", "patient_id", "sample_id"]).to_csv(OUT / "eligible_samples.csv", index=False)
