#!/usr/bin/env python3
"""Tables for Figure 4A-C and E and Supplementary Figure S4B: map specimen, niche Ro/e, niche network, margin balance, CRC stage contrasts.
input : work/Figure4/_data/{niche_counts, niche_celltype_counts, niche_depth, niche_mixing}.tsv, niche_labels.parquet;
        inputs/Figure4/pretreatment_samples.tsv; clinical/M3_specimen_clinical.xlsx (sheets specimen, crc_patient)
output: work/Figure4/_data/{A_map_choice, A_map_cells, B_roe, C_pairs, C_layout, E_axis, E_by_cancer, F_pairwise}.tsv
"""
import os
from importlib.machinery import SourceFileLoader
import numpy as np, pandas as pd, pyarrow.dataset as ds
from scipy import stats

C = SourceFileLoader("cfg", os.environ["M3_ROOT"] + "/code/_shared/config_fig4.py").load_module()
V2 = C.M3 / "work/Figure4"; D = V2 / "_data"
NICHES = ["Core", "Margin_vascular", "Margin_iCAF", "Margin_myCAF", "Margin_immune", "Stroma_immune", "Stroma_myCAF", "Stroma_SMC", "Stroma_epithelium"]; EPS_C, EPS_E, MIN_N = 0.005, 0.01, 10
PRE = pd.read_csv(C.M3 / "inputs/Figure4/pretreatment_samples.tsv", sep="\t")
pre = set(PRE.sample_id)
W = pd.read_csv(D / "niche_counts.tsv", sep="\t").pivot(index="sample_id", columns="niche", values="n_cells").fillna(0)[NICHES]
Wp = W.loc[W.index.isin(pre)]

P = Wp.div(Wp.sum(1), axis=0)
H = (-(P * np.log(P.where(P > 0))).sum(1))[Wp.sum(1) >= 5000].sort_values(ascending=False)
pd.DataFrame({"sample_id": H.index[:5], "entropy": H.values[:5], "n_assigned": Wp.loc[H.index[:5]].sum(1).values}).to_csv(D / "A_map_choice.tsv", sep="\t", index=False)
pick = H.index[0]
LB = pd.read_parquet(D / "niche_labels.parquet", columns=["cell_id", "sample_id", "niche"], filters=[("sample_id", "==", pick)])
t = ds.dataset(str(C.CELLS_PARQUET)).to_table(columns=["cell_id", "x_coord", "y_coord", "cancer_type"], filter=ds.field("sample_id") == pick).to_pandas()
t.merge(LB, on="cell_id").to_csv(D / "A_map_cells.tsv", sep="\t", index=False)

M = pd.read_csv(D / "niche_celltype_counts.tsv", sep="\t").groupby(["niche", "ct"]).n.sum().unstack(fill_value=0)
E = np.outer(M.sum(1) / M.values.sum(), M.sum(0))
R = (M / E).stack().rename("roe").reset_index().merge(M.div(M.sum(1), axis=0).stack().rename("share").reset_index(), on=["niche", "ct"])
R.to_csv(D / "B_roe.tsv", sep="\t", index=False)

NM = pd.read_csv(D / "niche_mixing.tsv", sep="\t"); NM = NM[NM.sample_id.isin(pre)]
S = NM.groupby(["A", "B"]).agg(nms=("nms", "median"), n_spec=("nms", "size")).reset_index()
S.to_csv(D / "C_pairs.tsv", sep="\t", index=False)
SD = pd.read_csv(D / "niche_depth.tsv", sep="\t"); SD = SD[SD.sample_id.isin(pre)]
depth = SD.groupby("niche").median_um.median()
pct = 100 * Wp.sum(0) / Wp.values.sum()
def nms_of(a, b):
    r = S[((S.A == a) & (S.B == b)) | ((S.A == b) & (S.B == a))]
    return float(r.nms.iloc[0]) if len(r) else np.nan
y = {n: np.log2((nms_of(n, "Margin_immune") + EPS_C) / (nms_of(n, "Margin_myCAF") + EPS_C)) for n in NICHES if n not in ("Margin_immune", "Margin_myCAF")}
y["Margin_immune"], y["Margin_myCAF"] = max(y.values()), min(y.values())
pd.DataFrame({"niche": NICHES, "depth_um": [depth[n] for n in NICHES], "mix_contrast": [y[n] for n in NICHES], "cell_pct": [pct[n] for n in NICHES]}).to_csv(D / "C_layout.tsv", sep="\t", index=False)

f = Wp[["Margin_immune", "Margin_myCAF", "Margin_vascular", "Margin_iCAF"]]
f = f[(f.Margin_immune + f.Margin_myCAF) > 0]
f = f.div(f.sum(1), axis=0)
xl = pd.read_excel(C.CLIN_XLSX)
sid = [c for c in xl.columns if "sample" in str(c).lower()][0]
cid = xl[[sid, "clinic_id"]].drop_duplicates(sid).set_index(sid).clinic_id
A = pd.DataFrame({"sample_id": f.index, "cancer_type": PRE.set_index("sample_id").loc[f.index, "cancer_type"].values,
                  "patient": [cid.get(s) for s in f.index], "f_immune": f.Margin_immune.values, "f_myCAF": f.Margin_myCAF.values,
                  "axis": np.log2((f.Margin_immune.values + EPS_E) / (f.Margin_myCAF.values + EPS_E))})
c3 = pd.read_excel(C.CLIN_XLSX, sheet_name="crc_patient", usecols=["clinic_id", "Pathological_Stage"]).drop_duplicates("clinic_id").set_index("clinic_id")
def stage_num(v):
    x = str(v).strip().upper()
    for k, n in [("IV", 4), ("III", 3), ("II", 2), ("I", 1)]:
        if x.startswith(k):
            return n
    return np.nan
A["stage"] = [stage_num(c3.loc[p, "Pathological_Stage"]) if (t == "CRC" and p in c3.index) else np.nan for p, t in zip(A.patient, A.cancer_type)]
A.drop(columns="patient").to_csv(D / "E_axis.tsv", sep="\t", index=False)
by = A.groupby("cancer_type")["axis"].agg(["median", "size"]).reset_index()
by = by[by["size"] >= MIN_N].sort_values("median")
h, p = stats.kruskal(*[A.loc[A.cancer_type == c, "axis"].values for c in by.cancer_type])
by["kruskal_H"], by["kruskal_P"] = h, p
by.to_csv(D / "E_by_cancer.tsv", sep="\t", index=False)

crc = A[A.cancer_type == "CRC"].dropna(subset=["stage"]).copy(); crc["stage"] = crc.stage.clip(upper=3).astype(int)
pw = []
for a, b in [(1, 2), (1, 3), (2, 3)]:
    x, z = crc.loc[crc.stage == a, "axis"], crc.loc[crc.stage == b, "axis"]
    pw.append({"contrast": f"{a} vs {b}", "n1": len(x), "n2": len(z), "med1": x.median(), "med2": z.median(), "P": stats.mannwhitneyu(x, z).pvalue})
PW = pd.DataFrame(pw); PW.to_csv(D / "F_pairwise.tsv", sep="\t", index=False)
