"""Figure 3, step 02: stroma compartments of the paired specimens and their cell-state counts.
input : data/object/cells/cells_final.parquet
output: work/Figure3/_data/{B_inventory.csv, B_meta.csv, B_counts.csv, A_exemplar_cells.csv, state_lineage.tsv}
"""
import os
import sys

import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compartments import compartments

M3 = os.environ["M3_ROOT"]
PQ = f"{M3}/data/object/cells/cells_final.parquet"
OUT = f"{M3}/work/Figure3/_data"
EXEMPLAR = "SXP_25060050_S_1"
MIN_EPI, MIN_TME = 200, 100

a = pq.read_table(PQ, columns=["sample_id", "celltype1", "celltype2", "cancer_type", "TMA"]).to_pandas()
lin = a.loc[~a.celltype1.isin(["Cancer", "Epi_Normal"]), ["celltype2", "celltype1"]].drop_duplicates().sort_values(["celltype1", "celltype2"])
assert not lin.celltype2.duplicated().any()
lin.to_csv(f"{OUT}/state_lineage.tsv", sep="\t", index=False)
inv = a.groupby("sample_id").agg(
    cancer_type=("cancer_type", "first"), TMA=("TMA", "first"),
    n_cancer=("celltype1", lambda s: (s == "Cancer").sum()),
    n_normal=("celltype1", lambda s: (s == "Epi_Normal").sum())).reset_index()
del a
inv["paired"] = (inv.n_cancer >= MIN_EPI) & (inv.n_normal >= MIN_EPI)
inv.to_csv(f"{OUT}/B_inventory.csv", index=False)

counts, meta = [], []
for sid in inv[inv.paired].sample_id:
    d = pq.read_table(PQ, columns=["sample_id", "x_coord", "y_coord", "celltype1", "celltype2"],
                      filters=[("sample_id", "==", sid)]).to_pandas()
    code = compartments(d.x_coord.values, d.y_coord.values, d.celltype1.values)
    for comp, k in [("malignant", 3), ("nonmalignant", 4)]:
        c = d.loc[code == k].groupby("celltype2").size().rename("n").reset_index()
        c["sample_id"], c["comp"] = sid, comp
        counts.append(c)
    meta.append(dict(sample_id=sid, n_mal=int((code == 3).sum()), n_non=int((code == 4).sum())))
    if sid == EXEMPLAR:
        pd.DataFrame({"x": d.x_coord, "y": d.y_coord, "celltype2": d.celltype2, "cls": code}).to_csv(
            f"{OUT}/A_exemplar_cells.csv", index=False)

C = pd.concat(counts)
M = pd.DataFrame(meta).merge(inv[["sample_id", "cancer_type", "TMA"]], on="sample_id")
M["keep"] = (M.n_mal >= MIN_TME) & (M.n_non >= MIN_TME)
M.to_csv(f"{OUT}/B_meta.csv", index=False)
W = C[C.sample_id.isin(M[M.keep].sample_id)].pivot_table(
    index="celltype2", columns=["sample_id", "comp"], values="n", aggfunc="sum", fill_value=0)
W.columns = [f"{s}|{c}" for s, c in W.columns]
W.to_csv(f"{OUT}/B_counts.csv")
