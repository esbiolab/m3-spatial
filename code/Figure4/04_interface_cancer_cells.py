#!/usr/bin/env python3
"""Cancer cells in the Core and the four margin niches, with the distance to their nearest TME cell.
input : work/Figure4/_data/niche_labels.parquet; data/object/cells/cells_final.parquet
output: work/Figure4/_data/interface_cancer_cells.parquet
"""
import os
import pandas as pd, pyarrow.parquet as pq
from scipy.spatial import cKDTree
P = os.environ["M3_ROOT"]; D = f"{P}/work/Figure4/_data"
IFACE = ["Core", "Margin_immune", "Margin_vascular", "Margin_iCAF", "Margin_myCAF"]
LB = pd.read_parquet(f"{D}/niche_labels.parquet", columns=["cell_id", "sample_id", "niche"])
LB = LB[LB.niche.isin(IFACE)]
rows = []
for sid, g in LB.groupby("sample_id"):
    d = pq.read_table(f"{P}/data/object/cells/cells_final.parquet",
                      columns=["cell_id", "x_coord", "y_coord", "celltype1", "patient_id", "cancer_type"], filters=[("sample_id", "==", sid)]).to_pandas()
    tme = d[~d.celltype1.isin(["Cancer", "Epi_Normal"])]
    c = d[d.celltype1 == "Cancer"].merge(g[["cell_id", "niche"]], on="cell_id")
    if len(c) == 0 or len(tme) == 0:
        continue
    c["dmin_tme"] = cKDTree(tme[["x_coord", "y_coord"]].to_numpy()).query(c[["x_coord", "y_coord"]].to_numpy(), k=1)[0]
    c["sample_id"] = sid
    rows.append(c[["cell_id", "sample_id", "patient_id", "cancer_type", "niche", "dmin_tme"]])
R = pd.concat(rows, ignore_index=True); R.to_parquet(f"{D}/interface_cancer_cells.parquet", index=False)
