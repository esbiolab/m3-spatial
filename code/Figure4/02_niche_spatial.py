#!/usr/bin/env python3
"""Per-specimen niche counts, niche x cell-type counts, niche depth relative to the malignant boundary and niche mixing scores.
input : work/Figure4/_data/niche_labels.parquet; inputs/shared/cells_with_regions.parquet
output: work/Figure4/_data/{niche_counts, niche_celltype_counts, niche_depth, niche_mixing}.tsv
"""
import os
from importlib.machinery import SourceFileLoader
import numpy as np, pandas as pd, pyarrow.dataset as ds
from scipy import ndimage
from scipy.spatial import cKDTree

C = SourceFileLoader("cfg", os.environ["M3_ROOT"] + "/code/_shared/config_fig4.py").load_module()
D = C.M3 / "work/Figure4/_data"
NICHES = ["Core", "Margin_vascular", "Margin_iCAF", "Margin_myCAF", "Margin_immune", "Stroma_immune", "Stroma_myCAF", "Stroma_SMC", "Stroma_epithelium"]; MIN_MIX, MIN_DEPTH = 50, 20
LB = pd.read_parquet(D / "niche_labels.parquet", columns=["cell_id", "sample_id", "niche"])
dset = ds.dataset(str(C.CELLS_PARQUET))
cnt, ctc, dep, mix = [], [], [], []
for s, g in LB.groupby("sample_id", sort=True):
    t = dset.to_table(columns=["cell_id", "celltype1", "celltype2", "x_coord", "y_coord"], filter=ds.field("sample_id") == s).to_pandas()
    t = t.merge(g[["cell_id", "niche"]], on="cell_id", how="left")
    mal = t.celltype2.astype(str).str.endswith("_Cancer").values
    nrm = (t.celltype1.astype(str) == "Epi_Normal").values
    t["ct"] = np.where(mal, "Malignant", t.celltype2.astype(str))
    L = t[t.niche.isin(NICHES)]
    vc = L.niche.value_counts()
    cnt += [{"sample_id": s, "niche": n, "n_cells": int(vc.get(n, 0))} for n in NICHES]
    ctc.append(L.groupby(["niche", "ct"]).size().rename("n").reset_index().assign(sample_id=s))
    if mal.sum() >= 100:
        m, gx, gy = C.malignant_mask(t.x_coord.values, t.y_coord.values, mal, nrm)
        if m.any():
            d_out = ndimage.distance_transform_edt(~m) * C.MASK_RES_UM; d_in = ndimage.distance_transform_edt(m) * C.MASK_RES_UM
            sd = np.where(m[gy, gx], -d_in[gy, gx], d_out[gy, gx])
            u = t.niche.isin(NICHES).values
            for n, v in pd.Series(sd[u]).groupby(t.niche.values[u]):
                if len(v) >= MIN_DEPTH:
                    dep.append({"sample_id": s, "niche": n, "n_cells": len(v), "median_um": float(v.median())})
    keep = [n for n in NICHES if vc.get(n, 0) >= MIN_MIX]
    xy = {n: L.loc[L.niche == n, ["x_coord", "y_coord"]].to_numpy() for n in keep}
    tr = {n: cKDTree(xy[n]) for n in keep}
    selfl = {n: (tr[n].count_neighbors(tr[n], C.RADIUS_UM) - len(xy[n])) / 2 for n in keep}
    for i, a in enumerate(keep):
        for b in keep[i + 1:]:
            if selfl[a] == 0 or selfl[b] == 0:
                continue
            ab = tr[a].count_neighbors(tr[b], C.RADIUS_UM); na, nb = len(xy[a]), len(xy[b])
            ma = 0.5 * (ab / selfl[a]) * (na - 1) / nb; mb = 0.5 * (ab / selfl[b]) * (nb - 1) / na
            mix.append({"sample_id": s, "A": a, "B": b, "nms": float(np.sqrt(max(ma, 0) * max(mb, 0))), "links": int(ab), "n_a": na, "n_b": nb})

pd.DataFrame(cnt).to_csv(D / "niche_counts.tsv", sep="\t", index=False)
pd.concat(ctc).to_csv(D / "niche_celltype_counts.tsv", sep="\t", index=False)
pd.DataFrame(dep).to_csv(D / "niche_depth.tsv", sep="\t", index=False)
pd.DataFrame(mix).to_csv(D / "niche_mixing.tsv", sep="\t", index=False)
