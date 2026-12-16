"""Figure 3, step 03: per-tumour change of each malignant-adjacent stroma state around a cancer cell per 1 SD of its program score.
input : data/object/cells/cells_final.parquet; work/Figure3/_data/mp_scores.parquet
output: work/Figure3/_data/{C_slopes.parquet, C_specimens.tsv}
usage : python 03_neighbour_slopes.py [workers=8]
"""
import os
import sys
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import statsmodels.api as sm
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compartments import compartments

M3 = os.environ["M3_ROOT"]
PQ = f"{M3}/data/object/cells/cells_final.parquet"
D0 = f"{M3}/work/Figure3/_data"
MPQ = f"{D0}/mp_scores.parquet"
R_UM, TOUCH_UM, MIN_NB, MIN_CANCER, MIN_TME, MIN_ENDO, MIN_CELLS, MAX_CELLS, MIN_STATE = 50.0, 12.0, 5, 500, 200, 20, 200, 20000, 20
MPS = ["Cell_Cycle", "MYC", "Hypoxia", "EMT", "Interferon"]
LN2 = np.log(2)
MAXITER, TOL = 100, 1e-8


def poisson_slope(y, X, off):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = sm.GLM(y, X, family=sm.families.Poisson(), offset=off).fit(maxiter=MAXITER, tol=TOL)
    return r.params[1] / LN2, bool(r.converged), int(r.fit_history["iteration"])


def qdummies(v, q=5):
    r = pd.qcut(pd.Series(v).rank(method="first"), q, labels=False).to_numpy()
    return np.stack([(r == k).astype(float) for k in range(1, q)], 1)


def one(sid):
    d = pq.read_table(PQ, columns=["sample_id", "x_coord", "y_coord", "celltype1", "celltype2", "cell_id"],
                      filters=[("sample_id", "==", sid)]).to_pandas()
    d["cls"] = compartments(d.x_coord.values, d.y_coord.values, d.celltype1.values)
    tme = d[~d.celltype1.isin(["Cancer", "Epi_Normal"])]
    mp = pq.read_table(MPQ, columns=["sample_id", "cell_id"] + MPS, filters=[("sample_id", "==", sid)]).to_pandas()
    can = d[d.celltype1 == "Cancer"].merge(mp[["cell_id"] + MPS], on="cell_id").dropna(subset=MPS)
    endo = tme[tme.celltype1 == "Endothelial"]
    if len(can) < MIN_CANCER or len(tme) < MIN_TME or len(endo) < MIN_ENDO:
        return None
    zall = (can[MPS] - can[MPS].mean()) / can[MPS].std(ddof=0)
    adj = tme[tme.cls == 3]
    if len(adj) < MIN_TME:
        return None
    cxy = can[["x_coord", "y_coord"]].to_numpy()
    dmin = cKDTree(tme[["x_coord", "y_coord"]].to_numpy()).query(cxy, k=1)[0]
    nb = cKDTree(adj[["x_coord", "y_coord"]].to_numpy()).query_ball_point(cxy, r=R_UM)
    nn = np.fromiter((len(v) for v in nb), int, len(nb))
    dves = cKDTree(endo[["x_coord", "y_coord"]].to_numpy()).query(cxy, k=1)[0]
    keep = np.flatnonzero((nn >= MIN_NB) & (dmin > TOUCH_UM))
    if len(keep) < MIN_CELLS:
        return None
    rng = np.random.default_rng(1)
    if len(keep) > MAX_CELLS:
        keep = np.sort(rng.choice(keep, MAX_CELLS, replace=False))
    states = sorted(adj.celltype2.unique()); sidx = {s: i for i, s in enumerate(states)}; K = len(states)
    lab = adj.celltype2.map(sidx).to_numpy(); rep = np.repeat(np.arange(len(keep)), nn[keep])
    cnt = np.bincount(rep * K + lab[np.concatenate([nb[i] for i in keep])], minlength=len(keep) * K).reshape(len(keep), K)
    off = np.log(nn[keep].astype(float))
    place = np.column_stack([qdummies(dmin[keep]), qdummies(dves[keep])])
    rows = []
    for m in MPS:
        z = zall[m].to_numpy()[keep]; z = (z - z.mean()) / z.std()
        X1 = np.column_stack([np.ones(len(keep)), z, place])
        for s_, k in sidx.items():
            y = cnt[:, k].astype(float)
            if y.sum() < MIN_STATE:
                continue
            b1, c1, i1 = poisson_slope(y, X1, off)
            rows.append(dict(sample_id=sid, program=m, state=s_, n_nb=int(y.sum()), slope_place=b1, conv_place=c1, n_iter_place=i1))
    return rows, dict(sample_id=sid, n_cancer=len(can), n_used=len(keep), median_nb=float(np.median(nn[keep])))


if __name__ == "__main__":
    sids = sorted(pq.read_table(MPQ, columns=["sample_id"]).to_pandas().sample_id.unique())
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 8) as pool:
        res = [r for r in pool.map(one, sids) if r is not None]
    R = pd.DataFrame([x for r in res for x in r[0]]); S = pd.DataFrame([r[1] for r in res])
    meta = pq.read_table(PQ, columns=["sample_id", "cancer_type", "patient_id", "treatment_status"]).to_pandas().drop_duplicates("sample_id")
    S = S.merge(meta, on="sample_id", how="left")
    R.to_parquet(f"{D0}/C_slopes.parquet", index=False); S.to_csv(f"{D0}/C_specimens.tsv", sep="\t", index=False)
