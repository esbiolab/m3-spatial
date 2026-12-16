#!/usr/bin/env python3
"""Niche labels: tumour-content tier (Core, Margin, Stroma) x dominant TME compartment for every cell, from consensus
clustering of the 50-um neighbourhood compositions and cohort-wide classification.
input : inputs/Figure4_niche/02_neighbourhood/_data/{nb_prop.npy, nb_index.parquet, vocabulary.tsv}
output: work/Figure4/_data/{niche_labels.parquet, niche_quality.tsv, niche_profile.tsv}
"""
import os
from importlib.machinery import SourceFileLoader
import numpy as np, pandas as pd
from sklearn.cluster import MiniBatchKMeans, AgglomerativeClustering
from sklearn.linear_model import LogisticRegression
from sklearn.decomposition import NMF
from scipy.optimize import linear_sum_assignment

C = SourceFileLoader("cfg", os.environ["M3_ROOT"] + "/code/_shared/config_fig4.py").load_module()
NB = C.FIG4 / "02_neighbourhood/_data"; OUT = C.M3 / "work/Figure4/_data"
RAW = np.load(NB / "nb_prop.npy", mmap_mode="r"); IDX = pd.read_parquet(NB / "nb_index.parquet")
V0 = pd.read_csv(NB / "vocabulary.tsv", sep="\t").label.tolist()
can = [i for i, v in enumerate(V0) if v.startswith("Cancer_")]; non = [i for i, v in enumerate(V0) if not v.startswith("Cancer_")]
TME = [V0[i] for i in non]
def comp47(block):
    B = np.asarray(block, np.float64); return np.column_stack([B[:, non], B[:, can].sum(1)])
def tme_prop(P47):
    T = P47[:, :-1]; return T / np.maximum(T.sum(1, keepdims=True), 1e-9)
MIN_NICHE_PCT = 2.0

rng = np.random.default_rng(C.SEED)
sub = np.sort(np.concatenate([rng.choice(ii, min(C.TRAIN_PER_S, len(ii)), replace=False) for _, ii in IDX.groupby("sample_id").indices.items()]))
P47 = comp47(RAW[sub]); mal = P47[:, -1]

def consensus(X, ref, k, n_runs=C.N_BOOT):
    Xr = X[ref]; Co = np.zeros((len(ref), len(ref)), np.float32); Cn = np.zeros_like(Co)
    for b in range(n_runs):
        r = np.random.default_rng(C.SEED + b); take = r.choice(len(X), int(C.BOOT_FRAC * len(X)), replace=False)
        lab = MiniBatchKMeans(k, n_init=5, random_state=C.SEED + b, batch_size=4096).fit(X[take]).predict(Xr)
        seen = np.isin(ref, take); m = seen[:, None] & seen[None, :]; Cn += m; Co += m & (lab[:, None] == lab[None, :])
    M = np.where(Cn > 0, Co / np.maximum(Cn, 1), 0.0)
    lab = AgglomerativeClustering(k, metric="precomputed", linkage="average").fit_predict(1 - M)
    st = np.array([M[i, lab == lab[i]].mean() for i in range(len(lab))]); v = M[np.triu_indices_from(M, 1)]
    core = np.zeros(len(lab), bool)
    for c in np.unique(lab):
        m = lab == c; core[m] = st[m] >= np.median(st[m])
    q = {"PAC": float(((v > 0.1) & (v < 0.9)).mean()), "median_strength": float(np.median(st)), "frac_above_0.8": float((st > 0.8).mean()),
         "min_cluster_frac": float(np.bincount(lab).min() / len(lab))}
    return lab, core, q

qual, prof_rows = [], []
X1 = C.clr(P47).astype(np.float32); ref1 = np.sort(rng.choice(len(X1), 8000, replace=False))
lab1, core1, q = consensus(X1, ref1, 3); qual.append({"level": "tier", **q})
ms = pd.Series(mal[ref1]).groupby(lab1).mean().sort_values()
TIER = {ms.index[0]: "Stroma", ms.index[1]: "Margin", ms.index[2]: "Core"}
clf1 = LogisticRegression(max_iter=3000).fit(X1[ref1][core1], np.vectorize(TIER.get)(lab1[core1]))
tier_sub = clf1.predict(X1)

lym = [v for v in TME if v.startswith(("CD4T", "CD8T", "B_", "NK"))]; mye = [v for v in TME if v.startswith(("Mph", "cDC", "pDC", "Mast", "Neut", "Mono"))]
GROUP = {"Immune": lym + mye, "Vascular": [v for v in TME if v.startswith("Endo")] + ["Pericyte"], "myCAF": ["myCAF_ACTA2"],
         "iCAF": ["iCAF_IL6"], "SMC": ["SMC"], "Epithelium": [v for v in TME if v.startswith("Epi")]}
NICHE_OF = {("Margin", "Immune"): "Margin_immune", ("Margin", "Vascular"): "Margin_vascular", ("Margin", "myCAF"): "Margin_myCAF",
            ("Margin", "iCAF"): "Margin_iCAF", ("Stroma", "Immune"): "Stroma_immune", ("Stroma", "SMC"): "Stroma_SMC",
            ("Stroma", "Epithelium"): "Stroma_epithelium"}
ms = np.flatnonzero(np.isin(tier_sub, ["Margin", "Stroma"])); Xt = tme_prop(P47[ms])
ref2 = np.sort(rng.choice(len(Xt), min(6000, len(Xt)), replace=False))
def nmf_fit(X, seed):
    m = NMF(K_PROG, init="nndsvda", random_state=seed, max_iter=500, tol=1e-4).fit(X); return m, m.components_.sum(1)
def prog_share(m, s, X):
    W = m.transform(X) * s[None, :]; return W / np.maximum(W.sum(1, keepdims=True), 1e-12)
OTH = [v for v in TME if not any(v in g for g in GROUP.values())]
def compartments(m, s_):
    H = m.components_ / s_[:, None]
    G = np.column_stack([H[:, [TME.index(v) for v in GROUP[g]]].sum(1) for g in GROUP] + [H[:, [TME.index(v) for v in OTH]].sum(1)])
    return np.array(list(GROUP) + ["other"])[G.argmax(1)]
for K_PROG in range(5, 13):
    nmf, nmf_s = nmf_fit(Xt, C.SEED); PROG = compartments(nmf, nmf_s)
    if set(GROUP) <= set(PROG): break
CN = list(GROUP)
def comp_share(m, s_, P, X):
    Sh = prog_share(m, s_, X); return np.column_stack([Sh[:, P == g].sum(1) for g in CN])
Co = np.zeros((len(ref2), len(ref2)), np.float32); Cn = np.zeros_like(Co)
for b in range(C.N_BOOT):
    r = np.random.default_rng(C.SEED + b); take = r.choice(len(Xt), int(C.BOOT_FRAC * len(Xt)), replace=False)
    m, s_ = nmf_fit(Xt[take], C.SEED + b); lab = comp_share(m, s_, compartments(m, s_), Xt[ref2]).argmax(1)
    seen = np.isin(ref2, take); mm = seen[:, None] & seen[None, :]; Cn += mm; Co += mm & (lab[:, None] == lab[None, :])
M = np.where(Cn > 0, Co / np.maximum(Cn, 1), 0.0); v = M[np.triu_indices_from(M, 1)]
lab = AgglomerativeClustering(len(CN), metric="precomputed", linkage="average").fit_predict(1 - M)
st = np.array([M[i, lab == lab[i]].mean() for i in range(len(lab))])
qual.append({"level": "TME_compartment", "PAC": float(((v > 0.1) & (v < 0.9)).mean()), "median_strength": float(np.median(st)),
             "frac_above_0.8": float((st > 0.8).mean()), "min_cluster_frac": float(np.bincount(lab).min() / len(lab))})
H = pd.DataFrame(nmf.components_ / nmf_s[:, None], columns=TME)
for i in range(K_PROG):
    prof_rows.append({"tier": "program", "niche": f"P{i}:{PROG[i]}", **{f"top{j + 1}": f"{a} {x * 100:.0f}" for j, (a, x) in
                      enumerate(H.iloc[i].sort_values(ascending=False).head(6).items())}})
pd.DataFrame(qual).to_csv(OUT / "niche_quality.tsv", sep="\t", index=False)

tierA = np.empty(len(RAW), dtype=object); progA = np.empty(len(RAW), dtype=object); prob = np.zeros(len(RAW), np.float32)
for a in range(0, len(RAW), 500000):
    b = min(a + 500000, len(RAW)); P = comp47(RAW[a:b])
    p1 = clf1.predict_proba(C.clr(P)); tierA[a:b] = clf1.classes_[p1.argmax(1)]; prob[a:b] = p1.max(1)
    pg = np.full(b - a, "", dtype=object); m = tierA[a:b] != "Core"
    if m.any():
        pg[m] = np.array(CN)[comp_share(nmf, nmf_s, PROG, tme_prop(P[m])).argmax(1)]
    progA[a:b] = pg
combo = np.where(tierA == "Core", "Core", np.char.add(np.char.add(tierA.astype(str), "|"), progA.astype(str))).astype(object)
combo[prob < C.PROB_THR] = "unassigned"
cs = pd.Series(combo).value_counts(normalize=True).mul(100)
keep = {c for c in cs.index if c not in ("unassigned",) and cs[c] >= MIN_NICHE_PCT}
def name_of(c):
    if c in ("Core", "unassigned"): return c
    if c not in keep: return "other"
    t, p = c.split("|"); return NICHE_OF.get((t, p), c.replace("|", "_"))
niche = pd.Series(combo).map({c: name_of(c) for c in cs.index}).values
L = pd.DataFrame({"cell_id": IDX.cell_id.values, "sample_id": IDX.sample_id.values, "niche": niche, "prob": prob})
L.to_parquet(OUT / "niche_labels.parquet", index=False)
allp = pd.DataFrame(prof_rows)
pct = L.niche.value_counts(normalize=True).mul(100).round(2)
T47 = pd.DataFrame(P47, columns=TME + ["Malignant"])
nsub = pd.Series(niche[sub])
rows = []
for n in [x for x in pct.index if x not in ("unassigned", "other")]:
    mm = (nsub == n).values; T = T47[mm]; Tt = T[TME].div(T[TME].sum(1).clip(lower=1e-9), axis=0).mean()
    rows.append({"tier": n.split("_")[0], "niche": n,
                 "pct_cells": pct[n], "malignant_share": round(float(T["Malignant"].mean()), 3),
                 **{f"top{j + 1}": f"{a} {x * 100:.0f}" for j, (a, x) in enumerate(Tt.sort_values(ascending=False).head(6).items())}})
allp = pd.concat([pd.DataFrame(rows), allp], ignore_index=True); allp.to_csv(OUT / "niche_profile.tsv", sep="\t", index=False)
