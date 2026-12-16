#!/usr/bin/env python3
"""Figure 6 / 03: accuracy of the 02 niche-transfer classifier (Supplementary Fig. S6F). Specimen-level 5-fold cross-validation over the atlas
specimens (folds by random permutation, seed 42); each fold trains the 02 classifier on the training specimens and predicts every held-out cell.
inputs/Figure4_niche/02_neighbourhood/_data, work/Figure4/_data/niche_labels.parquet -> work/Figure6/_data/niche_cv_{confusion, metrics, specimen_fraction}.tsv
"""
import os
import numpy as np, pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import confusion_matrix, precision_recall_fscore_support
M3 = os.environ["M3_ROOT"]; NB = f'{M3}/inputs/Figure4_niche/02_neighbourhood/_data'; O = f'{M3}/work/Figure6/_data'
V0 = pd.read_csv(f'{NB}/vocabulary.tsv', sep='\t').label.tolist(); can = [i for i, v in enumerate(V0) if v.startswith('Cancer_')]; non = [i for i, v in enumerate(V0) if not v.startswith('Cancer_')]
def feats(P47):
    T = P47[:, :-1] / np.maximum(P47[:, :-1].sum(1, keepdims=True), 1e-9); L = np.log(P47 + 1e-3); return np.hstack([L - L.mean(1, keepdims=True), T])
def p47(rows):
    B = np.asarray(RAW[rows], np.float64); return np.column_stack([B[:, non], B[:, can].sum(1)])
RAW = np.load(f'{NB}/nb_prop.npy', mmap_mode='r'); IDX = pd.read_parquet(f'{NB}/nb_index.parquet')
NL = pd.read_parquet(f'{M3}/work/Figure4/_data/niche_labels.parquet', columns=['cell_id', 'niche'])
assert len(NL) == len(IDX) and (NL.cell_id.values[::1000] == IDX.cell_id.values[::1000]).all()
y = NL.niche.values; grp = IDX.groupby('sample_id').indices; specs = np.array(sorted(grp))
fold = dict(zip(specs, np.random.default_rng(42).permutation(np.arange(len(specs)) % 5)))
pred = np.empty(len(IDX), dtype=object)
for k in range(5):
    tr = [s for s in specs if fold[s] != k]; te = [s for s in specs if fold[s] == k]; r = np.random.default_rng(42 + k)
    sub = np.sort(np.concatenate([r.choice(grp[s], min(1500, len(grp[s])), replace=False) for s in tr]))
    clf = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.1, random_state=42).fit(feats(p47(sub)), y[sub])
    rows = np.sort(np.concatenate([grp[s] for s in te]))
    for a in range(0, len(rows), 1_000_000):
        pred[rows[a:a + 1_000_000]] = clf.predict(feats(p47(rows[a:a + 1_000_000])))
CL = ['Core', 'Margin_immune', 'Margin_vascular', 'Margin_iCAF', 'Margin_myCAF', 'Stroma_immune', 'Stroma_myCAF', 'Stroma_SMC', 'Stroma_epithelium', 'other', 'unassigned']
pd.DataFrame(confusion_matrix(y, pred, labels=CL), index=pd.Index(CL, name='original'), columns=CL).to_csv(f'{O}/niche_cv_confusion.tsv', sep='\t')
p, rc, f, n = precision_recall_fscore_support(y, pred, labels=CL, zero_division=0)
pd.DataFrame(dict(niche=CL, n_cells=n, precision=p, recall=rc, F1=f)).to_csv(f'{O}/niche_cv_metrics.tsv', sep='\t', index=False)
D = pd.DataFrame(dict(sample_id=IDX.sample_id.values, original=y, predicted=pred)); out = []
for s, g in D.groupby('sample_id'):
    a, b = (g.original == 'Margin_myCAF').sum(), (g.original == 'Stroma_myCAF').sum(); c, d = (g.predicted == 'Margin_myCAF').sum(), (g.predicted == 'Stroma_myCAF').sum()
    out.append(dict(sample_id=s, original_desmo=a, original_fibrotic=b, predicted_desmo=c, predicted_fibrotic=d))
pd.DataFrame(out).to_csv(f'{O}/niche_cv_specimen_fraction.tsv', sep='\t', index=False)
