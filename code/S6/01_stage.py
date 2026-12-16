#!/usr/bin/env python3
"""Supplementary Fig. S6 / 01: desmoplastic margin fraction and cancer-myCAF_ACTA2 proximity (Figure6/04 definitions) by pathological stage (panels B, C) in
pretreatment CRC specimens of the atlas, patient mean; patients after neoadjuvant chemotherapy excluded; one-sided Jonckheere-Terpstra trend test (9,999 permutations).
inputs/Figure4/pretreatment_samples.tsv, clinical/, cells, work/Figure4/_data/niche_labels.parquet -> work/S6/_data/{stage_patients.tsv, stage_jt.tsv}
"""
import os
import numpy as np, pandas as pd
from importlib.machinery import SourceFileLoader
M3 = os.environ["M3_ROOT"]
cfg = SourceFileLoader('cfg', f'{M3}/code/Figure6/00_config.py').load_module()
c4 = SourceFileLoader('c4', f'{M3}/code/_shared/config_fig4.py').load_module()
OUT = f'{M3}/work/S6/_data'
PRE = pd.read_csv(f'{M3}/inputs/Figure4/pretreatment_samples.tsv', sep='\t')
ss = PRE.loc[PRE.cancer_type == 'CRC', 'sample_id'].tolist()
C = cfg.load_cells('discovery', ss)
desmo, prox = {}, {}
n = C.groupby(['sample_id', 'niche']).size().unstack(fill_value=0)
for s, r in n.iterrows():
    m, st = r.get('Margin_myCAF', 0), r.get('Stroma_myCAF', 0)
    if m >= 20 and st >= 20: desmo[s] = m / (m + st)
for s, c in C[C.niche == 'Margin_myCAF'].groupby('sample_id'):
    ct = c.celltype2.values
    if (ct == 'Cancer').sum() < 20 or (ct == 'myCAF_ACTA2').sum() < 20: continue
    prox[s] = cfg.cpscore(c[['x_coord', 'y_coord']].values, ct)
xl = pd.read_excel(c4.CLIN_XLSX); sid = [c for c in xl.columns if 'sample' in str(c).lower()][0]
xm = xl[[sid, 'patient_id', 'clinic_id']].drop_duplicates(sid).set_index(sid)
c3 = pd.read_excel(c4.CLIN_XLSX, sheet_name='crc_patient', usecols=['clinic_id', 'Pathological_Stage', 'NAC']).drop_duplicates('clinic_id').set_index('clinic_id')
def stage_num(v):
    x = str(v).strip().upper()
    for k, q in [('IV', 4), ('III', 3), ('II', 2), ('I', 1)]:
        if x.startswith(k): return q
    return np.nan
S = pd.DataFrame({'sample_id': ss}); S['cid'] = S.sample_id.map(xm.clinic_id); S['pid'] = S.sample_id.map(xm.patient_id)
S['desmo'] = S.sample_id.map(desmo); S['proximity'] = S.sample_id.map(prox)
S = S.join(c3, on='cid'); S['stage'] = S.Pathological_Stage.map(stage_num)
P = S.groupby('pid').agg(desmo=('desmo', 'mean'), proximity=('proximity', 'mean'), stage=('stage', 'first'), NAC=('NAC', 'first'), n_spec=('sample_id', 'size')).reset_index(drop=True)
P = P[P.NAC != 'Yes'].reset_index(drop=True)
P.to_csv(f'{OUT}/stage_patients.tsv', sep='\t', index=False)
def jt(gg):
    return sum(np.sum(np.subtract.outer(gg[j], gg[i]) > 0) + 0.5 * np.sum(np.subtract.outer(gg[j], gg[i]) == 0) for i in range(3) for j in range(i + 1, 3))
Q = P.dropna(subset=['stage']).copy(); Q['st'] = Q.stage.clip(upper=3).astype(int); RJ = []
for f in ['desmo', 'proximity']:
    e = Q.dropna(subset=[f]); gs = [e.loc[e.st == s, f].values for s in (1, 2, 3)]
    obs = jt(gs); pool = np.concatenate(gs); cut = np.cumsum([len(g) for g in gs])[:-1]; rng = np.random.default_rng(0)
    null = np.array([jt(np.split(rng.permutation(pool), cut)) for _ in range(9999)])
    RJ.append(dict(feature=f, n=len(e), n_I=len(gs[0]), n_II=len(gs[1]), n_III_IV=len(gs[2]), **{f'med_{k}': np.median(g) for k, g in zip(['I', 'II', 'III_IV'], gs)}, JT=obs, P_jonckheere=(1 + np.sum(null >= obs)) / 10000))
RJ = pd.DataFrame(RJ); RJ.to_csv(f'{OUT}/stage_jt.tsv', sep='\t', index=False)
