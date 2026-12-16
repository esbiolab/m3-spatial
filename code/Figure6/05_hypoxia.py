#!/usr/bin/env python3
"""Figure 6 / 05: cancer-cell hypoxia (panel B) and program and feature statistics (Supplementary Fig. S6): patient score = mean over specimens of the
mean per-cell UCell score; N0 vs N+ Mann-Whitney per cohort and pooled on within-cohort ranks; Spearman between features; logistic N+ ~ hypoxia + desmoplastic margin fraction + pT (ordinal T2-T4) + cohort, the two measures z-scored within cohort.
work/Figure6/_data/{percell_ucell.parquet, specimens, desmo_fraction, proximity} -> {hypoxia, hypoxia_stats, programs_patient, programs_by_n, feature_correlation, feature_joint_model}.tsv, percell_ucell_scale.json
"""
import os, json, numpy as np, pandas as pd, statsmodels.api as sm
from importlib.machinery import SourceFileLoader
from scipy import stats
cfg = SourceFileLoader('cfg', os.path.join(os.path.dirname(os.path.abspath(__file__)), '00_config.py')).load_module()
S = cfg.specimens(); D = cfg.D; PR = ['Cell_Cycle', 'EMT', 'Hypoxia', 'Interferon', 'MYC']
U = pd.read_parquet(f'{D}/percell_ucell.parquet')
json.dump({'q02': float(U[U.cohort == 'discovery'].Hypoxia.quantile(.02)), 'q98': float(U[U.cohort == 'discovery'].Hypoxia.quantile(.98))}, open(f'{D}/percell_ucell_scale.json', 'w'))
SP = U.groupby('sample_id')[PR].mean().reset_index().merge(S, on='sample_id')
P = SP.groupby(['patient_id', 'cohort', 'whole', 'Npos'])[PR].mean().reset_index()
P.rename(columns={'Hypoxia': 'v'})[['patient_id', 'cohort', 'whole', 'Npos', 'v']].to_csv(f'{D}/hypoxia.tsv', sep='\t', index=False)
P[['patient_id', 'cohort', 'whole', 'Npos'] + PR].to_csv(f'{D}/programs_patient.tsv', sep='\t', index=False)
R = []
for coh, e in P.groupby('cohort'):
    x = e.Hypoxia; r = cfg.mw(x, e.Npos)
    R.append(dict(cohort=coh, n_N0=r['n0'], n_Npos=r['n1'], med_N0=e.Hypoxia[e.Npos == 0].median(), med_Npos=e.Hypoxia[e.Npos == 1].median(), AUC=r['AUC'], P=r['P']))
R = pd.DataFrame(R); R.to_csv(f'{D}/hypoxia_stats.tsv', sep='\t', index=False)
R = []
for p in PR:
    for coh, e in P.groupby('cohort'):
        x = e[p]; R.append(dict(program=p, cohort=coh, **cfg.mw(x, e.Npos)))
    R.append(dict(program=p, cohort='pooled', **cfg.mw(cfg.batch_rank(P, p), P.Npos)))
R = pd.DataFrame(R); R.to_csv(f'{D}/programs_by_n.tsv', sep='\t', index=False)
F = P[['patient_id', 'cohort', 'whole', 'Npos', 'Hypoxia']].rename(columns={'Hypoxia': 'hypoxia'})
F = F.merge(pd.read_csv(f'{D}/desmo_fraction.tsv', sep='\t')[['patient_id', 'v']].rename(columns={'v': 'desmo'}), on='patient_id', how='left')
F = F.merge(pd.read_csv(f'{D}/proximity.tsv', sep='\t')[['patient_id', 'v']].rename(columns={'v': 'proximity'}), on='patient_id', how='left')
FE = ['hypoxia', 'desmo', 'proximity']; Rc = []
for coh, e in list(F.groupby('cohort')) + [('pooled', F)]:
    X = e.groupby('cohort')[FE].rank(pct=True)
    for a, b in [('hypoxia', 'desmo'), ('hypoxia', 'proximity'), ('desmo', 'proximity')]:
        ok = X[a].notna() & X[b].notna(); r = stats.spearmanr(X[a][ok], X[b][ok]); Rc.append(dict(cohort=coh, a=a, b=b, n=int(ok.sum()), rho=r[0], P=r[1]))
Rc = pd.DataFrame(Rc); Rc.to_csv(f'{D}/feature_correlation.tsv', sep='\t', index=False)
zs = lambda v: (v - v.mean()) / v.std()
CQ = pd.read_csv(f'{cfg.IN}/clinical_patients.tsv', sep='\t', usecols=['patient_id', 'pT'])
F = F.merge(CQ.assign(pT=CQ.pT.astype(str).str.extract(r'T(\d)')[0].astype(float))[['patient_id', 'pT']], on='patient_id', how='left')
Rj = []
for coh, e in list(F.groupby('cohort')) + [('pooled', F)]:
    e = e.dropna(subset=['hypoxia', 'desmo', 'pT']).copy()
    for f in ['hypoxia', 'desmo']: e[f'z_{f}'] = e.groupby('cohort')[f].transform(zs)
    X = e[['z_hypoxia', 'z_desmo', 'pT']]
    if e.cohort.nunique() > 1: X = pd.concat([X, pd.get_dummies(e.cohort, drop_first=True, dtype=float)], axis=1)
    m = sm.Logit(e.Npos, sm.add_constant(X)).fit(disp=0); ci = m.conf_int()
    for f, k in [('hypoxia', 'z_hypoxia'), ('desmo', 'z_desmo'), ('pT', 'pT')]:
        Rj.append(dict(cohort=coh, n=len(e), n_discovery=int((e.cohort == 'discovery').sum()), n_validation=int((e.cohort == 'validation').sum()),
                       feature=f, OR=np.exp(m.params[k]), lo=np.exp(ci.loc[k, 0]), hi=np.exp(ci.loc[k, 1]), P=m.pvalues[k]))
Rj = pd.DataFrame(Rj); Rj.to_csv(f'{D}/feature_joint_model.tsv', sep='\t', index=False)
