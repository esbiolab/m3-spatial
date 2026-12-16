#!/usr/bin/env python3
"""Figure 6 / 08: panel G gene table. Replicated gene = FDR < 0.05 in both cohorts with the same sign, detected in >= 5% of the compared cancer cells in
both cohorts and not flagged for spillover; shown = per comparison the five replicated genes with the largest mean log2 fold change up and down.
work/Figure6/_data/de_<mycaf|spp1>_<cohort>.tsv -> work/Figure6/_data/{contact_genes.tsv, contact_gene_counts.tsv}
"""
import os, numpy as np, pandas as pd
from importlib.machinery import SourceFileLoader
cfg = SourceFileLoader('cfg', os.path.join(os.path.dirname(os.path.abspath(__file__)), '00_config.py')).load_module()
P, N = {}, []
for a in ['mycaf', 'spp1']:
    d = pd.read_csv(f'{cfg.D}/de_{a}_discovery.tsv', sep='\t').set_index('gene'); v = pd.read_csv(f'{cfg.D}/de_{a}_validation.tsv', sep='\t').set_index('gene')
    x = d[['logFC', 'adj.P.Val', 'spill', 'det', 'n_spec']].join(v[['logFC', 'adj.P.Val', 'spill', 'det', 'n_spec']], lsuffix='_d', rsuffix='_v', how='inner')
    x['rep0'] = (x['adj.P.Val_d'] < .05) & (x['adj.P.Val_v'] < .05) & (np.sign(x.logFC_d) == np.sign(x.logFC_v)) & (x.det_d >= .05) & (x.det_v >= .05)
    x['rep'] = x.rep0 & ~x.spill_d & ~x.spill_v; x['m'] = (x.logFC_d + x.logFC_v) / 2; P[a] = x
    N.append(dict(comparison=a, n_spec_d=int(x.n_spec_d.iloc[0]), n_spec_v=int(x.n_spec_v.iloc[0]), tested=len(x), replicated=int(x.rep0.sum()),
                  spill_removed=int((x.rep0 & ~x.rep).sum()), final=int(x.rep.sum()), up=int((x.rep & (x.m > 0)).sum()), down=int((x.rep & (x.m < 0)).sum())))
pd.DataFrame(N).to_csv(f'{cfg.D}/contact_gene_counts.tsv', sep='\t', index=False)
sel = []
for a in P:
    x = P[a][P[a].rep]; sel += list(x[x.m > 0].sort_values('m', ascending=False).head(5).index) + list(x[x.m < 0].sort_values('m').head(5).index)
sel = list(dict.fromkeys(sel))
FUN = {'Invasive front': ['LAMA3', 'LAMB3', 'TACSTD2'], 'Stemness and growth': ['PDGFA', 'SOX4'], 'Chemokines': ['CXCL1'],
       'Differentiation': ['KRT20', 'FCGBP', 'SELENBP1', 'CDHR1', 'DUOX2', 'CEACAM1'], 'Metabolism': ['COQ8A', 'MLXIPL'], 'Proliferation': ['MKI67', 'ORC6'], 'Other': ['BCL11A']}
fn = {g: k for k, v in FUN.items() for g in v}; assert set(sel) <= set(fn), set(sel) - set(fn)
rows = []
for a, lab in [('mycaf', 'myCAF_ACTA2'), ('spp1', 'Mph_SPP1')]:
    for g in sel:
        r = P[a].loc[g] if g in P[a].index else None
        rows.append(dict(partner=lab, gene=g, function=fn[g], logFC_d=np.nan if r is None else r.logFC_d, logFC_v=np.nan if r is None else r.logFC_v,
                         fdr_d=np.nan if r is None else r['adj.P.Val_d'], fdr_v=np.nan if r is None else r['adj.P.Val_v'], rep=bool(r is not None and r.rep)))
E = pd.DataFrame(rows); E.to_csv(f'{cfg.D}/contact_genes.tsv', sep='\t', index=False)
