#!/usr/bin/env python3
"""Core immune measures per balance specimen: core cancer-cell antigen presentation, CD274 and IDO1; core CD8 T-cell proportion and cytotoxicity.
input : work/Figure4/_data/{F_core_programs.tsv, core_genes_Cancer.parquet, core_genes_CD8T.parquet, niche_labels.parquet, interface_cancer_cells.parquet}
output: work/Figure4/_data/G_core_immune.tsv
"""
import os
import numpy as np, pandas as pd, pyarrow.dataset as ds
M = os.environ["M3_ROOT"]; D = f'{M}/work/Figure4/_data'
S = list(pd.read_csv(f'{D}/F_core_programs.tsv', sep='\t').sample_id)
T = ds.dataset(f'{M}/data/object/cells/cells_final.parquet').to_table(columns=['cell_id', 'sample_id', 'celltype1', 'celltype2'], filter=ds.field('sample_id').isin(S)).to_pandas()
T = T.merge(pd.read_parquet(f'{D}/niche_labels.parquet', columns=['cell_id', 'niche']), on='cell_id', how='left')
lc = lambda k, t: np.log2(1e6 * k / t + 1)
C = pd.read_parquet(f'{D}/core_genes_Cancer.parquet').merge(T[['cell_id', 'celltype1', 'niche']], on='cell_id')
C = C.merge(pd.read_parquet(f'{D}/interface_cancer_cells.parquet', columns=['cell_id', 'dmin_tme']), on='cell_id', how='left')
C = C[(C.celltype1 == 'Cancer') & (C.niche == 'Core') & (C.dmin_tme > 12)]
A = C.groupby('sample_id')[['total', 'HLA-A', 'TAP1', 'TAP2', 'NLRC5', 'CD274', 'IDO1']].sum()
R = pd.DataFrame({'antigen_presentation': np.mean([lc(A[g], A.total) for g in ['HLA-A', 'TAP1', 'TAP2', 'NLRC5']], axis=0),
                  'CD274': lc(A.CD274, A.total), 'IDO1': lc(A.IDO1, A.total)}, index=A.index)
E = pd.read_parquet(f'{D}/core_genes_CD8T.parquet').merge(T[['cell_id', 'celltype2', 'niche']], on='cell_id')
E = E[E.celltype2.str.startswith('CD8T_') & (E.niche == 'Core')]
CYT = ['GZMA', 'GZMB', 'GZMH', 'GZMK', 'GNLY', 'PRF1']
core_n = T[T.niche == 'Core'].groupby('sample_id').size()
R['cd8_proportion'] = (E.groupby('sample_id').size().reindex(R.index, fill_value=0) / core_n.reindex(R.index)).values
P = E.groupby('sample_id')[['total'] + CYT].sum(); P['n'] = E.groupby('sample_id').size(); P = P[P.n >= 20]
P['cytotoxicity'] = np.mean([lc(P[g], P.total) for g in CYT], axis=0)
R = R.join(P[['cytotoxicity']], how='left').rename_axis('sample_id').reset_index()
R.to_csv(f'{D}/G_core_immune.tsv', sep='\t', index=False)
