#!/usr/bin/env python3
"""Figure 6 / 07: contact classes of border cancer cells (nonmalignant cell within 15 um) in Margin_* niches for panel G: mycaf = myCAF_ACTA2 within 15 um and
no Mph_SPP1 within 30 um; spp1 = the reverse; ctrl = neither within 30 um; margin myCAF_ACTA2 (s_myCAF) and Mph_SPP1 (s_Mph_SPP1) for the spillover filter.
work/Figure6/_data/specimens.tsv, cells, niches -> work/Figure6/_data/contact_class_<cohort>.tsv (sample_id, cell_id, cell, cls)
"""
import os, numpy as np, pandas as pd
from importlib.machinery import SourceFileLoader
from scipy.spatial import cKDTree
cfg = SourceFileLoader('cfg', os.path.join(os.path.dirname(os.path.abspath(__file__)), '00_config.py')).load_module()
for coh in ['discovery', 'validation']:
    C = cfg.load_cells(coh); cls = np.full(len(C), '', object)
    for s, i in C.groupby('sample_id').indices.items():
        c = C.iloc[i]; xy = c[['x_coord', 'y_coord']].values; t = c.celltype2.values
        can = np.where(t == 'Cancer')[0]; non = np.where(t != 'Cancer')[0]; mc = np.where(t == 'myCAF_ACTA2')[0]; sp = np.where(t == 'Mph_SPP1')[0]
        if len(can) == 0 or len(non) == 0: continue
        dn = cKDTree(xy[non]).query(xy[can])[0]
        dm = cKDTree(xy[mc]).query(xy[can])[0] if len(mc) else np.full(len(can), 1e9)
        dsp = cKDTree(xy[sp]).query(xy[can])[0] if len(sp) else np.full(len(can), 1e9)
        b = dn <= 15; k = np.full(len(can), '', object)
        k[b & (dm <= 15) & (dsp > 30)] = 'mycaf'; k[b & (dsp <= 15) & (dm > 30)] = 'spp1'; k[b & (dm > 30) & (dsp > 30)] = 'ctrl'
        cls[i[can]] = k
    marg = C.niche.str.startswith('Margin_').values
    cls[marg & (C.celltype2.values == 'myCAF_ACTA2')] = 's_myCAF'; cls[marg & (C.celltype2.values == 'Mph_SPP1')] = 's_Mph_SPP1'
    K = pd.DataFrame({'sample_id': C.sample_id.values, 'cell_id': C.cell_id.values, 'cell': C.cell.values, 'cls': cls})
    K = K[(K.cls != '') & marg]; K.to_csv(f'{cfg.D}/contact_class_{coh}.tsv', sep='\t', index=False)
