#!/usr/bin/env python3
"""Figure 6 / 01: cohort table and panel A flow. Discovery = CRC cohort B1 (upfront surgery) specimens of the atlas, validation = CRC cohort B1
specimens profiled after the atlas; patients without a recorded pathological N are excluded; spec_whole / whole = non-TMA specimen / patient.
inputs/Figure6/{cohort_samples.csv, clinical_patients.tsv}, clinical/M3_specimen_clinical.xlsx (sheet crc_patient), validation/ -> work/Figure6/_data/{specimens.tsv, cohort_flow.tsv}
"""
import pandas as pd, pyarrow.dataset as ds
import os
from importlib.machinery import SourceFileLoader
cfg = SourceFileLoader('cfg', os.path.join(os.path.dirname(os.path.abspath(__file__)), '00_config.py')).load_module(); M3, IN, D, CELLS_VAL = cfg.M3, cfg.IN, cfg.D, cfg.CELLS_VAL
CELLS_DISC = cfg.CELLS_DISC
C3 = pd.read_excel(f'{M3}/clinical/M3_specimen_clinical.xlsx', sheet_name='crc_patient', usecols=['SUBJID', 'Pathological_N'])
C3['pNc'] = C3.Pathological_N.astype(str).str.extract(r'(N\d)')[0]; c3 = C3.dropna(subset=['pNc']).drop_duplicates('SUBJID').set_index('SUBJID').pNc
CQ = pd.read_csv(f'{IN}/clinical_patients.tsv', sep='\t'); eq = CQ.set_index('patient_id').pN.astype(str).str.extract(r'(N\d)')[0]
CS = pd.read_csv(f'{M3}/inputs/Figure6/cohort_samples.csv')[['sample_id', 'patient_id']]
v = pd.read_csv(f'{M3}/validation/sample_overview.tsv', sep='\t'); v = v[(v.cancer_type == 'CRC') & (v.Cohort_detail == 'B1')][['sample_id']]
XL = pd.read_excel(f'{M3}/validation/M3_Rest_CRC_STAD_filtered.xlsx')[['sample_id', 'patient_id']].drop_duplicates('sample_id'); v = v.merge(XL, on='sample_id')
TMA = ds.dataset(CELLS_VAL).to_table(columns=['sample_id', 'TMA'], filter=ds.field('sample_id').isin(list(v.sample_id))).to_pandas().drop_duplicates('sample_id')
v = v.merge(TMA, on='sample_id'); v['spec_whole'] = (v.TMA == 'Non-TMA').astype(int)
TD = ds.dataset(CELLS_DISC).to_table(columns=['sample_id', 'TMA'], filter=ds.field('sample_id').isin(list(CS.sample_id))).to_pandas().drop_duplicates('sample_id')
CS = CS.merge(TD, on='sample_id', how='left'); CS['spec_whole'] = (CS.TMA == 'Non-TMA').astype(int)
for t in (CS, v): t['whole'] = t.groupby('patient_id').spec_whole.transform('max')
rows, spec = [], []
for coh, sp, pn in (('discovery', CS, c3), ('validation', v[['sample_id', 'patient_id', 'whole', 'spec_whole']], eq)):
    pts = sp.patient_id.unique(); inc = [p for p in pts if pd.notna(pn.get(p))]
    s = sp[sp.patient_id.isin(inc)].merge(CQ[['patient_id', 'pN', 'n_pos_nodes']], on='patient_id', how='left'); s['cohort'] = coh
    if coh == 'discovery': s['pN'] = s.patient_id.map(pn)
    s['Npos'] = (s.pN.astype(str).str.extract(r'(N\d)')[0] != 'N0').astype(int); spec.append(s)
    P = s.drop_duplicates('patient_id')
    r = dict(cohort=coh, n_pat=len(pts), n_spec=len(sp), no_pN=len(pts) - len(inc),
             n_inc=len(inc), inc_spec=len(s), inc_tma=int((s.spec_whole == 0).sum()), inc_whole=int((s.spec_whole == 1).sum()))
    r['N0'] = int((P.Npos == 0).sum()); r['Npos'] = int((P.Npos == 1).sum())
    rows.append(r)
S = pd.concat(spec)[['sample_id', 'patient_id', 'cohort', 'whole', 'spec_whole', 'Npos', 'pN', 'n_pos_nodes']]; S.to_csv(f'{D}/specimens.tsv', sep='\t', index=False)
F = pd.DataFrame(rows); F.to_csv(f'{D}/cohort_flow.tsv', sep='\t', index=False)
