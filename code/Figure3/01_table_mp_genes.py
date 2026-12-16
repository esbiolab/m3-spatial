"""Figure 3, step 01: Supplementary Table S2, the panel genes of the five cancer-cell programs.
input : work/Figure3/_data/mp_program_genes.tsv
output: work/Figure3/_data/Supplementary_Table_S2_MP_programs.xlsx
usage : python 01_table_mp_genes.py [output.xlsx]
"""
import os
import re
import sys
import zipfile

import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter

M3 = os.environ["M3_ROOT"]
G = pd.read_csv(f"{M3}/work/Figure3/_data/mp_program_genes.tsv", sep="\t")
OUT = sys.argv[1] if len(sys.argv) > 1 else f"{M3}/work/Figure3/_data/Supplementary_Table_S2_MP_programs.xlsx"
TITLE = "Supplementary Table S2. Panel genes of the five cancer-cell programs"
NAME = {"Hypoxia": "Hypoxia", "Interferon": "Interferon", "EMT": "EMT", "Cell_Cycle": "Cell cycle", "MYC": "MYC"}
ORDER = ["Hypoxia", "Interferon", "EMT", "Cell_Cycle", "MYC"]
G = G[G.n_specimens_measured > 0].copy()
G["mp"] = G.mp.map(lambda s: re.sub(r"\s+", " ", s).strip())
G["program"] = pd.Categorical(G.program, ORDER, ordered=True)
G = G.sort_values("program", kind="stable")

header = ["Program", "Meta-program", "Gene"]
rows = [[NAME[r.program], r.mp, r.gene] for _, r in G.iterrows()]
wb = Workbook(); ws = wb.active; ws.title = "Genes"
ws.append([TITLE]); ws["A1"].font = Font(bold=True)
ws.append(header)
for c in ws[2]:
    c.font = Font(bold=True)
for r in rows:
    ws.append(r)
ws.freeze_panes = "A3"
for j, h in enumerate(header, 1):
    ws.column_dimensions[get_column_letter(j)].width = min(max(len(str(h)), *(len(str(r[j - 1])) for r in rows)) + 2, 60)
wb.properties.creator = ""
wb.properties.lastModifiedBy = ""
wb.save(OUT)

APP = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
       '<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties" '
       'xmlns:vt="http://schemas.openxmlformats.org/officeDocument/2006/docPropsVTypes"/>')
tmp = OUT + ".tmp"
with zipfile.ZipFile(OUT) as zi, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zo:
    for it in zi.infolist():
        zo.writestr(it, APP if it.filename == "docProps/app.xml" else zi.read(it.filename))
os.replace(tmp, OUT)
