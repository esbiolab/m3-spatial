"""Figure 3, step 04: median slope across tumours, same-direction fraction and Wilcoxon signed-rank FDR per program x state.
input : work/Figure3/_data/C_slopes.parquet
output: work/Figure3/_data/C_summary.tsv
"""
import os

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests

D0 = os.environ["M3_ROOT"] + "/work/Figure3/_data"
MIN_TUMOURS = 50
R = pd.read_parquet(f"{D0}/C_slopes.parquet").dropna(subset=["slope_place"])
rows = []
for (p, s), v in R.groupby(["program", "state"]).slope_place:
    if len(v) < MIN_TUMOURS:
        continue
    m = v.median()
    rows.append(dict(program=p, state=s, n=len(v), median=m, same_dir=(np.sign(v) == np.sign(m)).mean(), P=wilcoxon(v).pvalue))
T = pd.DataFrame(rows)
T["FDR"] = multipletests(T.P, method="fdr_bh")[1]
T["robust"] = (T.FDR < 0.05) & (T.same_dir >= 0.70)
T.to_csv(f"{D0}/C_summary.tsv", sep="\t", index=False)
