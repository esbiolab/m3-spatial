#!/usr/bin/env python3
"""
Shared configuration for the Figure 4 niche scripts (Python side).

paths, niche classification parameters, malignant-mask construction and
composition helpers; loaded by Figure4/01-03, 07, 09 and S6/01.
"""

import os
from pathlib import Path
import numpy as np

M3      = Path(os.environ["M3_ROOT"])
FIG4    = M3 / "inputs/Figure4_niche"
CLIN    = M3 / "clinical"

CELLS_PARQUET = M3 / "inputs/shared/cells_with_regions.parquet"
CLIN_XLSX     = CLIN / "M3_specimen_clinical.xlsx"   # sheets: specimen (default), crc_patient, reference_qc

# ---- niche classification parameters ---------------------------------------
RADIUS_UM   = 50.0    # neighbourhood radius for the composition vector
N_BOOT      = 40      # consensus resamples
BOOT_FRAC   = 0.80
TRAIN_PER_S = 1500    # cells sampled per specimen for the training set
PROB_THR    = 0.70    # classifier probability below which a cell is unassigned
SEED        = 42

# ---- malignant mask --------------------------------------------------------
# A 20 um raster; a pixel is malignant with MASK_MIN_CELLS cancer cells or more,
# morphological closing at MASK_CLOSE_UM, and normal-epithelium-only pixels
# subtracted (malignant takes pixel-level precedence).
MASK_RES_UM       = 20.0
MASK_CLOSE_UM     = 40.0
MASK_MIN_CELLS    = 2      # cancer cells per pixel
MASK_MIN_NORMAL   = 2      # normal-epithelial cells per pixel
MASK_CLOSE_PX     = int(round(MASK_CLOSE_UM / MASK_RES_UM))


def clr(P: np.ndarray, eps: float = 1e-4) -> np.ndarray:
    """Centred log-ratio of a row-wise composition matrix."""
    L = np.log(P + eps)
    return L - L.mean(axis=1, keepdims=True)


def malignant_mask(x, y, is_cancer, is_normal_epi):
    """
    Rasterised malignant mask. Returns (mask, gx, gy) where gx/gy index each
    cell into the raster. The closing uses a square structuring element of
    side 2*MASK_CLOSE_PX+1.
    """
    from scipy import ndimage

    gx = np.floor((x - np.min(x)) / MASK_RES_UM).astype(int)
    gy = np.floor((y - np.min(y)) / MASK_RES_UM).astype(int)
    H, W = gy.max() + 1, gx.max() + 1

    ct = np.zeros((H, W), int)
    np.add.at(ct, (gy[is_cancer], gx[is_cancer]), 1)
    nt = np.zeros((H, W), int)
    np.add.at(nt, (gy[is_normal_epi], gx[is_normal_epi]), 1)

    tumour = ct >= MASK_MIN_CELLS
    normal_only = (nt >= MASK_MIN_NORMAL) & ~tumour     # malignant wins a tie

    if MASK_CLOSE_PX > 0 and tumour.any():
        k = 2 * MASK_CLOSE_PX + 1
        tumour = ndimage.binary_closing(tumour, np.ones((k, k)))
    return tumour & ~normal_only, gx, gy
