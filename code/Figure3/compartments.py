"""Figure 3 stroma compartments of one specimen: epithelial regions on a 10-um grid and 100-um adjacent-stroma bands.
input : cell x, y (um) and celltype1 of one specimen
output: compartment code per cell (0 other cells, 1 malignant epithelium, 2 nonmalignant epithelium,
        3 malignant-adjacent stroma, 4 nonmalignant-adjacent stroma)
"""
import numpy as np
from scipy import ndimage

BIN, DIL_UM, CLOSE_UM, MIN_PX, BUFFER_UM = 10, 20, 50, 50, 100
LABELS = ["Other cells", "Malignant epithelium", "Nonmalignant epithelium",
          "Malignant-adjacent stroma", "Nonmalignant-adjacent stroma"]


def grid_index(x, y):
    p = DIL_UM // BIN + CLOSE_UM // BIN + 2
    gx = ((x - x.min()) / BIN).astype(int) + p
    gy = ((y - y.min()) / BIN).astype(int) + p
    return gx, gy, (gy.max() + 2 + p, gx.max() + 2 + p)


def region_steps(gx, gy, shape, mask):
    k, c = DIL_UM // BIN, CLOSE_UM // BIN
    raw = np.zeros(shape, bool)
    raw[gy[mask], gx[mask]] = True
    img = ndimage.binary_erosion(ndimage.binary_closing(ndimage.binary_dilation(raw, iterations=k), iterations=c), iterations=k)
    lab, n = ndimage.label(img)
    sizes = ndimage.sum(img, lab, range(1, n + 1))
    img = np.isin(lab, np.where(sizes >= MIN_PX)[0] + 1)
    if not img.any():
        return raw, img, np.full(shape, np.inf)
    sd = np.where(img, -ndimage.distance_transform_edt(img) * BIN, ndimage.distance_transform_edt(~img) * BIN)
    return raw, img, sd


def region_sdist(gx, gy, shape, mask):
    if not mask.any():
        return np.full(len(gx), np.inf)
    return region_steps(gx, gy, shape, mask)[2][gy, gx]


def compartments(x, y, celltype1):
    x, y, celltype1 = np.asarray(x, float), np.asarray(y, float), np.asarray(celltype1)
    gx, gy, shape = grid_index(x, y)
    is_c, is_n = celltype1 == "Cancer", celltype1 == "Epi_Normal"
    d_c, d_n = region_sdist(gx, gy, shape, is_c), region_sdist(gx, gy, shape, is_n)
    tme = ~(is_c | is_n)
    code = np.zeros(len(x), np.int8)
    code[is_c], code[is_n] = 1, 2
    code[tme & (d_c <= BUFFER_UM) & (d_n > BUFFER_UM)] = 3
    code[tme & (d_n <= BUFFER_UM) & (d_c > BUFFER_UM)] = 4
    return code
