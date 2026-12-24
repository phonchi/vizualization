# 自適應核：每顆地震的帶寬 = max(h_min, 到第 n_p 個近鄰的距離)。
import numpy as np
from scipy.spatial import cKDTree
from scipy.special import ndtr
from gdms_toolkit import italy as it

cat, cells = it.experiment_catalog(), it.testing_cells()
R = cat[cat.in_R & (cat.mb >= 3.0) & (cat.period == "learning")]
A = R.loc[R.year <= 2000, ["x_km", "y_km"]].to_numpy()
B = R.loc[R.year >= 2001, ["x_km", "y_km"]].to_numpy()
area, X0, X1, Y0, Y1 = cells.area_km2.sum(), *cells[["x0", "x1", "y0", "y1"]].to_numpy().T[..., None]

def gain(train, test, h):                                # h 可以是一個數或每顆一個
    h = np.broadcast_to(h, len(train)); x, y = train.T
    r2 = ((test[:, None] - train[None]) ** 2).sum(-1)
    dens = (np.exp(-r2 / (2 * h * h)) / (2 * np.pi * h * h)).sum(1)
    inside = ((ndtr((X1 - x) / h) - ndtr((X0 - x) / h))
              * (ndtr((Y1 - y) / h) - ndtr((Y0 - y) / h))).sum()
    with np.errstate(divide="ignore"):
        return np.log(dens / inside * area).mean()

print("設定                      帶寬中位數   評早期   評晚期")
print(f"固定 20 km                   {20:5.1f}   {gain(B, A, 20.):7.2f}  {gain(A, B, 20.):7.2f}")
for hmin in (1.0, 5.56, 15.0):
    for k in (5, 50):
        H = [np.maximum(hmin, cKDTree(t).query(t, k + 1)[0][:, k]) for t in (B, A)]
        print(f"h_min={hmin:5.2f}, n_p={k:3d}         {np.median(H[1]):7.1f}   "
              f"{gain(B, A, H[0]):7.2f}  {gain(A, B, H[1]):7.2f}")
