# 兩半目錄交叉概似：用一半畫圖，用另一半評分，選 Gaussian 帶寬。
import numpy as np
from scipy.special import ndtr
from gdms_toolkit import italy as it

cat, cells = it.experiment_catalog(), it.testing_cells()
R = cat[cat.in_R & (cat.mb >= 3.0) & (cat.period == "learning")]
early, late = R[R.year <= 2000], R[R.year >= 2001]
xy = lambda d: d[["x_km", "y_km"]].to_numpy()
area = cells.area_km2.sum()

def gain(train, test, s):
    """每顆驗證事件的平均 ln(密度 / 均勻密度)；密度在 R 內積分為 1。"""
    r2 = ((test[:, None] - train[None]) ** 2).sum(-1)
    dens = np.exp(-r2 / (2 * s * s)).sum(1) / (2 * np.pi * s * s)
    cdf = lambda edge, x: ndtr((edge.to_numpy()[:, None] - x) / s)
    inside = ((cdf(cells.x1, train[:, 0]) - cdf(cells.x0, train[:, 0]))
              * (cdf(cells.y1, train[:, 1]) - cdf(cells.y0, train[:, 1]))).sum()
    with np.errstate(divide="ignore"):
        return np.log(dens / inside * area).mean()

A, B = xy(early), xy(late)
print("sigma(km)  評早期   評晚期   拿自己評自己")
for s in (0.1, 1, 3, 10, 20, 30, 60):
    print(f"{s:8.1f} {gain(B, A, s):8.2f} {gain(A, B, s):8.2f} {gain(A, A, s):10.2f}")
grid = np.geomspace(5, 60, 30)
b1 = grid[np.argmax([gain(B, A, s) for s in grid])]
b2 = grid[np.argmax([gain(A, B, s) for s in grid])]
print(f"最佳 sigma {b1:.1f} 與 {b2:.1f} km；換成 d_c = sqrt(2) sigma 是 {b1*2**.5:.1f} 與 {b2*2**.5:.1f} km")
