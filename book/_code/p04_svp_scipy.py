# 論文式做法：格內計數 → scipy.ndimage.gaussian_filter → 四鄰格內插。
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from gdms_toolkit import italy as it

cat, cells = it.experiment_catalog(), it.testing_cells()
R = cat[cat.in_R & (cat.mb >= 3.0) & (cat.period == "learning")]
A = R.loc[R.year <= 2000, ["x_km", "y_km"]].to_numpy()
B = R.loc[R.year >= 2001, ["x_km", "y_km"]].to_numpy()
h = 5.0                                                  # 格邊長（km）
x0, y0 = cells.x0.min() - 100, cells.y0.min() - 100
ex = np.arange(x0, cells.x1.max() + 100, h)
ey = np.arange(y0, cells.y1.max() + 100, h)
gx, gy = np.meshgrid(ex[:-1] + h / 2, ey[:-1] + h / 2, indexing="ij")
inside = it.cell_of(gx, gy, cells) >= 0

def gain(train, test, s):
    count = np.histogram2d(*train.T, bins=(ex, ey))[0]
    z = gaussian_filter(count, s / h, mode="constant", truncate=8)
    at = [(test[:, 0] - x0) / h - 0.5, (test[:, 1] - y0) / h - 0.5]
    return np.log(map_coordinates(z, at, order=1) / z[inside].mean()).mean()

grid = np.geomspace(5, 60, 30)
for name, tr, te in (("評早期", B, A), ("評晚期", A, B)):
    v = [gain(tr, te, s) for s in grid]
    print(f"{name}：sigma {grid[np.argmax(v)]:.1f} km，每顆增益 {max(v):.2f}")
