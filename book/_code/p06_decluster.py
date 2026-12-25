"""隨機除叢：同一組觸發形狀，只切換背景（M>=3.5，1980–2011）"""
import numpy as np
from scipy.spatial import cKDTree
from gdms_toolkit import italy

cat = italy.experiment_catalog()
cat = cat[(cat.mb >= 3.5) & (cat.year >= 1980) & (cat.year <= 2011)].sort_values("t_days")
t, x, y, m = (cat[k].to_numpy(float) for k in ("t_days", "x_km", "y_km", "mb"))
m, xy = m - 3.45, np.c_[x, y]
T0, T1 = italy.year_start_days(1990), italy.year_start_days(2012)
area, target = 1.055e6, t >= T0

alpha, c, p, D, q, gamma = 1.6, 0.019, 1.17, 1.9, 1.7, 0.4        # 形狀固定
r2 = ((xy[:, None] - xy[None])**2).sum(2)                         # [j, i]
lag = np.where(t[:, None] > t, t[:, None] - t, np.inf)
s2 = D**2 * np.exp(gamma * m)
unit = np.exp(alpha * m) * (p - 1) / c * (1 + lag / c)**-p * (q - 1) / (np.pi * s2) * (1 + r2 / s2)**-q
G = lambda s: 1 - (1 + s / c)**(1 - p)
exposure = (np.exp(alpha * m) * (G(T1 - t) - G(np.maximum(T0 - t, 0)))).sum()
trigger = unit.sum(1)

def decluster(h=None, itself=True, past=False, steps=300):
    """h=None：均勻背景。h=每顆的帶寬：以背景機率加權的高斯核平滑。"""
    if h is not None:
        kernel = np.exp(-r2 / (2 * h**2)) / (2 * np.pi * h**2)
        if not itself: np.fill_diagonal(kernel, 0)
        if past: kernel = np.tril(kernel)                          # 只累加較早的事件與自己
    phi, K = np.full(len(t), 0.5), 0.2
    for _ in range(steps):
        days = T1 - T0 if h is None else T1 - t[0]
        mu = np.full(len(t), phi[target].sum() / (area * days)) if h is None else kernel @ phi / days
        phi = mu / (mu + K * trigger)                              # E 步
        K = (1 - phi[target]).sum() / exposure                     # M 步
    return phi[target].mean(), K

h = np.maximum(cKDTree(xy).query(xy, 6)[0][:, 5], 5.56)            # 第 5 近鄰，至少 5.56 km
print(f"目標 {target.sum()} 顆，歷史共 {len(t)} 顆")
for name, args in [("均勻", {}), ("固定 100 km", dict(h=100.)), ("固定 20 km", dict(h=20.)),
                   ("變帶寬", dict(h=h)), ("變帶寬，不含自己", dict(h=h, itself=False)),
                   ("固定 20 km，只看過去", dict(h=20., past=True))]:
    share, K = decluster(**args)
    print(f"{name}：背景比例 {share:.3f}，K = {K:.3f}")
