"""空間核流出區域的比例：直線邊界與多邊形的封閉解（q = 1.5），以及一般 q 的帶號張角近似"""
import numpy as np
from gdms_toolkit import italy

D, gamma, q = 1.04, 0.45, 1.5
scale = lambda m: D * np.exp(gamma * (m - 2.5) / 2)
outside = lambda h, d: 0.5 - np.arctan(h / d) / np.pi   # 只在 q = 1.5 成立
for m in (3.0, 6.0):
    print(f"M{m}：d={scale(m):.2f} km，" + "，".join(f"離界 {h} km 流出 {outside(h, scale(m)):.1%}" for h in (1, 10, 50)))

rng = np.random.default_rng(6)
d, n = scale(6.0), 400_000
r = d * np.sqrt((1 - rng.random(n))**(1 / (1 - q)) - 1)
print(f"抽樣核對 M6、10 km：{np.mean(r * np.cos(2 * np.pi * rng.random(n)) > 10):.1%}")

P = italy.collection_polygon()[["x_km", "y_km"]].to_numpy()
split = lambda n: np.vstack([a + (b - a) * np.linspace(0, 1, n, endpoint=False)[:, None] for a, b in zip(P[:-1], P[1:])] + [P[:1]])

def angles(x, y, d, edge):
    """任意 q：每段邊界的帶號張角，乘上該段中點方向的徑向累積機率，再加總（近似）"""
    a, b = edge[:-1] - (x, y), edge[1:] - (x, y)
    angle = np.arctan2(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0], (a * b).sum(1))
    r2 = (((a + b) / 2)**2).sum(1)
    return abs((angle * (1 - (1 + r2 / d**2)**(1 - q))).sum()) / (2 * np.pi)

def exact(x, y, d):
    """q = 1.5：每條邊與來源圍成的三角形所張立體角，帶號相加（封閉解）"""
    a, b = P[:-1] - (x, y), P[1:] - (x, y)
    ra, rb = (d + np.sqrt(d**2 + (v**2).sum(1)) for v in (a, b))
    return abs(np.arctan2(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0], ra * rb + (a * b).sum(1)).sum()) / np.pi

cat = italy.experiment_catalog()
cat = cat[(cat.mb >= 3.0) & (cat.year >= 1990) & (cat.year <= 2011)]
cat = cat[italy.in_collection_region(cat.lon, cat.lat)]
src = list(zip(cat.x_km, cat.y_km, scale(cat.mb)))
F = np.array([exact(*s) for s in src])
print(f"{len(cat)} 顆 M>=3.0：收集區內的平均比例 {F.mean():.4f}，低於 0.9 的有 {(F < .9).sum()} 顆")
for n in (40, 160):
    A = np.array([angles(*s, split(n)) for s in src]); k = np.abs(A - F).argmax()
    print(f"每邊切 {n} 段：平均 {A.mean():.4f}；最差一顆 {A[k]:.3f}（正確 {F[k]:.3f}）")
