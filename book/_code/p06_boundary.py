"""空間核流出區域的比例：直線邊界的封閉解，與多邊形的帶號張角公式"""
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
edge = np.vstack([a + (b - a) * np.linspace(0, 1, 40, endpoint=False)[:, None] for a, b in zip(P[:-1], P[1:])] + [P[:1]])

def inside(x, y, d):
    """每段邊界對來源張開的帶號角度，乘上該方向的徑向累積機率，再加總"""
    a, b = edge[:-1] - (x, y), edge[1:] - (x, y)
    angle = np.arctan2(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0], (a * b).sum(1))
    r2 = (((a + b) / 2)**2).sum(1)
    return abs((angle * (1 - (1 + r2 / d**2)**(1 - q))).sum()) / (2 * np.pi)

cat = italy.experiment_catalog()
cat = cat[(cat.mb >= 3.0) & (cat.year >= 1990) & (cat.year <= 2011)]
F = np.array([inside(x, y, scale(m)) for x, y, m in zip(cat.x_km, cat.y_km, cat.mb)])
print(f"{len(cat)} 顆 M>=3.0：收集區內的平均比例 {F.mean():.3f}，低於 0.9 的有 {(F < .9).sum()} 顆")
