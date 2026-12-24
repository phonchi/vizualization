"""Amatrice 主震對 Norcia 一格、2016-09-30 起 91.31 天的第一代貢獻"""
import numpy as np
from gdms_toolkit import italy, italy_models

P = italy_models.PARAMS["ETAS"]
beta = italy.BETA                                # b = 1.084，與預報快取相同
cat = italy.experiment_catalog()
window = italy.forecast_windows().iloc[19]
cell = italy.testing_cells().iloc[87]
src = cat[(cat.mb >= 2.5) & (cat.t_days < window.t1)]
t, m, x, y = (src[k].to_numpy(float) for k in ("t_days", "mb", "x_km", "y_km"))

kappa = P["K"] * np.exp(P["alpha"] * (m - 2.5))
e = 1 - P["p"]
time = ((window.t2 - t + P["c"])**e - (window.t1 - t + P["c"])**e) / e
d = P["D"] * np.exp(P["gamma"] * (m - 2.5) / 2)  # 空間尺度（公里）

# q = 1.5 時，矩形積分有封閉解（四個角的 arctan）
corner = lambda u, v: np.arctan(u * v / (d * np.sqrt(d**2 + u**2 + v**2))) / (2 * np.pi)
u0, u1, v0, v1 = cell.x0 - x, cell.x1 - x, cell.y0 - y, cell.y1 - y
space = corner(u1, v1) - corner(u0, v1) - corner(u1, v0) + corner(u0, v0)
mass = np.exp(-beta * 2.5) - np.exp(-beta * 5.0) # 規模 5.0–7.5
rate = kappa * time * space * mass

i = np.flatnonzero((m == 6.2) & (src.year.to_numpy() == 2016))[0]
print(f"主震：產能 {kappa[i]:.4f}，時間 {time[i]:.4f}，d = {d[i]:.3f} km，")
print(f"      空間 {space[i]:.5f}，規模 {mass:.6f}，相乘 {rate[i]:.3e}")
for k in np.argsort(-rate)[:3]:
    print(f"{src.time.iloc[k]:%m-%d %H:%M} M{m[k]}：{rate[k]:.2e}（空間 {space[k]:.2f}，時間 {time[k]:.2f}）")
print(f"{len(src)} 顆來源合計 {rate.sum():.5f}")
for lo, hi in ((2.45, 3.45), (3.45, 4.45), (4.45, 5.45), (5.45, 8)):
    use = (m > lo) & (m < hi)
    print(f"  M{lo + .05:.1f}–{min(hi - .05, 7.5):.1f}：{rate[use].sum() / rate.sum():6.1%}")
print(f"預報快取（空間用 400 點抽樣，含背景）{italy_models.get_forecast('ETAS')[19, 87].sum():.5f}")
