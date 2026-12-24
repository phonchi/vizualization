# PPE：一顆來源對 cell 87 的貢獻，再把 115 顆加起來。
import numpy as np
from gdms_toolkit import italy as it

a, d, s = 0.62, 30.0, 9.0e-13                            # Biondini et al. (2023) 表 3
c = it.testing_cells().iloc[87]
w = it.forecast_windows().iloc[19]
n = 12                                                   # 格內 12 x 12 個中點
u = (np.arange(n) + 0.5) / n
gx, gy = np.meshgrid(c.x0 + (c.x1 - c.x0) * u, c.y0 + (c.y1 - c.y0) * u)

src = it.experiment_catalog().query("mb >= 5.0 and t_days < @w.t1 - 50")
f = np.log(w.t2 / w.t1)                                  # 時間積分
g = 1 - 10 ** (-1.084 * 2.5)                             # 規模積分，5.0 到 7.5
total = s * c.area_km2
for e in src.itertuples():
    K = np.mean(1 / (np.pi * (d**2 + (gx - e.x_km)**2 + (gy - e.y_km)**2))) * c.area_km2
    total += a * (e.mb - 5.0) * K
    if str(e.time)[:16] == "1997-09-26 09:40":
        print(f"1997 年 M{e.mb}：權重 {a*(e.mb-5):.3f}，空間 {K:.4f}，"
              f"貢獻 {a*(e.mb-5)*K*f*g:.3e} 顆")
print(f"時間積分 {f:.7f}，規模積分 {g:.5f}")
print(f"{len(src)} 顆來源合計 H = {total:.4f}，期望數 {total*f*g:.5f} 顆")
