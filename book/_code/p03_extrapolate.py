# 由小地震外推 M≥5：預測新資料的誤差，與檢查同一批資料的差距
import numpy as np
from gdms_toolkit import italy

cat = italy.experiment_catalog()
m = cat.loc[cat.in_R & (cat.period == "learning"), "mb"].round(1).to_numpy()
dm, L = 0.1, np.log(10)
seen = ((m >= 4.95) & (m < 7.5)).sum()

print(f"實際 M≥5：{seen} 顆，Poisson 標準差 {np.sqrt(seen):.1f}")
print("門檻    N      b     外推   外推誤差   同一批資料的差距／標準差")
for mc in (2.5, 3.0, 3.5, 4.0):
    x = m[m >= mc - dm / 2]
    n, h = len(x), 5.0 - mc
    b = np.log(1 + dm / (x.mean() - mc)) / (dm * L)
    mean = n * 10 ** (-b * h)
    rel = np.sqrt(1 / n + (L * h * b) ** 2 / n)       # 顆數與 b 互相獨立
    # 觀測的 M≥5 也參與了 N 與 b 的估計：給定 N，殘差變異要扣掉共變異
    r, k = 10 ** (-b * dm), round(h / dm)
    p = r ** k
    var = n * (p * (1 - p) - (k * p * (1 - r)) ** 2 / r)
    print(f"{mc}  {n:6d}  {b:.3f}  {mean:5.1f}   {mean * rel:4.1f}      {(mean - seen) / var ** 0.5:4.1f}")
