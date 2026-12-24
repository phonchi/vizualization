# 一顆 M4.2 來源事件，對一個三個月窗、一個方格、M>=5 的貢獻。
import numpy as np
from scipy.stats import norm

aM, bM, sM = 1.22, 1.0, 0.25             # Biondini et al. (2023) 表 3，EEPAS-NW
aT, bT, sT = 2.55, 0.35, 0.150
bA, sA, mu = 0.52, 1.00, 0.18
beta = 1.084 * np.log(10)

m_i, x_i, y_i = 4.2, 7096.706, 4747.850  # 1986-10-13 05:10，公里座標
lag1, lag2 = 10945.675, 11036.985        # 窗首、窗末距來源的天數
X0, X1, Y0, Y1 = 7080.010, 7122.436, 4733.593, 4776.019

eta = bM * (1 - mu) * np.exp(-beta * (aM + (bM - 1) * m_i + beta * sM**2 / 2))
f = np.diff(norm.cdf(np.log10([lag1, lag2]), aT + bT * m_i, sT))[0]
g = norm.sf(5.0, aM + bM * m_i, sM)      # 規模 5 以上；此處 Delta(m) 幾乎為 1
s_i = sA * 10 ** (bA * m_i / 2)
h = np.diff(norm.cdf([X0, X1], x_i, s_i))[0] * np.diff(norm.cdf([Y0, Y1], y_i, s_i))[0]

print(f"eta = {eta:.5f}")
print(f"時間 {f:.5f}   規模 {g:.4f}   空間 {h:.4f}（s_i = {s_i:.2f} km）")
print(f"四項相乘 = {eta * f * g * h:.3e} 顆")
