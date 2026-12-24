# 十顆地震的 b 值：從平均數到三種公式、兩種標準誤與不對稱區間
import numpy as np

m = np.array([2.5, 2.5, 2.5, 2.6, 2.6, 2.7, 2.8, 3.0, 3.2, 3.6])
mc, dm, N, L = 2.5, 0.1, len(m), np.log(10)      # mc 是最低規模箱的箱心
u = m.mean() - mc                                 # 平均超額

aki = 1 / (L * u)                                 # 把箱心當成連續門檻：錯
utsu = 1 / (L * (u + dm / 2))                     # 門檻改成箱左界
exact = np.log(1 + dm / u) / (dm * L)             # 幾何分布的精確解
print(f"平均 {m.mean():.2f}，u = {u:.2f}")
print(f"未修正 {aki:.3f}   Utsu {utsu:.3f}   精確 {exact:.3f}")

# 直接對幾何分布的對數概似做數值最大化，核對精確解
j = np.rint((m - mc) / dm)
grid = np.linspace(0.3, 3, 270001)
logr = -grid * L * dm
loglik = N * np.log1p(-np.exp(logr)) + j.sum() * logr
print(f"數值最大化 {grid[loglik.argmax()]:.3f}")

se_aki = exact / np.sqrt(N)
se_sb = L * exact**2 * np.sqrt(((m - m.mean())**2).sum() / (N * (N - 1)))
c = 1 + dm / u
h = np.sqrt(c / N)
b1 = np.log((c + h) / (1 + h)) / (dm * L)
b2 = np.log((c - h) / (1 - h)) / (dm * L)
print(f"標準誤：Aki {se_aki:.3f}，Shi–Bolt {se_sb:.3f}")
print(f"1σ 區間 [{b1:.2f}, {b2:.2f}]：向下 {exact - b1:.2f}，向上 {b2 - exact:.2f}")
