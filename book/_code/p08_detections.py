# 多重辨識：群內互換斜率為 -1 的模擬資料，比較四種斜率。
import numpy as np

rng = np.random.default_rng(8)
J, n = 34, 3                                  # 34 個主震，各 3 組辨識
Mm = rng.uniform(5.0, 7.0, J)
g = np.repeat(np.arange(J), n)
center = 3.0 + 0.4 * (Mm - 6)                 # 各主震的 log10 T 中心
truth = center[g] + rng.normal(0, 0.30, J*n)  # 潛在 log10 T
alpha = 3.0 + 0.8 * (Mm - 6) + rng.normal(0, 0.15, J)
x = truth + rng.normal(0, 0.15, J*n)          # 兩軸都有散布
y = alpha[g] - (truth - center[g]) + rng.normal(0, 0.15, J*n)

def demean(v):
    return v - (np.bincount(g, v) / n)[g]     # 減去所屬主震的平均

def slope(u, v):
    u, v = u - u.mean(), v - v.mean()
    return (u @ v) / (u @ u)

xc, yc = demean(x), demean(y)
b, b_rev = slope(xc, yc), slope(yc, xc)       # 面積對時間、時間對面積
rma = np.sign(xc @ yc) * np.sqrt((yc @ yc) / (xc @ xc))

res = yc - b * xc
S = xc @ xc
naive = np.sqrt(res @ res / (J*n - J - 1) / S)
score = np.bincount(g, xc * res)              # 以主震為單位加總
robust = np.sqrt(J / (J-1) * score @ score) / S

print(f"忽略主震的 OLS      {slope(x, y):+.3f}")
print(f"群內 OLS（y 對 x）   {b:+.3f}   一般 SE {naive:.3f}，cluster SE {robust:.3f}")
print(f"反向線換回原座標     {1 / b_rev:+.3f}")
print(f"群內 RMA            {rma:+.3f}   b*b' = r^2 = {b * b_rev:.3f}")
