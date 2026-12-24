# 二項分布怎麼變成 Poisson，以及隨機分流後各支流仍是獨立 Poisson。
import numpy as np
from scipy.stats import binom, poisson

L = 27 / 22                                     # 每年期望顆數
print("把一年切成 n 段，P(N=0..3)")
for n in (4, 12, 52, 365):
    p = binom.pmf(range(4), n, L / n)
    gap = 0.5 * np.abs(binom.pmf(range(60), n, L / n) - poisson.pmf(range(60), L)).sum()
    print(f"n={n:4d}", np.round(p, 4), f"與 Poisson 的總變異距離 {gap:.4f}")
print("Poisson", np.round(poisson.pmf(range(4), L), 4))

# 稀疏化：每顆 M>=5 以機率 q 達到 M>=6（GR 律，b=1.084）
rng = np.random.default_rng(2)
q = 10 ** (-1.084)
N = rng.poisson(L * 10, size=400_000)           # 十年總數
big = rng.binomial(N, q)                        # 每顆獨立決定去向
small = N - big
print(f"q={q:.4f}  期望 M>=6：{L*10*q:.3f} 顆")
print(f"模擬 M>=6：平均 {big.mean():.3f}、變異 {big.var():.3f}")
print(f"M>=6 與 M5-5.9 的相關 {np.corrcoef(big, small)[0, 1]:+.4f}")
