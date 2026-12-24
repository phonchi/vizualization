# 抽 Omori 等待時間：自己寫反函數，和 etas 4.1.0 的抽樣函數比較。
import numpy as np
from etas.simulation import simulate_aftershock_time_untapered, simulate_aftershock_time
from scipy.stats import kstest

c, p, n = 0.02, 1.2, 100_000
rng = np.random.default_rng(1); np.random.seed(1)            # etas 用 NumPy 的全域亂數
cdf = lambda x: 1 - (1 + x / c)**(1 - p)

mine = c * ((1 - rng.random(n))**(-1 / (p - 1)) - 1)
pkg = simulate_aftershock_time_untapered(np.log10(c), p - 1, size=n)   # 套件的 omega = p - 1
taper = simulate_aftershock_time(np.log10(c), p - 1, 3.0, size=n)      # tau = 1000 天的指數截尾
print("理論中位數", round(c * (2**(1 / (p - 1)) - 1), 3), "天")
for name, x in (("反函數", mine), ("etas", pkg), ("etas 截尾", taper)):
    print(f"{name:8s} 中位數 {np.median(x):6.3f} 天   超過 1000 天 {np.mean(x > 1000):6.2%}   "
          f"與未截尾 Omori 的 KS 距離 {kstest(x, cdf).statistic:.4f}")
