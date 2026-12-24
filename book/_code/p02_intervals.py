# 觀測到 N 顆，期望數的五種 95% 區間（SciPy，自己寫）。
import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2, norm

N, T = 27, 22.0
z = norm.ppf(0.975)

def loglik(L):                                  # 省略不含 L 的 -ln N!
    return N * np.log(L) - L

def drop(L):                                    # 剖面概似：比最高點低多少，再加 1.92
    return loglik(L) - loglik(N) + z**2 / 2

root = np.sqrt(N + z**2 / 4)
table = {
    "Wald": (N - z * np.sqrt(N), N + z * np.sqrt(N)),
    "Wald（ln 率）": (N * np.exp(-z / np.sqrt(N)), N * np.exp(z / np.sqrt(N))),
    "score": (N + z**2 / 2 - z * root, N + z**2 / 2 + z * root),
    "概似比": (brentq(drop, 1, N), brentq(drop, N, 100)),
    "Garwood": (chi2.ppf(0.025, 2 * N) / 2, chi2.ppf(0.975, 2 * N + 2) / 2),
}
for name, (lo, hi) in table.items():
    print(f"{name:10s} 期望數 {lo:7.3f} – {hi:7.3f}   年率 {lo/T:.3f} – {hi/T:.3f}")
