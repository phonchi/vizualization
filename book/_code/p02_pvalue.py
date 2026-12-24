# 開場問題的尾端機率：解析、模擬、把學習期的不確定性也算進去。
import numpy as np
from scipy.stats import binom, nbinom, poisson

N, T, n_obs, h = 27, 22, 25, 10
L = N / T * h
rng = np.random.default_rng(2)
exact = poisson.sf(n_obs - 1, L)                # P(N >= 25)，注意要減 1
print(f"期望 {L:.2f}；率已知：P(N>=25) = {exact:.6f}；誤用 sf(25) = {poisson.sf(25, L):.6f}")
for B in (1_000, 10_000, 1_000_000):
    hit = int((rng.poisson(L, B) >= n_obs).sum())
    p = (hit + 1) / (B + 1)
    print(f"  模擬 B={B:>9,d}：命中 {hit:4d}，p={p:.6f}，標準誤 {np.sqrt(p*(1-p)/B):.6f}")
print(f"率未知，條件於總數 {N+n_obs}：二項上尾 {binom.sf(n_obs-1, N+n_obs, h/(T+h)):.4f}")
tau = 0.540
print(f"逐年負二項（代入估計值）：{nbinom.sf(n_obs-1, h*tau, tau/(tau + N/T)):.4f}")
