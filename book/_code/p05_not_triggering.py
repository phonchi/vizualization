# 沒有任何觸發的資料，也能擬合出漂亮的分支比。
import numpy as np
from scipy.optimize import minimize

rng, T = np.random.default_rng(31), 3000.0
def hawkes(mu, n, d):                     # 真的有觸發
    gen = rng.uniform(0, T, rng.poisson(mu * T)); out = [gen]
    while len(gen):
        k = rng.poisson(n, len(gen)); gen = np.repeat(gen, k) + rng.exponential(1/d, k.sum())
        gen = gen[gen < T]; out.append(gen)
    return np.sort(np.concatenate(out))
def neyman_scott(rate, m, d):             # 看不見的中心各帶一群點，點之間互不影響
    c = rng.uniform(0, T, rng.poisson(rate * T)); k = rng.poisson(m, len(c))
    s = np.repeat(c, k) + rng.exponential(1/d, k.sum()); return np.sort(s[s < T])
def step(lo, hi, width):                  # 率只隨時間表改變的非齊次 Poisson
    seg = np.arange(0, T, width)
    return np.sort(np.concatenate([a + rng.uniform(0, width, rng.poisson(width * (hi if i % 2 else lo)))
                                   for i, a in enumerate(seg)]))
def fit(t):
    dt = np.diff(t)
    def nll(q):
        mu, n, d = np.exp(q); e = np.exp(-d * dt); S = 0.0; ll = np.log(mu)
        for x in e: S = x * (1 + S); ll += np.log(mu + n * d * S)
        return -(ll - mu * T - n * (1 - np.exp(-d * (T - t))).sum())
    r = minimize(nll, np.log([0.5, 0.5, 1.0]), method="Nelder-Mead", options=dict(maxiter=400))
    N = len(t); return np.exp(r.x), -r.fun - (N * np.log(N / T) - N)

for name, t in (("Hawkes（n = 0.5）", hawkes(0.5, 0.5, 2.0)), ("Neyman–Scott", neyman_scott(1/3, 3.0, 1.0)),
                ("率忽高忽低", step(0.3, 1.7, 50.0)), ("齊次 Poisson", np.sort(rng.uniform(0, T, 3000)))):
    q, gain = fit(t)
    print(f"{name:14s} {len(t)} 顆   估得分支比 {q[1]:.2f}   lnL 比 Poisson 多 {gain:.1f}")
