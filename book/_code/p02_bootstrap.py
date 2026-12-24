# 四種重抽方式，同一個估計量（年率）。
import numpy as np
from scipy.stats import nbinom

y = np.array([1,1,0,0,0,1,1,6,4,0,0,0,2,1,1,0,0,0,1,8,0,0])
n, B = len(y), 20_000
rng = np.random.default_rng(20261224)

def block(L):                                   # 首尾相接的區塊重抽
    start = rng.integers(0, n, size=(B, -(-n // L)))
    idx = (start[:, :, None] + np.arange(L)) % n
    return y[idx.reshape(B, -1)[:, :n]].mean(axis=1)

tau, mu = 0.540, y.mean()                       # 前面估得的負二項
draws = {
    "逐年重抽": block(1),
    "三年區塊": block(3),
    "Poisson 模型": rng.poisson(mu, (B, n)).mean(axis=1),
    "負二項模型": nbinom.rvs(tau, tau / (tau + mu), size=(B, n), random_state=rng).mean(axis=1),
}
for name, d in draws.items():
    lo, hi = np.quantile(d, [0.025, 0.975])
    print(f"{name:10s} SE={d.std(ddof=1):.3f}  95% 百分位區間 {lo:.2f} – {hi:.2f}")
