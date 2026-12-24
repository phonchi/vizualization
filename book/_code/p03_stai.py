# 合成餘震：完整規模隨時間下降時，哪種估計還準？真值 b = 1
import numpy as np
from scipy.stats import norm

rng, dm, L, M = np.random.default_rng(11), 0.1, np.log(10), 6.6
def one(n=9000, T=17 / 24, c=0.01, width=0.2):
    t = np.sort(c * ((1 + T / c) ** rng.random(n) - 1))      # Omori p=1
    m = np.floor((1.5 - dm/2 + rng.exponential(1/L, n)) / dm + .5) * dm
    m50 = M - 4.5 - 0.75 * np.log10(t)                       # 一半測得到的規模
    seen = rng.random(n) < norm.cdf((m - m50) / width)
    return m[seen]
def b(x, x0):
    x = x[x >= x0 - dm / 2]
    return np.log(1 + dm / (x.mean() - x0)) / (dm * L), len(x)

rows = {}
for _ in range(400):
    m = one()
    vals, cnt = np.unique(np.rint(m / dm), return_counts=True)
    peak = vals[cnt.argmax()] * dm
    d = np.diff(m)
    pair = abs(m[1:len(m)//2*2:2] - m[:len(m)//2*2:2])
    for k, v in {"規模，MaxC": b(m, peak), "規模，MaxC+0.2": b(m, peak + .2),
                 "規模，MaxC+0.8": b(m, peak + .8),
                 "正差 ≥0.1": b(d, .1), "負差 ≥0.1": b(-d, .1),
                 "絕對差 ≥0.1": b(pair, .1), "正差 ≥0.5": b(d, .5),
                 "負差 ≥0.5": b(-d, .5)}.items():
        rows.setdefault(k, []).append(v)
print("估計法            平均 b   散布    平均筆數")
for k, v in rows.items():
    v = np.array(v)
    print(f"{k:<14s}\t{v[:,0].mean():.3f}   {v[:,0].std():.3f}   {v[:,1].mean():5.0f}")
