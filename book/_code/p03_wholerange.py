# 全規模範圍法：GR 乘上偵測機率 Φ((m−μ_d)/λ_d)，三個參數一起估
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm
from gdms_toolkit import italy

dm, L = 0.1, np.log(10)
def neg_loglik(p, m, k):
    b, mu, lam = p
    if b <= 0 or lam <= 0:
        return np.inf
    logw = -b * L * (m - 2) + norm.logcdf((m - mu) / lam)
    top = logw.max()                               # log-sum-exp，避免溢位
    return -(k * (logw - top)).sum() + k.sum() * np.log(np.exp(logw - top).sum())

def fit(values, lo):
    m, k = np.unique(np.rint(values / dm).astype(int), return_counts=True)
    grid = np.arange(int(round(lo / dm)), m.max() + 30)
    count = np.zeros(len(grid)); ok = m >= grid[0]; count[m[ok] - grid[0]] = k[ok]
    best = min((minimize(neg_loglik, (1, mu, .3), args=(grid * dm, count),
                         method="Nelder-Mead") for mu in (1, 2, 3)), key=lambda q: q.fun)
    return *best.x, grid * dm, count

rng = np.random.default_rng(2)                     # 先做參數回復
x = np.floor((rng.exponential(1 / L, 60000) - .05) / dm + .5) * dm
x = x[rng.random(len(x)) < norm.cdf((x - 1.0) / 0.2)]
b, mu, lam, *_ = fit(x, 0.1)
print(f"合成（真值 1.00, 1.00, 0.20）：b={b:.2f} μ_d={mu:.2f} λ_d={lam:.2f}")

cat = italy.experiment_catalog(); cat = cat[cat.in_R & (cat.mb > 0)]
print("\n期間         b    μ_d   λ_d   μ_d+2λ_d（偵測率 98%）")
for a, z in ((1960, 1980), (1981, 1989), (1990, 2002), (2005, 2011), (2012, 2021)):
    b, mu, lam, *_ = fit(cat.mb[cat.year.between(a, z)].to_numpy(), 0.1)
    print(f"{a}–{z}  {b:.2f}  {mu:.2f}  {lam:.2f}   {mu + 2*lam:.1f}")
