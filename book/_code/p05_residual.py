# 時間變換殘差：真實過程是 Hawkes，分別用正確模型與齊次 Poisson 去檢查。
import numpy as np
from scipy.optimize import minimize
from scipy.stats import kstest
from statsmodels.stats.diagnostic import acorr_ljungbox

def simulate(mu, A, d, T, rng):
    gen = rng.uniform(0, T, rng.poisson(mu * T)); out = [gen]
    while len(gen):
        k = rng.poisson(A / d, len(gen)); gen = np.repeat(gen, k) + rng.exponential(1/d, k.sum())
        gen = gen[gen < T]; out.append(gen)
    return np.sort(np.concatenate(out))

def compensator(mu, A, d, t):             # Λ(t_i)，遞迴 O(n)；同時回傳事件處的率
    S, g, lam = 0.0, 0.0, []; L = []
    for dt in np.diff(np.r_[0.0, t]):
        g += S * (1 - np.exp(-d * dt)) / d; S *= np.exp(-d * dt)
        L.append(g); lam.append(mu + A * S); S += 1.0
    return mu * t + A * np.array(L), np.array(lam)

T, t = 1000.0, simulate(0.5, 1.0, 2.0, 1000.0, np.random.default_rng(8))
def nll(q):
    mu, A, d = np.exp(q); _, lam = compensator(mu, A, d, t)
    return -np.log(lam).sum() + mu * T + A / d * (1 - np.exp(-d * (T - t))).sum()
fit = np.exp(minimize(nll, np.log([0.5, 0.5, 1.0]), method="Nelder-Mead").x)
print(f"{len(t)} 顆；估得 μ {fit[0]:.2f}、A {fit[1]:.2f}、δ {fit[2]:.2f}，分支比 {fit[1]/fit[2]:.2f}")
for name, L in (("齊次 Poisson", len(t) / T * t), ("Hawkes", compensator(*fit, t)[0])):
    gap = np.diff(np.r_[0.0, L]); u = 1 - np.exp(-gap)
    ks, lb = kstest(gap, "expon"), acorr_ljungbox(u, lags=[10])
    print(f"{name:10s} KS 距離 {ks.statistic:.3f}（p 值 {ks.pvalue:.1e}）  "
          f"間隔相依 Ljung–Box p 值 {lb.lb_pvalue.iloc[0]:.1e}")
