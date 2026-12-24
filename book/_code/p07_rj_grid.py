"""產能與 p 一起更新：p 用格點，產能在每個 p 上仍有封閉解"""
import numpy as np
from scipy.stats import nbinom
from gdms_toolkit import italy

a, b, c, p0, r = -2.1429, .98337, .014409, .75235, .35660
p_mean, p_sd = .81, .1762                          # 18 條學習期序列各自的 p
cat = italy.experiment_catalog()
main = cat[(cat.time.dt.date.astype(str) == "2016-08-24")].nlargest(1, "mw").iloc[0]
tau = cat.t_days - main.t_days
near = np.hypot(cat.x_km - main.x_km, cat.y_km - main.y_km) <= 30
seq = cat.assign(tau=tau)[(tau > 1e-6) & near & (cat.mb >= 2.95)]
Mc = lambda t: np.maximum(2.95, 6.2 - 4.5 - .75 * np.log10(t))

def expected(p, S, T):                             # ∫ 10^{a+b(M-Mc(t))} (t+c)^-p dt
    u = np.linspace(np.log(S + c), np.log(T + c), 2001)
    t = np.exp(u) - c + 1e-12
    return np.trapezoid(10**(a + b * (6.2 - Mc(t))) * np.exp(u * (1 - p)), u)

rng, grid = np.random.default_rng(7), np.linspace(.3, 1.8, 151)
base = expected(p0, 0, 30)
for lag in (1/24, 1, 7):
    old = seq[(seq.tau <= lag) & (seq.mb >= Mc(seq.tau))]
    n, logw, E, F = len(old), [], [], []
    for p in grid:
        scale = base / expected(p, 0, 30)          # 固定 30 天總數，讓產能與形狀分開
        E.append(scale * expected(p, 0, lag))
        F.append(scale * 10**(a + b * 3.25) * ((lag + 7 + c)**(1 - p) - (lag + c)**(1 - p)) / (1 - p) if abs(p - 1) > 1e-9
                 else scale * 10**(a + b * 3.25) * np.log((lag + 7 + c) / (lag + c)))
        times = -p * np.log(old.tau + c).sum() - n * np.log(expected(p, 0, lag))
        logw.append(-.5 * ((p - p_mean) / p_sd)**2 + nbinom.logpmf(n, r, r / (r + E[-1])) + times)
    w = np.exp(np.array(logw) - max(logw)); w /= w.sum()
    i = rng.choice(len(grid), 40000, p=w)
    mean = rng.gamma(r + n, 1 / (r + np.array(E)[i])) * np.array(F)[i]
    lo, hi = np.percentile(rng.poisson(mean), [2.5, 97.5])
    seen = ((seq.tau > lag) & (seq.tau <= lag + 7)).sum()
    print(f"主震後 {lag:.2f} 天：n = {n}，p 後驗平均 {w @ grid:.2f}，未來 7 天 {mean.mean():.0f} [{lo:.0f}, {hi:.0f}]，實際 {seen}")
