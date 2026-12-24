# Amatrice 2016：以事件時間估 Omori–Utsu 的 K_O、c、p（K_O 解析消去）與標準誤。
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from gdms_toolkit import italy as it

cat = it.experiment_catalog()
main = cat[(cat.time >= "2016-08-24") & (cat.time < "2016-08-25")].nlargest(1, "mw").iloc[0]
near = np.hypot(cat.x_km - main.x_km, cat.y_km - main.y_km) <= 30
tau = (cat.time - main.time).dt.total_seconds() / 86400
S, T = 0.0, 60.0
t = np.sort(tau[near & (cat.mb >= 3.0) & (tau > S) & (tau <= T)].to_numpy())
N = len(t)

def I(c, p):
    L = np.log((T + c) / (S + c)); z = (1 - p) * L
    return (S + c)**(1 - p) * L * (np.expm1(z) / z if z else 1.0)

def nll(q):                               # q = (ln c, p)；K_O = N / I 已代入
    c, p = np.exp(q[0]), q[1]
    return p * np.log(t + c).sum() + N * np.log(I(c, p)) - N * np.log(N) + N

fits = [minimize(nll, [np.log(c), p], method="L-BFGS-B", bounds=[(-12, 5), (0.2, 5)])
        for c in (0.003, 0.05, 0.5) for p in (0.8, 1.2)]
best = min(fits, key=lambda r: r.fun)
c, p = np.exp(best.x[0]), best.x[1]
K = N / I(c, p)

# Fisher 資訊：對三個參數的一階導數，乘上率後積分（u = ln(t+c) 讓格點集中在早期）
u = np.linspace(np.log(S + c), np.log(T + c), 20001); s = np.exp(u); lam = K * s**-p
g = [np.full_like(s, 1/K), -p/s, -np.log(s)]
J = np.array([[np.trapezoid(a * b * lam * s, u) for b in g] for a in g])
se = np.sqrt(np.diag(np.linalg.inv(J)))
print(f"N = {N}，六組起點的 lnL 相差 {max(r.fun for r in fits) - best.fun:.1e}")
for name, v, e in zip(("K_O", "c", "p"), (K, c, p), se): print(f"{name:3s} = {v:8.4f} ± {e:.4f}")
print(f"lnL = {-best.fun:.3f}")
