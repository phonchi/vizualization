# EEPAS-NW 第一階段擬合：固定五個形狀參數，估 aM、aT、sigma_A、mu。
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm
from gdms_toolkit import italy as it, italy_models as im

bT, bA, sM, sT, beta = 0.40, 0.35, 0.32, 0.23, it.BETA   # Biondini 等的起始固定值
cat, cells = it.experiment_catalog(), it.testing_cells()
src, tgt = cat[cat.mb >= 2.5], it.target_events(cat, "learning")
t, m, x, y = src[["t_days", "mb", "x_km", "y_km"]].to_numpy(float).T
tk, mk, xk, yk = tgt[["t_days", "mb", "x_km", "y_km"]].to_numpy(float).T[..., None]
T0, T1 = it.year_start_days(1990), it.year_start_days(2012)

# PPE 背景：目標處的率，以及整個學習期的期望數
P, big = im.PARAMS["PPE"], m >= 5
w = P["a"] * (m[big] - 5)
k = w / (np.pi * (P["d"]**2 + (xk - x[big])**2 + (yk - y[big])**2)) * (t[big] < tk - 50)
rate0 = (k.sum(1) + P["s"]) / tk[:, 0] * beta * np.exp(-beta * (mk[:, 0] - 5))
inR = im.ppe_space_matrix(src[big], cells, P["d"]).sum(1)
N0 = (w * inR * np.log(T1 / np.clip(t[big] + 50, T0, T1))).sum()

lag = np.where(tk - t > 50, tk - t, np.nan)              # 50 天輸入延遲
lo, hi = np.maximum(T0 - t, 50), np.maximum(T1 - t, 50)
ux, ix = np.unique(cells[["x0", "x1"]], return_inverse=True)
uy, iy = np.unique(cells[["y0", "y1"]], return_inverse=True)
ix, iy = ix.reshape(-1, 2), iy.reshape(-1, 2)

def nll(p):
    aM, aT, sA, mu = p
    if not (sA > 0 and 0 < mu < 1): return np.inf
    s, c = sA * 10**(bA * m / 2), aT + bT * m
    eta = (1 - mu) * np.exp(-beta * (aM + beta * sM**2 / 2))
    f = norm.pdf(np.log10(lag), c, sT) / (lag * np.log(10))
    h = np.exp(-((xk - x)**2 + (yk - y)**2) / (2*s*s)) / (2*np.pi*s*s)
    rate = eta * np.nansum(f * norm.pdf(mk, aM + m, sM) * h, axis=1)
    Fx, Fy = norm.cdf((ux[:, None] - x) / s), norm.cdf((uy[:, None] - y) / s)
    H = ((Fx[ix[:, 1]] - Fx[ix[:, 0]]) * (Fy[iy[:, 1]] - Fy[iy[:, 0]])).sum(0)
    F = norm.cdf(np.log10(hi), c, sT) - norm.cdf(np.log10(lo), c, sT)
    N = eta * (F * norm.sf(5, aM + m, sM) * H).sum()
    return -np.log(mu * rate0 + rate).sum() + mu * N0 + N

r = minimize(nll, [1.5, 1.5, 2.0, 0.2], method="Nelder-Mead", options=dict(maxfev=260, xatol=1e-3, fatol=1e-3))
print("aM %.3f  aT %.3f  sigma_A %.3f  mu %.3f" % tuple(r.x))
print(f"負對數概似 {r.fun:.3f}；PPE 為 {-np.log(rate0).sum() + N0:.3f}；評估 {r.nfev} 次")
