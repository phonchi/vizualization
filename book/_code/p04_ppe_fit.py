# PPE 最大概似：a 有解析解，只需要對 d 做一維搜尋。
import numpy as np
from scipy.optimize import minimize_scalar
from gdms_toolkit import italy as it, italy_models as im

cat, cells = it.experiment_catalog(), it.testing_cells()
T0, T1, beta = it.year_start_days(1990), it.year_start_days(2012), it.BETA
src, tgt = cat.query("mb >= 5 and t_days < @T1"), it.target_events(cat, "learning")
ti, mi, xi, yi = src[["t_days", "mb", "x_km", "y_km"]].to_numpy(float).T
tk, mk, xk, yk = tgt[["t_days", "mb", "x_km", "y_km"]].to_numpy(float).T
N, mass, area = len(tgt), 1 - np.exp(-2.5 * beta), cells.area_km2.sum()
r2 = (xk[:, None] - xi)**2 + (yk[:, None] - yi)**2
known = ti < tk[:, None] - 50                            # 50 天輸入延遲
T = np.log(T1 / np.clip(ti + 50, T0, T1))                # 每顆來源的時間積分

def pieces(d):
    S = ((mi - 5) / (np.pi * (d*d + r2)) * known).sum(1)  # 目標處的 h0 / a
    I = ((mi - 5) * im.ppe_space_matrix(src, cells, d).sum(1) * T).sum() * mass
    return S, I

def loglik(a, d):
    S, I = pieces(d)
    return np.sum(np.log(a * S / tk) + np.log(beta) - beta * (mk - 5)) - a * I

best = minimize_scalar(lambda d: -loglik(N / pieces(d)[1], d), bounds=(5, 100), method="bounded",
                       options=dict(xatol=1e-3))
d = best.x; S, I = pieces(d); a = N / I
print(f"a = {a:.4f}，d = {d:.2f} km，lnL = {-best.fun:.3f}，期望數 {a * I:.2f}")
print(f"論文表 3 參數：lnL = {loglik(0.62, 30.0):.3f}，期望數 {0.62 * pieces(30.0)[1]:.2f}")
slope = np.sum(1 / (a * S)) - area * np.log(T1 / T0) * mass
print(f"s = 0 處的斜率 = {slope:.0f}（負值：s 往上加只會變差）")
