# 同一份資料：把時間切成細的對數箱，用 statsmodels 的 Poisson 迴歸估 Omori–Utsu。
# 固定 c 時 ln(期望數) = ln K_O - p ln(t+c) + ln(箱寬)，是帶 offset 的線性模型；再對 c 掃描。
import numpy as np
import statsmodels.api as sm
from scipy.optimize import minimize_scalar
from gdms_toolkit import italy as it

cat = it.experiment_catalog()
main = cat[(cat.time >= "2016-08-24") & (cat.time < "2016-08-25")].nlargest(1, "mw").iloc[0]
near = np.hypot(cat.x_km - main.x_km, cat.y_km - main.y_km) <= 30
tau = (cat.time - main.time).dt.total_seconds() / 86400
t = tau[near & (cat.mb >= 3.0) & (tau > 0) & (tau <= 60)].to_numpy()

def fit(nbin):
    edges = np.r_[0, np.geomspace(1e-3, 60, nbin)]
    y, w = np.histogram(t, edges)[0], np.diff(edges)
    mid = (edges[1:] + edges[:-1]) / 2
    def glm(lnc):
        X = sm.add_constant(-np.log(mid + np.exp(lnc)))
        return sm.GLM(y, X, family=sm.families.Poisson(), offset=np.log(w)).fit()
    r = minimize_scalar(lambda q: -glm(q).llf, bounds=(-9, 0), method="bounded")
    return np.exp(r.x), glm(r.x)

for nbin in (10, 30, 100, 1000):
    c, m = fit(nbin)
    print(f"{nbin:5d} 箱：K_O = {np.exp(m.params[0]):6.2f}   c = {c:.4f}   p = {m.params[1]:.4f}"
          f" ± {m.bse[1]:.4f}（c 視為已知）")
