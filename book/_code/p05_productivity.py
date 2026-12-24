# 產能律：每個主震 30 天、30 km 內的 M≥2.5 餘震數，對主震規模做計數迴歸。
import json
import numpy as np
import statsmodels.api as sm

d = json.load(open("book/_data/p05.json"))["productivity"]   # 由 scripts/build_p05_data.py 選出
M, n = np.array(d["M"]), np.array(d["count"])
X = sm.add_constant(M - 4)

po = sm.GLM(n, X, family=sm.families.Poisson()).fit()
nb = sm.NegativeBinomial(n, X).fit(disp=0)
ls = sm.OLS(np.log(n[n > 0]), X[n > 0]).fit()                 # 丟掉零、取對數的最小平方
print(f"{len(n)} 個主震，其中 {np.sum(n == 0)} 個沒有餘震")
print(f"Poisson   α = {po.params[1]:.2f} ± {po.bse[1]:.2f}   殘差離散 {po.pearson_chi2 / po.df_resid:.1f}（應接近 1）")
print(f"負二項    α = {nb.params[1]:.2f} ± {nb.bse[1]:.2f}   離散參數 {nb.params[2]:.2f}")
print(f"丟零取對數 α = {ls.params[1]:.2f} ± {ls.bse[1]:.2f}")
print(f"M4、M5、M6 的平均餘震數（負二項）：", np.round(np.exp(nb.params[0] + nb.params[1] * np.arange(3)), 1))
