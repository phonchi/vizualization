# 同一份模擬資料，改用 statsmodels 的混合效應模型（within-between 寫法）。
import numpy as np, pandas as pd
import statsmodels.formula.api as smf

rng = np.random.default_rng(8)
J, n = 34, 3
Mm = rng.uniform(5.0, 7.0, J)
g = np.repeat(np.arange(J), n)
center = 3.0 + 0.4 * (Mm - 6)
truth = center[g] + rng.normal(0, 0.30, J*n)
alpha = 3.0 + 0.8 * (Mm - 6) + rng.normal(0, 0.15, J)
d = pd.DataFrame(dict(event=g, M=Mm[g] - 6))
d["logT"] = truth + rng.normal(0, 0.15, J*n)
d["logA"] = alpha[g] - (truth - center[g]) + rng.normal(0, 0.15, J*n)

d["T_mean"] = d.groupby("event").logT.transform("mean")   # 群間資訊
d["T_dev"] = d.logT - d.T_mean                            # 群內資訊

fit = smf.mixedlm("logA ~ M + T_dev + T_mean", d, groups=d.event).fit(reml=True)
for name in ["T_dev", "T_mean", "M"]:
    print(f"{name:7s} {fit.params[name]:+.3f}  (SE {fit.bse[name]:.3f})")
tau2, s2 = fit.cov_re.iloc[0, 0], fit.scale
print(f"tau^2 = {tau2:.4f}, sigma^2 = {s2:.4f}")
print(f"部分匯聚權重 omega = {tau2 / (tau2 + s2 / n):.3f}")
