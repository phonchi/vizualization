# 同一個率，用 Poisson 迴歸估：每格一筆計數，曝光量為天數。
import numpy as np
import statsmodels.api as sm
from gdms_toolkit import italy as it

target = it.target_events(it.experiment_catalog(), "learning")
count = np.bincount(target.cell, minlength=177)          # 177 格的觀測數
fit = sm.GLM(count, np.ones(177), family=sm.families.Poisson(),
             exposure=np.full(177, 8035.0)).fit()

rate = np.exp(fit.params[0]) * 177
low, high = np.exp(fit.conf_int()[0]) * 177
print(f"全區每天 {rate:.6f} 顆，95% 區間 {low:.6f} 到 {high:.6f}")
print(f"177 格有 {np.sum(count == 0)} 格是零；最多的一格 {count.max()} 顆")
print(f"Pearson 卡方 / 自由度 = {fit.pearson_chi2 / fit.df_resid:.2f}（均勻率成立時約為 1）")
