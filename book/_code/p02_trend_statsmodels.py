# 同一個模型用 statsmodels 的 GLM；再做概似比檢定，問「率有沒有隨時間改變」。
import numpy as np
import statsmodels.api as sm
from scipy.stats import chi2

y = np.array([1,1,0,0,0,1,1,6,4,0,0,0,2,1,1,0,0,0,1,8,0,0])
x = np.arange(1990, 2012) - 2000.5
full = sm.GLM(y, sm.add_constant(x), family=sm.families.Poisson()).fit()
null = sm.GLM(y, np.ones(22), family=sm.families.Poisson()).fit()
print("a, b =", np.round(full.params, 4), " SE =", np.round(full.bse, 4))
lr = 2 * (full.llf - null.llf)
print(f"lnL：常數率 {null.llf:.4f}，對數線性 {full.llf:.4f}")
print(f"概似比 {lr:.4f}，p 值 {chi2.sf(lr, 1):.3f}；Wald z = {full.tvalues[1]:.3f}")
print(f"Pearson 卡方／自由度 = {full.pearson_chi2 / full.df_resid:.2f}")
