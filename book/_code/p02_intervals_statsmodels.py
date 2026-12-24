# 同一件事交給 statsmodels：Poisson 迴歸只放截距，以及專用的區間函式。
import numpy as np
import statsmodels.api as sm
from statsmodels.stats.rates import confint_poisson

y = np.array([1,1,0,0,0,1,1,6,4,0,0,0,2,1,1,0,0,0,1,8,0,0])   # 1990–2011
fit = sm.Poisson(y, np.ones((22, 1))).fit(disp=0)
b, se = fit.params[0], fit.bse[0]
lo, hi = np.exp(fit.conf_int()[0])
print(f"截距 {b:.4f}（SE {se:.4f}） → 年率 {np.exp(b):.4f}，lnL = {fit.llf:.3f}")
print(f"fit.conf_int 換回率    {lo:.3f} – {hi:.3f}")
for method in ("wald", "score", "exact-c"):
    lo, hi = confint_poisson(27, 22, method=method)
    print(f"confint_poisson {method:8s} {lo:.3f} – {hi:.3f}")
