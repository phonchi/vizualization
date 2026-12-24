# 同一份資料：statsmodels 的 Poisson 與 NegativeBinomial（nb2：變異 = mu + alpha·mu²）。
import numpy as np
import statsmodels.api as sm

y = np.array([1,1,0,0,0,1,1,6,4,0,0,0,2,1,1,0,0,0,1,8,0,0])
one = np.ones((22, 1))
pois = sm.Poisson(y, one).fit(disp=0)
nb = sm.NegativeBinomial(y, one, loglike_method="nb2").fit(disp=0)
print("Poisson  ln mu = %.4f（SE %.4f） lnL %.3f" % (pois.params[0], pois.bse[0], pois.llf))
print("NB2      ln mu = %.4f（SE %.4f） lnL %.3f" % (nb.params[0], nb.bse[0], nb.llf))
print("         alpha = %.4f（SE %.4f） → tau = %.4f" % (nb.params[1], nb.bse[1], 1/nb.params[1]))
robust = sm.Poisson(y, one).fit(disp=0, cov_type="HC0")
print("Poisson＋穩健標準誤  SE(ln mu) = %.4f" % robust.bse[0])
