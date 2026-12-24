# 四個計數模型排在一起：lnL、AIC、AICc、BIC（資料都是同樣的 22 個年計數）。
import numpy as np
import statsmodels.api as sm

y = np.array([1,1,0,0,0,1,1,6,4,0,0,0,2,1,1,0,0,0,1,8,0,0])
n, one = len(y), np.ones((len(y), 1))
trend = sm.add_constant(np.arange(n) - 10.5)
fits = {
    "Poisson": sm.Poisson(y, one).fit(disp=0),
    "Poisson＋趨勢": sm.Poisson(y, trend).fit(disp=0),
    "零膨脹 Poisson": sm.ZeroInflatedPoisson(y, one).fit(disp=0, maxiter=500),
    "負二項": sm.NegativeBinomial(y, one).fit(disp=0),
}
for name, f in fits.items():
    k = len(f.params)
    aic = 2 * k - 2 * f.llf
    print(f"{name:10s} k={k} lnL={f.llf:8.3f} AIC={aic:6.2f} "
          f"AICc={aic + 2*k*(k+1)/(n-k-1):6.2f} BIC={k*np.log(n) - 2*f.llf:6.2f}")

# 非巢狀比較：逐年的對數概似差
zi, nb = fits["零膨脹 Poisson"], fits["負二項"]
d = nb.model.loglikeobs(nb.params) - zi.model.loglikeobs(zi.params)
print(f"負二項－零膨脹：總和 {d.sum():.3f}，每年平均 {d.mean():.3f}，標準誤 {d.std(ddof=1)/np.sqrt(n):.3f}")
print("差最多的三年：", [(1990 + int(i), round(float(d[i]), 2)) for i in np.argsort(-abs(d))[:3]])
