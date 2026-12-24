# 兩段期間的 Poisson 率是否相同：statsmodels 的現成檢定。
from statsmodels.stats.rates import test_poisson_2indep, confint_poisson_2indep

for method in ("exact-cond", "score", "wald"):
    r = test_poisson_2indep(25, 10, 27, 22, method=method)
    print(f"{method:10s} 雙尾 p 值 = {r.pvalue:.4f}")
lo, hi = confint_poisson_2indep(25, 10, 27, 22, method="score", compare="ratio")
print(f"率的比值 {(25/10)/(27/22):.2f}，95% 區間 {lo:.2f} – {hi:.2f}")
