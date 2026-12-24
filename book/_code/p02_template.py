# 通用模板：給一個 lnL 函式（參數已轉換到整條實數線），回傳 MLE、標準誤與剖面區間。
import numpy as np
from scipy.optimize import brentq, minimize
from scipy.stats import poisson

def fit(loglik, start):
    f = lambda q: -loglik(np.asarray(q, float))
    best = min((minimize(f, np.array(start) + d, method="Nelder-Mead",
                options=dict(xatol=1e-8, fatol=1e-10)) for d in (-1.0, 0.0, 1.0)), key=lambda r: r.fun)
    x, d, h = best.x, len(best.x), 1e-4
    E = np.eye(d) * h
    H = np.array([[(f(x+a+b) - f(x+a-b) - f(x-a+b) + f(x-a-b)) / (4*h*h) for b in E] for a in E])
    se = np.sqrt(np.diag(np.linalg.inv(H)))

    def profile(j, v):                          # 固定第 j 個參數，其餘重新最佳化
        if d == 1:
            return -f([v])
        inner = lambda r: f(np.insert(r, j, v))
        return -minimize(inner, np.delete(x, j), method="Nelder-Mead").fun

    ci = []
    for j in range(d):
        g = lambda v: profile(j, v) + best.fun + 1.9207
        ci.append((brentq(g, x[j] - 6*se[j], x[j]), brentq(g, x[j], x[j] + 6*se[j])))
    return x, se, ci, -best.fun

if __name__ == "__main__":
    x, se, ci, top = fit(lambda q: poisson.logpmf(27, np.exp(q[0])), [3.0])
    print(f"單參數：Λ={np.exp(x[0]):.3f}，剖面區間 {np.exp(ci[0][0]):.3f} – {np.exp(ci[0][1]):.3f}")
    y, t = np.array([1,1,0,0,0,1,1,6,4,0,0,0,2,1,1,0,0,0,1,8,0,0]), np.arange(22) - 10.5
    x, se, ci, top = fit(lambda q: poisson.logpmf(y, np.exp(q[0] + q[1]*t)).sum(), [0.0, 0.0])
    print(f"雙參數：b={x[1]:.4f}（SE {se[1]:.4f}），剖面區間 {ci[1][0]:.4f} – {ci[1][1]:.4f}，lnL={top:.4f}")
