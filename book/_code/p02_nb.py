# 負二項的最大概似：平均 mu、形狀 tau，兩者取對數後最佳化（SciPy）。
import numpy as np
from scipy.optimize import minimize
from scipy.stats import nbinom, poisson

y = np.array([1,1,0,0,0,1,1,6,4,0,0,0,2,1,1,0,0,0,1,8,0,0])

def nll(theta):
    mu, tau = np.exp(theta)                     # 取對數，保證兩者為正
    return -nbinom.logpmf(y, tau, tau / (tau + mu)).sum()

m, v = y.mean(), y.var(ddof=1)
start = np.log([m, m**2 / (v - m)])             # 動差估計當起始值
fit = minimize(nll, start, method="Nelder-Mead", options=dict(xatol=1e-8, fatol=1e-10))

def hessian(f, x, h=1e-4):                      # 中央差分
    E, d = np.eye(len(x)) * h, len(x)
    return np.array([[(f(x+E[i]+E[j]) - f(x+E[i]-E[j]) - f(x-E[i]+E[j]) + f(x-E[i]-E[j]))
                      / (4*h*h) for j in range(d)] for i in range(d)])

se = np.sqrt(np.diag(np.linalg.inv(hessian(nll, fit.x))))
mu, tau = np.exp(fit.x)
print(f"起始值 tau={np.exp(start[1]):.3f}（動差法）")
print(f"mu={mu:.4f}  tau={tau:.4f}  離散度 1/tau={1/tau:.4f}  變異 {mu + mu**2/tau:.2f}")
print(f"SE：ln mu {se[0]:.4f}，ln tau {se[1]:.4f}")
print("95% 區間 mu ", np.round(mu * np.exp([-1.96*se[0], 1.96*se[0]]), 3))
print("95% 區間 tau", np.round(tau * np.exp([-1.96*se[1], 1.96*se[1]]), 3))
print(f"lnL：Poisson {poisson.logpmf(y, m).sum():.3f}，負二項 {-fit.fun:.3f}")
