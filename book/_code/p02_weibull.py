# 事件間隔：指數（一參數）與 Weibull（二參數），最後一段沒等到地震，按截尾處理。
import sys; from pathlib import Path; sys.path.insert(0, str(Path.cwd()))
import numpy as np
from scipy.optimize import minimize
from gdms_toolkit import italy

t = italy.target_events(italy.experiment_catalog(), "learning").t_days.to_numpy()
gap, tail = np.diff(t), italy.year_start_days(2012) - t[-1]

def loglik(q):
    k, s = np.exp(q)                            # 形狀 k、尺度 s（天）
    seen = np.log(k / s) + (k - 1) * np.log(gap / s) - (gap / s)**k
    return seen.sum() - (tail / s)**k           # 截尾段只貢獻 ln P(W > tail)

fit = minimize(lambda q: -loglik(q), [0.0, np.log(gap.mean())], method="Nelder-Mead",
               options=dict(xatol=1e-8, fatol=1e-10))
E = np.eye(2) * 1e-4
H = np.array([[-(loglik(fit.x+a+b) - loglik(fit.x+a-b) - loglik(fit.x-a+b) + loglik(fit.x-a-b))
               / 4e-8 for b in E] for a in E])
C = np.linalg.inv(H)
(k, s), se = np.exp(fit.x), np.sqrt(np.diag(C))
s1 = (gap.sum() + tail) / len(gap)              # 指數的解析解
print(f"間隔 {len(gap)} 段，平均 {gap.mean():.0f} 天，中位數 {np.median(gap):.1f} 天，最後截尾 {tail:.0f} 天")
print(f"指數    尺度 {s1:.1f} 天                lnL {loglik(np.log([1, s1])):.3f}")
print(f"Weibull k={k:.4f} 尺度 {s:.2f} 天         lnL {-fit.fun:.3f}")
print(f"k 的 95% 區間 {k*np.exp(-1.96*se[0]):.3f} – {k*np.exp(1.96*se[0]):.3f}，與尺度的相關 {C[0,1]/se.prod():+.2f}")
