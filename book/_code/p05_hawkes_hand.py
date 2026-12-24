# 三顆事件的 Hawkes 對數概似：逐項列出，並用三種方法核對。
import numpy as np
from scipy.integrate import quad

mu, A, d = 0.3, 0.6, 1.0                 # φ(τ) = A exp(-dτ)，分支比 A/d = 0.6
t, T = np.array([2.0, 5.0, 5.8]), 12.0

def rate(x):                             # 歷史只含嚴格早於 x 的事件
    past = t[t < x]
    return mu + A * np.exp(-d * (x - past)).sum()

lam = np.array([rate(x) for x in t])
part = A / d * (1 - np.exp(-d * (T - t)))
print("事件處的率     ", lam.round(5))
print("取對數         ", np.log(lam).round(5), " 和", round(np.log(lam).sum(), 5))
print("每顆的積分     ", part.round(5), " 加背景", round(mu * T + part.sum(), 5))
print("lnL            ", round(np.log(lam).sum() - mu * T - part.sum(), 5))

num = quad(rate, 0, T, points=t, epsabs=1e-10)[0]
print("數值積分核對   ", round(num, 5))
h = 1e-4                                 # 小時段 Bernoulli：每格機率 λh，率只用格子左端以前的歷史
left = np.arange(-h / 2, T, h)
lg = np.array([rate(x) for x in left]); hit = np.isin(np.arange(len(left)), np.searchsorted(left, t) - 1)
print("小時段極限核對 ", round(np.log(lg[hit]).sum() + np.log1p(-lg[~hit] * h).sum(), 4))
bad = np.array([rate(x + h) for x in left[hit]])
print("把自己算進歷史 ", round(np.log(bad).sum() - mu * T - part.sum(), 4), "（錯誤示範）")
print("齊次 Poisson   ", round(3 * np.log(3 / T) - 3, 5))
