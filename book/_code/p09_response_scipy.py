"""用 scipy.stats 的現成分布重寫三個核：Omori 是 Lomax，EEPAS 時間核是 lognormal。"""
import numpy as np
from scipy import stats

ln10 = np.log(10)
K, c, p, alpha = .029, .004, 1.042, 1.12
omori = stats.lomax(p - 1, scale=c)                 # 密度 (p-1)/c (1+t/c)^-p
total = K*c**(1 - p)/(p - 1)                        # 未正規化係數換成無限時間的總產能
print('M6 的直接後代（M≥2.5），前 7 天', round(total*np.exp(alpha*3.5)*omori.cdf(7), 2))
print('Omori 的中位等待', f'{omori.ppf(.5):.3g} 天；十年內只出現', round(omori.cdf(3652.5), 3))

for m in (4, 5, 6):
    lag = stats.lognorm(.15*ln10, scale=10**(2.55 + .35*m))
    lo, mid, hi = lag.ppf([.025, .5, .975])/365.25
    print(f'EEPAS M{m}：中位等待 {mid:.1f} 年，中央 95% {lo:.1f}–{hi:.1f} 年')

for m in (4, 6):
    r2 = stats.lomax(.5, scale=(1.04*np.exp(.225*(m - 2.5)))**2)     # ETAS 的 r² 也是 Lomax
    ray = stats.rayleigh(scale=10**(.52*m/2))                         # EEPAS 的距離是 Rayleigh
    print(f'M{m} 一半的貢獻落在：ETAS {r2.ppf(.5)**.5:.1f} km，EEPAS {ray.ppf(.5):.1f} km')
