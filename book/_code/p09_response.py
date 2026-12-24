"""同一顆地震在 ETAS 與 EEPAS 裡各貢獻幾顆 M≥5（全平面、直接貢獻）。"""
import numpy as np
from scipy.special import ndtr

beta = 1.084*np.log(10)
gr = np.exp(-beta*2.5) - np.exp(-beta*5)            # 觸發出的 M≥2.5 之中，落在 5.0–7.5 的比例
grid = 5 + (np.arange(250) + .5)/100                # 目標規模 5.0–7.5 的中點


def etas(m, t1, t2, K=.029, c=.004, p=1.042, alpha=1.12):
    omori = ((t1 + c)**(1 - p) - (t2 + c)**(1 - p))/(p - 1)
    return K*np.exp(alpha*(m - 2.5))*omori*gr


def eepas(m, t1, t2, aM=1.22, sM=.25, aT=2.55, bT=.35, sT=.15, mu=.18, m0=2.45):
    eta = (1 - mu)*np.exp(-beta*(aM + beta*sM**2/2))
    time = np.subtract(*ndtr((np.log10([t2, t1]) - aT - bT*m)/sT))
    delta = ndtr((grid - aM - m0 - beta*sM**2)/sM)
    mag = (np.exp(-.5*((grid - aM - m)/sM)**2)/(sM*np.sqrt(2*np.pi))/delta).sum()*.01
    return eta*time*mag


year = 365.25
for m in (4, 5, 6):
    print(f'來源 M{m}')
    for lab, a, b in (('0–7 天', 1e-9, 7), ('7 天–10 年', 7, 10*year), ('10–50 年', 10*year, 50*year)):
        old = a >= 7                                # EEPAS 另有 50 天延遲，前兩段的差別可忽略
        print(f'  {lab:9s} ETAS {etas(m, a, b):.6f}   EEPAS {eepas(m, max(a, 50.), b) if old else 0:.6f}')
