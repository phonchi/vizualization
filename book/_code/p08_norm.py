# 用數值積分檢查 eta 與 Delta：所有來源加總後，應還原 GR 規模率。
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm

aM, bM, sM, mu, m0 = 1.22, 1.0, 0.25, 0.18, 2.45
beta = 1.084 * np.log(10)

def eta(z):
    return bM * (1 - mu) * np.exp(-beta * (aM + (bM - 1) * z + beta * sM**2 / 2))

def Delta(m):
    return norm.cdf((m - aM - bM * m0 - beta * sM**2) / sM)

def total(m, low):                      # 來源率 exp(-beta z) 乘上 eta 與規模核
    f = lambda z: np.exp(-beta * z) * eta(z) * norm.pdf(m, aM + bM * z, sM)
    center = (m - aM - beta * sM**2) / bM
    return quad(f, max(low, center - 12*sM), center + 12*sM)[0]

print("  m   全範圍/目標   只收 z>=m0   Delta(m)")
for m in (3.5, 4.0, 4.5, 5.0):
    target = (1 - mu) * np.exp(-beta * m)
    print(f"{m:.1f}   {total(m, -20)/target:.6f}     {total(m, m0)/target:.6f}     {Delta(m):.6f}")
