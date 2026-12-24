# 累積數的積分 ∫(t+c)^(-p) dt：直接套公式，與 p 接近 1 時仍穩定的寫法。
import numpy as np
from scipy.integrate import quad

def naive(a, b, c, p):
    return ((b + c)**(1 - p) - (a + c)**(1 - p)) / (1 - p)

def stable(a, b, c, p):
    L = np.log((b + c) / (a + c))
    z = (1 - p) * L                      # expm1(z)/z 在 z→0 時平滑地趨近 1
    return (a + c)**(1 - p) * L * (np.expm1(z) / z if z else 1.0)

a, b, c = 0.0, 60.0, 0.0205
print("    1-p     直接套公式的相對誤差   expm1 寫法的相對誤差")
for eps in (1e-2, 1e-5, 1e-8, 1e-11, 1e-14):
    p = 1 - eps
    f = lambda u: np.exp(eps * u)        # 令 u = ln(t+c)，被積函數變平滑
    ref = quad(f, np.log(a + c), np.log(b + c), epsabs=0, epsrel=1e-13)[0]
    print(f"{eps:8.0e}   {abs(naive(a, b, c, p)/ref - 1):18.1e}   {abs(stable(a, b, c, p)/ref - 1):18.1e}")
print("p = 1：", round(stable(a, b, c, 1.0), 4), "= ln((b+c)/(a+c)) =", round(np.log((b + c) / (a + c)), 4))
