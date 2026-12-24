# 兩個主震、各三組辨識：混在一起與分開看，斜率的符號相反。
import numpy as np

g = np.array([0, 0, 0, 1, 1, 1])
x = np.array([3.0, 3.3, 3.6, 3.6, 3.9, 4.2])     # log10 T_P
y = np.array([3.6, 3.4, 3.0, 4.2, 3.9, 3.6])     # log10 A_P

def sums(u, v):
    return u @ u, v @ v, u @ v                   # Sxx, Syy, Sxy

mean = lambda v: (np.bincount(g, v) / np.bincount(g))[g]
for name, u, v in [("全部混合", x - x.mean(), y - y.mean()),
                   ("群內", x - mean(x), y - mean(y)),
                   ("群間", mean(x) - x.mean(), mean(y) - y.mean())]:
    Sxx, Syy, Sxy = sums(u, v)
    print(f"{name:5s} Sxx={Sxx:.3f}  Syy={Syy:.3f}  Sxy={Sxy:+.3f}  斜率={Sxy/Sxx:+.3f}")
