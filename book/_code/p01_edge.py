# 邊界效應的小模擬：來源在平面上均勻，只收區內來源時，靠邊的格會少算多少？
import numpy as np
from scipy.stats import norm

L, s, half = 42.43, 15.0, 3                               # 格邊長、高斯核標準差（km）、7x7 格
rng = np.random.default_rng(3); edge = (half + 0.5)*L
hand = s*norm.pdf(0)/L                                    # 半無限平面、格寬遠大於 s
u = np.linspace(0, L, 4001); f = norm.sf(u/s)
exact = float((f[1:] + f[:-1]).sum() / 2 / (len(u) - 1))
total = np.zeros((2, 7, 7)); e = (np.arange(8) - 3.5)*L
for _ in range(300):
    n = rng.poisson(0.02*(2*edge + 200)**2)               # 每 km2 0.02 顆，外擴 100 km
    x, y = rng.uniform(-edge - 100, edge + 100, (2, n))
    gx = np.diff(norm.cdf((e[:, None] - x)/s), axis=0); gy = np.diff(norm.cdf((e[:, None] - y)/s), axis=0)
    inn = (abs(x) < edge) & (abs(y) < edge)
    total[0] += gx @ gy.T; total[1] += (gx*inn) @ gy.T
r = total[1]/total[0]
print(f"一側臨界：手算少 {hand:.3f}，數值積分少 {exact:.3f}，模擬少 {1-r[0, 1:-1].mean():.3f}")
print(f"兩側臨界（角落）：1-(1-{exact:.3f})^2 = {1-(1-exact)**2:.3f}，模擬少 {1-r[[0, 0, -1, -1], [0, -1, 0, -1]].mean():.3f}")
print(f"中央的格：模擬少 {1-r[3, 3]:.4f}")
