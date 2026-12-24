# 沒有任何規律可學的世界：地震完全均勻。看「平滑時混進未來」能造出多少假技巧。
import numpy as np
from scipy.stats import norm

rng = np.random.default_rng(7); L, n_side, side = 42.43, 13, 13*42.43     # 169 格的正方形
e = np.arange(n_side + 1)*L
def smooth(p, s):                                         # 高斯平滑成每格機率，混 5% 均勻底
    gx = np.diff(norm.cdf((e[:, None] - p[:, 0])/s), axis=0); gy = np.diff(norm.cdf((e[:, None] - p[:, 1])/s), axis=0)
    m = gx @ gy.T; return 0.95*m/m.sum() + 0.05/n_side**2
def gain(m, q):                                           # 對均勻模型的每顆增益（兩邊總數相同）
    i, j = (q//L).astype(int).T; return np.log(m[i, j]*n_side**2).mean()

print("平滑距離   誠實   混入測試期   （每顆，自然對數；1,000 次平均）")
for s in (5, 10, 20, 40):
    a, b = [], []
    for _ in range(1000):
        past, test = rng.uniform(0, side, (100, 2)), rng.uniform(0, side, (25, 2))
        a.append(gain(smooth(past, s), test)); b.append(gain(smooth(np.r_[past, test], s), test))
    print(f"{s:>5} km  {np.mean(a):+.3f}    {np.mean(b):+.3f}")
