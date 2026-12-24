# 兩組 b 值不同嗎？概似比、F 檢定與常態近似
import numpy as np
from scipy.stats import chi2, f, norm

L, dm = np.log(10), 0.1
def compare(b1, n1, b2, n2):
    """輸入兩組的 b 與顆數。b0 是共用一個 b 時的最大概似估計。"""
    b0 = (n1 + n2) / (n1 / b1 + n2 / b2)
    lr = 2 * (n1 * np.log(b1 / b0) + n2 * np.log(b2 / b0))
    p_lr = chi2.sf(lr, 1)
    ratio = b1 / b2                              # b1/b2 ~ F(2n2, 2n1)
    p_f = 2 * np.minimum(f.sf(ratio, 2*n2, 2*n1), f.cdf(ratio, 2*n2, 2*n1))
    z = (b1 - b2) / np.sqrt(b1**2 / n1 + b2**2 / n2)
    return b0, lr, p_lr, p_f, 2 * norm.sf(abs(z))

print("b1    n1    b2    n2     b0     LR    p(LR)  p(F)   p(z)")
for a in ((1.0, 200, 1.2, 150), (1.0, 100, 1.2, 100), (1.0, 1000, 1.1, 1000)):
    b0, lr, *p = compare(*a)
    print("%.1f %5d  %.1f %5d  %.3f  %5.2f  " % (*a, b0, lr) + "  ".join(f"{q:.3f}" for q in p))

# 真的沒有差別時，5% 檢定會錯幾次？用取整後的規模模擬
rng, K = np.random.default_rng(4), 20000
r = 10 ** (-dm)
for n1, n2 in ((200, 150), (30, 30)):
    b1, b2 = (np.log(1 + 1 / (rng.geometric(1 - r, (K, n)) - 1).mean(1)) / (dm * L)
              for n in (n1, n2))
    _, _, p_lr, *_ = compare(b1, n1, b2, n2)
    print(f"虛無假設成立，n = {n1}, {n2}：誤報率 {(p_lr < .05).mean():.3f}")
