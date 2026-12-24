# 移動視窗找「b 值異常」：真值從頭到尾固定為 1，會看到什麼？
import numpy as np
from scipy.stats import norm

rng, dm, L, N, W = np.random.default_rng(8), 0.1, np.log(10), 5000, 100
def series(j, step):
    """每窗 W 顆、每次前進 step 顆的 b 值。"""
    c = np.r_[0, j.cumsum()]
    s = np.arange(0, len(j) - W + 1, step)
    return np.log(1 + W / (c[s + W] - c[s])) / (dm * L)

lo, hi, flag, any_flag, worst = [], [], [], [], []
for _ in range(2000):
    j = rng.geometric(1 - 10 ** (-dm), N) - 1
    b_all = np.log(1 + 1 / j.mean()) / (dm * L)
    b = series(j, 10)                                # 重疊視窗，畫圖常用
    lo.append(b.min()); hi.append(b.max()); worst.append(abs(np.log(b / b_all)).max())
    g = series(j, W)                                 # 不重疊視窗，用來計數
    out = abs(np.log(g / b_all)) * np.sqrt(W) > 1.96
    flag.append(out.sum()); any_flag.append(out.any())
print(f"b 全程等於 1，{N} 顆，每窗 {W} 顆")
print(f"重疊視窗的最小 b：中位數 {np.median(lo):.2f}；最大 b：中位數 {np.median(hi):.2f}")
print(f"{N // W} 個不重疊視窗中，單窗 95% 檢定平均標記 {np.mean(flag):.1f} 個")
print(f"整張圖至少一個「異常」的機率 {np.mean(any_flag):.0%}")
z = np.quantile(worst, .95) * np.sqrt(W)
print(f"重疊視窗要控制整張圖的誤報率為 5%，門檻須由 1.96 提高到 {z:.2f} 個標準誤")
print(f"Bonferroni（{N // W} 個獨立視窗）給 {norm.isf(.025 / (N // W)):.2f}")
