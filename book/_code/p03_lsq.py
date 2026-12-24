# 對累積曲線畫直線 vs 最大概似：同一批合成目錄，真值 b = 1
import numpy as np

rng, L, dm, K = np.random.default_rng(5), np.log(10), 0.1, 3000

def line_fit(j):
    """對 log10(累積數) 做最小平方直線，回傳 b 與迴歸報出的標準誤。"""
    cum = np.bincount(j)[::-1].cumsum()[::-1]      # 每個門檻以上的顆數
    x, y = dm * np.arange(len(cum)), np.log10(cum)
    dx = x - x.mean()
    slope = (dx * y).sum() / (dx**2).sum()
    resid = y - y.mean() - slope * dx
    return -slope, np.sqrt((resid**2).sum() / (len(x) - 2) / (dx**2).sum())

print("   N    MLE 平均±散布    報出SE | 直線 平均±散布    報出SE   95%區間涵蓋率")
for N in (100, 300, 1000, 10000):
    out = []
    for _ in range(K if N < 5000 else 600):
        j = rng.geometric(1 - 10 ** (-dm), N) - 1  # 完整的離散 GR 樣本
        mle = np.log(1 + 1 / j.mean()) / (dm * L)
        out.append((mle, mle / np.sqrt(N), *line_fit(j)))
    q = np.array(out)
    cover = [(abs(q[:, k] - 1) < 1.96 * q[:, k + 1]).mean() for k in (0, 2)]
    print(f"{N:5d}  {q[:,0].mean():.3f}±{q[:,0].std():.3f}  {q[:,1].mean():.3f}"
          f"  | {q[:,2].mean():.3f}±{q[:,2].std():.3f}  {q[:,3].mean():.3f}"
          f"   MLE {cover[0]:.0%}、直線 {cover[1]:.0%}")
