# 四種 Mc 估計法，自己寫。資料：HORUS、測試區 R、規模 > 0
import numpy as np
from gdms_toolkit import italy

cat = italy.experiment_catalog()
cat = cat[cat.in_R & (cat.mb > 0)]                # 規模恰為 0 的紀錄另外處理
dm, L, rng = 0.1, np.log(10), np.random.default_rng(1)

def fit(k, i):
    """k：每個 0.1 格的顆數；i：門檻的格號。回傳 b、標準誤、N、r。"""
    n = k[i:].sum(); j = (np.arange(len(k) - i) * k[i:]).sum() / n
    r = j / (1 + j); b = -np.log10(r) / dm
    return b, b / np.sqrt(n), n, r
def maxc(k):
    return k.argmax() * dm
def gft(k, i):
    """Wiemer–Wyss 的 R：累積數與 GR 累積數相差的比例，換成百分制。"""
    b, _, n, r = fit(k, i)
    obs = k[i:][::-1].cumsum()[::-1]
    return 100 * (1 - abs(obs - n * r ** np.arange(len(obs))).sum() / obs.sum())
def unstable(k, i):
    """|後續五個門檻的平均 b − 目前的 b|，以標準誤為單位。"""
    b, se, *_ = fit(k, i)
    return abs(np.mean([fit(k, i + s)[0] for s in range(5)]) - b) / se
def ks_p(k, i, sims=400):
    """每次模擬都重估 b，再算與自己的擬合之間的最大距離。"""
    def dist(h, r):
        return abs(1 - r ** np.arange(1, len(h) + 1) - h.cumsum() / h.sum()).max()
    _, _, n, r = fit(k, i); d0, hit = dist(k[i:], r), 0
    for _ in range(sims):
        h = np.bincount(rng.geometric(1 - r, n) - 1)
        hit += dist(h, fit(h, 0)[3]) >= d0
    return hit / sims

print("期間        N     MaxC  GFT90  GFT95  b穩定    KS")
for a, z in ((1960, 1980), (1981, 1989), (1990, 2002), (2003, 2004), (2005, 2011),
             (1990, 2011)):
    k = np.bincount(np.rint(cat.mb[cat.year.between(a, z)] / dm).astype(int))
    cand = range(10, 46)
    row = [maxc(k),
           next((i * dm for i in cand if gft(k, i) >= 90), np.nan),
           next((i * dm for i in cand if gft(k, i) >= 95), np.nan),
           next((i * dm for i in cand if unstable(k, i) <= 1), np.nan),
           next((i * dm for i in cand if ks_p(k, i) >= 0.1), np.nan)]
    print(f"{a}–{z}  {k.sum():6d}  " + "   ".join(f"{v:4.1f}" for v in row))
