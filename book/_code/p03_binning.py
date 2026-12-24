# 規模取整造成多大的偏誤？真值 b = 1，每組 1000 顆，重複 4000 次
import numpy as np

rng, L, b, N, K = np.random.default_rng(3), np.log(10), 1.0, 1000, 4000

def simulate(dm):
    """先從箱左界產生連續規模，再取整到箱心。箱心的最低值定為 0。"""
    x = rng.exponential(1 / (b * L), (K, N)) - dm / 2
    return np.floor(x / dm + 0.5) * dm

print("箱寬   未修正 Aki      Utsu 半箱       精確式")
for dm in (0.01, 0.1, 0.2, 0.5):
    u = simulate(dm).mean(axis=1)
    est = [1 / (L * u), 1 / (L * (u + dm / 2)), np.log(1 + dm / u) / (dm * L)]
    print(f"{dm:4.2f}  " + "  ".join(f"{e.mean():.3f}±{e.std():.3f}" for e in est))

print("\n理論值（N 很大時）")
for dm in (0.01, 0.1, 0.2, 0.5):
    r = 10 ** (-b * dm)
    u = dm * r / (1 - r)
    print(f"{dm:4.2f}  {1/(L*u):.3f}  {1/(L*(u+dm/2)):.3f}  {np.log(1+dm/u)/(dm*L):.3f}")
