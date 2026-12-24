# 分支模擬同一個 Hawkes：先抽背景，再一代一代抽直接後代。
import numpy as np

def branching(mu, n_off, d, T, rng):
    gen = rng.uniform(0, T, rng.poisson(mu * T)); out = [gen]
    while len(gen):
        kids = rng.poisson(n_off, len(gen))                  # 每顆的直接後代數
        gen = np.repeat(gen, kids) + rng.exponential(1 / d, kids.sum())
        gen = gen[gen < T]; out.append(gen)                  # 窗外的不再有窗內後代
    return np.sort(np.concatenate(out)), len(out[0])

rng = np.random.default_rng(2025)
mu, A, d, T = 0.5, 1.0, 2.0, 200.0
sims, bg = zip(*(branching(mu, A / d, d, T, rng) for _ in range(2000)))
n = np.array([len(s) for s in sims])
half = np.array([(s >= T / 2).sum() for s in sims])
print(f"每份 {n.mean():.1f} 顆，後半段每天 {half.mean() / (T/2):.3f} 顆（理論 {mu/(1 - A/d):.3f}）")
print(f"後半段計數的變異數／平均 {half.var() / half.mean():.2f}（長窗理論 {1/(1 - A/d)**2:.2f}）")
print(f"被觸發的比例 {1 - sum(bg) / n.sum():.3f}（理論 {A/d:.2f}）")
