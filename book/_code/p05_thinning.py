# Ogata thinning 模擬指數核 Hawkes：先用上界提候選，再決定要不要收。
import numpy as np

def thinning(mu, A, d, T, rng):
    t, s, S, tried = [], 0.0, 0.0, 0      # S = Σ exp(-d(s - t_i))
    while True:
        bound = mu + A * S                 # 核遞減，下一顆之前率只會更低
        w = rng.exponential(1 / bound)
        s += w
        if s >= T: return np.array(t), tried
        S *= np.exp(-d * w); tried += 1
        if rng.random() * bound <= mu + A * S:
            t.append(s); S += 1.0          # 收下之後才進入歷史

rng = np.random.default_rng(2024)
mu, A, d, T = 0.5, 1.0, 2.0, 200.0         # 分支比 0.5，長期率 1
sims, tried = zip(*(thinning(mu, A, d, T, rng) for _ in range(2000)))
n = np.array([len(s) for s in sims])
half = np.array([(s >= T / 2).sum() for s in sims])
print(f"每份 {n.mean():.1f} 顆，後半段每天 {half.mean() / (T/2):.3f} 顆（理論 {mu/(1 - A/d):.3f}）")
print(f"後半段計數的變異數／平均 {half.var() / half.mean():.2f}（長窗理論 {1/(1 - A/d)**2:.2f}）")
print(f"候選的接受比例 {n.sum() / sum(tried):.2f}")
