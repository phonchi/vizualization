"""分支模擬：Amatrice 主震當下發報，歷史＋背景，7 天（M≥2.5，全平面）"""
import numpy as np
from gdms_toolkit import italy, italy_models

P, beta, T, n_sim = italy_models.PARAMS["ETAS"], italy.BETA, 7.0, 2000
K, c, p, alpha = P["K"], P["c"], P["p"], P["alpha"]
rng = np.random.default_rng(2016)
cat = italy.experiment_catalog()
cat = cat[cat.mb >= 2.5]
t0 = cat[(cat.time.dt.date.astype(str) == "2016-08-24") & (cat.mb == 6.2)].t_days.iloc[0]
learn = cat[(cat.period == "learning") & cat.in_R]
background = P["nu"] * len(learn) / 8035 * T                    # R 內 7 天的背景顆數
e = 1 - p

def children(age, m):
    """親代在發報時的年齡 age（窗內新事件為負的發生時刻）→ 窗內子代的時刻與規模"""
    lo, hi = np.maximum(age, 0) + c, age + T + c
    k = rng.poisson(K * np.exp(alpha * (m - 2.5)) * (hi**e - lo**e) / e)
    lo, hi, age = (np.repeat(v, k) for v in (lo, hi, age))
    t = (lo**e + rng.random(len(lo)) * (hi**e - lo**e))**(1/e) - c - age
    return t, magnitude(len(t))

def magnitude(k):                                               # GR，截在 7.5
    return 2.5 - np.log1p(-rng.random(k) * (1 - np.exp(-beta * 5))) / beta

past = cat[cat.t_days <= t0]
age, mag = t0 - past.t_days.to_numpy(), past.mb.to_numpy()
first, full, big = np.zeros(n_sim), np.zeros(n_sim), np.zeros((n_sim, 2))
for i in range(n_sim):
    t, m = children(age, mag)
    nb = rng.poisson(background)
    t, m = np.r_[t, rng.random(nb) * T], np.r_[m, magnitude(nb)]
    first[i] = full[i] = len(t); big[i] = (m >= 5).sum()
    while len(t):                                               # 新事件再生子代，直到沒有
        t, m = children(-t, m)
        full[i] += len(t); big[i, 1] += (m >= 5).sum()
se = full.std(ddof=1) / n_sim**.5
print(f"第一代平均 {first.mean():.1f}，完整 {full.mean():.1f} ± {se:.1f}，比值 {full.mean()/first.mean():.2f}")
print(f"變異數／平均：第一代 {first.var()/first.mean():.2f}，完整 {full.var()/full.mean():.2f}")
print(f"完整的 95% 範圍 {np.percentile(full, [2.5, 97.5])}；同平均的 Poisson 約 ±{1.96*full.mean()**.5:.0f}")
P5 = (big > 0).mean(axis=0)
print(f"P(M≥5)：第一代 {P5[0]:.3f}，完整 {P5[1]:.3f}")
