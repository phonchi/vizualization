# 同一段 Norcia 序列，改用 SeismoStats 的 b-positive 與 b-more-positive
import numpy as np
from seismostats.analysis import (BPositiveBValueEstimator,
                                  BMorePositiveBValueEstimator)
from gdms_toolkit import italy

cat = italy.load_horus()
day = cat[(cat.time >= "2016-10-30") & (cat.time < "2016-11-02")]
main = day.loc[day.mw.idxmax()]
dist = 111.19 * np.hypot(day.lat - main.lat,
                         (day.lon - main.lon) * np.cos(np.radians(main.lat)))
seq = day[(dist <= 50) & (day.time >= main.time)].head(1000)
m, t = seq.mb.round(1).to_numpy(), seq.time.to_numpy()

for dmc in (0.1, 0.3, 0.5):
    p = BPositiveBValueEstimator()
    p.calculate(m, mc=m.min(), delta_m=0.1, times=t, dmc=dmc)
    q = BMorePositiveBValueEstimator()
    q.calculate(m, mc=m.min(), delta_m=0.1, times=t, dmc=dmc)
    se = q._std_bootstrap(random_state=1)        # 等於 q.std，但固定亂數
    print(f"dmc={dmc}: b-positive {p.b_value:.3f}±{p.std:.3f} (N={p.n})   "
          f"b-more-positive {q.b_value:.3f}±{se:.3f} (N={q.n})")

p = BPositiveBValueEstimator()            # 先截到 Mc 以上再取差
p.calculate(m, mc=2.5, delta_m=0.1, times=t, dmc=0.1)
print(f"先取 M≥2.5 再取正差：{p.b_value:.3f}±{p.std:.3f} (N={p.n})")
