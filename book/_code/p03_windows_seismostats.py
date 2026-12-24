# b-significance 檢定（Mirwald 等 2024）：b 沿時間的起伏超過抽樣誤差嗎？
import numpy as np
from seismostats.analysis.b_significant import b_significant_1D
from gdms_toolkit import italy

def report(name, m, t, mc, n_m=100):
    p, mac, mu, sd = b_significant_1D(m, mc=mc, delta_m=0.1, times=t, n_m=n_m)
    print(f"{name:<24s} N={(m >= np.asarray(mc) - .05).sum():5d}  "
          f"平均自相關 {mac:+.3f}（預期 {mu:+.3f}±{sd:.3f}）  p={p:.3f}")

rng = np.random.default_rng(8)
m = np.round((rng.geometric(1 - 10 ** (-.1), 5000) - 1) * .1 + 2.5, 1)
report("合成，b 固定為 1", m, np.arange(5000), 2.5)

cat = italy.experiment_catalog()
s = cat[cat.in_R & cat.year.between(1990, 2011)]
report("HORUS 1990–2011，M≥2.5", s.mb.round(1).to_numpy(), s.t_days.to_numpy(), 2.5)
report("HORUS 1990–2011，M≥3.0", s.mb.round(1).to_numpy(), s.t_days.to_numpy(), 3.0)
