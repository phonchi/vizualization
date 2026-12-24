# scipy.stats.bootstrap：同樣逐年重抽，比較三種把重抽值變成區間的方法。
import numpy as np
from scipy.stats import bootstrap

y = np.array([1,1,0,0,0,1,1,6,4,0,0,0,2,1,1,0,0,0,1,8,0,0])
for method in ("percentile", "basic", "BCa"):
    r = bootstrap((y,), np.mean, n_resamples=20_000, method=method,
                  rng=np.random.default_rng(1))
    lo, hi = r.confidence_interval
    print(f"{method:10s} SE={r.standard_error:.3f}  95% 區間 {lo:.2f} – {hi:.2f}")
