"""40 個窗的隨機化 PIT：同一份資料，結果隨補上的亂數變動。"""
import numpy as np
from scipy.stats import kstest, poisson
from gdms_toolkit import italy, italy_models as im

rng = np.random.default_rng(1)
n = italy.bin_targets(italy.target_events(italy.experiment_catalog())).sum((1, 2))
print('掛零的窗', (n == 0).sum(), '／', n.size)
for m in im.MODELS:
    mu = im.get_forecast(m).sum((1, 2))
    lo, hi = poisson.cdf(n - 1, mu), poisson.cdf(n, mu)
    p = [kstest(rng.uniform(lo, hi), 'uniform').pvalue for _ in range(1000)]
    print(f'{m:6s} KS p 值的 5%、50%、95% 分位：{np.percentile(p, [5, 50, 95]).round(3)}')
