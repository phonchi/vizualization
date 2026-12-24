"""T 檢定的功效：真相設為 EEPAS，看多常判定它勝過 PPE。"""
import numpy as np
from scipy import stats
from gdms_toolkit import italy_models as im

rng = np.random.default_rng(1)
a, b = (im.get_forecast(m).ravel() for m in ('EEPAS', 'PPE'))
a, b = a/a.sum(), b/b.sum()                         # 只比形狀，總數相同
d, cdf = np.log(a/b), np.cumsum(a)
gain = (a*d).sum()
sd = np.sqrt((a*(d - gain)**2).sum())
print(f'真實 IGPE（KL 散度）{gain:.3f}，逐事件標準差 {sd:.3f}')
for n in (10, 25, 50, 100, 200):
    x = d[np.searchsorted(cdf/cdf[-1], rng.random((4000, n)))]        # 4000 份、每份 n 顆獨立目標
    t = x.mean(1)/(x.std(1, ddof=1)/np.sqrt(n))
    print(f'{n:4d} 顆  功效 {np.mean(abs(t) > stats.t.ppf(.975, n-1)):.3f}')
