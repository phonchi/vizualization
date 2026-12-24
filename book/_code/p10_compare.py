"""配對 T 與 W 檢定：逐步計算。"""
import numpy as np
from scipy import stats
from gdms_toolkit import italy, italy_models as im

omega = italy.bin_targets(italy.target_events(italy.experiment_catalog()))
idx = np.repeat(np.arange(omega.size), omega.ravel())       # 每顆目標所在的窗格箱
F = {m: im.get_forecast(m) for m in im.MODELS}


def compare(a, b):
    x = np.log(F[a].ravel()[idx]/F[b].ravel()[idx])
    n, shift = len(x), (F[b].sum() - F[a].sum())/len(x)
    gain, se = x.mean() + shift, x.std(ddof=1)/np.sqrt(n)
    half = stats.t.ppf(.975, n - 1)*se
    y = x + shift                                           # W 檢定的虛無中心移到 0
    rank = stats.rankdata(abs(y))
    small = min(rank[y > 0].sum(), rank[y < 0].sum())
    ties = np.unique(rank, return_counts=True)[1]
    var = n*(n + 1)*(2*n + 1)/24 - (ties**3 - ties).sum()/48
    z = (small - n*(n + 1)/4)/np.sqrt(var)
    print(f'{a:5s} 對 {b:4s} IGPE={gain:7.4f}  [{gain-half:7.4f}, {gain+half:6.4f}]  t={gain/se:6.3f}'
          f'  T p={2*stats.t.sf(abs(gain/se), n-1):.4f}  W p={2*stats.norm.sf(abs(z)):.4f}')


for pair in (('PPE', 'SUP'), ('ETAS', 'SUP'), ('EEPAS', 'SUP'), ('EEPAS', 'PPE'), ('ETAS', 'PPE'), ('EEPAS', 'ETAS')):
    compare(*pair)
