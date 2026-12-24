"""pyCSEP 0.8.2 的 T 與 W 檢定：直接給每顆目標的率與兩個總數。"""
import numpy as np
from csep.core.poisson_evaluations import _t_test_ndarray, _w_test_ndarray
from gdms_toolkit import italy, italy_models as im

omega = italy.bin_targets(italy.target_events(italy.experiment_catalog()))
idx = np.repeat(np.arange(omega.size), omega.ravel())
F = {m: im.get_forecast(m) for m in im.MODELS}
for a, b in (('PPE', 'SUP'), ('ETAS', 'SUP'), ('EEPAS', 'SUP'), ('EEPAS', 'PPE'), ('ETAS', 'PPE'), ('EEPAS', 'ETAS')):
    ra, rb = F[a].ravel()[idx], F[b].ravel()[idx]
    t = _t_test_ndarray(ra, rb, len(idx), F[a].sum(), F[b].sum())
    w = _w_test_ndarray(np.log(ra) - np.log(rb), (F[a].sum() - F[b].sum())/len(idx))
    print(f"{a:5s} 對 {b:4s} IGPE={t['information_gain']:7.4f}  [{t['ig_lower']:7.4f}, {t['ig_upper']:6.4f}]"
          f"  t={t['t_statistic']:6.3f}  W p={w['probability']:.4f}")
