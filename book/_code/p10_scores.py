"""四個模型的窗格機率：對數、Brier 與一個不適當的線性分數。"""
import numpy as np
from gdms_toolkit import italy, italy_models as im

omega = italy.bin_targets(italy.target_events(italy.experiment_catalog()))
hit = omega.sum(2) > 0                                       # 40 窗 × 177 格：有沒有 M>=5
print(f'{hit.size} 個窗格，{hit.sum()} 個有目標地震')
print('預報        對數分數    Brier（平方誤差和）  線性分數')
P = {m: -np.expm1(-im.get_forecast(m).sum(2)) for m in im.MODELS}
P['全部報 0'] = np.zeros(hit.shape)
for m, p in P.items():
    with np.errstate(divide='ignore'):
        log = np.where(hit, np.log(p), np.log1p(-p)).sum()
    print(f'{m:6s} {log:12.3f}  {((p - hit)**2).sum():12.4f}  {np.where(hit, p, 1 - p).sum():14.2f}')
