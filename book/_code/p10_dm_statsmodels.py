"""以窗為單位的 Diebold–Mariano 檢定：每窗分數差，HAC 標準誤。"""
import numpy as np
import statsmodels.api as sm
from gdms_toolkit import csep_teaching as ct, italy, italy_models as im

omega = italy.bin_targets(italy.target_events(italy.experiment_catalog()))
score = {m: ct.poll(im.get_forecast(m), omega).sum((1, 2)) for m in im.MODELS}   # 40 個窗的 jPOLL
for a, b in (('PPE', 'SUP'), ('ETAS', 'SUP'), ('EEPAS', 'SUP'), ('EEPAS', 'PPE')):
    d = score[a] - score[b]
    line = f'{a:5s} 對 {b}: 總分差 {d.sum():6.2f}'
    for lag in (0, 1, 2):
        fit = sm.OLS(d, np.ones(40)).fit(cov_type='HAC', cov_kwds=dict(maxlags=lag, kernel='uniform'))
        line += f'   lag {lag}: z={fit.tvalues[0]:.2f} p={fit.pvalues[0]:.3f}'
    print(line)
