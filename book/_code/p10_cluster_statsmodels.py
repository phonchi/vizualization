"""statsmodels：只有截距的迴歸，配群聚穩健標準誤。"""
import json
import numpy as np
import statsmodels.api as sm
from gdms_toolkit import italy_models as im

E = json.load(open('book/_data/p10.json'))['events']
seq = np.array(E['seq'])
T = {m: im.get_forecast(m).sum() for m in im.MODELS}
for a, b in (('PPE', 'SUP'), ('ETAS', 'SUP'), ('EEPAS', 'SUP'), ('EEPAS', 'PPE')):
    y = np.array(E['ratio'][a]) - np.array(E['ratio'][b]) + (T[b] - T[a])/25
    fit = sm.OLS(y, np.ones(25)).fit(cov_type='cluster', cov_kwds=dict(groups=seq), use_t=True)
    lo, hi = fit.conf_int()[0]
    print(f'{a:5s} 對 {b}: {fit.params[0]:.3f}  群聚 SE {fit.bse[0]:.3f}  [{lo:.2f}, {hi:.2f}]  p={fit.pvalues[0]:.3f}')
