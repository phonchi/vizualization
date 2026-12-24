"""同一個問題交給 scipy：直接最大化原始率（含總量）的 Poisson 對數分數。"""
import json
import numpy as np
from scipy.optimize import minimize_scalar

D = json.load(open('book/_data/p11.json'))


def score(w, period):
    d = D[period]
    e, p = (np.array(d['r'][m]) for m in ('ETAS', 'EEPAS'))
    return np.log(w*e + (1 - w)*p).sum() - (w*d['T']['ETAS'] + (1 - w)*d['T']['EEPAS'])


w = minimize_scalar(lambda v: -score(v, 'learning'), bounds=(0, 1), method='bounded').x
print(f'學習期選出的 ETAS 權重 {w:.3f}')
for period in ('learning', 'testing'):
    n = D[period]['N']
    print(f'{period:8s} 混合對 ETAS 每顆 {(score(w, period) - score(1, period))/n:+.3f}，'
          f'對 EEPAS 每顆 {(score(w, period) - score(0, period))/n:+.3f}')
