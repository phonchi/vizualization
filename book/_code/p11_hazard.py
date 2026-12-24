"""從格內期望數走到場址搖動，再走到行動門檻。地動式為教學用合成式。"""
import numpy as np
from scipy.stats import norm

beta = 1.084*np.log(10)
edge = np.linspace(5, 7.5, 26)
share = np.exp(-beta*(edge[:-1] - 5)) - np.exp(-beta*(edge[1:] - 5))
share /= share.sum()
mid = (edge[:-1] + edge[1:])/2
log_median = -4 + mid - 1.3*np.log(20 + 10)          # 距離 20 km 的 ln PGA(g)
exceed = norm.sf((np.log(.1) - log_median)/.65)      # P(PGA > 0.1 g | m)

for name, rate in (('SUP', .001730), ('PPE', .005787), ('EEPAS', .008092), ('ETAS', .070232)):
    quake = -np.expm1(-rate)
    shake = -np.expm1(-rate*(share*exceed).sum())
    print(f'{name:5s} 三個月 P(M≥5) = {quake:.4f}，P(PGA>0.1 g) = {shake:.5f}，C/L=0.02 時行動：{quake > .02}')
