"""從格內期望數走到場址搖動，再走到行動門檻。地動式為教學用合成式。"""
import numpy as np
from scipy.stats import norm
from gdms_toolkit import italy_models as im

mid = np.linspace(5, 7.5, 26)[:-1] + .05             # 25 個規模箱的中心
log_median = -4 + mid - 1.3*np.log(20 + 10)          # 距離 20 km 的 ln PGA(g)
exceed = norm.sf((np.log(.1) - log_median)/.65)      # P(PGA > 0.1 g | m)

for name in ('SUP', 'PPE', 'EEPAS', 'ETAS'):
    rate = im.get_forecast(name)[19, 92]             # 第 20 窗、Amatrice 所在格
    quake = -np.expm1(-rate.sum())
    shake = -np.expm1(-(rate*exceed).sum())
    print(f'{name:5s} 三個月 P(M≥5) = {quake:.4f}，P(PGA>0.1 g) = {shake:.5f}，'
          f'C/L=0.02 時行動：依地震 {quake > .02}、依搖動 {shake > .02}')
