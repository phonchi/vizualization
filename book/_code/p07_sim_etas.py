"""etas 4.1.0：同一組參數、同一個發報時刻，用套件的 simulate_catalog_continuation"""
import logging
import numpy as np, pandas as pd
from shapely.geometry import Polygon
from etas.simulation import simulate_catalog_continuation
from gdms_toolkit import italy, italy_models

logging.disable(logging.CRITICAL); np.random.seed(2016)
P, beta = italy_models.PARAMS["ETAS"], italy.BETA
cat = italy.experiment_catalog(); cat = cat[cat.mb >= 2.5]
main = cat[(cat.time.dt.date.astype(str) == "2016-08-24") & (cat.mb == 6.2)].iloc[0]
past = cat[(cat.time <= main.time) & (cat.t_days > main.t_days - 3652)]    # 最近 10 年
history = pd.DataFrame(dict(time=past.time, latitude=past.lat, longitude=past.lon,
                            magnitude=past.mb, xi_plus_1=1.0)).reset_index(drop=True)
rho, d = P["q"] - 1, P["D"]**2                                  # 換成套件的記號（第 6 頁 6.3 節）
theta = dict(log10_mu=-20., log10_iota=None,                    # 關掉背景，只比觸發
             log10_k0=np.log10(P["K"] * rho / np.pi * d**rho), a=P["alpha"] + rho * P["gamma"],
             log10_c=np.log10(P["c"]), omega=P["p"] - 1, log10_tau=np.inf,
             log10_d=np.log10(d), gamma=P["gamma"], rho=rho)
square = Polygon([(30, 0), (30, 25), (55, 25), (55, 0)])        # 先緯度後經度；夠大，不裁切
start = main.time + pd.Timedelta(milliseconds=1)
N = []
for _ in range(200):
    s = simulate_catalog_continuation(history, past.time.min(), start, square, start + pd.Timedelta(days=7),
                                      theta, mc=2.5, beta_main=beta, m_max=7.5)
    s = s[s.time > start]
    N.append([(s.generation == 1).sum(), len(s)])
N = np.array(N); se = N.std(axis=0, ddof=1) / len(N)**.5

e = 1 - P["p"]; age = main.t_days - past.t_days.to_numpy()      # 第一代的解析值
exact = (P["K"] * np.exp(P["alpha"] * (past.mb - 2.5)) * ((age + 7 + P["c"])**e - (age + P["c"])**e) / e).sum()
print(f"第一代：解析 {exact:.2f}，套件 {N[:, 0].mean():.2f} ± {se[0]:.2f}")
print(f"全部世代：套件 {N[:, 1].mean():.2f} ± {se[1]:.2f}，比值 {N[:, 1].mean() / N[:, 0].mean():.2f}")
