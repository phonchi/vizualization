"""lmizrahi/etas 4.1.0：義大利 M>=4.0 的 EM 反演（均勻背景），再換算成本頁記號"""
import logging, math
import pandas as pd
from etas.inversion import ETASParameterCalculation, branching_ratio, parameter_dict2array
from gdms_toolkit import italy

logging.disable(logging.CRITICAL)
cat = italy.experiment_catalog()
cat = cat[(cat.mb >= 4.0) & (cat.year >= 1980) & (cat.year <= 2011)].reset_index(drop=True)
frame = pd.DataFrame(dict(latitude=cat.lat, longitude=cat.lon, time=cat.time, magnitude=cat.mb))
config = dict(
    catalog=frame, mc=4.0, delta_m=0.1, coppersmith_multiplier=100,
    auxiliary_start="1980-01-01", timewindow_start="1990-01-01", timewindow_end="2012-01-01",
    shape_coords=italy.collection_polygon()[["lat", "lon"]].to_numpy().tolist(),   # 先緯度
    fixed_parameters=dict(log10_tau=12.26),                    # 幾乎不截尾的 Omori–Utsu
    theta_0=dict(log10_mu=-7, log10_k0=-2.0, a=1.8, log10_c=-2, omega=0.1,
                 log10_tau=12.26, log10_d=0.5, gamma=1.0, rho=0.6))
etas = ETASParameterCalculation(config)
etas.prepare()
theta = etas.invert()                                          # E 步與 M 步交替
theta = {k: v for k, v in theta.items() if v is not None}

rho, w = theta["rho"], theta["omega"]
d, c = 10**theta["log10_d"], 10**theta["log10_c"]
K = 10**theta["log10_k0"] * math.pi / rho * d**-rho * c**-w / w
print(f"目標 {len(etas.target_events)} 顆，{etas.i} 次迭代")
print(f"alpha = a - rho gamma = {theta['a'] - rho * theta['gamma']:.3f}")
print(f"p = 1 + omega = {1 + w:.3f}，c = {c:.4f} 天，K = {K:.3f}")
print(f"q = 1 + rho = {1 + rho:.3f}，D = sqrt(d) = {math.sqrt(d):.2f} km，gamma = {theta['gamma']:.3f}")
n = branching_ratio(parameter_dict2array({**theta, "log10_iota": None}), etas.beta)
print(f"分支比 {n:.3f}；背景比例 {etas.n_hat / len(etas.target_events):.3f}")
