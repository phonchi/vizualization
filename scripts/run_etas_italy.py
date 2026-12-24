"""lmizrahi/etas 4.1.0（a644aae）在義大利學習期的 EM 反演；輸出 data/cache/experiments/etas_italy_mizrahi/。

設定：HORUS M>=3.0、深度<=40 km、收集區 S；輔助期 1980-1989、主期 1990-2011；規模取整 0.1。
用法：run_etas_italy.py [free|omori]；omori 固定 tau 極大，使時間核退回未截尾的 Omori-Utsu 形式。
"""
from pathlib import Path
import json, resource, sys, time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
resource.setrlimit(resource.RLIMIT_AS, (8*1024**3,)*2)
from gdms_toolkit import italy as it
from etas.inversion import ETASParameterCalculation, branching_ratio, parameter_dict2array
variant = sys.argv[1] if len(sys.argv) > 1 else 'free'
OUT = ROOT/'data/cache/experiments/etas_italy_mizrahi'/variant; OUT.mkdir(parents=True, exist_ok=True)
cat = it.experiment_catalog(); cat = cat[(cat.mb >= 3.0) & (cat.year >= 1980) & (cat.year <= 2011)].reset_index(drop=True)
cat.assign(id=cat.index.astype(str), latitude=cat.lat, longitude=cat.lon, magnitude=cat.mb)[['id', 'latitude', 'longitude', 'time', 'magnitude']].to_csv(OUT/'catalog.csv', index=False)
poly = it.collection_polygon(); shape = poly[['lat', 'lon']].to_numpy().tolist()
cfg = dict(fn_catalog=str(OUT/'catalog.csv'), data_path=str(OUT), auxiliary_start='1980-01-01 00:00:00', timewindow_start='1990-01-01 00:00:00',
           timewindow_end='2012-01-01 00:00:00', mc=3.0, delta_m=0.1, coppersmith_multiplier=100, shape_coords=shape, id=variant,
           theta_0=dict(log10_mu=-6.5, log10_k0=-2.5, a=1.8, log10_c=-2.5, omega=-0.02, log10_tau=3.5, log10_d=0.5, gamma=1.0, rho=0.6))
if variant == 'omori': cfg['fixed_parameters'] = dict(log10_tau=12.26)
(OUT/'config.json').write_text(json.dumps(cfg, indent=1)); began = time.time()
c = ETASParameterCalculation(cfg); c.prepare(); theta = c.invert(); c.store_results(str(OUT), store_pij=True)
res = dict(theta={k: (None if v is None else float(v)) for k, v in theta.items()}, beta=float(c.beta), b=float(c.beta/np.log(10)), n_iterations=getattr(c, 'i', None),
           n_hat=float(c.n_hat), n_target=int(len(c.target_events)), background_fraction=float(c.n_hat/len(c.target_events)),
           branching_ratio=float(branching_ratio(parameter_dict2array(theta), c.beta)), seconds=round(time.time()-began, 1), maxrss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024)
(OUT/'summary.json').write_text(json.dumps(res, indent=1, default=str)); print(json.dumps(res, indent=1, default=str))
