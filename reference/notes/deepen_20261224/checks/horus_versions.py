"""比較各版 HORUS：目標數、主震數，以及重算的期望數對論文表 7 的差距。

原始檔放在 data/cache/horus_versions/（不進版控）；來源網址見 VERSIONS。
用法：python reference/notes/deepen_20261224/checks/horus_versions.py
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[4]))
import gdms_toolkit.italy as it, gdms_toolkit.italy_models as im
ROOT = Path(__file__).resolve().parents[4]; V = ROOT/'data/cache/horus_versions'
VERSIONS = {'2022-10-25': (V/'edin/HORUS_Ita_Catalog.txt', 'https://github.com/edinburgh-seismicity-hub/spatio_temporal_ETAS_for_OEF/blob/0b032040d4b56e99795065d324832b2c2f4fc2a9/data/HORUS_Ita_Catalog.zip'),
            '2024-06-25': (ROOT/'data/cache/italy/HORUS_Ita_Catalog.txt', it.DRIVE_FOLDER)}
PAPER = {'SUP': [12.27]*5, 'PPE': [14.03, 13.98, 13.87, 12.94, 11.25], 'EEPAS': [14.41, 14.40, 14.38, 14.21, 13.86]}
WIN = {'3 個月': 40, '6 個月': 20, '1 年': 10, '5 年': 2, '10 年': 1}

def main_shocks(t):
    """前 365 天、50 公里內沒有其他目標的目標（論文引用 Gasperini 等 2021 的規則）。"""
    d, xy = t.t_days.to_numpy(), t[['x_km', 'y_km']].to_numpy(); keep = [not any(d[i]-d[j] <= 365.25 and np.hypot(*(xy[i]-xy[j])) <= 50 for j in range(i)) for i in range(len(t))]
    return t[keep]
def windows(n):
    e = np.linspace(it.year_start_days(2012), it.year_start_days(2022), n+1); return pd.DataFrame(dict(window=np.arange(1, n+1), t1=e[:-1], t2=e[1:]))

out = {}
for tag, (f, url) in VERSIONS.items():
    it.RAW_CATALOG, it.CLEAN_CATALOG = f, V/f'clean_{tag}.csv'
    c = it.experiment_catalog(); L, T = (it.target_events(c, p) for p in ('learning', 'testing')); E = {'SUP': [], 'PPE': [], 'EEPAS': []}
    for n in WIN.values():
        w = windows(n); p = im.ppe_forecast(c, w); E['SUP'].append(im.sup_forecast(c, w).sum()); E['PPE'].append(p.sum()); E['EEPAS'].append(im.eepas_forecast(c, w, p).sum())
    out[tag] = dict(url=url, learning=len(L), testing=len(T), main=[len(main_shocks(L)), len(main_shocks(T))], expected={k: [round(float(x), 3) for x in v] for k, v in E.items()},
                    targets=[[f'{r.time:%Y-%m-%d %H:%M}', round(r.mw, 2)] for r in T.itertuples()])
    print(tag, 'targets', len(L), len(T), 'main', out[tag]['main'])
    for k in E: print('  ', k, np.round(E[k], 2), ' 論文', PAPER[k], ' RMS 差', round(float(np.sqrt(np.mean((np.array(E[k])-PAPER[k])**2))), 3))
(ROOT/'reference/notes/deepen_20261224/checks/horus_versions.json').write_text(json.dumps(out, ensure_ascii=False, indent=1))
