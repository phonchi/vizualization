"""第 0 頁（第一次來先讀）用到的數字 → book/_data/p00.json。以 scripts/heavy.sh .venv/bin/python 執行，約數秒。"""
from pathlib import Path
import json, sys
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from gdms_toolkit import italy as it, italy_models as im
c = it.experiment_catalog(); out = {}
near = lambda m, km: np.hypot(c.x_km - m.x_km, c.y_km - m.y_km) <= km
def shock(day, mag): g = c[(c.time >= day) & (c.time < pd.Timestamp(day) + pd.Timedelta('1D'))]; r = g.loc[g.mw.idxmax()]; assert abs(r.mb - mag) < .05, r.mb; return r
A = shock('2016-08-24', 6.2)
# 規模：學習期收集區
L = c[(c.year >= 1990) & (c.year <= 2011)]; ms = [2.5, 3.0, 3.5, 4.0, 4.5, 5.0]
out['gr'] = [[m, int((L.mb >= m - .001).sum())] for m in ms]
# Amatrice：30 公里內 M>=3，前 30 天與後 60 天逐日
s = c[near(A, 30) & (c.mb >= 3) & (c.t_days != A.t_days)]; d = s.t_days - A.t_days
out['daily'] = [[k, int(((d > k) & (d <= k + 1)).sum()) if k else int(((d > 0) & (d <= 1)).sum())] for k in range(-30, 60)]
out['before_year'] = int(((d > -365.25) & (d < 0)).sum()); out['A'] = [str(A.time)[:16], float(A.mw)]
# 主震與最大餘震：30 天、50 公里內
rows = []
for name, day, mag in (('Umbria–Marche 1997', '1997-09-26', 6.0), ('L’Aquila 2009', '2009-04-06', 6.3), ('Emilia 2012', '2012-05-20', 6.1), ('Amatrice 2016', '2016-08-24', 6.2), ('Norcia 2016', '2016-10-30', 6.6)):
    m = shock(day, mag); g = c[near(m, 50) & (c.t_days > m.t_days) & (c.t_days <= m.t_days + 30)]; b = g.loc[g.mw.idxmax()]; rows.append([name, float(m.mb), float(b.mb), round(float(m.mb - b.mb), 1), str(b.time)[:10]])
out['bath'] = rows
# 空間集中：測試區各格的 M>=2.5
R = c[c.in_R & (c.mb >= 2.5)]; n = np.sort(np.bincount(R.cell, minlength=177))[::-1]; out['space'] = dict(total=int(n.sum()), top18=int(n[:18].sum()), top_share=float(n[:18].sum()/n.sum()))
# 序列地圖點
q = c[near(A, 60) & (c.mb >= 3) & (c.time >= '2016-08-24') & (c.time < '2017-02-01')]
out['map'] = [[round(r.x_km - A.x_km, 1), round(r.y_km - A.y_km, 1), float(r.mb), round(r.t_days - A.t_days, 2)] for r in q.itertuples()]
# 同一格的三份預報（Norcia，2016-09-30 起）
w = it.forecast_windows(); i = int(np.searchsorted(w.t1, it.decimal_days(pd.Timestamp('2016-10-15')), side='right') - 1); cell = int(it.cell_of(np.array([shock('2016-10-30', 6.6).x_km]), np.array([shock('2016-10-30', 6.6).y_km]))[0])
out['cell'] = dict(cell=cell, window=str(w.start[i])[:10], forecast={k: float(im.get_forecast(k)[i, cell].sum()) for k in im.MODELS})
(ROOT/'book/_data/p00.json').write_text(json.dumps(out, ensure_ascii=False, indent=0) + '\n'); print({k: v for k, v in out.items() if k != 'map'}, len(out['map']))
