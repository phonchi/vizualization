# 模擬目錄格式：每一列是一顆模擬地震，附上它屬於第幾份目錄。沒有地震的目錄不會出現在檔案裡。
import numpy as np, pandas as pd
from pathlib import Path
from gdms_toolkit import italy as it, italy_models as im

rng = np.random.default_rng(20); n_cat, w = 10000, 19
F, cells, win = im.get_forecast("EEPAS")[w], it.testing_cells(), it.forecast_windows()
n = rng.poisson(F.sum(), n_cat)                            # 每份目錄的顆數
box = rng.choice(F.size, n.sum(), p=F.ravel()/F.sum()); j, k = np.divmod(box, 25)
u = rng.random((3, n.sum()))
t = win.start[w] + pd.to_timedelta(u[2]*it.SPEC.window_days, unit="D")
df = pd.DataFrame(dict(lon=cells.x0.to_numpy()[j] + u[0]*it.SPEC.cell_side_km, lat=cells.y0.to_numpy()[j] + u[1]*it.SPEC.cell_side_km,
    mag=np.round(5.0 + 0.1*k, 1), time_string=t.strftime("%Y-%m-%dT%H:%M:%S.%f"), depth=10.0,
    catalog_id=np.repeat(np.arange(n_cat), n), event_id=np.arange(n.sum())))
out = Path("data/cache/experiments/p01"); out.mkdir(parents=True, exist_ok=True)
df.to_csv(out/"sim_window20.csv", index=False, float_format="%.4f")
print(df.head(3).to_string(index=False))
present = df.catalog_id.nunique()
print(f"{n_cat} 份目錄，檔案裡只看得到 {present} 份，其餘 {n_cat-present} 份是零顆")
print(f"至少一顆的機率：正確 {present/n_cat:.4f}（理論 {1-np.exp(-F.sum()):.4f}），用檔案裡的份數當分母 {1.0:.4f}")
print(f"平均顆數：正確 {len(df)/n_cat:.4f}（原期望 {F.sum():.4f}），分母用錯 {len(df)/present:.4f}")
