# pyCSEP 讀模擬目錄，再壓成格箱期望數。
import subprocess, sys, warnings
from pathlib import Path
warnings.filterwarnings("ignore")
import numpy as np, csep
from csep.core.regions import CartesianGrid2D
from csep.models import Polygon
from gdms_toolkit import italy as it, italy_models as im

path = "data/cache/experiments/p01/sim_window20.csv"
if not Path(path).exists():                              # 檔案由 pandas 分頁的程式產生
    subprocess.run([sys.executable, "book/_code/p01_catalogs.py"], check=True, stdout=subprocess.DEVNULL)
region = CartesianGrid2D([Polygon([(c.x0, c.y0), (c.x0, c.y1), (c.x1, c.y1), (c.x1, c.y0)]) for c in it.testing_cells().itertuples()],
                         it.SPEC.cell_side_km, magnitudes=it.magnitude_edges()[:-1])
F = im.get_forecast("EEPAS")[19]
for n_cat in (None, 10000):
    fc = csep.load_catalog_forecast(path, name="sim", region=region, n_cat=n_cat)
    seen = sum(1 for _ in fc)
    rate = csep.load_catalog_forecast(path, name="sim", region=region, n_cat=n_cat).get_expected_rates() if n_cat else None
    print(f"n_cat={n_cat}：逐一讀到 {seen} 份", "" if rate is None else f"，總期望 {rate.sum():.4f}，陣列 {rate.data.shape}")
got = rate.spatial_counts(); want = F.sum(axis=1)
print(f"原預報 {F.sum():.4f}；最大的一格 模擬 {got[want.argmax()]:.4f}，原值 {want.max():.4f}")
print(f"177 格中模擬值為 0 的有 {(got == 0).sum()} 格，格箱為 0 的占 {(rate.data == 0).mean():.0%}")
