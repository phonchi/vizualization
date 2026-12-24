# 同樣的目標地震交給 pyCSEP 0.8.2：建目錄、篩選、分到格與規模箱。
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from csep.core.catalogs import CSEPCatalog
from csep.core.regions import CartesianGrid2D
from csep.models import Polygon
from gdms_toolkit import italy as it

cells, h = it.testing_cells(), it.load_horus()
grid = [Polygon([(c.x0, c.y0), (c.x0, c.y1), (c.x1, c.y1), (c.x1, c.y0)]) for c in cells.itertuples()]
region = CartesianGrid2D(grid, it.SPEC.cell_side_km, name="italy-177", magnitudes=it.magnitude_edges()[:-1])
h = h[h.is_earthquake & h.in_cpti15 & (h.mb >= 4.0)]             # pyCSEP 沒有這兩個旗標欄，要先用 pandas 篩
x, y = it.lonlat_to_km(h.lon, h.lat)                             # 把公里座標放進 lon／lat 欄
ms = (h.time - np.datetime64("1970-01-01")).dt.total_seconds() * 1000
data = [(str(i), int(t), b, a, d, m) for i, t, a, b, d, m in zip(h.index, ms, x, y, h.depth, h.mb)]
cat = CSEPCatalog(data=data, name="HORUS")
print("讀入", cat.event_count)
cat = cat.filter(["datetime >= 2012-01-01 00:00:00", "datetime < 2022-01-01 00:00:00",
                  "magnitude >= 5.0", "magnitude < 7.5", "depth <= 40.0"])
print("時間、規模、深度篩選後", cat.event_count)
cat = cat.filter_spatial(region)
counts = cat.spatial_magnitude_counts()
print("落在 177 格內", cat.event_count, " 計數陣列", counts.shape)
mine = it.bin_targets(it.target_events(it.experiment_catalog())).sum(axis=0)
print("與本站的計數相同：", bool((counts == mine).all()))
