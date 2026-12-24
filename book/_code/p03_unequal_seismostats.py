# SeismoStats 的 Weichert 估計；完整度表填箱的「左界」與起始年
import contextlib, io
import numpy as np
from seismostats.analysis.bvalue.weichert import estimate_b_weichert
from gdms_toolkit import italy

cat = italy.experiment_catalog()
cat = cat[cat.in_R & (cat.year <= 2011) & (cat.mb >= 2.45)]
table = np.array([[2.45, 1990], [2.95, 1981], [3.95, 1960]])

for last in (2011, 2012):
    with contextlib.redirect_stdout(io.StringIO()):
        b, se, rate, *_ = estimate_b_weichert(
            cat.mb.round(1).to_numpy(), cat.time.to_numpy().astype("datetime64[D]"),
            table, mag_max=7.45, last_year=last, delta_m=0.1)
    print(f"last_year={last}: b = {b:.3f} ± {se:.3f}，M≥2.5 每年 {rate:.0f} 顆")
