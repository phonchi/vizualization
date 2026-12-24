"""可行性與交叉核對：pyCSEP 直接使用 177 個公里座標方格，並與 csep_teaching 比對。

CartesianGrid2D 只要求等距正方格，因此把 (x_km, y_km) 放進 lon/lat 欄位即可分箱；
代價是不能使用 pyCSEP 內建的地圖與大圓距離功能。用 research_env 執行。
"""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from csep.core import poisson_evaluations as pe, binomial_evaluations as be
from csep.core.regions import CartesianGrid2D
from csep.core.forecasts import GriddedForecast
from csep.core.catalogs import CSEPCatalog
from csep.models import Polygon
from gdms_toolkit import italy, italy_models as im, csep_teaching as ct

cells = italy.testing_cells(); dh = float((cells.x1 - cells.x0).mean())
print("side spread", (cells.x1-cells.x0).min(), (cells.x1-cells.x0).max(), (cells.y1-cells.y0).min(), (cells.y1-cells.y0).max())
mags = italy.magnitude_edges()[:-1]
polys = [Polygon([(r.x0, r.y0), (r.x0, r.y1), (r.x1, r.y1), (r.x1, r.y0)]) for r in cells.itertuples()]
region = CartesianGrid2D(polys, dh, name="italy-177-km", magnitudes=mags)
t = italy.target_events(italy.experiment_catalog())
ev = [(str(i), int(r.time.timestamp()*1000), r.y_km, r.x_km, r.depth, r.mb + 1e-6) for i, r in enumerate(t.itertuples())]
cat = CSEPCatalog(data=ev, region=region, name="HORUS targets")
omega = italy.bin_targets(t).sum(axis=0)
got = cat.spatial_magnitude_counts()
print("events", len(t), "count grids equal", np.array_equal(got, omega), got.sum(), omega.sum())
fc = {m: GriddedForecast(data=im.get_forecast(m, "testing").sum(axis=0), region=region, magnitudes=mags, name=m) for m in im.MODELS}
out = {}
for m, f in fc.items():
    d = f.data
    r = {"N_fore": float(d.sum())}
    r["N"] = [float(x) for x in pe.number_test(f, cat).quantile]; n = ct.n_test(d, omega); r["N_teach"] = [n["delta1"], n["delta2"]]
    r["NB"] = [float(x) for x in be.negative_binomial_number_test(f, cat, 67.76).quantile]
    for k, a, b in (("S", pe.spatial_test, ct.s_test), ("M", pe.magnitude_test, ct.m_test), ("cL", pe.conditional_likelihood_test, ct.cl_test)):
        e = a(f, cat, num_simulations=2000, seed=1, verbose=False); r[k] = float(e.quantile); r[k+"_teach"] = b(d, omega, n_sim=2000)["quantile"]
    if m != "SUP":
        e = pe.paired_t_test(f, fc["SUP"], cat); g = ct.information_gain(d, fc["SUP"].data, omega)
        r["T"] = [float(e.observed_statistic), *map(float, e.test_distribution)]; r["T_teach"] = [g["igpe"], *g["ci"]]
        r["W_p"] = float(pe.w_test(f, fc["SUP"], cat).quantile)
    out[m] = r; print(m, json.dumps(r))
p = ROOT/"data/cache/experiments/pycsep_italy"; p.mkdir(parents=True, exist_ok=True); (p/"result.json").write_text(json.dumps(out, indent=1))
