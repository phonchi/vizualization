"""pyCSEP 的 catalog-based 檢驗：1,000 份目錄，叢集與否的平均相同。"""
import numpy as np
from csep.core import catalog_evaluations as ce
from csep.core.catalogs import CSEPCatalog
from csep.core.forecasts import CatalogForecast
from csep.core.regions import CartesianGrid2D
from csep.models import Polygon
from gdms_toolkit import italy, italy_models as im

rng, J = np.random.default_rng(1), 1000
C = italy.testing_cells()
region = CartesianGrid2D([Polygon([(r.x0, r.y0), (r.x0, r.y1), (r.x1, r.y1), (r.x1, r.y0)]) for r in C.itertuples()],
                         float((C.x1 - C.x0).mean()), magnitudes=italy.magnitude_edges()[:-1])
rate = im.get_forecast('PPE').sum(0)                           # 格 × 規模箱
cx, cy = ((C.x0 + C.x1)/2).to_numpy(), ((C.y0 + C.y1)/2).to_numpy()
mags = italy.magnitude_edges()[:-1] + .05


def catalog(cell, mag):
    return CSEPCatalog(data=[(str(i), 0, cy[c], cx[c], 10., m) for i, (c, m) in enumerate(zip(cell, mag))], region=region)


def simulate(n):
    out = []
    for _ in range(J):
        cell = rng.choice(177, rng.poisson(rate.sum()*(1 - n)), p=rate.sum(1)/rate.sum())
        gen = cell
        while len(gen):
            gen = np.repeat(gen, rng.poisson(n, len(gen)))     # 後代留在同一格
            cell = np.concatenate([cell, gen])
        out.append(catalog(cell, rng.choice(mags, len(cell), p=rate.sum(0)/rate.sum())))
    return CatalogForecast(catalogs=out, region=region, n_cat=J, name=f'n={n}')


t = italy.target_events(italy.experiment_catalog())
obs = catalog(t.cell, t.mb + .001)
for n in (0, .5):
    f = simulate(n)
    N, S, M = (test(f, obs, verbose=False).quantile for test in (ce.number_test, ce.spatial_test, ce.magnitude_test))
    print(f'n={n:<3}  N: d1={N[0]:.3f} d2={N[1]:.3f}   S: q={S[1]:.3f}   M: P(D>=D_obs)={M[0]:.3f}')
