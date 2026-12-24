"""第 8 頁的補充計算，寫回 book/_data/p08.json（先跑 build_p08_data.py）。約 1–2 分鐘。

1 兩組參數（表 3 與階段一）的測試期預報差異；2 前兆貢獻依來源年代；3 餘震權重的歸因；
4 參數回復：由表 3 的 EEPAS 產生合成目標，重估 aM、aT、sigma_A、mu，看估計值散布。
"""
import json, os, sys
os.environ.setdefault('OMP_NUM_THREADS', '1')
from multiprocessing import Pool
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.special import ndtr
from scipy.stats import norm
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from gdms_toolkit import italy as it, italy_models as im
P, Q, B, L10 = dict(im.PARAMS['EEPAS']), im.PARAMS['PPE'], it.BETA, np.log(10)
cat = it.experiment_catalog(); cells = it.testing_cells(); win = it.forecast_windows()
T0, T1 = it.year_start_days(1990), it.year_start_days(2012)
S1 = dict(P, aM=1.107, aT=2.360, sA=2.094, mu=.172, bT=.40, bA=.35, sM=.32, sT=.23)

src = cat[cat.mb >= 3.0]                                     # M<3 的來源貢獻 < 0.1%
t, m, x, y = (src[c].to_numpy(float) for c in ('t_days', 'mb', 'x_km', 'y_km'))
big = cat[cat.mb >= 5]; bt, bm, bx, by = (big[c].to_numpy(float) for c in ('t_days', 'mb', 'x_km', 'y_km')); wb = Q['a'] * (bm - 5)
sb = im.ppe_space_matrix(big, cells, Q['d']).sum(1)
I0 = (wb * sb * np.log(T1 / np.clip(bt + 50, T0, T1))).sum() + Q['s'] * cells.area_km2.sum() * np.log(T1 / T0)
SA = np.geomspace(.2, 8, 30)
def cellsum(sA):
    s = (sA * 10 ** (P['bA'] * m / 2))[:, None]
    X = ndtr((cells.x1.to_numpy() - x[:, None]) / s) - ndtr((cells.x0.to_numpy() - x[:, None]) / s)
    return (X * (ndtr((cells.y1.to_numpy() - y[:, None]) / s) - ndtr((cells.y0.to_numpy() - y[:, None]) / s))).sum(1)
HS = np.array([cellsum(v) for v in SA]); lo = np.maximum(T0 - t, 50); hi = T1 - t; act = hi > lo

def nll(p, tt, mt, xt, yt, lam0, lag, lg, ok, r2, factor):
    aM, aT, lsA, u = p
    if not (.5 < aM < 2.5 and 1 < aT < 4 and np.log10(SA[0]) < lsA < np.log10(SA[-1]) and .001 < u < .999): return 1e6
    eta = np.exp(-B * (aM + B * P['sM'] ** 2 / 2)); ss = 10 ** (lsA + P['bA'] * m / 2); mu = aT + P['bT'] * m
    k = np.where(ok, np.exp(-.5 * ((lg - mu) / P['sT']) ** 2 - .5 * ((mt[:, None] - aM - m) / P['sM']) ** 2 - r2 / (2 * ss ** 2)) / (lag * ss ** 2), 0)
    S = eta * k.sum(1) / (2 * np.pi) ** 2 / P['sT'] / P['sM'] / L10
    j = np.interp(lsA, np.log10(SA), np.arange(len(SA))); a = min(int(j), len(SA) - 2); H = HS[a] * (1 - j + a) + HS[a + 1] * (j - a)
    F = np.where(act, ndtr((np.log10(np.maximum(hi, 1)) - mu) / P['sT']) - ndtr((np.log10(lo) - mu) / P['sT']), 0)
    I = eta * (F * ndtr(-(5 - aM - m) / P['sM']) * H).sum()
    return -(np.log(factor * (u * lam0 + (1 - u) * S)).sum() - factor * (u * I0 + (1 - u) * I))   # factor：率放大倍數，視為已知

def fit(tt, mt, xt, yt, factor=1):
    lam0 = np.array([(np.where(bt < a - 50, wb / (np.pi * (Q['d'] ** 2 + (bx - b) ** 2 + (by - c) ** 2)), 0).sum() + Q['s']) / a * B * np.exp(-B * (q - 5)) for a, q, b, c in zip(tt, mt, xt, yt)])
    lag = tt[:, None] - t; ok = lag > 50; lag = np.where(ok, lag, 1); lg = np.log10(lag); r2 = (xt[:, None] - x) ** 2 + (yt[:, None] - y) ** 2
    start = np.array([P['aM'], P['aT'], np.log10(P['sA']), P['mu']])
    simplex = np.vstack([start, start + np.diag([.15, .15, .15, .12])])     # log10(1)=0 時預設步長會退化，須自訂
    best = None
    for k in range(2):                                                      # 第二輪由第一輪終點重啟
        r = minimize(nll, simplex[0], args=(tt, mt, xt, yt, lam0, lag, lg, ok, r2, factor), method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-3, maxiter=400, initial_simplex=simplex))
        simplex = np.vstack([r.x, r.x + np.diag([-.08, .08, -.08, .06 if r.x[3] < .5 else -.06])])
    return [r.x[0], r.x[1], 10 ** r.x[2], r.x[3], -r.fun, len(tt)]

mu0 = P['aT'] + P['bT'] * m; F0 = np.where(act, ndtr((np.log10(np.maximum(hi, 1)) - mu0) / P['sT']) - ndtr((np.log10(lo) - mu0) / P['sT']), 0)
W = np.exp(-B * (P['aM'] + B * P['sM'] ** 2 / 2)) * F0 * norm.sf((5 - P['aM'] - m) / P['sM']) * cellsum(P['sA']) * (1 - P['mu'])
PP = im.get_forecast('PPE', 'learning').sum(2); LW = im.learning_windows(); x0, x1, y0, y1 = (cells[c].to_numpy() for c in ('x0', 'x1', 'y0', 'y1'))
def inside(a, b): return ((a >= x0) & (a < x1) & (b >= y0) & (b < y1)).any()
def simulate(rng, factor=1):
    E = []
    for i in rng.choice(len(W), rng.poisson(W.sum() * factor), p=W / W.sum()):
        a, b = (ndtr((np.log10(v[i]) - mu0[i]) / P['sT']) for v in (lo, hi)); z = norm.ppf(rng.uniform(a, b)) * P['sT'] + mu0[i]
        c = P['aM'] + m[i]; mm = norm.isf(rng.uniform(0, norm.sf((5 - c) / P['sM']))) * P['sM'] + c; s = P['sA'] * 10 ** (P['bA'] * m[i] / 2)
        while True:
            a, b = x[i] + s * rng.normal(), y[i] + s * rng.normal()
            if inside(a, b): break
        E.append((t[i] + 10 ** z, mm, a, b))
    p = PP.ravel() / PP.sum()
    for i in rng.choice(p.size, rng.poisson(P['mu'] * PP.sum() * factor), p=p):
        w, c = np.unravel_index(i, PP.shape); E.append((rng.uniform(LW.t1[w], LW.t2[w]), 5 + rng.exponential(1 / B), rng.uniform(x0[c], x1[c]), rng.uniform(y0[c], y1[c])))
    return np.array(E).T
def job(a):
    seed, factor = a
    return fit(*simulate(np.random.default_rng(seed), factor), factor)

if __name__ == '__main__':
    f = ROOT / 'book/_data/p08.json'; D = json.loads(f.read_text())
    g = it.target_events(cat, 'learning'); real = fit(*(g[c].to_numpy(float) for c in ('t_days', 'mb', 'x_km', 'y_km')))
    print('義大利', np.round(real, 3), 'E(source)', W.sum(), 'E(ppe)', P['mu'] * PP.sum())
    with Pool(4) as pool: R1 = np.array(pool.map(job, [(s, 1) for s in range(60)])); R10 = np.array(pool.map(job, [(1000 + s, 5) for s in range(24)]))
    q = lambda R: {n: np.percentile(R[:, i], [2.5, 16, 50, 84, 97.5]).tolist() for i, n in enumerate(('aM', 'aT', 'sA', 'mu', 'lnL', 'N'))}
    D['recovery'] = dict(real=real, n27=q(R1), n135=q(R10), draws=np.round(R1[:, :4], 4).tolist())
    print(json.dumps({k: D['recovery'][k] for k in ('n27', 'n135')}, indent=1))
    ppe = im.get_forecast('PPE'); A = im.get_forecast('EEPAS'); C = im.eepas_forecast(cat, win, ppe, params=S1)
    a, c = A.sum((0, 2)), C.sum((0, 2)); lr = np.log(c / a); tg = it.target_events(cat); w = np.searchsorted(win.t1, tg.t_days, side='right') - 1; k = np.clip(((tg.mb - 5) / .1 + 1e-6).astype(int), 0, 24)
    r = np.log(C[w, tg.cell, k] / A[w, tg.cell, k])
    D['stage1'] = dict(total=C.sum(), table3_total=A.sum(), corr_log=float(np.corrcoef(np.log(a), np.log(c))[0, 1]), ratio_pct=np.percentile(c / a, [5, 25, 50, 75, 95]).tolist(), cell3=a.tolist(), cell1=c.tolist(),
        mean_log_ratio=float(r.mean()), score_diff=float(r.sum() - C.sum() + A.sum()), m6=[float(A[:, :, 10:].sum()), float(C[:, :, 10:].sum())])
    print({k: v for k, v in D['stage1'].items() if not k.startswith('cell')})
    s = cat[cat.mb >= 2.5].reset_index(drop=True); eta, mag, sp = im.eepas_pieces(s, cells); ts, ms = s.t_days.to_numpy(), s.mb.to_numpy()
    con = sum(eta * im.eepas_time_mass(ts, ms, a, b) * (ts <= a - 50) for a, b in zip(win.t1, win.t2)) * sp.sum(1) * mag.sum(1)
    e = [it.year_start_days(v) if v > 1960 else -1 for v in (1960, 1981, 1990, 2003, 2022)]; h = np.histogram2d(ts, ms, bins=[e, [2.45, 2.95, 3.95, 9]], weights=con)[0]
    D['by_era'] = dict(eras=['1960–80', '1981–89', '1990–2002', '2003–21'], mags=['2.5–2.9', '3.0–3.9', '≥4.0'], share=(h / con.sum()).tolist()); print(np.round(100 * h / con.sum(), 1))
    import csv
    R = ROOT / 'data/cache/experiments/pyeepas_italy_3bc8b258/results_italy_reproduce'
    D['pyeepas'] = dict(commit='3bc8b258', **{n: {k: float(v) for k, v in next(csv.DictReader(open(R / f'Fitted_par_{n}_1990_2012.csv'))).items()} for n in ('PPE', 'aftershock', 'EEPAS')})
    f.write_text(json.dumps(D, ensure_ascii=False, indent=None))
