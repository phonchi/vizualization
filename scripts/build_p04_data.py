"""第 4 頁（SUP、SVP、PPE）的數字與圖資料 → book/_data/p04.json。

以 data/cache/research_env/venv/bin/python 執行，約 3 分鐘。PPE 參數取自 Biondini et al. (2023) Table 3；
SVP 的帶寬掃描、PPE 概似與模擬都是本站計算。帶寬一律用 Gaussian 標準差 sigma；論文的 dc = sqrt(2)*sigma。
"""
from pathlib import Path
import json, sys, time
import numpy as np, pandas as pd
from numba import njit, prange, set_num_threads
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import minimize_scalar
from scipy.spatial import cKDTree
from scipy.special import ndtr
CLOCK = time.time()
def tick(k): print(f'[{time.time()-CLOCK:.0f} s] {k}', flush=True)
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from gdms_toolkit import italy as it, italy_models as im
set_num_threads(4)
cat = it.experiment_catalog(); cells = it.testing_cells(); win = it.forecast_windows(); Y = it.year_start_days
T0, T1, T2 = Y(1990), Y(2012), Y(2022); AREA = cells.area_km2.sum(); B = it.BETA; M = 1 - np.exp(-2.5 * B)
R = cat[cat.in_R]; out = {}
xy = lambda d: (d.x_km.to_numpy(), d.y_km.to_numpy())

# ---- 1 SUP ----
tick('1')
n25 = int(((R.mb >= 2.5) & (R.period == 'learning')).sum())
out['sup'] = dict(n25=n25, b_exact=float(np.log10(n25 / 27) / 2.5), mass=M, learn=float(im.get_forecast('SUP', 'learning').sum()),
    test=float(im.get_forecast('SUP').sum()), cell=float(im.get_forecast('SUP')[0, 87].sum()), area=float(AREA), days=T1 - T0,
    warm=int(((R.mb >= 5) & (R.period == 'warmup')).sum()), learn_n=int(((R.mb >= 5) & (R.period == 'learning')).sum()), test_n=int(((R.mb >= 5) & (R.period == 'testing')).sum()))
g = it.target_events(cat, 'learning'); out['sup']['cells_hit'] = int(g.cell.nunique()); c = g.cell.value_counts(); out['sup']['top_cells'] = [[int(k), int(v)] for k, v in c.items()]

# ---- 2 SVP：核密度、R 內質量、交叉概似 ----
tick('2')
ux, ix = np.unique(cells[['x0', 'x1']], return_inverse=True); uy, iy = np.unique(cells[['y0', 'y1']], return_inverse=True); ix, iy = ix.reshape(-1, 2), iy.reshape(-1, 2)
@njit(parallel=True)
def logdens(x, y, X, Y_, h, skip):
    """log sum_j N(x_i; X_j, h_j)；在對數域相加，孤立點不會下溢成 -inf。skip：te==tr 時跳過自己（留一）。"""
    o = np.zeros(len(x)); L = 2 * np.log(h)
    for i in prange(len(x)):
        top = -np.inf
        for j in range(len(X)):
            if skip and i == j: continue
            e = -((x[i] - X[j]) ** 2 + (y[i] - Y_[j]) ** 2) / (2 * h[j] * h[j]) - L[j]
            if e > top: top = e
        s = 0.
        for j in range(len(X)):
            if skip and i == j: continue
            e = -((x[i] - X[j]) ** 2 + (y[i] - Y_[j]) ** 2) / (2 * h[j] * h[j]) - L[j] - top
            if e > -40: s += np.exp(e)
        o[i] = top + np.log(s) - np.log(2 * np.pi)
    return o
def cellmass(X, Y_, h):
    tot = np.zeros(len(cells))
    for a in range(0, len(X), 3000):
        u, v, q = X[a:a+3000], Y_[a:a+3000], h[a:a+3000]
        Fx, Fy = ndtr((ux[:, None] - u) / q), ndtr((uy[:, None] - v) / q)
        tot += ((Fx[ix[:, 1]] - Fx[ix[:, 0]]) * (Fy[iy[:, 1]] - Fy[iy[:, 0]])).sum(1)
    return tot
def srcmass(X, Y_, h):
    o = []
    for a in range(0, len(X), 3000):
        u, v, q = X[a:a+3000], Y_[a:a+3000], h[a:a+3000]; Fx, Fy = ndtr((ux[:, None] - u) / q), ndtr((uy[:, None] - v) / q)
        o.append(((Fx[ix[:, 1]] - Fx[ix[:, 0]]) * (Fy[iy[:, 1]] - Fy[iy[:, 0]])).sum(0))
    return np.concatenate(o)
def gain(tr, te, h, loo=False):
    """每顆驗證事件相對均勻分布的平均對數密度比；密度在 R 內正規化。loo：te==tr 時留一。"""
    h = np.broadcast_to(np.asarray(h, float), tr[0].shape).copy()
    if loo: c = srcmass(*tr, h); return float((logdens(*te, *tr, h, True) - np.log(c.sum() - c)).mean() + np.log(AREA))   # 分母也扣掉自己
    return float(logdens(*te, *tr, h, False).mean() - np.log(cellmass(*tr, h).sum()) + np.log(AREA))
def best(f, lo, hi):
    r = minimize_scalar(lambda u: -f(np.exp(u)), bounds=(np.log(lo), np.log(hi)), method='bounded', options=dict(xatol=2e-3)); return float(np.exp(r.x)), float(-r.fun)
split = it.decimal_days(pd.Timestamp('2009-04-01')); sel = lambda m, a, b: xy(R[(R.mb >= m) & (R.t_days >= a) & (R.t_days < b)])
SIG = np.geomspace(3, 60, 16); tab = []
for name, a, b, c_ in (('paper', T0, split, T2), ('learning', T0, Y(2001), T1)):
    for m in (2.5, 3.0, 3.5, 4.0, 4.5):
        p, q = sel(m, a, b), sel(m, b, c_); s1, v1 = best(lambda s: gain(q, p, s), 2, 200); s2, v2 = best(lambda s: gain(p, q, s), 2, 200)
        tab.append(dict(split=name, m=m, n1=len(p[0]), n2=len(q[0]), sig_on1=s1, gain_on1=v1, sig_on2=s2, gain_on2=v2)); print(tab[-1], flush=True)
out['cv_table'] = tab
w1, w2 = sel(4.5, T0, split), sel(4.5, split, T2); out['wide'] = [[float(s), gain(w2, w1, s)] for s in (100, 200, 300, 400, 500, 1000, 2000)]; print('wide', out['wide'], flush=True)
p, q = sel(2.5, T0, split), sel(2.5, split, T2); on1, on2 = [gain(q, p, s) for s in SIG], [gain(p, q, s) for s in SIG]
p3, q3 = sel(3.0, T0, Y(2001)), sel(3.0, Y(2001), T1); a3 = tuple(np.r_[u, v] for u, v in zip(p3, q3))
FS = np.geomspace(.05, 60, 22)
out['curves'] = dict(sig=SIG.tolist(), on1=on1, on2=on2, fsig=FS.tolist(), resub=[gain(a3, a3, s) for s in FS], loo=[gain(a3, a3, s, True) for s in FS],
    half1=[gain(q3, p3, s) for s in FS], half2=[gain(p3, q3, s) for s in FS], n3=[len(p3[0]), len(q3[0])])
out['curves']['loo_best'] = best(lambda s: gain(a3, a3, s, True), .05, 60)
# 論文式的格點版：格內計數 → gaussian_filter → 四鄰格內插（C8 與其後的說明）；格邊長論文沒有交代，所以掃過去
def grid_cv(h):
    x0, y0 = cells.x0.min() - 100, cells.y0.min() - 100; ex, ey = np.arange(x0, cells.x1.max() + 100 + h, h), np.arange(y0, cells.y1.max() + 100 + h, h)
    u, v = np.meshgrid(np.arange(x0 + 100, cells.x1.max(), 5.), np.arange(y0 + 100, cells.y1.max(), 5.), indexing='ij'); k = it.cell_of(u.ravel(), v.ravel(), cells) >= 0; u, v = u.ravel()[k], v.ravel()[k]
    E = [sel(2.5, T0, split), sel(2.5, split, T2)]; H = [np.histogram2d(*e, bins=(ex, ey))[0] for e in E]; row = [h]; G_ = np.arange(4, 40, .5)
    for tr, te in ((1, 0), (0, 1)):
        val = []
        for dc in G_:
            z = gaussian_filter(H[tr], dc / 2 ** .5 / h, mode='constant', truncate=8); f = lambda X, Y_: map_coordinates(z, [(X - x0) / h - .5, (Y_ - y0) / h - .5], order=1)
            val.append(np.log(np.maximum(f(*E[te]), 1e-300)).mean() - np.log(f(u, v).mean()))
        row += [float(G_[int(np.argmax(val))]), float(max(val))]
    return row
out['grid_cv'] = [grid_cv(h) for h in (5., 10., 15., 20., 30.)]; print(out['grid_cv'], flush=True)

# ---- 3 自適應核：h_j = max(hmin, 第 np 近鄰距離) ----
tick('3')
def knn(tr, k): return cKDTree(np.c_[tr]).query(np.c_[tr], k=k + 1)[0][:, k]
NP = [3, 5, 10, 20, 40, 80, 160, 320, 640, 1280]; ad = dict(np=NP)
for lab, u, v in (('on1', q, p), ('on2', p, q)):
    ad[lab] = [gain(u, v, np.maximum(1.0, knn(u, k))) for k in NP]; ad[lab + '_median_h'] = [float(np.median(np.maximum(1., knn(u, k)))) for k in NP]
    ad[lab + '_range_h'] = [np.percentile(np.maximum(1., knn(u, k)), [5, 95]).tolist() for k in NP]
ad['hmin'] = [[hm, k, gain(q, p, np.maximum(hm, knn(q, k))), gain(p, q, np.maximum(hm, knn(p, k)))] for hm in (5., 10., 15.) for k in (5, 20, 80, 320)]
out['adaptive'] = ad; print(ad['on1'][-3:], ad['on2'][-3:], ad['hmin'])

# ---- 4 SVP 空間配置（只用學習期 M≥2.5；sigma = 14.5/sqrt2）與論文表 5 的核對 ----
tick('4')
lr = sel(2.5, T0, T1); sP = 14.5 / 2 ** .5; h = np.full(len(lr[0]), sP); q_svp = cellmass(*lr, h); tot = q_svp.sum(); q_svp = q_svp / tot
mk = g.mb.to_numpy(); magterm = (np.log(B) - B * (mk - 5)).sum()
sup_ln = 27 * np.log(27 / (AREA * (T1 - T0) * M)) + magterm - 27; svp_ln = sup_ln + 27 * (logdens(*xy(g), *lr, h, False) - np.log(tot) + np.log(AREA)).mean()
out['svp'] = dict(sigma=sP, q=q_svp.tolist(), n=len(lr[0]), inside=float(tot / len(lr[0])), sup_lnL=float(sup_ln), svp_lnL=float(svp_ln), cell87=float(q_svp[87]), top=int(q_svp.argmax()), top_q=float(q_svp.max()), min_q=float(q_svp.min()))
for v in (14.5,):
    hh = np.full(len(lr[0]), v); out['svp']['lnL_if_sigma'] = float(sup_ln + 27 * (logdens(*xy(g), *lr, hh, False) - np.log(cellmass(*lr, hh).sum()) + np.log(AREA)).mean())
print({k: v for k, v in out['svp'].items() if k != 'q'})

# ---- 5 PPE 概似 ----
tick('5')
s = cat[(cat.mb >= 5) & (cat.t_days < T1)]; ti, mi, xi, yi = s[['t_days', 'mb', 'x_km', 'y_km']].to_numpy(float).T
tk, mk, xk, yk = g[['t_days', 'mb', 'x_km', 'y_km']].to_numpy(float).T; r2 = (xk[:, None] - xi) ** 2 + (yk[:, None] - yi) ** 2
out['ppe_input'] = dict(source=s[['t_days', 'mb', 'x_km', 'y_km']].to_numpy(float).round(5).tolist(), target=g[['t_days', 'mb', 'x_km', 'y_km']].to_numpy(float).round(5).tolist(), cells=cells[['x0', 'x1', 'y0', 'y1']].to_numpy(float).round(5).tolist())
const = (np.log(B / tk) - B * (mk - 5)).sum(); SB = AREA * np.log(T1 / T0) * M
def fine_space(d, n=48):
    X, Yy, dA = im._cell_sample_points(cells, n); return np.array([(1 / (np.pi * (d * d + (X - a) ** 2 + (Yy - b) ** 2))).sum(1) * dA for a, b in zip(xi, yi)])
def pieces(d, delay=50.):
    use = ti < tk[:, None] - delay; L = np.log(T1 / np.clip(ti + delay, T0, T1))
    return ((mi - 5) / (np.pi * (d * d + r2)) * use).sum(1), float(((mi - 5) * (fine_space if delay < 5 else lambda q_: im.ppe_space_matrix(s, cells, q_))(d).sum(1) * L).sum() * M)
def prof(d, delay=50.):
    S, I = pieces(d, delay); a = 27 / I
    return const + 27 * np.log(a) + np.log(S).sum() - 27, a
DG = np.geomspace(5, 120, 60); PR = np.array([prof(d) for d in DG]); r = minimize_scalar(lambda d: -prof(d)[0], bounds=(5, 100), method='bounded', options=dict(xatol=1e-4)); d0 = float(r.x); l0, a0 = prof(d0)
AG = np.linspace(.2, 1.4, 41); surf = [[float(const + 27 * np.log(a) + np.log(S).sum() - a * I) for a in AG] for S, I in map(pieces, DG[::2])]
fine = np.linspace(8, 110, 1021); pf = np.array([prof(d)[0] for d in fine[::5]]); ff = fine[::5]; ci = lambda c: [float(ff[pf > l0 - c].min()), float(ff[pf > l0 - c].max())]
S30, I30 = pieces(30.); S0, _ = pieces(d0); sg = np.r_[0, np.geomspace(1e-8, 1.5e-4, 25)]
def at_s(v):
    def f(d):
        S, I = pieces(d); q_ = minimize_scalar(lambda a: -(np.log(a * S + v).sum() - a * I - v * SB), bounds=(1e-6, 2), method='bounded', options=dict(xatol=1e-6)); return -q_.fun
    q_ = minimize_scalar(lambda d: -f(d), bounds=(1, 80), method='bounded', options=dict(xatol=1e-2)); return float(const - q_.fun)
out['ppe'] = dict(d=DG.tolist(), lnL=PR[:, 0].tolist(), a=PR[:, 1].tolist(), a_grid=AG.tolist(), d_grid=DG[::2].tolist(), surf=surf, best=dict(a=float(a0), d=d0, lnL=float(l0)),
    table3=dict(lnL=float(const + np.log(.62 * S30).sum() - .62 * I30), N=.62 * I30), I30=I30, ci95=ci(1.92), ci68=ci(.5), SB=float(SB), h_uniform=27 / SB,
    inv_h=np.sort(1 / (a0 * S0)).tolist(), score_s=float((1 / (a0 * S0)).sum() - SB), s_grid=sg.tolist(), s_prof=[at_s(v) - float(l0) for v in sg],
    n_src=len(s), n_src_warm=int((ti < T0).sum()), n_zero=int((mi == 5).sum()), mean_w=float((mi - 5).mean()), mass30=float(im.ppe_space_matrix(s, cells, 30.).sum(1).mean()),
    mass_by=[[float(d), float(prof(d)[1]), float(prof(d)[0])] for d in (10, 20, 30, 40, 60)])
out['ppe']['delay'] = []
for dl in (0., 1., 7., 30., 50., 180., 365.):
    q_ = minimize_scalar(lambda d: -prof(d, dl)[0], bounds=(.5, 100), method='bounded'); out['ppe']['delay'].append([dl, float(q_.x), float(prof(q_.x, dl)[1]), float(-q_.fun)])
print({k: v for k, v in out['ppe'].items() if k in ('best', 'table3', 'ci95', 'ci68', 'score_s', 'delay', 'mass30', 'h_uniform', 'mean_w', 'n_src', 'n_src_warm', 'n_zero')})
print(np.c_[sg, out['ppe']['s_prof']][::4])

# ---- 5b 參數化 bootstrap：固定來源歷史，由擬合的 PPE 抽 27 顆目標，重估 d、a ----
tick('5b')
rng = np.random.default_rng(20261224); X, Yy, dA = im._cell_sample_points(cells); gx, gy = X.ravel(), Yy.ravel(); L = np.log(T1 / np.clip(ti + 50, T0, T1)); lo = np.clip(ti + 50, T0, T1)
W = (mi - 5) * im.ppe_space_matrix(s, cells, d0).sum(1) * L; W /= W.sum(); dd = np.geomspace(3, 150, 70); II = np.array([pieces(d)[1] for d in dd])
P = [1 / (d0 ** 2 + (gx - a) ** 2 + (gy - b) ** 2) for a, b in zip(xi, yi)]; P = [np.cumsum(v / v.sum()) for v in P]; bd, ba = [], []
for _ in range(300):
    k = rng.choice(len(ti), 27, p=W); t = lo[k] * (T1 / lo[k]) ** rng.random(27); j = np.array([np.searchsorted(P[i], u) for i, u in zip(k, rng.random(27))]); half = (cells.x1 - cells.x0)[0] / 24
    xb, yb = gx[j] + rng.uniform(-half, half, 27), gy[j] + rng.uniform(-half, half, 27)
    rr = (xb[:, None] - xi) ** 2 + (yb[:, None] - yi) ** 2; use = ti < t[:, None] - 50
    v = np.array([-27 * np.log(I) + np.log(((mi - 5) / (d * d + rr) * use).sum(1)).sum() for d, I in zip(dd, II)]); i = v.argmax(); bd.append(dd[i]); ba.append(27 / II[i])
out['ppe']['boot'] = dict(n=300, truth=d0, d=np.percentile(bd, [2.5, 16, 50, 84, 97.5]).tolist(), a=np.percentile(ba, [2.5, 16, 50, 84, 97.5]).tolist(), hist=np.histogram(np.log10(bd), bins=np.linspace(np.log10(3), np.log10(150), 18))[0].tolist(), corr=float(np.corrcoef(np.log(bd), np.log(ba))[0, 1]), at_edge=float(np.mean((np.array(bd) <= dd[0]) | (np.array(bd) >= dd[-1]))))
print(out['ppe']['boot'])

# 第二組：總數也隨 Poisson(27) 變動；並記錄真值處的概似比，直接檢查 1.92 門檻
rng = np.random.default_rng(20261225); bd, ba, lr2, up = [], [], [], []; d3 = np.r_[dd, d0]; I3 = np.r_[II, pieces(d0)[1]]
for _ in range(1000):
    n = max(1, rng.poisson(27)); k = rng.choice(len(ti), n, p=W); t = lo[k] * (T1 / lo[k]) ** rng.random(n); j = np.array([np.searchsorted(P[i], u) for i, u in zip(k, rng.random(n))])
    xb, yb = gx[j] + rng.uniform(-half, half, n), gy[j] + rng.uniform(-half, half, n); rr = (xb[:, None] - xi) ** 2 + (yb[:, None] - yi) ** 2; use = ti < t[:, None] - 50
    v = np.array([-n * np.log(I) + np.log(((mi - 5) / (d * d + rr) * use).sum(1)).sum() for d, I in zip(d3, I3)]); i = v.argmax(); bd.append(d3[i]); ba.append(n / I3[i]); lr2.append(2 * (v[i] - v[-1]))
e = .5; f_ = lambda d: prof(d)[0]; Vd = -e * e / (f_(d0 + e) - 2 * f_(d0) + f_(d0 - e)); da = (prof(d0 + e)[1] - prof(d0 - e)[1]) / (2 * e); Va = a0 ** 2 / 27 + da ** 2 * Vd; sw = im.ppe_space_matrix(s, cells, 30.).sum(1)
out['ppe']['boot2'] = dict(n=1000, d=np.percentile(bd, [2.5, 50, 97.5]).tolist(), corr=float(np.corrcoef(np.log(bd), np.log(ba))[0, 1]), cover=float(np.mean(np.array(lr2) <= 3.84)), q95=float(np.percentile(lr2, 95)))
out['ppe']['hess'] = dict(se_d=float(Vd ** .5), se_a=float(Va ** .5), corr=float(da * Vd / (Vd * Va) ** .5)); out['ppe']['contrib'] = float(.62 * ((mi - 5) * sw).mean()); print(out['ppe']['boot2'], out['ppe']['hess'], out['ppe']['contrib'])

# ---- 6 cell 87 手算 ----
tick('6')
src = cat[cat.mb >= 5].reset_index(drop=True); sp = im.ppe_space_matrix(src, cells, 30.); w = .62 * (src.mb - 5).to_numpy(); t1, t2 = win.t1[19], win.t2[19]; C = cells.iloc[87]
con = w * sp[:, 87] * np.log(t2 / t1) * M; use = (src.t_days < t1 - 50).to_numpy(); rc = np.hypot(src.x_km - C.xc, src.y_km - C.yc)
order = np.argsort(-con * (src.t_days < t1)); ppe = im.get_forecast('PPE')
out['targets_learning'] = [[str(a)[:10], float(b), int(c_)] for a, b, c_ in g[['time', 'mb', 'cell']].to_numpy()]
out['hand'] = dict(eepas=float(im.get_forecast('EEPAS')[19, 87].sum()), t1=t1, t2=t2, log=float(np.log(t2 / t1)), n=int(use.sum()), total=float(con[use].sum()), cached=float(ppe[19, 87].sum()), nodelay=float(con[src.t_days < t1].sum()), xc=C.xc, yc=C.yc,
    rows=[dict(time=str(src.time[i])[:16], m=float(src.mb[i]), x=float(src.x_km[i]), y=float(src.y_km[i]), r=float(rc[i]), K=float(sp[i, 87]), con=float(con[i]), used=bool(use[i])) for i in order[:12]],
    series=ppe[:, 87].sum(1).tolist(), sup=float(im.get_forecast('SUP')[19, 87].sum()))
def cellint(d, n, x, y):
    u = (np.arange(n) + .5) / n; a, b = np.meshgrid(C.x0 + (C.x1 - C.x0) * u, C.y0 + (C.y1 - C.y0) * u); return float((1 / (np.pi * (d * d + (a - x) ** 2 + (b - y) ** 2))).mean() * C.area_km2)
i0 = [i for i in order if use[i]][0]; near = int(np.where((src.time.dt.year == 1972) & (src.mb == 5.2) & (rc < 12))[0][0])
out['hand']['quad'] = [[d, [cellint(d, n, src.x_km[near], src.y_km[near]) for n in (1, 3, 12, 200)]] for d in (30., 10., 3.)]; out['hand']['first'] = out['hand']['rows'][[r_['used'] for r_ in out['hand']['rows']].index(True)]
print(out['hand']['quad'], out['curves']['loo_best'], np.round(out['curves']['loo'], 2), np.round(out['curves']['half1'], 2))

# ---- 7 時間行為 ----
tick('7')
total = ppe.sum((1, 2)); Hj = lambda t: float((w * sp.sum(1) * (src.t_days < t - 50)).sum() * M); hz = []
for lab, n in (('3 個月', 40), ('6 個月', 20), ('1 年', 10), ('5 年', 2), ('10 年', 1)):
    e = np.linspace(T1, T2, n + 1); hz.append([lab, float(sum(Hj(a) * np.log(b / a) for a, b in zip(e[:-1], e[1:])))])
tt = np.arange(365., T2, 91.31); big = R[R.mb >= 5].t_days.to_numpy()
ok_ = tt > 3652; ra = np.array([Hj(t) / t for t in tt]); mea = np.array([(big < t).sum() / t for t in tt]); out['rate_corr'] = float(np.corrcoef(ra[ok_], mea[ok_])[0, 1])
out['time'] = dict(total=total.tolist(), sum=float(total.sum()), horizon=hz, t=(1960 + tt / 365.2425).round(3).tolist(), rate=[Hj(t) / t * 365.2425 for t in tt], mean=[float((big < t).sum() / t * 365.2425) for t in tt]); print(hz)

# ---- 8 空間集中程度 ----
tick('8')
def gini(v): v = np.sort(v / v.sum())[::-1]; c = np.r_[0, np.cumsum(v)]; return float(2 * ((c[1:] + c[:-1]) / 2).mean() - 1)
maps = {n: im.get_forecast(n).sum((0, 2)) for n in ('SUP', 'PPE', 'EEPAS', 'ETAS')}; maps['SVP'] = q_svp
out['gini'] = {k: gini(v) for k, v in maps.items()}; out['top10'] = {k: float(np.sort(v)[::-1][:18].sum() / v.sum()) for k, v in maps.items()}
out['corr_ppe_eepas'] = float(np.corrcoef(np.log(maps['PPE']), np.log(maps['EEPAS']))[0, 1]); out['maxmin'] = {k: float(v.max() / v.min()) for k, v in maps.items()}; print(out['gini'], out['top10'], out['maxmin'], out['corr_ppe_eepas'])

# ---- 9 合成震央：已知帶寬找不找得回來（方形區域 400 km，不裁邊，密度在全平面正規化） ----
tick('9')
def cv(tr, te, grid):
    v = [logdens(*te, *tr, np.full(len(tr[0]), z), False).mean() for z in grid]; return grid[int(np.argmax(v))]
rng = np.random.default_rng(1); G = np.geomspace(1, 60, 61); sim = {'grid': G.tolist()}; TRUE = 10.
def known(n):   # 訓練目錄 400 顆固定，驗證目錄由它的核密度（帶寬 10 km）抽出
    tr = tuple(rng.uniform(0, 400, (2, 400))); k = rng.integers(0, 400, n); return cv(tr, tuple(c_[k] + rng.normal(0, TRUE, n) for c_ in tr), G)
A1 = [known(n) for n in (50, 400) for _ in range(100)]
sim['known'] = [dict(n=n, q=np.percentile(A1[i*100:(i+1)*100], [2.5, 50, 97.5]).tolist(), hist=np.histogram(A1[i*100:(i+1)*100], bins=np.arange(4, 20.1, 1))[0].tolist()) for i, n in enumerate((50, 400))]
def smooth(n):   # 固定的 12 個震源帶，標準差 10 km
    k = rng.integers(0, 12, n); return tuple(cc[k] + rng.normal(0, TRUE, n) for cc in CEN)
def clustered(n):  # 同樣的震源帶，但 80% 事件是叢集成員，離主震 2 km；兩半的叢集互相獨立
    nm = max(1, n // 5); mx = smooth(nm); k = np.r_[np.arange(nm), rng.integers(0, max(1, nm // 10), n - nm)]; j = np.r_[np.zeros(nm), np.full(n - nm, 2.)]; return tuple(c_[k] + j * rng.normal(0, 1, n) for c_ in mx)
def loo(a): return G[int(np.argmax([logdens(*a, *a, np.full(len(a[0]), z), True).mean() for z in G]))]
rng = np.random.default_rng(2); CEN = rng.uniform(50, 350, (2, 12)); sim['mix'] = []
for n in (50, 200, 800, 3200):
    z = [cv(smooth(n), smooth(n), G) for _ in range(40)]; sim['mix'].append([n, float(np.median(z)), *np.percentile(z, [10, 90]).tolist()])
rng = np.random.default_rng(3); sim['cluster'] = {}
for lab, f in (('smooth', smooth), ('clustered', clustered)):
    a = [(cv(x_ := f(400), f(400), G), loo(x_)) for _ in range(60)]; sim['cluster'][lab] = dict(half=float(np.median([z[0] for z in a])), loo=float(np.median([z[1] for z in a])))
out['sim'] = sim; print({k: v for k, v in sim.items() if k != 'grid'})
# PyEEPAS（3bc8b258，自己擬合的 a、d）的 PPE 預報，第 0 欄是規模箱編號
import scipy.io
q_ = scipy.io.loadmat(ROOT/'data/cache/experiments/pyeepas_italy_3bc8b258/results_italy_reproduce/PREVISIONI_3m_PPE_2012_2022.mat')['PREVISIONI_3m'][:, 1:].sum(0); p_ = im.get_forecast('PPE').sum((0, 2))
out['pyeepas_ppe'] = dict(total=float(q_.sum()), maxrel=float(np.abs(q_ / p_ - 1).max()))
near = lambda x, y, r: np.hypot(cat.x_km - x, cat.y_km - y) < r
out['check'] = dict(laquila_after=int((near(7113.55, 4683.51, 40) & (cat.mb >= 2.5) & (cat.time > '2009-04-06 01:32:41') & (cat.year < 2012)).sum()), norcia_m5=int((near(C.xc, C.yc, 60) & (cat.mb >= 5) & (cat.year >= 2016)).sum()))
(ROOT/'book/_data/p04.json').write_text(json.dumps(out, ensure_ascii=False, separators=(',', ':'), default=float) + '\n')
tick('done')
