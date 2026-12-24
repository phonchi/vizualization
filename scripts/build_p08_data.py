"""第 8 頁（Ψ 與 EEPAS）用到的數字與圖資料 → book/_data/p08.json。

以 data/cache/research_env/venv/bin/python 執行，約 1 分鐘。參數取自 Biondini et al. (2023) Table 3。
"""
from pathlib import Path
import json, sys
import numpy as np
from numba import njit
from scipy.optimize import minimize_scalar
from scipy.stats import norm
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from gdms_toolkit import italy as it, italy_models as im
P, Q, B, L10 = im.PARAMS['EEPAS'], im.PARAMS['PPE'], it.BETA, np.log(10)
cat = it.experiment_catalog(); cells = it.testing_cells(); win = it.forecast_windows()
src = cat[cat.mb >= 2.5].reset_index(drop=True)
t, m, x, y = (src[c].to_numpy(float) for c in ('t_days', 'mb', 'x_km', 'y_km'))
out = {'n_sources': len(src), 'beta': B}

# ---- 1 單顆事件 × 單窗 × 單格的手算 ----
eta, mag, sp = im.eepas_pieces(src, cells)
w, c = 19, 87
t1, t2 = win.t1[w], win.t2[w]
tm = im.eepas_time_mass(t, m, t1, t2) * (t <= t1 - 50)
con = eta * tm * sp[:, c] * mag.sum(1); k = int(np.argmax(con)); s = P['sA'] * 10 ** (P['bA'] * m[k] / 2)
mu_t = P['aT'] + P['bT'] * m[k]
C = cells.iloc[c]
zt = [(np.log10(a - t[k]) - mu_t) / P['sT'] for a in (t1, t2)]
zx = [(C[a] - x[k]) / s for a in ('x0', 'x1')]; zy = [(C[a] - y[k]) / s for a in ('y0', 'y1')]
out['hand'] = dict(date=str(src.time[k]), m=m[k], x=x[k], y=y[k], t1=t1, t2=t2, start=str(win.start[w]), end=str(win.end[w]),
    lag1=t1 - t[k], lag2=t2 - t[k], mu_t=mu_t, median_days=10 ** mu_t, s_km=s, cell=[C.x0, C.x1, C.y0, C.y1], zt=zt, zx=zx, zy=zy,
    eta=eta[k], time=tm[k], space=sp[k, c], mag=mag[k].sum(), mag_closed=float(1 - norm.cdf((5 - P['aM'] - m[k]) / P['sM'])),
    contribution=con[k], cell_source_sum=con.sum(), n_used=int((t <= t1 - 50).sum()),
    ppe=im.get_forecast('PPE')[w, c].sum(), eepas=im.get_forecast('EEPAS')[w, c].sum(), sup=im.get_forecast('SUP')[w, c].sum())
tg = it.target_events(cat); out['hand']['targets_in_cell_window'] = [[str(a)[:16], b] for a, b in tg.loc[(tg.cell == c) & (tg.t_days >= t1) & (tg.t_days < t2), ['time', 'mb']].to_numpy()]

# ---- 2 測試期前兆項由哪些規模的來源提供 ----
tot = sum(eta * im.eepas_time_mass(t, m, a, b) * (t <= a - 50) for a, b in zip(win.t1, win.t2)) * sp.sum(1) * mag.sum(1)
edges = np.array([2.45, 2.95, 3.45, 3.95, 4.45, 4.95, 5.45, 8]); idx = np.digitize(m, edges) - 1
out['by_mag'] = dict(labels=['2.5–2.9', '3.0–3.4', '3.5–3.9', '4.0–4.4', '4.5–4.9', '5.0–5.4', '≥5.5'],
    n=[int((idx == i).sum()) for i in range(7)], contribution=[float(tot[idx == i].sum()) for i in range(7)], total=tot.sum())

# ---- 3 學習期概似：μ_E 逐點最佳化後的 (a_T, σ_A) 曲面 ----
T0, T1 = it.year_start_days(1990), it.year_start_days(2012)
g = it.target_events(cat, 'learning'); tt, mt, xt, yt = (g[c].to_numpy(float) for c in ('t_days', 'mb', 'x_km', 'y_km'))
big = m >= 5.0
wb = Q['a'] * (m[big] - 5.0)
lam0 = np.array([(np.where(t[big] < a - 50, wb / (np.pi * (Q['d'] ** 2 + (x[big] - b) ** 2 + (y[big] - c_) ** 2)), 0).sum() + Q['s'])
                 / a * B * np.exp(-B * (q - 5)) for a, q, b, c_ in zip(tt, mt, xt, yt)])
sb = im.ppe_space_matrix(src[big], cells, Q['d']).sum(1)
I0 = (wb * sb * np.log(T1 / np.clip(t[big] + 50, T0, T1))).sum() + Q['s'] * cells.area_km2.sum() * np.log(T1 / T0)
eta0 = np.exp(-B * (P['aM'] + B * P['sM'] ** 2 / 2)); gm = norm.pdf((mt[:, None] - P['aM'] - m) / P['sM']) / P['sM']
mass5 = norm.sf((5 - P['aM'] - m) / P['sM'])
def space(sA):
    p = dict(P, sA=sA); ss = sA * 10 ** (P['bA'] * m / 2)
    r2 = (xt[:, None] - x) ** 2 + (yt[:, None] - y) ** 2
    return np.exp(-r2 / (2 * ss ** 2)) / (2 * np.pi * ss ** 2), im.eepas_pieces(src, cells, params=p)[2].sum(1)
lag = tt[:, None] - t; ok = lag > 50; lg = np.log10(np.where(ok, lag, 1)); lo = np.maximum(T0 - t, 50); hi = T1 - t
def tim(aT):
    mu = aT + P['bT'] * m
    f = np.where(ok, norm.pdf((lg - mu) / P['sT']) / (P['sT'] * L10 * np.where(ok, lag, 1)), 0)
    F = np.where(hi > lo, norm.cdf((np.log10(np.maximum(hi, 1)) - mu) / P['sT']) - norm.cdf((np.log10(lo) - mu) / P['sT']), 0)
    return f, F
def lnL(mu, S, I): return np.log(mu * lam0 + (1 - mu) * S).sum() - mu * I0 - (1 - mu) * I
ppe_lnL = np.log(lam0).sum() - I0
AT = np.linspace(1.8, 3.2, 29); SA = np.geomspace(0.35, 3.0, 27)
sps = [space(v) for v in SA]; tms = [tim(v) for v in AT]
Z = np.zeros((len(SA), len(AT))); MU = Z.copy(); NN = Z.copy()
for i, (h, Hs) in enumerate(sps):
    for j, (f, F) in enumerate(tms):
        S = eta0 * (f * gm * h).sum(1); I = eta0 * (F * mass5 * Hs).sum()
        r = minimize_scalar(lambda u: -lnL(u, S, I), bounds=(1e-4, .9999), method='bounded'); Z[i, j] = -r.fun; MU[i, j] = r.x; NN[i, j] = r.x * I0 + (1 - r.x) * I
h, Hs = space(P['sA']); f, F = tim(P['aT']); S = eta0 * (f * gm * h).sum(1); I = eta0 * (F * mass5 * Hs).sum()
bi = np.unravel_index(Z.argmax(), Z.shape); ridge = Z.argmax(0)
out['surface'] = dict(aT=AT.tolist(), sA=SA.tolist(), lnL=np.round(Z, 3).tolist(), mu=np.round(MU, 3).tolist(), ppe_lnL=ppe_lnL, ppe_N=I0,
    table3_lnL=lnL(P['mu'], S, I), table3_N=P['mu'] * I0 + (1 - P['mu']) * I, best=dict(aT=AT[bi[1]], sA=SA[bi[0]], lnL=Z.max(), mu=MU[bi], N=NN[bi]),
    ridge_sA=SA[ridge].tolist(), ridge_lnL=Z.max(0).tolist(), product=np.round(np.log10(SA[ridge] ** 2) + AT, 3).tolist())

# ---- 3b σ_T 剖面：每個 σ_T 重新最佳化 a_T、μ_E（σ_A 等固定於 Table 3）----
prof = []
keep = P['sT']
for v in (.08, .10, .12, .15, .18, .22, .27, .33, .40):
    P['sT'] = v; best = (-1e9,)
    for aT in np.linspace(2.0, 2.9, 19):
        f, F = tim(aT); S = eta0 * (f * gm * h).sum(1); I = eta0 * (F * mass5 * Hs).sum()
        r = minimize_scalar(lambda u: -lnL(u, S, I), bounds=(1e-4, .9999), method='bounded')
        if -r.fun > best[0]: best = (-r.fun, aT, r.x)
    prof.append(dict(sT=v, lnL=best[0], aT=best[1], mu=best[2]))
P['sT'] = keep; out['sigmaT_profile'] = prof
# ---- 4 時間完整度 p(L, m) ----
z = np.linspace(2.45, 8, 1200); Ls = np.geomspace(1, 1000, 80)
comp = {}
for M in (5., 6., 7.):
    W = norm.pdf((M - P['aM'] - z) / P['sM']) * np.exp(-B * z)
    comp[str(M)] = [float((W * norm.cdf((np.log10(v * 365.25) - P['aT'] - P['bT'] * z) / P['sT'])).sum() / W.sum()) for v in Ls]
out['completeness'] = dict(years=Ls.tolist(), p=comp, at={M: {str(v): float(np.interp(np.log(v), np.log(Ls), comp[M])) for v in (20, 30, 52, 62, 100)} for M in comp})

# ---- 5 餘震降權（Biondini 式 A16–A20 的已發表參數）----
@njit
def weights(t, m, x, y, bigt, bigm, bigx, bigy, a, d, s, B, nu, k, c, p, delta, su, tmin):
    w = np.ones(len(t))
    for i in range(len(t)):
        h = s
        for j in range(len(bigt)):
            if bigt[j] < t[i] - 50: h += a * (bigm[j] - 5) / (np.pi * (d * d + (bigx[j] - x[i]) ** 2 + (bigy[j] - y[i]) ** 2))
        base = nu * h / t[i] * B * np.exp(-B * (m[i] - 5)); trig = 0.
        for j in range(i):
            if t[j] < t[i] and round(10 * (m[j] - m[i])) > round(10 * delta):   # 式 A18 的 H(0)=0：嚴格不等式，用十分位整數比較
                v = su * su * 10 ** m[j]
                trig += (p - 1) / (t[i] - t[j] + c) ** p * B * np.exp(-B * (m[i] - m[j])) * np.exp(-((x[i] - x[j]) ** 2 + (y[i] - y[j]) ** 2) / (2 * v)) / (2 * np.pi * v)
        w[i] = base / (base + k * trig)
    return w
W = weights(t, m, x, y, t[big], m[big], x[big], y[big], Q['a'], Q['d'], Q['s'], B, .61, .13, .03, 1.2, .7, .006, 0.)
out['weights'] = dict(mean=W[t > 365].mean(), below_0_1=float((W[t > 365] < .1).mean()), above_0_9=float((W[t > 365] > .9).mean()),
    hist=np.histogram(W[t > 365], np.linspace(0, 1, 21))[0].tolist(), hand_event=W[k], mean_by_mag=[float(W[(idx == i) & (t > 365)].mean()) for i in range(7)])

# ---- 6 時間核一覽 ----
out['time_table'] = [dict(m=q, target=P['aM'] + q, median_yr=10 ** (P['aT'] + P['bT'] * q) / 365.25, lo5=10 ** (P['aT'] + P['bT'] * q - 1.645 * P['sT']) / 365.25,
    hi95=10 ** (P['aT'] + P['bT'] * q + 1.645 * P['sT']) / 365.25, s_km=P['sA'] * 10 ** (P['bA'] * q / 2)) for q in (2.5, 3., 3.5, 4., 4.5, 5., 6.)]
out['eta'] = eta[0]; out['delta'] = {str(q): float(norm.cdf((q - P['aM'] - 2.45 - P['sM'] ** 2 * B) / P['sM'])) for q in (3.5, 4., 4.5, 5.)}
# ---- 7 矩形演算法的多重辨識（book/_code/p08_rectangle.py）----
sys.path.insert(0, str(ROOT / 'book/_code'))
import p08_rectangle as rect
out['detections'] = {}
for day in ('2009-04-06', '2012-05-20', '2016-08-24'):
    e = cat[cat.time.dt.strftime('%Y-%m-%d') == day].sort_values('mw').iloc[-1]; d = rect.detect(e)
    out['detections'][day] = dict(m=float(e.mb), TP=d[:, 0].tolist(), AP=d[:, 1].tolist(), MP=d[:, 2].tolist(), r=[float(min(v, 999)) for v in d[:, 3]])
class E(json.JSONEncoder):
    def default(self, o): return o.item() if hasattr(o, 'item') else str(o)
(ROOT / 'book/_data/p08.json').write_text(json.dumps(out, ensure_ascii=False, cls=E))
show = {k: v for k, v in out.items() if k not in ('surface', 'completeness', 'by_mag', 'time_table', 'hand', 'detections', 'weights')}
show['surface'] = {k: v for k, v in out['surface'].items() if k not in ('lnL', 'mu', 'aT', 'sA')}; show['comp'] = out['completeness']['at']
print(json.dumps(show, ensure_ascii=False, indent=1, cls=E))
