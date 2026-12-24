"""第 9 頁：同一顆地震、同一段歷史，四種反應 → book/_data/p09.json。經 scripts/heavy.sh 以研究環境執行。"""
import json, sys, time
from pathlib import Path
import numpy as np, pandas as pd
from scipy.special import ndtr
ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT), str(ROOT/'scripts')]
import build_p07_data as h7
from gdms_toolkit import italy, italy_models as im
P, B, SP = im.PARAMS, italy.BETA, italy.SPEC; C = italy.testing_cells(); CAT = italy.experiment_catalog(); WIN = italy.forecast_windows(); EDGE = italy.magnitude_edges(SP); L = lambda a, n=6: np.round(np.asarray(a, float), n).tolist()
gr5, gr = im._gr_bin_mass(EDGE, 5.).sum(), im._gr_bin_mass(EDGE, 2.5).sum(); E, H, A = P['ETAS'], P['EEPAS'], P['PPE']; out = dict(gr5=gr5, gr=gr, params={k: {a: b for a, b in v.items() if a != 'source'} for k, v in P.items()}, beta=B)

# ---- 1 單顆來源：Amatrice 位置，改變規模 ----
am = CAT[(CAT.time.dt.strftime('%Y-%m-%d') == '2016-08-24') & (CAT.mb >= 6)].iloc[0]; MS = [3., 4., 5., 6.]; src = pd.DataFrame(dict(mb=MS, x_km=am.x_km, y_km=am.y_km, t_days=am.t_days)); t0 = float(am.t_days)
Sp = im.ppe_space_matrix(src, C, A['d']).sum(1); Se = im.etas_space_matrix(src, C, E, n_samples=20000).sum(1); eta, mag, sh = im.eepas_pieces(src, C); out['space_in_R'] = dict(PPE=L(Sp), ETAS=L(Se), EEPAS=L(sh.sum(1))); g = np.r_[0, np.geomspace(1e-3, 36525, 400)]
th = dict(KB=E['K'], c=E['c'], alpha=E['alpha'], p=E['p'], beta=B, m0=2.5); R = h7.resolvent(th, g, 1200); out['n10'] = float(E['K']*h7.mean_mult(B, E['alpha'], 5.)*h7.H(E['c'], 3652.5+E['c'], E['p'])); out['resp'] = dict(tau=L(np.sqrt(g[1:-1]*g[2:])), grid=L(g), m=MS)
cum = {k: [] for k in ('PPE', 'ETAS1', 'ETAS', 'EEPAS')}
for i, m in enumerate(MS):
    f = E['K']*np.exp(E['alpha']*(m-2.5))*h7.H(E['c'], g+E['c'], E['p']); cum['PPE'].append(A['a']*max(m-5, 0)*Sp[i]*gr5*np.log(np.maximum(t0+g, t0+50)/(t0+50))); cum['ETAS1'].append(f*Se[i]*gr); cum['ETAS'].append((R@f)*Se[i]*gr); lt = np.log10(np.maximum(g, 1e-9)); u = ndtr((lt-H['aT']-H['bT']*m)/H['sT'])-ndtr((np.log10(50)-H['aT']-H['bT']*m)/H['sT']); cum['EEPAS'].append(eta[i]*mag[i].sum()*sh[i].sum()*np.maximum(u, 0))
out['resp']['cum'] = {k: L(v, 9) for k, v in cum.items()}; out['resp']['rate'] = {k: [L((np.diff(c)/np.diff(g))[1:], 14) for c in v] for k, v in cum.items()}; out['eta'] = L(eta); out['magmass'] = L(mag.sum(1))
HZ = [1, 7, 30, 91.3125, 365.25, 1826.25, 3652.5, 18262.5]; out['horizon'] = dict(days=HZ, **{k: [L([np.interp(h, g, c) for h in HZ], 9) for c in v] for k, v in cum.items()}); r = {k: np.array(out['resp']['rate'][k][3]) for k in ('ETAS', 'EEPAS')}; tau = np.array(out['resp']['tau']); j = np.flatnonzero(r['EEPAS'] > r['ETAS']); out['cross'] = [float(tau[j[0]]), float(tau[j[-1]])] if len(j) else None

# ---- 2 距離：半徑 r 內的核質量 ----
rr = np.geomspace(.1, 300, 120); out['radius'] = dict(r=L(rr), ETAS={}, EEPAS={}, PPE=L(np.log1p((rr/A['d'])**2)/np.log1p((300/A['d'])**2)))
for m in (4., 6.): s2 = E['D']**2*np.exp(E['gamma']*(m-2.5)); s = H['sA']*10**(H['bA']*m/2); out['radius']['ETAS'][str(m)] = L(1-(1+rr**2/s2)**(1-E['q'])); out['radius']['EEPAS'][str(m)] = L(1-np.exp(-rr**2/2/s**2))
out['half'] = {str(m): [float(E['D']*np.exp(E['gamma']*(m-2.5)/2)*(.5**(1/(1-E['q']))-1)**.5), float(H['sA']*10**(H['bA']*m/2)*(2*np.log(2))**.5)] for m in (4., 5., 6.)}

# ---- 3 同一段歷史：逐窗誰供應期望數（來源規模、來源年齡），以及 Amatrice 前後兩窗的地圖 ----
F = {m: im.get_forecast(m) for m in im.MODELS}; out['window'] = dict(start=[str(x)[:10] for x in WIN.start] if 'start' in WIN else L(WIN.t1), total={m: L(F[m].sum((1, 2))) for m in F}); out['totals'] = {m: float(F[m].sum()) for m in F}
k = int(np.searchsorted(WIN.t1.to_numpy(), t0)); out['map'] = dict(k=[k-1, k], t1=[float(WIN.t1.iloc[i]) for i in (k-1, k)], x=L(C[['x0', 'x1']].mean(axis=1), 1), y=L(C[['y0', 'y1']].mean(axis=1), 1), src=[float(am.x_km), float(am.y_km)], **{m: [L(F[m][i].sum(1)) for i in (k-1, k)] for m in F}); cell = int(italy.cell_of(np.array([am.x_km]), np.array([am.y_km]), C)[0]); out['map']['cell'] = cell; out['map']['at'] = {m: [float(F[m][i, cell].sum()) for i in (k-1, k)] for m in F}
s = CAT[CAT.mb >= 2.5].reset_index(drop=True); t, m = s.t_days.to_numpy(), s.mb.to_numpy(); t1, t2 = WIN.t1.iloc[k], WIN.t2.iloc[k]; e_, mg, sh_ = im.eepas_pieces(s, C); w = {}; u = t <= t1-50; w['EEPAS'] = np.where(u, e_*mg.sum(1)*sh_.sum(1)*im.eepas_time_mass(t, m, t1, t2), 0); u = t < t1
w['ETAS'] = np.where(u, E['K']*np.exp(E['alpha']*(m-2.5))*im.etas_space_matrix(s, C, E).sum(1)*gr*h7.H(np.maximum(t1-t, 0)+E['c'], np.maximum(t2-t, 1e-9)+E['c'], E['p']), 0); b5 = m >= 5; w['PPE'] = np.zeros(len(s)); q = b5 & (t < t1-50); w['PPE'][q] = A['a']*(m[q]-5)*im.ppe_space_matrix(s[q], C, A['d']).sum(1)*np.log(t2/t1)*gr5
mb, ab = [2.45, 2.95, 3.45, 3.95, 4.45, 4.95, 5.45, 9], np.r_[-1, 7, 30, 365.25, 3652.5, 7305, 14610, 1e9]; out['share'] = dict(mag=['2.5–2.9', '3.0–3.4', '3.5–3.9', '4.0–4.4', '4.5–4.9', '5.0–5.4', '≥5.5'], age=['≤7 天', '7–30 天', '30 天–1 年', '1–10 年', '10–20 年', '20–40 年', '>40 年'], total={a: float(v.sum()) for a, v in w.items()}, bymag={a: L(np.histogram(m, mb, weights=v)[0]/v.sum()) for a, v in w.items()}, byage={a: L(np.histogram(t1-t, ab, weights=v)[0]/v.sum()) for a, v in w.items()})
out['share']['half_n'] = {a: int(np.searchsorted(np.cumsum(np.sort(v)[::-1]), v.sum()/2)+1) for a, v in w.items()}; out['share']['n_src'] = {a: int((v > 0).sum()) for a, v in w.items()}

# ---- 4 相似程度與計算時間 ----
M = im.MODELS; v = {a: np.log(F[a].sum((0, 2))) for a in M}; out['rank'] = {a: {b: float(pd.Series(v[a]).corr(pd.Series(v[b]), method='spearman')) if 'SUP' not in (a, b) else None for b in M} for a in M}; sm = lambda a: float(np.sort(F[a].sum((0, 2)))[::-1][:18].sum()/F[a].sum()); out['top18'] = {a: sm(a) for a in M}; out['sec'] = {}
for a, f in (('SUP', im.sup_forecast), ('PPE', im.ppe_forecast), ('ETAS', im.etas_forecast), ('EEPAS', im.eepas_forecast)):
    q0 = time.perf_counter(); z = f(CAT, WIN); out['sec'][a] = time.perf_counter()-q0; assert abs(z.sum()-F[a].sum()) < .05*F[a].sum(), a
ev = italy.target_events(CAT, 'testing'); out['cellts'] = dict(t=[float(1960+a/365.25) for a in WIN.t1], **{a: L(F[a][:, cell].sum(1), 7) for a in F}, events=[float(1960+a/365.25) for a, c in zip(ev.t_days, ev.cell) if int(c) == cell], mags=[float(b) for b, c in zip(ev.mb, ev.cell) if int(c) == cell])
out['home'] = {k: {a: json.loads((ROOT/'book/_data/strengths.json').read_text())[k][a] for a in ('A', 'other')} for k in ('holdout', 'final')}
(ROOT/'book/_data/p09.json').write_text(json.dumps(out, default=float)); print('n10', out['n10'], 'cross', out['cross'], 'sec', out['sec']); print(json.dumps({k: out[k] for k in ('space_in_R', 'half', 'eta', 'magmass', 'horizon', 'share', 'rank', 'top18', 'totals')}, ensure_ascii=False, default=float)); print(out['map']['at'], out['map']['k'], out['window']['start'][k-1:k+1])
