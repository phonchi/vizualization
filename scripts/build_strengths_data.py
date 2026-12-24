"""主場實驗（規格：reference/notes/deepen_20261224/limits_plan/PLAN_strengths.md，執行前提交）→ data/cache/experiments/strengths/。

用法（研究環境，經 scripts/heavy.sh）：fit｜holdout｜new（修訂 1：新序列目標的擬合與驗證）｜final；不加參數則寫出 book/_data/strengths.json。
"""
import dataclasses, json, sys, time
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT), str(ROOT/'scripts')]
import build_limits_data as L
from numba import njit, prange
from scipy.optimize import minimize, minimize_scalar
from scipy.special import ndtr
from gdms_toolkit import italy as it, italy_models as im
q, h7 = L.q, L.h7; OUT = ROOT/'data/cache/experiments/strengths'; OUT.mkdir(parents=True, exist_ok=True); ys = it.year_start_days
MT = 4.0; SP = dataclasses.replace(it.SPEC, mT=MT); CAT = it.experiment_catalog(); CELLS = it.testing_cells(); EDGE = it.magnitude_edges(SP); B = it.BETA
SRC = CAT[CAT.mb >= 2.5].reset_index(drop=True); GR = im._gr_bin_mass(EDGE, MT)
rd = lambda f: json.loads((OUT/f'{f}.json').read_text()) if (OUT/f'{f}.json').exists() else {}
def sv(f, d): (OUT/f'{f}.json').write_text(json.dumps(d, default=float)); print('saved', f, flush=True)
NEW = False
_b = CAT[CAT.mb >= MT]; _t, _x, _y = _b[['t_days', 'x_km', 'y_km']].to_numpy(float).T
FIRST = {i for i, t, x, y in zip(_b.index, _t, _x, _y) if not ((_t < t) & (_t >= t-90) & (np.hypot(_x-x, _y-y) <= 50)).any()}   # 只看過去
def tgt(a, b): g = CAT[CAT.in_R & (CAT.mb >= MT) & (CAT.mb < 7.5) & (CAT.t_days >= ys(a)) & (CAT.t_days < ys(b))]; return (g[g.index.isin(FIRST)] if NEW else g).reset_index(drop=True)
class W:                                                     # forecast 函式需要的窗
    def __init__(s, e): s.t1, s.t2 = np.asarray(e[:-1]), np.asarray(e[1:])
    def __len__(s): return len(s.t1)

def fit_ppe(a, b):
    g = tgt(a, b); s = CAT[(CAT.mb >= MT) & (CAT.t_days < ys(b))]; t, m, x, y = s[['t_days', 'mb', 'x_km', 'y_km']].to_numpy(float).T; T0, T1 = ys(a), ys(b); tk = g.t_days.to_numpy()[:, None]
    r2 = (g.x_km.to_numpy()[:, None]-x)**2+(g.y_km.to_numpy()[:, None]-y)**2; use = t < tk-50; w = m-MT; lg = np.log(T1/np.clip(t+50, T0, T1)); mass = GR.sum()
    def f(d): S = (w/(np.pi*(d*d+r2))*use).sum(1); I = (w*im.ppe_space_matrix(s, CELLS, d).sum(1)*lg).sum()*mass; return S, I
    def nl(d): S, I = f(d); return -(len(g)*np.log(len(g)/I)+np.log(np.maximum(S, 1e-300)).sum())
    d = float(minimize_scalar(nl, bounds=(1, 80), method='bounded', options=dict(xatol=.05)).x); S, I = f(d); A = len(g)/I
    return dict(a=A, d=d, s=0., m_ref=MT), A*S/tk[:, 0], float(len(g))

@njit(parallel=True, fastmath=True)
def _rate(tk, xk, yk, gm, um, t, x, y, m, eta, c, sT, s2, D):
    o = np.zeros(len(tk))
    for j in prange(len(tk)):
        v = 0.
        for i in range(len(t)):
            lag = tk[j]-t[i]
            if lag <= D: break
            a = gm[um[i], j]
            if a < 1e-9: continue
            z = (np.log10(lag)-c[i])/sT; r = ((xk[j]-x[i])**2+(yk[j]-y[i])**2)/(2*s2[i])
            if r > 30: continue
            v += eta[i]*a*np.exp(-.5*z*z-r)/(lag*sT*s2[i])
        o[j] = v/(np.log(10)*np.sqrt(2*np.pi)*2*np.pi)
    return o
UX, IX = np.unique(CELLS[['x0', 'x1']], return_inverse=True); UY, IY = np.unique(CELLS[['y0', 'y1']], return_inverse=True); IX, IY = IX.reshape(-1, 2), IY.reshape(-1, 2)
def region(x, y, s): Fx, Fy = ndtr((UX[:, None]-x)/s), ndtr((UY[:, None]-y)/s); return ((Fx[IX[:, 1]]-Fx[IX[:, 0]])*(Fy[IY[:, 1]]-Fy[IY[:, 0]])).sum(0)
def magfun(P, um, v):                                        # 規模核 g/Δ：列＝不重複的來源規模
    de = ndtr((v-P['aM']-SP.m0-P['sM']**2*B)/P['sM']); return np.exp(-.5*((v[None]-P['aM']-um[:, None])/P['sM'])**2)/(P['sM']*np.sqrt(2*np.pi))/de
KEY = ('aM', 'sM', 'aT', 'bT', 'sT', 'bA', 'sA', 'mu'); BND = [(.8, 2), (.1, .6), (1, 3.5), (.1, .6), (.1, .6), (.2, .7), (.5, 5), (.01, .99)]
def fit_eepas(a, b, rp, N0):
    BND = [(.5, 2.5), (.1, .6), (0, 3.5), (.1, .6), (.1, .8), (.2, .7), (.1, 5), (.01, .99)] if NEW else globals()['BND']
    g = tgt(a, b); s = SRC[SRC.t_days < ys(b)]; t, m, x, y = s[['t_days', 'mb', 'x_km', 'y_km']].to_numpy(float).T; T0, T1 = ys(a), ys(b); um, ui = np.unique(m, return_inverse=True)
    tk, xk, yk, mk = g[['t_days', 'x_km', 'y_km', 'mb']].to_numpy(float).T; mm = (EDGE[:-1, None]+(np.arange(5)+.5)/50).ravel(); r0 = rp*np.exp(-B*(mk-MT))*(1-np.exp(-B*.1))/.1; lo, hi = np.log10(np.maximum(T0-t, 50)), np.log10(np.maximum(T1-t, 50.0001)); n = [0]
    def nll(v):
        P = dict(zip(KEY, v)); eta = np.full(len(t), (1-P['mu'])*np.exp(-B*(P['aM']+B*P['sM']**2/2))); c = P['aT']+P['bT']*m; sg = P['sA']*10**(P['bA']*m/2); n[0] += 1
        r = _rate(tk, xk, yk, magfun(P, um, mk+.05), ui, t, x, y, m, eta, c, P['sT'], sg**2, 50.); M = magfun(P, um, mm).sum(1)*.02
        return -np.log(P['mu']*r0+r).sum()+P['mu']*N0+(eta*(ndtr((hi-c)/P['sT'])-ndtr((lo-c)/P['sT']))*M[ui]*region(x, y, sg)).sum()
    best = None
    for st in ([1.22, .25, 2.55, .35, .15, .52, 1., .18], [1.1, .35, 2.0, .4, .3, .4, 2., .4]):
        f = minimize(nll, st, method='L-BFGS-B', bounds=BND, options=dict(maxiter=60, ftol=1e-8)); print('EEPAS', a, b, np.round(f.x, 3), round(f.fun, 3), n[0], flush=True); best = f if best is None or f.fun < best.fun else best
    return dict(zip(KEY, map(float, best.x)), bM=1., delay=50.), float(best.fun), float(-np.log(r0).sum()+N0)
def fit():
    R = {}
    for y1 in (2004, 2012):
        t0 = time.time(); P, rp, N0 = fit_ppe(1990, y1); E, ne, np_ = fit_eepas(1990, y1, rp, N0); R[y1] = dict(ppe=P, eepas=E, nll_eepas=ne, nll_ppe=np_); print(y1, P, E, 'EEPAS', ne, 'PPE', np_, round(time.time()-t0), 's', flush=True)
    sv('fit_new' if NEW else 'fit', R)

def etas_daily(y1, ya, yb):
    """每日更新、含全部世代；空間沿用直接子代。回傳 (日, 格) 的 M≥3.5（真值 ≥3.45）期望數。"""
    f = OUT/f'etas_{y1}_{ya}_{yb}.npy'
    if f.exists(): return np.load(f)
    th, beta, bg, _ = L.fitted('adaptive', 3.5, 1990, y1); t, x, y, m = L.data(3.5, yb); T0, D = ys(ya), int(ys(yb)-ys(ya)); g = np.r_[0, np.geomspace(1e-3, 1, 40)]
    import pandas as pd
    S = im.etas_space_matrix(pd.DataFrame(dict(x_km=x, y_km=y, mb=m)), CELLS, dict(D=th[5], gamma=th[7], q=th[6], m_c=0.), n_samples=2000); X, Y, dA = im._cell_sample_points(CELLS, 6); b = bg(X.ravel(), Y.ravel()).reshape(X.shape).sum(1)*dA
    R = h7.resolvent(dict(KB=th[1], c=th[2], alpha=th[3], p=th[4], beta=beta, m0=3.45), g, 800)[-1]; w = th[1]*np.exp(th[3]*m); o = np.zeros((D, len(CELLS)))
    for d in range(D): k = t < T0+d; lo = (T0+d-t[k]+th[2])[:, None]; o[d] = R@((w[k][:, None]*q.H(lo, lo+g[None], th[4])).T@S[k]+g[:, None]*b)
    np.save(f, o); print('ETAS', y1, o.sum(), flush=True); return o
def svp(y0, y1):
    s = CAT[CAT.in_R & (CAT.mb >= 3) & (CAT.t_days >= ys(y0)) & (CAT.t_days < ys(y1))]; x, y = s.x_km.to_numpy(), s.y_km.to_numpy(); z = 14.5/2**.5
    Fx, Fy = ndtr((UX[:, None]-x)/z), ndtr((UY[:, None]-y)/z); c = ((Fx[IX[:, 1]]-Fx[IX[:, 0]])*(Fy[IY[:, 1]]-Fy[IY[:, 0]])).sum(1); return c/c.sum()*len(tgt(y0, y1))/(ys(y1)-ys(y0))
def links(g):
    n = len(g); p = np.arange(n); t, x, y = g.t_days.to_numpy(), g.x_km.to_numpy(), g.y_km.to_numpy()
    for i in range(n):
        for j in range(i):
            if t[i]-t[j] <= 90 and np.hypot(x[i]-x[j], y[i]-y[j]) <= 50 and p[i] != p[j]: p[p == p[i]] = p[j]
    return np.unique(p, return_inverse=True)[1]
def summ(ya, yb, g, d, dL, sub=None):
    """d：每顆對數率比；dL：每日總期望差（A−B）。回傳每顆增益與兩種區塊的區間。"""
    k = np.ones(len(g), bool) if sub is None else g.mb.to_numpy() >= sub; T0 = ys(ya); nq = int(round((ys(yb)-T0)/91.3125)); qk = np.minimum(((g.t_days.to_numpy()-T0)/91.3125).astype(int), nq-1); dq = np.minimum((np.arange(len(dL))/91.3125).astype(int), nq-1)
    c, n = np.bincount(qk[k], d[k], nq)-np.bincount(dq, dL, nq), np.bincount(qk[k], minlength=nq); N = n.sum(); rng = np.random.default_rng(11); i = rng.integers(0, nq, (20000, nq)); z = c[i].sum(1)/np.maximum(n[i].sum(1), 1)
    s = np.unique(links(g)[k], return_inverse=True)[1]; G = s.max()+1; X, ns = np.bincount(s, d[k]), np.bincount(s); i = rng.integers(0, G, (20000, G)); zs = (X[i].sum(1)-dL.sum())/ns[i].sum(1); j = int(ns.argmax()); top = np.argsort(-X)[0]
    rest = lambda u: float((X.sum()-X[u]-dL.sum())/(N-ns[u])); return dict(N=int(N), G=int(G), I=float(c.sum()/N), quarter=np.percentile(z, [2.5, 97.5]).tolist(), p=float(max(2*min((z <= 0).mean(), (z >= 0).mean()), 1e-4)), seq=np.percentile(zs, [2.5, 97.5]).tolist(), drop_big=rest(j), drop_top=rest(top), n_big=int(ns[j]), cum=np.cumsum(c).tolist())
def run(y1, ya, yb, weights=None):
    F = rd('fit')[str(y1)]; g = tgt(ya, yb); T0, T1 = ys(ya), ys(yb); D = int(T1-T0); day = (g.t_days.to_numpy()-T0).astype(int); c = g.cell.to_numpy().astype(int); k = np.searchsorted(EDGE, g.mb.to_numpy()+1e-6)-1; out = dict(N=len(g), n_seq=int(links(g).max()+1)); sh = GR/GR.sum()
    _, beta, _, _ = L.fitted('adaptive', 3.5, 1990, y1); E = etas_daily(y1, ya, yb)*np.exp(-beta*.5); eT, eE = E.sum(1), E[day, c]*sh[k]; v = svp(1990, y1); vT, vE = np.full(D, v.sum()), v[c]*sh[k]
    def slow(n):
        e = np.linspace(T0, T1, n+1); w = W(e); P = im.ppe_forecast(CAT, w, SP, F['ppe']); A = im.eepas_forecast(CAT, w, P, SP, F['eepas']); i = np.clip(np.searchsorted(e, g.t_days, side='right')-1, 0, n-1); dd = np.clip(np.searchsorted(e, T0+np.arange(D)+.5)-1, 0, n-1); ln = np.bincount(dd, minlength=n)
        return [(z.sum((1, 2))[dd]/ln[dd], z[i, c, k]/np.diff(e)[i]) for z in (P, A)]
    lr = lambda a, b: np.log(a[1]/b[1]); etas, sv_ = (eT, eE), (vT, vE); SUB = (None, 4.5, 5.0); cmp = lambda a, b: {str(s or MT): summ(ya, yb, g, lr(a, b), (a[0]-b[0])*(1 if s is None else GR[EDGE[:-1] >= s-1e-6].sum()/GR.sum()), s) for s in SUB}
    out['A'] = cmp(etas, sv_); out['B'] = {}
    for lab, yrs in (('1 年', 1), ('3 個月', .25), ('5 年', 5)): p, a = slow(max(1, int(round((yb-ya)/yrs)))); out['B'][lab] = dict(cmp(a, p), total=[a[0].sum(), p[0].sum()])
    p, a = slow(int(round(D/30))); M = np.array([eE, a[1], p[1]]); S = np.array([eT.sum(), a[0].sum(), p[0].sum()])
    if weights is None: f = minimize(lambda u: -(np.log(np.exp(u)@M/np.exp(u).sum()).sum()-np.exp(u)@S/np.exp(u).sum()), [0., 0., 0.], method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-4, fatol=1e-6)); u = np.exp(f.x-f.x.max()); weights = (u/u.sum()).tolist()
    w = np.array(weights); hy = (w[0]*eT+w[1]*a[0]+w[2]*p[0], w@M); out.update(weights=weights, totals=dict(ETAS=S[0], EEPAS=S[1], PPE=S[2], SVP=vT.sum(), HYB=hy[0].sum()), C=cmp(hy, etas), C2=dict(EEPAS=cmp(hy, a), PPE=cmp(hy, p), SVP=cmp(hy, sv_)), other=dict(EEPAS_SVP=cmp(a, sv_), PPE_SVP=cmp(p, sv_), ETAS_PPE=cmp(etas, p), ETAS_EEPAS=cmp(etas, a)))
    show(out); return out
def show(o):
    print('N', o['N'], '序列', o['n_seq'], '總數', {k: round(v, 1) for k, v in o['totals'].items()}, '權重', np.round(o['weights'], 3))
    pr = lambda n, d: [print(f"  {n} M≥{s} N={v['N']} G={v['G']} I={v['I']:.3f} 季[{v['quarter'][0]:.3f},{v['quarter'][1]:.3f}] p={v['p']:.4f} 序列[{v['seq'][0]:.3f},{v['seq'][1]:.3f}] 去最大序列({v['n_big']}) {v['drop_big']:.3f} 去貢獻最大 {v['drop_top']:.3f}", flush=True) for s, v in d.items() if s != 'total']
    pr('A ETAS−SVP', o['A']); [pr(f'B EEPAS−PPE {k}', v) for k, v in o['B'].items()]; pr('C 混合−ETAS', o['C']); [pr(f'C2 混合−{k}', v) for k, v in o['C2'].items()]; [pr(k, v) for k, v in o['other'].items()]
def run_new(y1, ya, yb):
    F = rd('fit_new')[str(y1)]; g = tgt(ya, yb); T0, T1 = ys(ya), ys(yb); D = int(T1-T0); c = g.cell.to_numpy().astype(int); k = np.searchsorted(EDGE, g.mb.to_numpy()+1e-6)-1; v = svp(1990, y1); vE = v[c]*(GR/GR.sum())[k]; out = dict(N=len(g), B2={})
    for lab, yrs in (('1 年', 1), ('3 個月', .25), ('5 年', 5)):
        n = max(1, int(round((yb-ya)/yrs))); e = np.linspace(T0, T1, n+1); w = W(e); P = im.ppe_forecast(CAT, w, SP, F['ppe']); A = im.eepas_forecast(CAT, w, P, SP, F['eepas']); i = np.clip(np.searchsorted(e, g.t_days, side='right')-1, 0, n-1); dd = np.clip(np.searchsorted(e, T0+np.arange(D)+.5)-1, 0, n-1); ln = np.bincount(dd, minlength=n); dt = np.diff(e)[i]
        ap = lambda z: z.sum((1, 2))[dd]/ln[dd]; at = lambda z: z[i, c, k]; f = lambda s: 1 if s is None else GR[EDGE[:-1] >= s-1e-6].sum()/GR.sum()
        out['B2'][lab] = dict({str(s or MT): summ(ya, yb, g, np.log(at(A)/at(P)), (ap(A)-ap(P))*f(s), s) for s in (None, 4.5)}, total=[A.sum(), P.sum()], SVP={'EEPAS': summ(ya, yb, g, np.log(at(A)/dt/vE), ap(A)-v.sum()), 'PPE': summ(ya, yb, g, np.log(at(P)/dt/vE), ap(P)-v.sum())})
        z = out['B2'][lab]; [print(f"  B2 {lab} {n_} N={r['N']} I={r['I']:.3f} 季[{r['quarter'][0]:.3f},{r['quarter'][1]:.3f}] p={r['p']:.4f} 序列[{r['seq'][0]:.3f},{r['seq'][1]:.3f}] 去最大 {r['drop_big']:.3f}", flush=True) for n_, r in ((4.0, z['4.0']), (4.5, z['4.5']), ('EEPAS−SVP', z['SVP']['EEPAS']), ('PPE−SVP', z['SVP']['PPE']))]; print('   總數', np.round(z['total'], 1), 'SVP', round(v.sum()*D, 1))
    return out
def new(): global NEW; NEW = True; fit(); sv('holdout_new', run_new(2004, 2004, 2012))
def holdout(): sv('holdout', run(2004, 2004, 2012))
def final():
    global NEW; sv('final', run(2012, 2012, 2022, rd('holdout')['weights'])); NEW = True; sv('final_new', run_new(2012, 2012, 2022))
def build(): f = ROOT/'book/_data/strengths.json'; f.write_text(json.dumps(L.h7r(dict(fit=rd('fit'), holdout=rd('holdout'), final=rd('final'), fit_new=rd('fit_new'), holdout_new=rd('holdout_new'), final_new=rd('final_new'))), ensure_ascii=False)); print(f, f.stat().st_size//1024, 'KB')
if __name__ == '__main__': globals()[sys.argv[1] if len(sys.argv) > 1 else 'build']()
