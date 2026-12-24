"""克服限制的三個實驗（規格見 data/cache/experiments/limits/PLAN.md，執行前寫成）→ data/cache/experiments/limits/*.json、book/_data/limits.json。

用法（研究環境，經 scripts/heavy.sh）：fit｜holdout｜issue｜sequence｜final；不加參數則合併。
  fit       M≥3.5 四種模型與 M≥3.0 變動背景，擬合 1990–2003；另以 1990–2011 重估（只供 final）
  holdout   實驗 1：2004–2011 的條件對數概似（逐季）
  issue     實驗 2：發報間隔 × 第一代／完整
  sequence  實驗 3：序列產能
  final     2012–2021 只算一次（回溯，已被看過）
"""
import json, os, sys, time
from pathlib import Path
os.environ.setdefault('NUMBA_CACHE_DIR', str(Path(__file__).resolve().parents[1]/'data/cache/experiments/limits/numba'))   # 不與 p06、p07 腳本共用編譯快取
import numpy as np
from scipy.optimize import minimize
from scipy.stats import nbinom, gamma as gam
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT)); OUT = ROOT/'data/cache/experiments/limits'
sys.path.insert(0, str(ROOT/'scripts'))
import build_p06_data as q, build_p07_data as h7
it = q.it; ys = it.year_start_days; MOD = ('uniform', 'adaptive', 'uniform_ab', 'adaptive_ab')
def rd(f): p = OUT/f'{f}.json'; return json.loads(p.read_text()) if p.exists() else {}
def sv(f, d): (OUT/f'{f}.json').write_text(json.dumps(d, default=float)); print('saved', f, flush=True)

def data(mc, y1):
    c, t, x, y, m = q.catalog(mc, 1980, y1); return t, x, y, m
def fitted(name, mc, y0, y1):
    """回傳 θ、β 與「任意位置的背景密度（每天每 km²）」所需的核；結果存檔可續用。"""
    key = f'{name}|{mc}|{y0}|{y1}'; R = rd('fit'); t, x, y, m = data(mc, y1); T0, T1 = ys(y0), ys(y1); beta = 1/m[t >= T0].mean(); h = q.bandwidth(x, y)
    if key not in R:
        a = time.time(); E = q.Etas(t, x, y, m, T0, T1); st = list(q.START); free = slice(None)
        if name.endswith('_ab'): st[3] = beta; st[1] = .01; free = np.array([0, 1, 2, 4, 5, 6, 7])
        E.fit(st, 'uniform' if name.startswith('uniform') else 'kernel', h, name.startswith('adaptive'), free); R = rd('fit')
        R[key] = dict(E.res, beta=beta, ph=E.ph.round(5).tolist(), seconds=time.time()-a); sv('fit', R); print(key, {k: round(v, 4) for k, v in E.res['theta'].items()}, E.res['background_fraction'], E.res['lnL'], round(R[key]['seconds'], 1), flush=True)
    r = R[key]; th = np.array([r['theta'][k] for k in q.NAMES]); ph = np.array(r['ph']); days = T1-T0
    if name.startswith('uniform'): return th, beta, lambda px, py: np.full(len(px), th[0]/q.AREA/days), th[0]/days
    return th, beta, lambda px, py: th[0]*q.kde(np.asarray(px, float), np.asarray(py, float), x, y, ph, h, False)/days, th[0]*float(ph@q.in_mass(x, y, h))/days
def fit():
    for y1 in (2004, 2012):
        for n in MOD: fitted(n, 3.5, 1990, y1)
        fitted('adaptive', 3.0, 1990, y1)

def blocks(d, sel=None, n=4000, seed=5):
    """d：每塊的分數差；sum 的 bootstrap 95% 區間（整塊重抽）。"""
    d = np.asarray(d, float); i = np.random.default_rng(seed).integers(0, len(d), (n, len(d))); return [float(d.sum())]+np.percentile(d[i].sum(1), [2.5, 97.5]).tolist()
def condll(name, mc, y0, y1, ya, yb, step=91.3125):
    """參數凍結；[ya,yb) 逐季的條件對數概似（每顆的歷史隨時間更新）。"""
    th, beta, bg, rate = fitted(name, mc, y0, y1); t, x, y, m = data(mc, yb); T0, T1 = ys(ya), ys(yb); F = q.inside(x, y, m, q.BND[:, 0], q.BND[:, 1], *th[5:]); j0 = int(np.searchsorted(t, T0)); w = th[1]*np.exp(th[3]*m)*F
    S = q.trig(t, x, y, m, j0, *th[1:])[j0:, 0]; u = bg(x[j0:], y[j0:]); L = np.log(u+S); K = int(round((T1-T0)/step)); ed = np.linspace(T0, T1, K+1); k = np.clip(np.searchsorted(ed, t[j0:], side='right')-1, 0, K-1); out = np.bincount(k, L, K)
    for i in range(K): s = t < ed[i+1]; out[i] -= rate*(ed[i+1]-ed[i])+(w[s]*q.G(t[s], ed[i], ed[i+1], th[2], th[4])).sum()
    return out, np.bincount(k, minlength=K)
def compare(A, n):
    r = {}; half = len(n)//2
    for k in A:
        if k == 'uniform': continue
        d = A[k]-A['uniform']; j = int(np.argmax(np.abs(d))); r[k] = dict(per_event=[v/n.sum() for v in blocks(d)], halves=[float(d[:half].sum()/n[:half].sum()), float(d[half:].sum()/n[half:].sum())], drop=float(np.delete(d, j).sum()/np.delete(n, j).sum()), drop_n=int(n[j]), d=d.round(3).tolist())
    return r
def holdout():
    A = {}
    for k in MOD: A[k], n = condll(k, 3.5, 1990, 2004, 2004, 2012)
    r = compare(A, n); sv('holdout', dict(n=n.tolist(), cmp=r)); [print(k, {a: b for a, b in v.items() if a != 'd'}) for k, v in r.items()]; print(n.tolist())

def daily(name, mc, y0, y1, ya, yb, step):
    """每 step 天發報一次；回傳每日全區期望數（第一代、完整）。區外流出以 F_i 扣除，後代的流出忽略。"""
    th, beta, bg, rate = fitted(name, mc, y0, y1); t, x, y, m = data(mc, yb); w = th[1]*np.exp(th[3]*m)*q.inside(x, y, m, q.BND[:, 0], q.BND[:, 1], *th[5:]); T0 = ys(ya); D = int(ys(yb)-T0)
    d7 = dict(KB=th[1], c=th[2], alpha=th[3], p=th[4], beta=beta, m0=mc-.05); n = int(np.ceil(D/step)); st = [T0+round(i*step) for i in range(n)]+[T0+D]; W = int(max(np.diff(st))); g = np.unique(np.r_[0, np.geomspace(1e-3, W, 40 if W < 3 else 90), np.arange(1, W+1)]); R = h7.resolvent(d7, g, 800); one = []; full = []; di = np.searchsorted(g, np.arange(W+1))
    for a, b in zip(st[:-1], st[1:]):
        s = t < a; lo = (a-t[s]+th[2])[:, None]; L = rate*g+(w[s][:, None]*q.H(lo, lo+g[None], th[4])).sum(0); k = int(b-a)
        one += np.diff(L[di])[:k].tolist(); full += np.diff((R@L)[di])[:k].tolist()
    return np.array(one), np.array(full)
def pois(y, mu): return y*np.log(mu)-mu
def run_issue(y0, y1, ya, yb, steps=(91.3125, 30, 7, 1), mods=MOD):
    t = data(3.5, yb)[0]; T0 = ys(ya); D = int(ys(yb)-T0); y = np.bincount((t[t >= T0]-T0).astype(int), minlength=D)[:D]; qk = np.minimum((np.arange(D)/91.3125).astype(int), int(round(D/91.3125))-1); K = qk.max()+1; out = dict(n=int(y.sum()), y_quarter=np.bincount(qk, y, K).tolist(), rows=[]); base = None; P = {}
    for m in mods:
        for s in steps:
            for lab, mu in zip(('first', 'full'), daily(m, 3.5, y0, y1, ya, yb, s)): P[m, s, lab] = mu, np.bincount(qk, pois(y, mu), K)
    for (m, s, lab), (mu, S) in P.items():
        ref = P[m, steps[0], 'full'][1]; d = S-ref; j = int(np.argmax(np.abs(d))); f = P[m, s, 'first'][1]; row = dict(model=m, step=s, kind=lab, total=float(mu.sum()), quarter=np.bincount(qk, mu, K).round(3).tolist(), vs_quarter=[v/y.sum() for v in blocks(d)], drop=float(np.delete(d, j).sum()/(y.sum()-out['y_quarter'][j])), halves=[float(d[:K//2].sum()), float(d[K//2:].sum())], full_minus_first=[v/y.sum() for v in blocks(S-f)])
        out['rows'].append(row); print(m, s, lab, round(row['total'], 1), out['n'], 'vs 季報', np.round(row['vs_quarter'], 3), 'drop', round(row['drop'], 3), '完整−第一代', np.round(row['full_minus_first'], 3), flush=True)
    return out
def issue(): sv('issue', run_issue(1990, 2004, 2004, 2012))

# ------------------------------------------------------------ 實驗 3
B0 = 2.95; LAGS = (0., 1/24, 1.); HZ = 7.
def seqs(cat, y0, y1, R=30, T=30):
    """前瞻定義：只看過去 365 天、100 km 內沒有同樣大或更大者；之後發生更大的地震也保留。"""
    big = cat[cat.mb >= 4.45]; out = []
    for _, e in big[(big.t_days >= ys(y0)) & (big.t_days < ys(y1)-T)].iterrows():
        dt = e.t_days-big.t_days; r = np.hypot(big.x_km-e.x_km, big.y_km-e.y_km)
        if ((dt > 0) & (dt <= 365) & (r <= 100) & (big.mb >= e.mb)).any(): continue
        tau = cat.t_days-e.t_days; k = (tau > 1e-6) & (tau <= T) & (np.hypot(cat.x_km-e.x_km, cat.y_km-e.y_km) <= R) & (cat.mb >= B0); tau, m = tau[k].to_numpy(), cat.mb[k].to_numpy(); g = m >= h7.HELM(e.mb, tau); out.append(dict(day=str(e.time)[:10], M=float(e.mb), t0=float(e.t_days), x=float(e.x_km), y=float(e.y_km), tau=tau[g], m=m[g]))
    return out
def rjfit(S, b, slope):
    N = np.array([len(s['tau']) for s in S]); lt = np.concatenate([s['tau'] for s in S]); own = np.repeat(np.arange(len(S)), N); M = np.array([s['M'] for s in S]); mk = np.concatenate([np.maximum(B0, h7.HELM(s['M'], s['tau'])) for s in S])
    def par(v): a, lc, p, lr = v[:4]; sl = v[4] if slope else b; return a, np.exp(lc), p, np.exp(lr), sl
    def nll(v):
        a, c, p, r, sl = par(v); ae = a+(sl-b)*(M-5); E = np.array([h7.expo(x, z, b, c, p, 0, 30) for x, z in zip(M, ae)])
        return -nbinom.logpmf(N, r, r/(r+E)).sum()-(np.log(10)*(ae[own]+b*(M[own]-mk))-p*np.log(lt+c)-np.log(E[own])).sum()
    f = minimize(nll, [-2, np.log(.02), .9, -.5]+[b]*slope, method='Nelder-Mead', options=dict(maxiter=1500, xatol=1e-4, fatol=1e-4)); return dict(zip(('a', 'c', 'p', 'r', 'slope'), map(float, par(f.x))), nll=float(f.fun))
def sequence(y0=1990, y1=2004, ya=2004, yb=2012, tag='sequence'):
    W = h7.World(); cat = W.cat; th, beta, bg, rate = fitted('adaptive', 3.0, y0, y1); b = beta/np.log(10); d7 = dict(KB=th[1], c=th[2], alpha=th[3], p=th[4], beta=beta, m0=B0)
    tr, te = seqs(cat, y0, y1), seqs(cat, ya, yb); g, gs = rjfit(tr, b, False), rjfit(tr, b, True); print(len(tr), len(te), g, gs, flush=True); grid = np.linspace(.3, 1.8, 76)
    llp = lambda s, v, T: -v*np.log(s['tau'][s['tau'] <= T]+g['c']).sum()-(s['tau'] <= T).sum()*np.log(h7.expo(s['M'], g['a'], b, g['c'], v, 0, T)); pv = np.array([grid[np.argmax([llp(s, v, 30) for v in grid])] for s in tr if len(s['tau']) >= 10]); pm, ps = pv.mean(), pv.std(ddof=1)
    G7 = np.r_[0, np.geomspace(1e-4, HZ, 120)]; R = h7.resolvent(d7, G7, 800); CT, CX, CY, CM = (cat[k].to_numpy(float) for k in ('t_days', 'x_km', 'y_km', 'mb')); ok = CM >= B0; CT, CX, CY, CM = CT[ok], CX[ok], CY[ok], CM[ok]
    def etas(s, lag):
        """30 km 內的歷史為來源：未來 7 天、門檻 max(2.95, Mc(τ)) 的期望，分成主震直接子代家族 A 與其他 B；另回傳主震的歸屬顆數 n 與曝光 e。"""
        t1 = s['t0']+max(lag, 1e-6); k = (CT < t1) & (np.hypot(CX-s['x'], CY-s['y']) <= 30); main = np.abs(CT-s['t0']) < 1e-7; k |= main; t, m = CT[k], CM[k]; w = th[1]*np.exp(th[3]*(m-B0)); mn = main[k]; b0 = float(bg([s['x']], [s['y']])[0])*np.pi*900; lo = (t1-t+th[2])[:, None]; L = w[:, None]*q.H(lo, lo+G7[None], th[4])
        thr = np.maximum(0, h7.HELM(s['M'], lag+(G7[1:]+G7[:-1])/2)-B0); v = np.exp(-beta*thr); f = lambda z: float((np.diff(R@z)*v).sum()); A, B = f(L[mn].sum(0)), f(L[~mn].sum(0)+b0*G7); n = e = 0.
        if lag:
            u = np.r_[0, np.geomspace(1e-4, lag, 80)]; mid = (u[1:]+u[:-1])/2; e = float((w[mn][0]*np.diff([q.H(th[2], z+th[2], th[4]) if z else 0. for z in u])*np.exp(-beta*np.maximum(0, h7.HELM(s['M'], mid)-B0))).sum())
            for z in s['tau'][s['tau'] <= lag]: dt = s['t0']+z-t; o = dt > 1e-9; r = w[o]*(dt[o]+th[2])**-th[4]; n += r[mn[o]].sum()/(r.sum()+b0)
        return A, B, n, e
    def rows(S):
        out = []
        for s in S:
            for lag in LAGS: k = s['tau'] <= lag; y = int(((s['tau'] > lag) & (s['tau'] <= lag+HZ)).sum()); out.append(dict(day=s['day'], M=s['M'], lag=lag, n=int(k.sum()), y=y, e=etas(s, lag), s=s))
        return out
    Rt, Rv = rows(tr), rows(te); par = {}
    def th_nodes(r, n, e, K=40): return gam.ppf((np.arange(K)+.5)/K, r+n, scale=1/(r+e))
    def mix_re(o, r, k): A, B, n, e = o['e']; mu = np.maximum(th_nodes(r, n, e)*A+B, 1e-6); return np.full(len(mu), 1/len(mu)), np.full(len(mu), k), mu
    def cd(o, name):
        """回傳負二項混合的（權重、size、平均）"""
        s, lag, n = o['s'], o['lag'], o['n']; ex = lambda f, v, S, T: h7.expo(s['M'], f['a']+(f['slope']-b)*(s['M']-5), b, f['c'], v, S, T) if T > S else 0.
        if name == 'etas': k = par['etas', lag]; A, B, _, _ = o['e']; return np.ones(1), np.array([k]), np.array([A+B])
        if name == 'etas_re': return mix_re(o, *par['re', lag])
        f = gs if name.startswith('slope') else g; r = f['r']
        if name == 'rj': return np.ones(1), np.array([r]), np.array([ex(f, f['p'], lag, lag+HZ)])
        if name in ('rj_a', 'slope_a'): e = ex(f, f['p'], 0, lag); return np.ones(1), np.array([r+n]), np.array([ex(f, f['p'], lag, lag+HZ)*(r+n)/(r+e)])
        sc = ex(f, f['p'], 0, 30)/np.array([ex(f, v, 0, 30) for v in grid]); e = sc*np.array([ex(f, v, 0, lag) for v in grid]); mu = sc*np.array([ex(f, v, lag, lag+HZ) for v in grid]); lw = -.5*((grid-pm)/ps)**2
        if lag: lw = lw+nbinom.logpmf(n, r, r/(r+e))+np.array([llp(s, v, lag) for v in grid])
        w = np.exp(lw-lw.max()); return w/w.sum(), np.full(len(grid), r+n), mu*(r+n)/(r+e)
    def lp(o, c): w, k, mu = c; return float(np.log(max((w*nbinom.pmf(o['y'], k, k/(k+mu))).sum(), 1e-300)))
    for lag in LAGS:
        Z = [o for o in Rt if o['lag'] == lag]; par['etas', lag] = float(np.exp(minimize(lambda v: -sum(lp(o, (np.ones(1), np.exp(v), np.array([o['e'][0]+o['e'][1]]))) for o in Z), [0.], method='Nelder-Mead').x[0])); par['re', lag] = np.exp(minimize(lambda v: -sum(lp(o, mix_re(o, *np.exp(np.clip(v, -4, 6)))) for o in Z), [0., 1.], method='Nelder-Mead', options=dict(maxiter=120)).x).tolist()
    print(par, 'p', pm, ps, flush=True); names = ('rj', 'rj_a', 'rj_ap', 'slope_a', 'etas', 'etas_re'); out = dict(ntrain=len(tr), ntest=len(te), generic=g, slope=gs, pm=pm, ps=ps, par={'|'.join(map(str, k)): v for k, v in par.items()}, rows=[], cmp=[])
    for o in Rv:
        r = dict(day=o['day'], M=o['M'], lag=o['lag'], n=o['n'], y=o['y'], lp={}, mean={}, cover={})
        for k in names: c = cd(o, k); w, z, mu = c; F = lambda y: (w*nbinom.cdf(y, z, z/(z+mu))).sum(); r['lp'][k] = lp(o, c); r['mean'][k] = float(w@mu); r['cover'][k] = bool(F(o['y']) > .025 and (F(o['y']-1) if o['y'] else 0) < .975)
        out['rows'].append(r)
    for lag in LAGS:
        Z = [r for r in out['rows'] if r['lag'] == lag]; Y = np.array([r['y'] for r in Z])
        for k in names:
            for ref in ('rj', 'etas'):
                d = np.array([r['lp'][k]-r['lp'][ref] for r in Z]); j = int(np.argmax(np.abs(d))); c = dict(lag=lag, model=k, ref=ref, diff=blocks(d), drop=float(np.delete(d, j).sum()), mean=float(sum(r['mean'][k] for r in Z)), obs=int(Y.sum()), cover=float(np.mean([r['cover'][k] for r in Z])), big=[float(sum(r['mean'][k] for r in Z if r['M'] >= 5.15)), int(sum(r['y'] for r in Z if r['M'] >= 5.15))]); out['cmp'].append(c)
                if ref == 'rj': print(f"lag {lag:.3f} {k:8s} Δ {np.round(c['diff'], 2)} drop {c['drop']:.2f} 合計 {c['mean']:.0f}/{c['obs']} 涵蓋 {c['cover']:.2f} M≥5.2 {c['big'][0]:.0f}/{c['big'][1]}", flush=True)
    sv(tag, out)
def final():
    A = {}
    for k in MOD: A[k], n = condll(k, 3.5, 1990, 2012, 2012, 2022)
    r = compare(A, n); [print(k, {a: b for a, b in v.items() if a != 'd'}) for k, v in r.items()]
    sv('final', dict(holdout=dict(n=n.tolist(), cmp=r), issue=run_issue(1990, 2012, 2012, 2022))); sequence(1990, 2012, 2012, 2022, 'final_sequence')
def build():
    R = rd('fit'); d = dict(fits={k: dict(theta=v['theta'], bg=v['background_fraction'], lnL=v['lnL'], N=v['N'], beta=v['beta']) for k, v in R.items()}, **{k: rd(k) for k in ('holdout', 'issue', 'sequence', 'final', 'final_sequence')})
    f = ROOT/'book/_data/limits.json'; f.write_text(json.dumps(h7r(d), ensure_ascii=False)); print(f, f.stat().st_size//1024, 'KB')
def h7r(v): return [h7r(x) for x in v] if isinstance(v, (list, tuple)) else {a: h7r(b) for a, b in v.items()} if isinstance(v, dict) else float(f'{v:.6g}') if isinstance(v, float) else v
if __name__ == '__main__': globals()[sys.argv[1] if len(sys.argv) > 1 else 'build']()
