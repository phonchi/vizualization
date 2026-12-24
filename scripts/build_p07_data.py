"""第 7 頁（短期預報：R–J、STEP 與 ETAS 模擬）的實驗與圖資料 → book/_data/p07.json。

用法（研究環境，經 scripts/heavy.sh）：
  build_p07_data.py cases｜windows｜rj｜stai｜uncertainty｜gain   各實驗，結果存 data/cache/experiments/p07_short_term/<名稱>.json
  build_p07_data.py                                        合併各實驗並寫 book/_data/p07.json
模型：與預報快取相同的 ETAS-SUP（Biondini 等 2023，表 3；m0 = 2.5、b = 1.084），背景只放在測試區 R。
所有參數都只用到 1990–2011 的資料；測試期事件只在發報前當歷史，發報後只當觀測對照。
"""
from pathlib import Path
import json, sys, time
import numpy as np, pandas as pd
from numba import njit
from scipy.optimize import minimize
from scipy.stats import nbinom
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from gdms_toolkit import italy as it, italy_models as im
OUT = ROOT/'data/cache/experiments/p07_short_term'; OUT.mkdir(parents=True, exist_ok=True)
P = im.PARAMS['ETAS']; BETA = it.BETA; MMAX = 7.5
CACHE = dict(KB=P['K'], c=P['c'], alpha=P['alpha'], p=P['p'], D=P['D'], q=P['q'], gamma=P['gamma'], beta=BETA, m0=2.5)

# ---------------------------------------------------------------- 時間平均：逐代卷積
def H(a, b, p):
    e = 1-p; L = np.log(b/a); return L*np.exp(e*np.log(a)) if abs(e) < 1e-9 else np.exp(e*np.log(a))*np.expm1(e*L)/e
def mean_mult(beta, alpha, L):
    """E[exp(α(m−m0))]，GR 截在 m0+L。"""
    d = beta-alpha; return beta*(L if abs(d) < 1e-9 else (1-np.exp(-d*L))/d)/(1-np.exp(-beta*L))   # α=β 時為極限 βL/(1−e^{−βL})
def generations(first, th, T, ngen=60, ns=260, nq=1500):
    """first(s)：已知事件＋背景在發報後 s 天內的累積期望。回傳 s 網格與每一代的累積期望 A_g(s)。
    A_{g+1}(s) = ∫_0^s k(u) A_g(s−u) du，k(u)=K_B E[e^{αΔ}] (u+c)^{−p}；積分以 k 的分位點求值。"""
    s = np.r_[0, np.geomspace(1e-5, T, ns)]; e = 1-th['p']; c = th['c']
    K = th['KB']*mean_mult(th['beta'], th['alpha'], MMAX-th['m0']); A = [first(s)]; U = (np.arange(nq)+.5)/nq
    n = K*np.array([H(c, x+c, th['p']) if x > 0 else 0. for x in s]); u = ((c**e+U[None]*((s[:, None]+c)**e-c**e))**(1/e)-c)
    for _ in range(ngen):
        a = n*np.interp(np.clip(s[:, None]-u, 0, None), s, A[-1]).mean(1); A.append(a)
        if a[-1] < 1e-7*sum(x[-1] for x in A): break
    return s, np.array(A)
def first_from(t, m, t0, th, bg=0.):
    k = th['KB']*np.exp(th['alpha']*(m-th['m0'])); lo = t0-t+th['c']; e = 1-th['p']
    return lambda s: np.array([bg*x+(k*((lo+x)**e-lo**e)).sum()/e for x in np.atleast_1d(s)])

# ---------------------------------------------------------------- 分支模擬
@njit(cache=True)
def simulate(seed, nsim, cum, lo, x0, y0, d0, bgday, cx0, cx1, cy0, cy1, th, T, hz, thr, cap=400000):
    """lo＝t0−t_i+c；cum＝各來源在 [t0,t0+T] 的直接子代期望數累積和；bgday＝每格每天背景顆數。
    hz＝窗長（遞增），thr＝規模門檻。回傳 每份模擬的顆數（平面第一代、平面全部、R 第一代、R 全部、R 內各門檻第一代／全部）與格點合計。"""
    np.random.seed(seed); KB, c, a, p, D, q, g, beta, m0, L = th; e = 1-p; nh, nc, nt = len(hz), len(cx0), len(thr)
    tot = np.zeros((nsim, nh, 4), np.int32); big = np.zeros((nsim, nh, nt, 2), np.int32); cell = np.zeros((nh, nc, 2)); hit = np.zeros((nh, nc, nt, 3)); mx = np.zeros((nsim, nh, 2), np.float32)
    B = bgday*len(cx0)*T; S = cum[-1] if len(cum) else 0.; ncap = 0
    t, x, y, m = np.zeros(cap), np.zeros(cap), np.zeros(cap), np.zeros(cap); gen = np.zeros(cap, np.int32); seen = np.zeros((nh, nc, nt, 2), np.int64)-1
    F = 1-np.exp(-beta*L)
    for r in range(nsim):
        nb, nf = np.random.poisson(B), np.random.poisson(S); n = nb+nf
        for i in range(nb):
            k = np.random.randint(nc); t[i] = np.random.random()*T; x[i] = cx0[k]+np.random.random()*(cx1[k]-cx0[k]); y[i] = cy0[k]+np.random.random()*(cy1[k]-cy0[k])
        for i in range(nb, n):
            j = min(np.searchsorted(cum, np.random.random()*S), len(cum)-1); A = lo[j]**e
            t[i] = (A+np.random.random()*((lo[j]+T)**e-A))**(1/e)-lo[j]
            rr = d0[j]*np.sqrt((1-np.random.random())**(1/(1-q))-1); f = np.random.random()*2*np.pi; x[i] = x0[j]+rr*np.cos(f); y[i] = y0[j]+rr*np.sin(f)
        for i in range(n): m[i] = m0-np.log(1-np.random.random()*F)/beta; gen[i] = 0
        i = 0
        while i < n:
            A = c**e; R = T-t[i]; I = ((c+R)**e-A)/e; k = np.random.poisson(KB*np.exp(a*(m[i]-m0))*I); d = D*np.exp(g*(m[i]-m0)/2)
            if n+k > cap: ncap += 1; break
            for j in range(n, n+k):
                t[j] = t[i]+(A+np.random.random()*((c+R)**e-A))**(1/e)-c
                rr = d*np.sqrt((1-np.random.random())**(1/(1-q))-1); f = np.random.random()*2*np.pi; x[j] = x[i]+rr*np.cos(f); y[j] = y[i]+rr*np.sin(f)
                m[j] = m0-np.log(1-np.random.random()*F)/beta; gen[j] = gen[i]+1
            n += k; i += 1
        for i in range(n):
            w = -1
            for k in range(nc):
                if cx0[k] <= x[i] < cx1[k] and cy0[k] <= y[i] < cy1[k]: w = k; break
            for h in range(nh-1, -1, -1):
                if t[i] >= hz[h]: break
                for z in range(2):
                    if z == 0 and gen[i] > 0: continue
                    tot[r, h, z] += 1
                    if m[i] > mx[r, h, z] and w >= 0: mx[r, h, z] = m[i]
                    if w < 0: continue
                    tot[r, h, 2+z] += 1; cell[h, w, z] += 1
                    for v in range(nt):
                        if m[i] >= thr[v]:
                            big[r, h, v, z] += 1
                            if z == 1: hit[h, w, v, 2] += 1   # 全部世代的總顆數（不是命中份數）
                            if seen[h, w, v, z] != r: seen[h, w, v, z] = r; hit[h, w, v, z] += 1
    return tot, big, cell, hit, mx, ncap

class World:
    def __init__(s):
        s.cat = it.experiment_catalog(); s.cells = it.testing_cells(); c = s.cat[s.cat.mb >= 2.5-1e-9]
        s.t, s.x, s.y, s.m = (c[k].to_numpy(float) for k in ('t_days', 'x_km', 'y_km', 'mb')); s.inR = c.in_R.to_numpy(); s.c = c
        learn = c[(c.period == 'learning') & c.in_R]; s.mu0 = len(learn)/(it.year_start_days(2012)-it.year_start_days(1990))
        s.bg = P['nu']*s.mu0                                          # R 內每天背景顆數（M≥2.5）
    def main(s, day):
        d = pd.Timestamp(day); q = s.cat[(s.cat.time >= d) & (s.cat.time < d+pd.Timedelta(days=1))]; return q.loc[q.mw.idxmax()]
    def run(s, t0, hz, nsim, seed, th=CACHE, thr=(4.95, 5.0, 5.5, 6.0, 6.5), bg=None):
        k = s.t < t0; hz = np.array(hz, float); T = hz[-1]; e = 1-th['p']; lo = t0-s.t[k]+th['c']; kap = th['KB']*np.exp(th['alpha']*(s.m[k]-th['m0']))
        cum = np.cumsum(kap*((lo+T)**e-lo**e)/e); d = th['D']*np.exp(th['gamma']*(s.m[k]-th['m0'])/2); C = s.cells
        par = np.array([th['KB'], th['c'], th['alpha'], th['p'], th['D'], th['q'], th['gamma'], th['beta'], th['m0'], MMAX-th['m0']])
        return simulate(seed, nsim, cum, lo, s.x[k], s.y[k], d, (s.bg if bg is None else bg)/len(C), *(C[v].to_numpy(float) for v in ('x0', 'x1', 'y0', 'y1')), par, T, hz, np.array(thr))
    def first_R(s, t0, hz):
        """官方第一代實作（快取用的函式）在 R 內的 M≥5 期望數，換回 M≥2.5。"""
        w = pd.DataFrame(dict(t1=[t0]*len(hz), t2=[t0+h for h in hz])); a = im.etas_forecast(s.cat, w); mass = np.exp(-BETA*2.5)-np.exp(-BETA*5); return a.sum((1, 2))/mass, a.sum(2)/mass
def se(v): return float(v.std(ddof=1)/len(v)**.5)
def save(name, d): (OUT/f'{name}.json').write_text(json.dumps(d, default=float)); print('saved', name)
MASS5 = float(np.exp(-BETA*2.5)-np.exp(-BETA*5))

def cases():
    """Amatrice 與 Norcia：不同發報時刻 × 窗長，第一代與完整模擬。"""
    # 先以第 5 頁 5.12 節的指數核例子核對「逐代卷積」的想法：dλ/ds 的封閉解 8.56、凍結 3.88
    A, de, mu, l0 = .6, 1., .3, 1.18302; s = np.linspace(0, 10, 4001); g = mu*s+(l0-mu)*(1-np.exp(-de*s))/de; tot = g.copy(); a = g
    for _ in range(60): a = np.array([np.trapezoid(A*np.exp(-de*s[:i+1][::-1])*a[:i+1], s[:i+1]) for i in range(0, 4001, 10)]); a = np.interp(s, s[::10], a); tot += a
    out = dict(expo=[float(g[-1]), float(tot[-1])]); print(out)
    W = World(); hz = [1, 7, 30, 91.31, 365.25]; rows = []
    for name, day in (('Amatrice', '2016-08-24'), ('Norcia', '2016-10-30')):
        e = W.main(day)
        for lag in (0., 1/24, 1., 7., 30.):
            t0 = e.t_days+max(lag, 1e-7); T = time.time(); tot, big, cell, hit, mx, cap = W.run(t0, hz, 20000, 700+int(lag*24)+(name == 'Norcia'))
            k = W.t < t0; s, G = generations(first_from(W.t[k], W.m[k], t0, CACHE, W.bg), CACHE, hz[-1]); an1 = np.interp(hz, s, G[0]); an = np.interp(hz, s, G.sum(0)); off, offcell = W.first_R(t0, hz)
            j = int(e.cell) if e.cell >= 0 else 0
            for h, T1 in enumerate(hz):
                f = (W.t > t0) & (W.t <= t0+T1); a = tot[:, h].astype(float)
                row = dict(name=name, lag=lag, T=T1, first_an=an1[h], full_an=an[h], first_sim=a[:, 0].mean(), full_sim=a[:, 1].mean(), full_se=se(a[:, 1]), firstR=a[:, 2].mean(), fullR=a[:, 3].mean(), fullR_se=se(a[:, 3]), firstR_official=off[h], var_fullR=a[:, 3].var(ddof=1), q=np.percentile(a[:, 3], [2.5, 50, 97.5]).tolist(),
                    p5=[(big[:, h, 0, z] > 0).mean() for z in (0, 1)], n5=[big[:, h, 0, z].mean() for z in (0, 1)], p6=[(big[:, h, 3, z] > 0).mean() for z in (0, 1)], cap=int(cap),
                    p50=[(big[:, h, 1, z] > 0).mean() for z in (0, 1)], var5=float(big[:, h, 1, 1].var(ddof=1)), n50=[big[:, h, 1, z].mean() for z in (0, 1)],
                    cell=[cell[h, j, z]/20000 for z in (0, 1)], cell_hit5=[hit[h, j, 1, z]/20000 for z in (0, 1)], obsR=int((f & W.inR).sum()), obsR3=int((f & W.inR & (W.m >= 2.95)).sum()), obsR5=int((f & W.inR & (W.m >= 4.95)).sum()))
                rows.append(row)
            print(name, lag, [(r['T'], round(r['first_an'], 1), round(r['full_an'], 1), round(r['first_sim'], 1), round(r['full_sim'], 1), round(r['firstR'], 1), round(r['firstR_official'], 1), round(r['fullR'], 1), r['obsR'], round(r['full_an']/r['first_an'], 3), round(r['fullR']/r['firstR'], 3)) for r in rows[-5:]], round(time.time()-T, 1), flush=True)
            if lag == 0 and name == 'Amatrice':
                h = 3; out['hist'] = {str(T1): [np.bincount(np.minimum(tot[:, i, 2+z], 400), minlength=401).tolist() for z in (0, 1)] for i, T1 in enumerate(hz) if T1 in (7, 91.31)}
                out['map'] = dict(first=(cell[h, :, 0]/20000*MASS5).tolist(), full=(cell[h, :, 1]/20000*MASS5).tolist())
                out['gen'] = dict(s=s[1:].tolist(), first=G[0][1:].tolist(), g2=G[1][1:].tolist(), g3=G[2][1:].tolist(), full=G.sum(0)[1:].tolist())
    out['rows'] = rows
    # 單一大震剛發生、不計背景：比值只依賴時間核與 n(T)
    q = json.loads((ROOT/'book/_data/p06.json').read_text()); f = q['fits']['adaptive_mc3.0']; u = q['fits']['uniform_mc3.0']
    sets = dict(cache=CACHE, adaptive=dict(f, beta=q['beta']['3.0'], m0=2.95), uniform=dict(u, beta=q['beta']['3.0'], m0=2.95)); out['ratio'] = {}
    for key, th in sets.items():
        s, G = generations(first_from(np.array([-1e-9]), np.array([6.2]), 0., th), th, 365.25); r = G.sum(0)[1:]/G[0][1:]; g = np.geomspace(.01, 365, 80)
        out['ratio'][key] = dict(T=g.tolist(), r=np.interp(g, s[1:], r).tolist(), at={str(T): float(np.interp(T, s[1:], r)) for T in (1/24, 1, 7, 30, 91.31, 365.25)}, n={str(T): float(th['KB']*mean_mult(th['beta'], th['alpha'], MMAX-th['m0'])*H(th['c'], T+th['c'], th['p'])) for T in (1/24, 1, 7, 30, 91.31, 365.25)},
            gens=[float(np.interp(91.31, s, a)) for a in G[:8]], direct={str(T): float(np.interp(T, s, G[0])) for T in (1, 7, 30, 91.31)}, full={str(T): float(np.interp(T, s, G.sum(0))) for T in (1, 7, 30, 91.31)})
        print(key, out['ratio'][key]['at'], out['ratio'][key]['n'], out['ratio'][key]['gens'][:4], out['ratio'][key]['direct'], out['ratio'][key]['full'])
    save('cases', out)

def windows():
    """40 個標準窗：快取的第一代與完整模擬。"""
    W = World(); w = it.forecast_windows(); cache = im.get_forecast('ETAS').sum(2); obs = it.bin_targets(it.target_events(W.cat)).sum((1, 2)); rows = []; F = np.zeros((40, 177)); A = np.zeros((40, 177)); T = time.time(); p = []
    for i, r in w.iterrows():
        tot, big, cell, hit, mx, cap = W.run(r.t1, [r.t2-r.t1], 10000, 900+i); F[i], A[i] = cell[0, :, 0]/1e4*MASS5, cell[0, :, 1]/1e4*MASS5; a = tot[:, 0].astype(float); f = (W.t >= r.t1) & (W.t < r.t2) & W.inR
        rows.append(dict(start=str(r.start)[:10], cache=cache[i].sum(), first=F[i].sum(), full=A[i].sum(), full_se=se(a[:, 3])*MASS5, q=np.percentile(a[:, 3], [2.5, 97.5]).tolist(), mean25=a[:, 3].mean(), first25=a[:, 2].mean(), obs25=int(f.sum()), obs5=int(obs[i]), p5=float((big[:, 0, 1, 1] > 0).mean()), var25=a[:, 3].var(ddof=1), cap=int(cap)))
    k = 87; print('time', time.time()-T, 'cache', cache.sum(), 'first', F.sum(), 'full', A.sum(), 'cell87 w19', cache[19, k], F[19, k], A[19, k]); R = A.sum(1)/F.sum(1); print(np.round(R, 3), [r['obs5'] for r in rows], [r['cap'] for r in rows])
    top = np.argsort(-cache[19])[:8]; print([(int(j), round(cache[19, j], 4), round(F[19, j], 4), round(A[19, j], 4)) for j in top])
    save('windows', dict(rows=rows, cache_total=cache.sum(), first_total=F.sum(), full_total=A.sum(), cell=[cache[19, k], F[19, k], A[19, k]], ratio_cells=[(int(j), F[19, j], A[19, j]) for j in np.argsort(-F[19])[:30]], obs_total=int(obs.sum()), first19=F[19].tolist(), full19=A[19].tolist()))

# ---------------------------------------------------------------- R–J：義大利通式與序列更新
HELM = lambda M, tau: M-4.5-.75*np.log10(np.maximum(tau, 1e-9))             # Helmstetter 等（2006），第 3 頁
def expo(M, a, b, c, p, S, T, mc=2.95, nq=400):
    """R–J 期望數：只計 M≥max(mc, Mc(τ)) 的部分，τ∈[S,T]；對 ln(τ+c) 做中點積分。"""
    u = np.linspace(np.log(S+c), np.log(T+c), nq+1); u = (u[1:]+u[:-1])/2; du = (np.log(T+c)-np.log(S+c))/nq; tau = np.exp(u)-c
    return float((10**(a+b*(M-np.maximum(mc, HELM(M, tau))))*np.exp(u*(1-p))).sum()*du)
def sequences(cat, y0, y1, mmin=4.45, R=30, T=30):
    """主震：365 天、100 km 內之前沒有同樣大或更大，且之後 T 天、R 內沒有更大者。回傳各序列 M≥max(2.95,Mc(τ)) 的時間與規模。"""
    big = cat[cat.mb >= mmin]; out = []
    for i, e in big[(big.year >= y0) & (big.year <= y1)].iterrows():
        dt = e.t_days-big.t_days; r = np.hypot(big.x_km-e.x_km, big.y_km-e.y_km); out_ok = not ((dt > 0) & (dt <= 365) & (r <= 100) & (big.mb >= e.mb)).any() and not ((dt < 0) & (dt >= -T) & (r <= R) & (big.mb > e.mb)).any()
        if not out_ok or e.t_days+T > it.year_start_days(y1+1): continue
        tau = cat.t_days-e.t_days; k = (tau > 1e-6) & (tau <= T) & (np.hypot(cat.x_km-e.x_km, cat.y_km-e.y_km) <= R) & (cat.mb >= 2.95)
        tau, m = tau[k].to_numpy(), cat.mb[k].to_numpy(); q = m >= HELM(e.mb, tau); out.append(dict(day=str(e.time)[:10], M=float(e.mb), tau=tau[q], m=m[q], raw=len(tau)))
    return out
def rj():
    W = World(); cat = W.cat; b = json.loads((ROOT/'book/_data/p06.json').read_text())['beta']['3.0']/np.log(10); S = sequences(cat, 1990, 2011); N = np.array([len(s['tau']) for s in S]); T = 30
    print('b', b, 'n', len(S), 'zeros', (N == 0).sum(), 'total', N.sum(), [(s['day'], s['M'], len(s['tau']), s['raw']) for s in S if s['M'] >= 5.25])
    def nll(v):
        a, lc, p, lr = v; c, r = np.exp(lc), np.exp(lr); E = np.array([expo(s['M'], a, b, c, p, 0, T) for s in S]); val = -nbinom.logpmf(N, r, r/(r+E)).sum()
        for s, e in zip(S, E):                                             # 給定顆數後的時間密度（門檻隨時間變）
            if len(s['tau']): val -= (a+b*(s['M']-np.maximum(2.95, HELM(s['M'], s['tau']))))@np.full(len(s['tau']), np.log(10))-p*np.log(s['tau']+c).sum()-len(s['tau'])*np.log(e)
        return val
    f = min((minimize(nll, x0, method='Nelder-Mead', options=dict(maxiter=2500, xatol=1e-5, fatol=1e-5)) for x0 in ([-2, np.log(.02), 1.0, 0.], [-1.7, np.log(.05), 1.1, -.5])), key=lambda r: r.fun); a, c, p, r = f.x[0], np.exp(f.x[1]), f.x[2], np.exp(f.x[3])
    h = 1e-3; J = np.zeros((4, 4)); I = np.eye(4)*h
    for i in range(4):
        for j in range(4): J[i, j] = (nll(f.x+I[i]+I[j])-nll(f.x+I[i]-I[j])-nll(f.x-I[i]+I[j])+nll(f.x-I[i]-I[j]))/(4*h*h)
    sd = np.sqrt(np.diag(np.linalg.inv(J))); g = dict(a=a, b=b, c=c, p=p, r=r, se=sd.tolist(), nseq=len(S), nzero=int((N == 0).sum()), ntot=int(N.sum()), nll=f.fun); print(g)
    E = np.array([expo(s['M'], a, b, c, p, 0, T) for s in S]); g['seq'] = [dict(day=s['day'], M=s['M'], N=len(s['tau']), E=e, post=(r+len(s['tau']))/(r+e)) for s, e in zip(S, E)]
    out = dict(generic=g, update=[], forecast=[], larger=[])
    for name, day in (('Amatrice', '2016-08-24'), ('Norcia', '2016-10-30')):
        m = W.main(day); M = float(m.mb); tau = cat.t_days-m.t_days; k = (tau > 1e-6) & (np.hypot(cat.x_km-m.x_km, cat.y_km-m.y_km) <= 30) & (cat.mb >= 2.95); tau, mg = tau[k].to_numpy(), cat.mb[k].to_numpy()
        for lag in (0, 1/24, .25, 1, 3, 7, 30):
            q = (tau <= lag) & (mg >= HELM(M, tau)); n = int(q.sum()); e = expo(M, a, b, c, p, 0, lag) if lag else 0.; post = (r+n)/(r+e)
            row = dict(name=name, lag=lag, n=n, raw=int((tau <= lag).sum()), E=e, post=post, mle=n/e if e else None, sd=(r+n)**.5/(r+e))
            for H_ in (1, 7, 30):                                          # 未來 H_ 天、M≥2.95（完整）與 M≥4.95 的預報
                gH = 10**(a+b*(M-2.95))*H(lag+c, lag+H_+c, p); obs = (tau > lag) & (tau <= lag+H_); rr = r+n
                for z, key in ((1., 'M3'), (10**(-b*2), 'M5')):
                    mu = gH*z*post; row[f'{key}_{H_}'] = dict(gen=gH*z, mean=mu, mle=gH*z*n/e if e else None, q=nbinom.ppf([.025, .975], rr, rr/(rr+mu)).tolist(), q0=nbinom.ppf([.025, .975], r, r/(r+gH*z)).tolist(), p=float(1-(rr/(rr+mu))**rr), pgen=float(1-(r/(r+gH*z))**r), ppois=float(1-np.exp(-mu)), obs=int((obs & (mg >= (2.95 if key == 'M3' else 4.95))).sum()))
            out['update'].append(row); print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items() if not isinstance(v, dict)}, row['M3_7'], row['M5_7'])
    # 各序列自己的 p（c 固定在通式），與 (a,p) 一起更新
    def llp(tau, M, T_, p_, S_=0.): return -p_*np.log(tau+c).sum()-len(tau)*np.log(expo(M, a, b, c, p_, S_, T_))
    ps = []; grid = np.linspace(.3, 1.8, 151)
    for s in S:
        if len(s['tau']) >= 10: ps.append((s['day'], s['M'], len(s['tau']), float(grid[np.argmax([llp(s['tau'], s['M'], T, v) for v in grid])])))
    v = np.array([q[3] for q in ps]); g['pseq'] = ps; g['pmean'], g['psd'] = v.mean(), v.std(ddof=1); print('p by seq', ps, v.mean(), v.std(ddof=1))
    keep = [i for i, s in enumerate(S) if s['day'] != '1997-09-26']; S0, N0 = S, N; S, N = [S0[i] for i in keep], N0[keep]; f2 = minimize(nll, f.x, method='Nelder-Mead', options=dict(maxiter=2500, xatol=1e-5, fatol=1e-5)); g['no1997'] = dict(a=f2.x[0], c=float(np.exp(f2.x[1])), p=f2.x[2], r=float(np.exp(f2.x[3]))); S, N = S0, N0; print('no1997', g['no1997'])
    out['joint'] = []; rng = np.random.default_rng(77)
    for name, day in (('Amatrice', '2016-08-24'), ('Norcia', '2016-10-30')):
        m = W.main(day); M = float(m.mb); tau = cat.t_days-m.t_days; k = (tau > 1e-6) & (np.hypot(cat.x_km-m.x_km, cat.y_km-m.y_km) <= 30) & (cat.mb >= 2.95); tau, mg = tau[k].to_numpy(), cat.mb[k].to_numpy()
        for lag in (1/24, .25, 1, 3, 7, 30):
            q = (tau <= lag) & (mg >= HELM(M, tau)); t = tau[q]; n = len(t); E30 = expo(M, a, b, c, p, 0, T); lw = []; pr = []
            for v in grid:                                                 # 產能以 30 天期望數計，與 p 分開
                sc = E30/expo(M, a, b, c, v, 0, T); e = sc*expo(M, a, b, c, v, 0, lag); lw.append(-.5*((v-g['pmean'])/g['psd'])**2+nbinom.logpmf(n, r, r/(r+e))+llp(t, M, lag, v)); pr.append((sc, e))
            w = np.exp(np.array(lw)-max(lw)); w /= w.sum(); i = rng.choice(len(grid), 40000, p=w); sc, e = np.array(pr)[i].T; mult = rng.gamma(r+n, 1/(r+e)); row = dict(name=name, lag=lag, n=n, p=float(w@grid), psd=float((w@grid**2-(w@grid)**2)**.5))
            for H_ in (1, 7, 30): mu = mult*sc*10**(a+b*(M-2.95))*np.array([H(lag+c, lag+H_+c, v) for v in grid])[i]; Nf = rng.poisson(mu); row[f'M3_{H_}'] = dict(mean=mu.mean(), q=np.percentile(Nf, [2.5, 97.5]).tolist(), obs=int(((tau > lag) & (tau <= lag+H_)).sum())); row[f'M5_{H_}'] = float(1-np.exp(-mu*10**(-2*b)).mean())
            out['joint'].append(row); print(row)
    # 加州、日本、義大利通式：一週內出現同樣大或更大地震
    for nm, (a_, b_, c_, p_) in dict(California=(-1.67, .91, .05, 1.08), Japan=(-1.83, .85, .3, 1.3), Italy=(a, b, c, p)).items(): L = 10**a_*H(c_, 7+c_, p_); out['larger'].append(dict(name=nm, a=a_, b=b_, c=c_, p=p_, L=L, P=1-np.exp(-L)))
    print(out['larger'])
    # STEP 三成分示範：Amatrice 30 km 圓內，四個象限
    m = W.main('2016-08-24'); M = float(m.mb); d = cat.t_days-m.t_days; dx, dy = cat.x_km-m.x_km, cat.y_km-m.y_km; k = (d > 1e-6) & (np.hypot(dx, dy) <= 30) & (cat.mb >= 2.95); tau, mg, qd = d[k].to_numpy(), cat.mb[k].to_numpy(), (2*(dx[k] > 0)+(dy[k] > 0)).to_numpy(); out['step'] = []
    for lag in (1/24, .25, 1, 3, 7, 30):
        q = (tau <= lag) & (mg >= HELM(M, tau)); t, z = tau[q], qd[q]; n = len(t); nq = np.bincount(z, minlength=4); mc = np.maximum(2.95, HELM(M, t)); ln = np.log(10)
        def ll(a_, c_, p_): return ln*(a_+b*(M-mc)).sum()-p_*np.log(t+c_).sum()-expo(M, a_, b, c_, p_, 0, lag)-n*np.log(4)
        def nl(v): c_, p_ = np.exp(v[0]), v[1]; a_ = np.log10(n/expo(M, 0, b, c_, p_, 0, lag)); return -ll(a_, c_, p_)
        fs = min((minimize(nl, x0, method='L-BFGS-B', bounds=[(np.log(1e-4), np.log(1.)), (.3, 2.5)]) for x0 in ([np.log(.02), 1.], [np.log(.1), 1.2])), key=lambda r: r.fun); cs, ps = np.exp(fs.x[0]), fs.x[1]; as_ = np.log10(n/expo(M, 0, b, cs, ps, 0, lag))
        L = [ll(a, c, p), -fs.fun, -fs.fun+n*np.log(4)+(nq[nq > 0]*np.log(nq[nq > 0]/n)).sum()]; K = [0, 3, 6]; AIC = np.array([2*k_-2*l for k_, l in zip(K, L)]); w = np.exp(-(AIC-AIC.min())/2); w /= w.sum(); aicc = AIC+np.array([2*k_*(k_+1)/(n-k_-1) for k_ in K]); wc = np.exp(-(aicc-aicc.min())/2); wc /= wc.sum()
        fut = [10**(a_+b*(M-2.95))*H(lag+c_, lag+7+c_, p_) for a_, c_, p_ in ((a, c, p), (as_, cs, ps))]
        out['step'].append(dict(lag=lag, n=n, nq=nq.tolist(), lnL=L, AIC=AIC.tolist(), w=w.tolist(), wc=wc.tolist(), a=as_, c=cs, p=ps, next7=fut+[fut[1]], mix=float(w@np.array(fut+[fut[1]])), obs=int(((tau > lag) & (tau <= lag+7)).sum()))); print(out['step'][-1])
    save('rj', out)

# ---------------------------------------------------------------- 漏測與參數不確定
def resolvent(th, s, nq=1500):
    """s 網格（s[0]=0）上的線性算子 R：完整累積期望 = R @ 第一代累積期望。"""
    e = 1-th['p']; c = th['c']; K = th['KB']*mean_mult(th['beta'], th['alpha'], MMAX-th['m0']); U = (np.arange(nq)+.5)/nq; C = np.zeros((len(s), len(s)))
    for i in range(1, len(s)):
        v = np.clip(s[i]-((c**e+U*((s[i]+c)**e-c**e))**(1/e)-c), 0, None); j = np.clip(np.searchsorted(s, v)-1, 0, len(s)-2); w = (v-s[j])/(s[j+1]-s[j]); q = K*H(c, s[i]+c, th['p'])/nq
        C[i] += np.bincount(j, 1-w, len(s))*q+np.bincount(j+1, w, len(s))*q
    return np.linalg.inv(np.eye(len(s))-C)
GRID = np.r_[0, np.geomspace(1e-4, 7, 160)]
def mc_after(t, m, tq, big=4.95, floor=2.45):
    """每個時刻 tq 的 Mc：之前每顆 M≥big 各給一條 Helmstetter 曲線，取最大。"""
    out = np.full(len(tq), floor)
    for a, b in zip(t[m >= big], m[m >= big]): d = tq-a; k = d > 1e-9; out[k] = np.maximum(out[k], HELM(b, d[k]))
    return out
def seq_sim(rng, M, T, th):
    """只有時間與規模的一條序列（主震在 0）。"""
    e = 1-th['p']; c = th['c']; t, m, i = [0.], [M], 0
    while i < len(t):
        A, B = c**e, (T-t[i]+c)**e; k = rng.poisson(th['KB']*np.exp(th['alpha']*(m[i]-th['m0']))*(B-A)/e); t += (t[i]+(A+rng.random(k)*(B-A))**(1/e)-c).tolist(); m += (th['m0']-np.log1p(-rng.random(k)*(1-np.exp(-th['beta']*(MMAX-th['m0']))))/th['beta']).tolist(); i += 1
    o = np.argsort(t); return np.array(t)[o], np.array(m)[o]
def stai():
    R = resolvent(CACHE, GRID); rng = np.random.default_rng(713); ab = BETA-CACHE['alpha']; out = dict(syn=[], real=[])
    def forecast(t, m, w, lag, hz=(1, 7)): f = first_from(t, m+np.log(w)/CACHE['alpha'], lag, CACHE)(GRID); g = R@f; return [float(np.interp(h, GRID, g)) for h in hz]
    for lag in (1/24, .25, 1.):
        A = []; lost = []
        for _ in range(1500):
            t, m = seq_sim(rng, 6.6, lag, CACHE); mc = mc_after(t, m, t); mc[0] = 2.45; k = m >= mc; one = np.ones(len(t)); wt = np.exp(ab*(np.maximum(mc, 2.5)-2.5)); lost.append(((~k).sum(), len(t)-1)); A.append([forecast(t, m, one, lag), forecast(t[k], m[k], one[k], lag), forecast(t[k], m[k], wt[k], lag)])
        A = np.array(A); l = np.array(lost); row = dict(lag=lag, n=l[:, 1].mean(), lost=l[:, 0].sum()/l[:, 1].sum(), full=A[:, 0].mean(0).tolist(), raw=A[:, 1].mean(0).tolist(), comp=A[:, 2].mean(0).tolist(), rms_raw=np.sqrt(((A[:, 1]/A[:, 0]-1)**2).mean(0)).tolist(), rms_comp=np.sqrt(((A[:, 2]/A[:, 0]-1)**2).mean(0)).tolist()); out['syn'].append(row); print(row)
    W = World()
    for name, day in (('Amatrice', '2016-08-24'), ('Norcia', '2016-10-30')):
        e = W.main(day)
        for lag in (1/24, .25, 1.):
            t0 = e.t_days+lag; near = np.hypot(W.x-e.x_km, W.y-e.y_km) <= 30; k = (W.t < t0) & near; t, m = W.t[k], W.m[k]; mc = mc_after(t, m, t); w = np.where(m >= mc, np.exp(ab*(np.maximum(mc, 2.5)-2.5)), 0.); w[np.abs(t-e.t_days) < 1e-6] = 1.; z = w > 0; since = t > e.t_days+1e-6
            a, b_ = forecast(t, m, np.ones(len(t)), t0), forecast(t[z], m[z], w[z], t0)
            out['real'].append(dict(name=name, lag=lag, n=int(since.sum()), below=int((since & ~z).sum()), eff=float(w[since].sum()), raw=a, comp=b_, obs=[int((near & (W.t > t0) & (W.t <= t0+h)).sum()) for h in (1, 7)])); print(out['real'][-1])
    save('stai', out)
def uncertainty():
    """第 6 頁變動背景擬合（M≥3，1990–2011）的 Hessian → 參數抽樣 → Amatrice 主震後 7 天 M≥3 的期望數。不重跑擬合，只在既有估計值處算曲率。"""
    import importlib.util as u; sp = u.spec_from_file_location('p06', ROOT/'scripts/build_p06_data.py'); q = u.module_from_spec(sp); sp.loader.exec_module(q)
    q6 = json.loads((ROOT/'book/_data/p06.json').read_text()); f6 = q6['fits']['adaptive_mc3.0']; beta = q6['beta']['3.0']; c, t, x, y, m = q.catalog(3.0); E = q.Etas(t, x, y, m, it.year_start_days(1990), it.year_start_days(2012)); th = np.array([f6[k] for k in q.NAMES]); h = q.bandwidth(x, y)
    ph = np.full(len(t), .5)
    for _ in range(12): uu = q.kde(x, y, x, y, ph, h, False)/(E.T1-E.T0); ph = E.phi(th, uu)
    uu = q.kde(x, y, x, y, ph, h, False)/(E.T1-E.T0); U = float(ph@q.in_mass(x, y, h)); v = E.pack(th); E.base = v.copy(); g0 = E.nll(v, uu[E.first:], U, slice(None)); print('nll', g0[0], f6['lnL'], 'grad', np.round(g0[1], 2)); J = np.zeros((8, 8))
    for i in range(8): e = np.zeros(8); e[i] = 1e-3; J[i] = (E.nll(v+e, uu[E.first:], U, slice(None))[1]-E.nll(v-e, uu[E.first:], U, slice(None))[1])/2e-3
    C = np.linalg.inv((J+J.T)/2); sd = np.sqrt(np.diag(C)); print('sd', dict(zip(q.NAMES, np.round(sd, 4)))); rng = np.random.default_rng(7); V = rng.multivariate_normal(v, C, 400); s = np.r_[0, np.geomspace(1e-4, 7, 90)]
    def fc(z): d = dict(zip(q.NAMES, E.full(z)), beta=beta, m0=2.95); F = first_from(np.array([-1e-9]), np.array([6.2]), 0., d)(s); G = resolvent(d, s, 500)@F; return F[-1], G[-1]
    b0 = fc(v); r = np.array([fc(z) for z in V]); out = dict(sd=dict(zip(q.NAMES, sd.tolist())), corr_K_alpha=C[1, 3]/sd[1]/sd[3], corr_c_p=C[2, 4]/sd[2]/sd[4], best=list(b0), mean=r.mean(0).tolist(), cv=(r.std(0)/r.mean(0)).tolist(), q=np.percentile(r[:, 1], [2.5, 97.5]).tolist(), n=400); print(out)
    save('uncertainty', out)

def gain():
    """機率增益與蒙地卡羅誤差：Amatrice 主震前一刻與後一刻，未來 7 天。"""
    W = World(); e = W.main('2016-08-24'); j = int(e.cell); out = dict(cell=j, rows=[], conv=[])
    for lab, dt in (('before', -1e-4), ('after', 1e-7), ('1 h', 1/24), ('1 d', 1.), ('7 d', 7.), ('30 d', 30.)):
        tot, big, cell, hit, mx, cap = W.run(e.t_days+dt, [7], 200000, 41, thr=(5., 5.5, 6., 6.2)); q = hit[0, j]/2e5; out['rows'].append(dict(lab=lab, p=q[:, 1].tolist(), first=q[:, 0].tolist(), n25=cell[0, j, 1]/2e5, n25_first=cell[0, j, 0]/2e5)); print(out['rows'][-1])
        if lab == 'after':
            z = big[:, 0, 0, 1] > 0; out['PR'] = float(z.mean())
            for n in (100, 300, 1000, 3000, 10000, 30000, 100000): v = [float(z[i*n:(i+1)*n].mean()) for i in range(min(20, 200000//n))]; out['conv'].append(dict(n=n, est=v, se=float((z.mean()*(1-z.mean())/n)**.5)))
            print(out['PR'], [(c['n'], np.std(c['est'], ddof=1) if len(c['est']) > 1 else 0, c['se']) for c in out['conv']])
    save('gain', out); scaled()
def scaled():
    """Norcia 那一格、同一批模擬：直接數 M≥5 的平均顆數，與「M≥2.5 平均顆數 × GR 比例」。兩者估計同一個期望數。"""
    W = World(); w = it.forecast_windows().iloc[19]; d = []; r = []; W.run(w.t1, [1.], 10, 1, thr=(5.,))
    for i in range(20): cell, hit = W.run(w.t1, [w.t2-w.t1], 10000, 4100+i, thr=(5.,))[2:4]; d.append(hit[0, 87, 0, 2]/1e4); r.append(cell[0, 87, 1]/1e4*MASS5)
    ms = lambda v: [float(np.mean(v)), float(np.std(v, ddof=1))]; out = json.loads((OUT/'gain.json').read_text()); out['rb'] = dict(count=ms(d), scaled=ms(r), n=10000, reps=20); print(out['rb']); save('gain', out)
def same_future(W):
    """固定同一段未來（主震後第 1–7 天、測試區 M≥2.5），比較不同更新時刻的平面完整期望。"""
    g = np.unique(np.r_[0, np.geomspace(1e-4, 8, 200), 1, 6, 7]); R = resolvent(CACHE, g); out = {}
    for nm, day in (('Amatrice', '2016-08-24'), ('Norcia', '2016-10-30')):
        t0 = W.main(day).t_days; v = []
        for lag in (0, 1/24, .25, 1): s = t0+max(lag, 1e-7); k = W.t < s; A = R@first_from(W.t[k], W.m[k], s, CACHE, W.bg)(g); v.append(float(np.interp(7-lag, g, A)-np.interp(1-lag, g, A)))
        out[nm] = dict(lag=[0, 1/24, .25, 1], full=v, obs=int(((W.t > t0+1) & (W.t <= t0+7) & W.inR).sum()))
    return out
def build():
    D = {k: json.loads((OUT/f'{k}.json').read_text()) for k in ('cases', 'windows', 'rj', 'stai', 'uncertainty', 'gain')}
    W = World(); m = W.main('2016-08-24'); tau = W.cat.t_days-m.t_days; k = (tau > 1e-6) & (tau <= 100) & (np.hypot(W.cat.x_km-m.x_km, W.cat.y_km-m.y_km) <= 30) & (W.cat.mb >= 2.95)
    D['amatrice'] = dict(tau=tau[k].round(4).tolist(), m=W.cat.mb[k].tolist(), t0=float(m.t_days)); D['meta'] = dict(cache=CACHE, mass5=MASS5, bg=W.bg)
    q6 = json.loads((ROOT/'book/_data/p06.json').read_text()); D['p06'] = {k: q6[k] for k in ('parent', 'stai_ratio')}; D['limits'] = json.loads((ROOT/'book/_data/limits.json').read_text()); D['same_future'] = same_future(W); print(D['same_future'])
    def r5(v): return [r5(x) for x in v] if isinstance(v, list) else {a: r5(b) for a, b in v.items()} if isinstance(v, dict) else float(f'{v:.6g}') if isinstance(v, float) else v
    f = ROOT/'book/_data/p07.json'; f.write_text(json.dumps(r5(D), ensure_ascii=False)); print(f, f.stat().st_size//1024, 'KB')

if __name__ == '__main__':
    globals()[sys.argv[1] if len(sys.argv) > 1 else 'build']()
