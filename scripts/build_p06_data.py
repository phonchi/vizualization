"""第 6 頁（ETAS：結構與估計）的實驗與圖資料 → book/_data/p06.json。

用法（研究環境 data/cache/research_env/venv/bin/python）：
  build_p06_data.py sweep 3.0｜sweep 3.5｜synthetic variable｜synthetic uniform｜contours｜diagnose｜em_variants   各實驗，可中斷續跑，寫入 data/cache/experiments/p06_background/
  build_p06_data.py               讀實驗結果與兩套件輸出，算手算數字，寫 book/_data/p06.json（一分鐘內）
模型：λ = ν u(x,y) + Σ κ(m_i) g(t−t_i) f(r; m_i)，g(τ)=(τ+c)^{-p} 不正規化（容許 p≤1），f 正規化；觸發的空間積分以收集區 S 的多邊形或整個平面計算。
"""
from pathlib import Path
import json, os, sys, time
os.environ.setdefault('NUMBA_NUM_THREADS', '4')
import numpy as np, pandas as pd
from numba import njit, prange
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.spatial import cKDTree
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from gdms_toolkit import italy as it, italy_models as im
OUT = ROOT/'data/cache/experiments/p06_background'; NAMES = ('nu', 'KB', 'c', 'alpha', 'p', 'D', 'q', 'gamma')

# ---------------------------------------------------------------- 概似 ----
@njit(parallel=True, fastmath=True, cache=True)
def trig(t, x, y, m, first, K, c, a, p, D, q, g):
    """第 first 顆起，每顆事件的觸發率與對 (lnK_B, lnc, α, p, lnσ, q, γ) 的導數；歷史為所有較早事件。"""
    n = len(t); S = np.zeros((n, 8)); lead = np.log(K*(q-1)/np.pi); lnD2 = 2*np.log(D)
    for j in prange(first, n):
        s = np.zeros(8)
        for i in range(j):
            tau = t[j]-t[i]
            if tau <= 0: continue
            ls = lnD2+g*m[i]; z = ((x[j]-x[i])**2+(y[j]-y[i])**2)*np.exp(-ls); lt = np.log(tau+c); lz = np.log(1+z)
            v = np.exp(lead+a*m[i]-p*lt-ls-q*lz); dt = -p*c/(c+tau); ds = -1+q*z/(1+z)
            s[0] += v; s[1] += v*dt; s[2] += v*m[i]; s[3] -= v*lt; s[4] += v*ds; s[5] += v*(1/(q-1)-lz); s[6] += v*ds*m[i]
        S[j] = s
    return S
@njit(parallel=True, fastmath=True, cache=True)
def inside(x, y, m, bx, by, D, q, g):
    """空間核落在多邊形內的比例：對每段邊界的帶號張角加總（來源在區內外皆可）。"""
    n = len(x); F = np.zeros(n)
    for i in prange(n):
        s2 = D*D*np.exp(g*m[i]); f = 0.
        for k in range(len(bx)-1):
            ax, ay, cx, cy = bx[k]-x[i], by[k]-y[i], bx[k+1]-x[i], by[k+1]-y[i]
            ang = np.arctan2(ax*cy-ay*cx, ax*cx+ay*cy); r2 = ((ax+cx)**2+(ay+cy)**2)/4
            f += ang*(1-(1+r2/s2)**(1-q))
        F[i] = abs(f)/(2*np.pi)
    return F
@njit(parallel=True, fastmath=True, cache=True)
def kde(px, py, x, y, w, h, skip):
    out = np.zeros(len(px))
    for j in prange(len(px)):
        s = 0.
        for i in range(len(x)):
            if skip and i == j: continue
            s += w[i]*np.exp(-((px[j]-x[i])**2+(py[j]-y[i])**2)/(2*h[i]**2))/(2*np.pi*h[i]**2)
        out[j] = s
    return out
def boundary(step=8.):
    P = it.collection_polygon()[['x_km', 'y_km']].to_numpy(); out = [P[:1]]
    for a, b in zip(P[:-1], P[1:]): out.append(a+(b-a)*np.linspace(0, 1, max(2, int(np.hypot(*(b-a))/step)+1))[1:, None])
    return np.vstack(out)
BND = boundary(); AREA = abs(np.sum(BND[:-1, 0]*BND[1:, 1]-BND[1:, 0]*BND[:-1, 1]))/2
def H(a, b, p):
    """∫_a^b s^{-p} ds；p 接近 1 時仍穩定。"""
    e = 1-p; L = np.log(b/a); return L*np.exp(e*np.log(a)) if abs(e) < 1e-9 else np.exp(e*np.log(a))*np.expm1(e*L)/e
def G(t, T0, T1, c, p): return H(np.maximum(T0-t, 0)+c, T1-t+c, p)
class Etas:
    """t,x,y,m：時間排序的目錄（含輔助期）；m 為相對參考規模；T0,T1 為主期；poly=False 時觸發核對全平面積分。"""
    def __init__(s, t, x, y, m, T0, T1, poly=True):
        s.t, s.x, s.y, s.m, s.T0, s.T1, s.poly = *(np.asarray(v, float) for v in (t, x, y, m)), T0, T1, poly
        s.first = int(np.searchsorted(s.t, T0)); s.N = len(s.t)-s.first; s.evals = 0
    def comp(s, th):
        nu, K, c, a, p, D, q, g = th
        F = inside(s.x, s.y, s.m, BND[:, 0], BND[:, 1], D, q, g) if s.poly else 1.
        return K*np.exp(a*s.m)*G(s.t, s.T0, s.T1, c, p)*F
    def nll(s, v, u, U, free):
        th = s.unpack(v, free); nu, K, c, a, p, D, q, g = th; s.evals += 1
        S = trig(s.t, s.x, s.y, s.m, s.first, K, c, a, p, D, q, g)[s.first:]; lam = nu*u+S[:, 0]; L0 = s.comp(th)
        val = -np.log(lam).sum()+nu*U+L0.sum(); w = 1/lam
        dth = np.array([nu*(w@u), w@S[:, 0], w@S[:, 1], w@S[:, 2], w@S[:, 3], 2*(w@S[:, 4]), (w@S[:, 5])*(q-1), w@S[:, 6]])
        x0 = s.pack(th); dc = np.zeros(8); dc[0] = nu*U; dc[1] = L0.sum(); dc[3] = L0@s.m
        for k in (2, 4, 5, 6, 7):
            e = np.zeros(8); e[k] = 1e-4; dc[k] = (s.comp(s.full(x0+e)).sum()-s.comp(s.full(x0-e)).sum())/2e-4
        return val, (dc-dth)[free]
    @staticmethod
    def pack(th): nu, K, c, a, p, D, q, g = th; return np.array([np.log(nu), np.log(K), np.log(c), a, p, np.log(D), np.log(q-1), g])
    @staticmethod
    def full(v): return np.array([np.exp(v[0]), np.exp(v[1]), np.exp(v[2]), v[3], v[4], np.exp(v[5]), 1+np.exp(v[6]), v[7]])
    def unpack(s, v, free): w = s.base.copy(); w[free] = v; return s.full(w)
    def mle(s, th, u, U, free=slice(None), gtol=.05):
        s.base = s.pack(th); r = minimize(s.nll, s.base[free], args=(u, U, free), jac=True, method='L-BFGS-B', options=dict(gtol=gtol, ftol=1e-9, maxiter=80))
        return s.unpack(r.x, free), -r.fun
    def phi(s, th, u_all):
        S = trig(s.t, s.x, s.y, s.m, 0, *th[1:])[:, 0]; return th[0]*u_all/(th[0]*u_all+S)
    def fit(s, th, mode='uniform', h=None, loo=False, free=slice(None), itmax=12):
        """mode='uniform' 或 'kernel'（h 為每顆事件的頻寬）；kernel 依 Zhuang 等（2002）交替：核平滑背景 ↔ 最大概似。"""
        n = len(s.t); one = np.ones(n)/(AREA*(s.T1-s.T0)); th = np.array(th, float)
        if mode == 'uniform':
            th[0] = .4*s.N; th, ll = s.mle(th, one[s.first:], 1., free); ph = s.phi(th, one); u, U = one, 1.
        else:
            th[0] = 1.; ph = np.full(n, .5); W = in_mass(s.x, s.y, h); prev = 9.
            for k in range(itmax):
                for _ in range(8 if k == 0 else 4): u = kde(s.x, s.y, s.x, s.y, ph, h, loo)/(s.T1-s.T0); ph = s.phi(th, u)
                u = kde(s.x, s.y, s.x, s.y, ph, h, loo)/(s.T1-s.T0); U = float(ph@W)
                th, ll = s.mle(th, u[s.first:], U, free); ph = s.phi(th, u); b = ph[s.first:].mean()
                if abs(b-prev) < 5e-4: break
                prev = b
        s.res = dict(theta=dict(zip(NAMES, map(float, th))), lnL=float(ll), background_fraction=float(ph[s.first:].mean()), N=s.N,
                     score_check=float(th[0]*U/s.N), triggered_expected=float(s.comp(th).sum())); s.th, s.ph, s.u, s.U, s.h = th, ph, u, U, h
        return s
def in_mass(x, y, h):
    """常態核落在 S 內的比例（同一個帶號張角公式，徑向 CDF 為 1−exp(−r²/2h²)）。"""
    return _in_gauss(x, y, h, BND[:, 0], BND[:, 1])
@njit(parallel=True, fastmath=True, cache=True)
def _in_gauss(x, y, h, bx, by):
    F = np.zeros(len(x))
    for i in prange(len(x)):
        f = 0.
        for k in range(len(bx)-1):
            ax, ay, cx, cy = bx[k]-x[i], by[k]-y[i], bx[k+1]-x[i], by[k+1]-y[i]
            f += np.arctan2(ax*cy-ay*cx, ax*cx+ay*cy)*(1-np.exp(-((ax+cx)**2+(ay+cy)**2)/(8*h[i]**2)))
        F[i] = abs(f)/(2*np.pi)
    return F
def bandwidth(x, y, k=5, hmin=5.56): return np.maximum(cKDTree(np.c_[x, y]).query(np.c_[x, y], k+1)[0][:, k], hmin)
def catalog(mc, y0=1980, y1=2012):
    c = it.experiment_catalog(); c = c[(c.mb >= mc-1e-6) & (c.year >= y0) & (c.year < y1)].sort_values('t_days'); c = c[it.in_collection_region(c.lon, c.lat)]  # 與兩套件相同：只留多邊形內
    t = c.t_days.to_numpy(float); return c, np.maximum.accumulate(t+np.arange(len(t))*1e-9), c.x_km.to_numpy(float), c.y_km.to_numpy(float), c.mb.to_numpy(float)-(mc-.05)

# ---------------------------------------------------------------- 模擬 ----
from matplotlib.path import Path as MP
POLY = MP(BND)
def simulate(rng, th, beta, start, T1, bg, hist=None, mmax=4.55):
    """分支法：[start, T1] 的背景由 bg(rng, 天數) 給位置；hist=(t,x,y,m) 為已知歷史，只當親代。回傳 S 內事件 (t,x,y,m,是否背景)。"""
    nu, K, c, a, p, D, q, g = th; X = bg(rng, T1-start); n = len(X); mag = lambda k: -np.log1p(-rng.random(k)*(1-np.exp(-beta*mmax)))/beta; e = 1-p
    gen = [rng.uniform(start, T1, n), X[:, 0], X[:, 1], mag(n)]; keep = [np.c_[tuple(gen)+(np.ones(n),)]]; total = n
    if hist is not None: gen = [np.r_[u, v] for u, v in zip(gen, hist)]
    while len(gen[0]):
        lo, hi = np.maximum(start-gen[0], 0)+c, T1-gen[0]+c; k = rng.poisson(K*np.exp(a*gen[3])*H(lo, hi, p)); i = np.repeat(np.arange(len(k)), k); m = len(i); total += m
        if total > 300000: return None
        u = rng.random(m); tt = gen[0][i]-c+(lo[i]*(hi[i]/lo[i])**u if abs(e) < 1e-9 else (lo[i]**e+u*(hi[i]**e-lo[i]**e))**(1/e))
        r = np.sqrt(D*D*np.exp(g*gen[3][i])*((1-rng.random(m))**(1/(1-q))-1)); f = rng.random(m)*2*np.pi
        gen = [tt, gen[1][i]+r*np.cos(f), gen[2][i]+r*np.sin(f), mag(m)]; keep.append(np.c_[tuple(gen)+(np.zeros(m),)])
    E = np.vstack(keep); E = E[POLY.contains_points(E[:, 1:3])]; return E[np.argsort(E[:, 0])]
def uniform_bg(rate):
    lo, hi = BND.min(0), BND.max(0)
    def f(rng, days):
        n = rng.poisson(rate*days); X = np.empty((0, 2))
        while len(X) < n: Z = rng.uniform(lo, hi, (4*n, 2)); X = np.vstack([X, Z[POLY.contains_points(Z)]])
        return X[:n]
    return f
def kernel_bg(rate, x, y, w, h):
    pr = w/w.sum()
    def f(rng, days):
        n = rng.poisson(rate*days); X = np.empty((0, 2))
        while len(X) < n: i = rng.choice(len(pr), 2*n, p=pr); Z = np.c_[x[i], y[i]]+rng.normal(size=(2*n, 2))*h[i, None]; X = np.vstack([X, Z[POLY.contains_points(Z)]])
        return X[:n]
    return f

T0, T1 = it.year_start_days(1990), it.year_start_days(2012); START = [1., .04, .02, 1.3, 1.1, 1.6, 1.6, .4]
def store(k=None, v=None):
    """result.json 逐筆存檔，可中斷續跑。"""
    f = OUT/'result.json'; R = json.loads(f.read_text()) if f.exists() else {}
    if k: R[k] = v; f.write_text(json.dumps(R, indent=1)); msg = f'{k:34s} {json.dumps(v)}'; open(OUT/'run.log', 'a').write(msg+'\n'); print(msg[:330], flush=True)
    return R
def refit(name, mc, mode, h, loo=False, poly=True, th=START, free=slice(None)):
    """結果已有就跳過。"""
    k = f'{name}_mc{mc}'; R = store()
    if k not in R: t0 = time.time(); c, t, x, y, m = catalog(mc); e = Etas(t, x, y, m, T0, T1, poly).fit(th, mode, bandwidth(x, y) if h == 'adaptive' else None if h is None else np.full(len(t), float(h)), loo, free); R = store(k, dict(e.res, seconds=round(time.time()-t0, 1)))
    return np.array([R[k]['theta'][n] for n in NAMES])
def restore(name, mc):
    """由存下的 θ 重建 φ 與 u（固定 θ 時只剩不動點迭代）。"""
    c, t, x, y, m = catalog(mc); e = Etas(t, x, y, m, T0, T1); r = store()[f'{name}_mc{mc}']; e.th = np.array([r['theta'][n] for n in NAMES]); one = np.ones(len(t))/(AREA*(T1-T0)); e.h = bandwidth(x, y)
    if name == 'uniform': e.u, e.U = one, 1.; e.ph = e.phi(e.th, one)
    else:
        S = trig(t, x, y, m, 0, *e.th[1:])[:, 0]; e.ph = np.full(len(t), .5)
        for _ in range(60): e.u = kde(x, y, x, y, e.ph, e.h, name.endswith('loo'))/(T1-T0); e.ph = e.th[0]*e.u/(e.th[0]*e.u+S)
        e.U = float(e.ph@in_mass(x, y, e.h))
    assert abs(e.ph[e.first:].mean()-r['background_fraction']) < 2e-3, (e.ph[e.first:].mean(), r['background_fraction'])
    return e
def sweep(mc='3.0'):
    """真實目錄：只切換背景。M≥3.0 做頻寬掃描，M≥3.5 另做固定觸發參數的對照。"""
    mc = float(mc); un = refit('uniform', mc, 'uniform', None); refit('uniform_plane', mc, 'uniform', None, poly=False); refit('adaptive', mc, 'kernel', 'adaptive'); refit('adaptive_loo', mc, 'kernel', 'adaptive', True)
    for h in (200, 100, 50, 20, 10, 5): refit(f'fixed_{h}', mc, 'kernel', h)
    if mc == 3.5: refit('adaptive_fixedtheta', mc, 'kernel', 'adaptive', th=un, free=np.array([0])); refit('adaptive_onlyK', mc, 'kernel', 'adaptive', th=un, free=np.array([0, 1]))
def synthetic(kind='variable', seeds='4'):
    """合成目錄：真值已知，背景一次不均勻、一次均勻；兩種背景假設各擬合一次。variable 另在大震後依 Mc(t)=M−3.8−log10(t) 刪除事件再擬合。"""
    f = restore('adaptive', 3.5); rate = f.th[0]*f.U/(T1-T0); beta = 1/(f.m[f.first:].mean()); bg = kernel_bg(rate, f.x, f.y, f.ph, f.h) if kind == 'variable' else uniform_bg(rate)
    if 'synthetic_truth' not in store(): store('synthetic_truth', dict(theta=dict(zip(NAMES, map(float, f.th))), beta=float(beta), rate=float(rate)))
    for seed in range(int(seeds)):
        if f'syn_{kind}_{seed}' in store(): continue
        rng = np.random.default_rng(600+seed); E = None
        while E is None: E = simulate(rng, f.th, beta, it.year_start_days(1970), T1, bg)
        E = E[E[:, 0] >= it.year_start_days(1980)]; row = dict(n=int((E[:, 0] >= T0).sum()), truth=float(E[E[:, 0] >= T0, 4].mean())); sets = [('full', E, ('uniform', 'adaptive', 'adaptive_loo'))]
        if kind == 'variable':
            gone = np.zeros(len(E), bool)
            for i in np.flatnonzero(E[:, 3] >= 1.5):
                dt = E[:, 0]-E[i, 0]; near = (dt > 0) & (dt < 30) & (np.hypot(E[:, 1]-E[i, 1], E[:, 2]-E[i, 2]) < 50); gone |= near & (E[:, 3] < E[i, 3]-3.8-np.log10(np.where(near, dt, 1.)))
            row['stai_removed'] = int(gone.sum()); sets.append(('stai', E[~gone], ('adaptive',)))
        for lab, Z, names in sets:
            for name in names: e = Etas(*Z[:, :4].T, T0, T1).fit(START, 'uniform' if name == 'uniform' else 'kernel', bandwidth(Z[:, 1], Z[:, 2]), name.endswith('loo')); row[f'{lab}_{name}'] = dict(e.res['theta'], bg=e.res['background_fraction'], lnL=e.res['lnL'])
        store(f'syn_{kind}_{seed}', row)
def contours():
    """概似等高線（M≥3.5，變動背景與其餘參數固定在估計值）"""
    f = restore('adaptive', 3.5); v0 = f.pack(f.th); f.base = v0; con = {}; n = 21
    for (i, wi), (k, wk) in (((2, .9), (4, .1)), ((1, .35), (3, .3)), ((5, .35), (6, .45)), ((5, .35), (7, .5))):
        A, B = v0[i]+np.linspace(-wi, wi, n), v0[k]+np.linspace(-wk, wk, n); Z = np.zeros((n, n))
        for ia, av in enumerate(A):
            for ib, bv in enumerate(B):
                v = v0.copy(); v[i], v[k] = av, bv; w = f.full(v); S = trig(f.t, f.x, f.y, f.m, f.first, *w[1:])[f.first:, 0]; Z[ib, ia] = np.log(w[0]*f.u[f.first:]+S).sum()-w[0]*f.U-f.comp(w).sum()
        con[f'{NAMES[i]}|{NAMES[k]}'] = dict(x=[float(f.full(np.where(np.arange(8) == i, av, v0))[i]) for av in A], y=[float(f.full(np.where(np.arange(8) == k, bv, v0))[k]) for bv in B], z=(Z-Z.max()).round(3).tolist())
    (OUT/'contours.json').write_text(json.dumps(con)); print({k: np.array(v['z']).min() for k, v in con.items()})
def diagnose(nsim='100'):
    """M≥3.0：時間變換，以及由擬合參數模擬整個主期（歷史取 1980–1989）。"""
    cells = it.testing_cells(); yr = np.array([it.year_start_days(k) for k in range(1990, 2013)]); diag = {}
    def stat(t, x, y): q = it.cell_of(x, y, cells); h = np.histogram(t, yr)[0]; return [len(t), len(np.unique(q[q >= 0])), float(h.max()/len(t)), float(h.min())]
    for name in ('uniform', 'adaptive'):
        f = restore(name, 3.0); nu, K, c, a, p, D, q, g = f.th; w = K*np.exp(a*f.m)*inside(f.x, f.y, f.m, BND[:, 0], BND[:, 1], D, q, g); tj = f.t[f.first:]
        if name == 'adaptive': np.savez(OUT/'phi.npz', t=f.t, x=f.x, y=f.y, m=f.m, adaptive=f.ph, uniform=un.ph, u=f.u, h=f.h, first=f.first)
        else: un = f
        tr = np.array([nu*f.U*(tt-T0)/(T1-T0)+(w[:n]*H(np.maximum(T0-f.t[:n], 0)+c, tt-f.t[:n]+c, p)).sum() for tt, n in zip(tj, range(f.first, len(f.t)))])
        gap = np.diff(np.r_[0, tr]); z = np.sort(1-np.exp(-gap)); n = len(gap); ks = float(np.max(np.abs(z-(np.arange(n)+.5)/n))+.5/n); count = float(np.max(np.abs(tr-np.arange(1, n+1))))
        bg = uniform_bg(nu*f.U/(T1-T0)) if name == 'uniform' else kernel_bg(nu*f.U/(T1-T0), f.x, f.y, f.ph, f.h); rng = np.random.default_rng(66); hist = [v[:f.first] for v in (f.t, f.x, f.y, f.m)]; beta = 1/f.m[f.first:].mean(); sims = []
        for _ in range(int(nsim)): E = simulate(rng, f.th, beta, T0, T1, bg, hist); sims.append(None if E is None else stat(*E[:, :3].T))
        diag[name] = dict(ks=ks, max_count_gap=count, tau=tr[::25].round(2).tolist(), index=list(range(1, n+1, 25)), t=tj[::25].round(1).tolist(), observed=stat(tj, f.x[f.first:], f.y[f.first:]), sims=sims, beta=float(beta))
        S = [v for v in sims if v]; print(name, ks, count, diag[name]['observed'], len(S), np.percentile(S, [2.5, 50, 97.5], axis=0).round(3).tolist(), flush=True)
    (OUT/'diag.json').write_text(json.dumps(diag))

def em_variants():
    """解釋 lmizrahi 的均勻背景結果為何高於完整最大概似：限距離的配對，加上兩種 M 步。"""
    c, t, x, y, m = catalog(3.0); T0, T1 = it.year_start_days(1990), it.year_start_days(2012); n = len(t); j0 = int(np.searchsorted(t, T0)); N = n-j0; AT = AREA*(T1-T0)
    near = (100*10**(.59*(m+2.95)-2.44))**2; J, I = [], []          # 套件：斜滑斷層地下破裂長度 × 100
    for j in range(j0, n): k = np.flatnonzero((x[:j]-x[j])**2+(y[:j]-y[j])**2 <= near[:j]); I.append(k); J.append(np.full(len(k), j))
    J, I = np.concatenate(J), np.concatenate(I); tau, r2, mi = t[J]-t[I], (x[J]-x[I])**2+(y[J]-y[I])**2, m[I]; R = dict(pairs=len(J))
    for name in ('full_normalised', 'exact'):
        v = np.array([np.log(.04), 1.3, np.log(.02), 1.15, np.log(1.6), np.log(.6), .4]); nu = .3*N
        def terms(v):
            lk, a, lc, p, lD, lq, g = v; c_, q = np.exp(lc), 1+np.exp(lq); ls = 2*lD+g*mi; z = r2*np.exp(-ls)
            return lk+a*mi-p*np.log(tau+c_)+np.log((q-1)/np.pi)-ls-q*np.log1p(z), c_, q, z
        for step in range(60):
            g0 = np.exp(terms(v)[0]); lam = nu/AT+np.bincount(J-j0, g0, N); w = g0/lam[J-j0]; phi = nu/AT/lam; lh = np.bincount(I, w, n)
            def Q(v):
                f, c_, q, z = terms(v); lk, a, _, p, lD, lq, g = v; L0 = np.exp(lk+a*m)*G(t, T0, T1, c_, p); W = w.sum(); ds = -1+q*z/(1+z); lt = np.log(tau+c_)
                comp = lambda lc, p: (np.exp(lk+a*m)*G(t, T0, T1, np.exp(lc), p)).sum()-(lh@np.log(G(t, T0, T1, np.exp(lc), p)*(p-1)*np.exp(lc*(p-1))) if name == 'full_normalised' else 0)
                val = -(w@f)+comp(v[2], p); e = 1e-5
                grad = np.array([-W+L0.sum(), -(w@mi)+L0@m, (w@(p*c_/(tau+c_)))+(comp(v[2]+e, p)-comp(v[2]-e, p))/2/e, (w@lt)+(comp(v[2], p+e)-comp(v[2], p-e))/2/e,
                                 -2*(w@ds), -(w@(1/(q-1)-np.log1p(z)))*(q-1), -(w@(ds*mi))])
                return val, grad
            bd = [(None, None)]*3+[(1.0005 if name == 'full_normalised' else .7, 2)]+[(None, None)]*3
            z = minimize(Q, v, jac=True, method='L-BFGS-B', bounds=bd, options=dict(maxiter=15)).x; d = abs(z-v).max()+abs(phi.sum()/nu-1); v, nu = z, phi.sum()
            if d < 1e-3: break
        R[name] = dict(background_fraction=float(nu/N), steps=step+1, KB=float(np.exp(v[0])), alpha=float(v[1]), c=float(np.exp(v[2])), p=float(v[3]), D=float(np.exp(v[4])), q=float(1+np.exp(v[5])), gamma=float(v[6]))
        print(name, R[name], flush=True)
    (OUT/'em_variants.json').write_text(json.dumps(R, indent=1))
def build():
    """讀各實驗與兩套件輸出，算頁面用的數字與圖資料。"""
    R = store(); rd = lambda f: json.loads((OUT/f).read_text()); X = ROOT/'data/cache/experiments'; r3 = lambda v: [float(f'{z:.4g}') for z in np.asarray(v, float)]
    keep = lambda r: dict({k: float(f'{v:.6g}') for k, v in r['theta'].items()}, bg=round(r['background_fraction'], 5), lnL=round(r['lnL'], 2), N=r['N'], score=round(r['score_check'], 5))
    out = dict(area=AREA, fits={k: keep(v) for k, v in R.items() if 'theta' in v and 'lnL' in v}, truth=R['synthetic_truth'], synthetic={k: [R[f'syn_{k}_{i}'] for i in range(4)] for k in ('variable', 'uniform')}, contours=rd('contours.json'), em_variants=rd('em_variants.json'))
    beta = {'3.0': None, '3.5': None}
    for mc in (3.0, 3.5): c, t, x, y, m = catalog(mc); beta[str(mc)] = float(1/m[t >= T0].mean())
    out['beta'] = beta
    # 有限窗分支比（GR 平均到無上限）；p<=1 時無限窗發散
    Ts = np.r_[np.logspace(-3, 9, 61)]; nT = lambda f, b, T: f['KB']*H(f['c'], T+f['c'], f['p'])*b/(b-f['alpha'])
    B = dict(KB=.029, c=.004, p=1.042, alpha=1.12, q=1.5, D=1.04, gamma=.45); bB = 1.08*np.log(10); out['nT'] = dict(T=r3(Ts), sup=r3([nT(B, bB, T) for T in Ts]))
    for k in ('uniform', 'adaptive'): f = out['fits'][f'{k}_mc3.0']; out['nT'][k] = r3([nT(f, beta['3.0'], T) for T in Ts]); f['n1'], f['n91'], f['n8035'] = [float(nT(f, beta['3.0'], T)) for T in (1, 91.31, 8035)]
    # 表 3 的參數配上真實學習期目錄：期望觸發數／事件數
    c = it.experiment_catalog(); L = c[(c.period == 'learning') & (c.mb >= 2.5)]; T0L, T1L = T0, T1
    ex = lambda S: float((B['KB']*np.exp(B['alpha']*(S.mb-2.5))*G(S.t_days.to_numpy(), T0L, T1L, B['c'], B['p'])).sum())
    out['sup_check'] = dict(N=len(L), expected=ex(L), share=ex(L)/len(L), mean_multiplier=float(np.exp(B['alpha']*(L.mb-2.5)).mean()))
    # 套件輸出
    pk = {}
    for k in ('free', 'omori'):
        q = json.loads((X/f'etas_italy_mizrahi/{k}/summary.json').read_text()); t = q['theta']; rho, w, ltau = t['rho'], t['omega'], t['log10_tau']; d, c_ = 10**t['log10_d'], 10**t['log10_c']; KB = 10**t['log10_k0']*np.pi/rho*d**-rho; tau = 10**ltau
        frac = lambda T: quad(lambda s: KB*np.exp(s*(-w))*np.exp((c_-np.exp(s))/tau), np.log(c_), np.log(T+c_), limit=300)[0]   # τ 截尾；s=ln(t+c)
        pk[f'lm_{k}'] = dict(KB=KB, c=c_, p=1+w, alpha=t['a']-rho*t['gamma'], D=d**.5, q=1+rho, gamma=t['gamma'], tau_years=tau/365.25, bg=q['n_hat']/6005, share={str(T): frac(T)*beta['3.0']/(beta['3.0']-t['a']+rho*t['gamma']) for T in (1, 91.31, 8035, 36525, 365250)})
    for h in (20, 50): q = json.loads((OUT/f'mizrahi_kernel/h{h}.json').read_text()); pk[f'lm_h{h}'] = dict(bg=q['background_fraction'], n=q['branching_ratio'])
    for mc in ('3.0', '3.5'):
        f = X/f'etas_italy_R_mc{mc}/probs.csv'; pr = pd.read_csv(f); pk[f'R_{mc}'] = dict(bg=float(1-pr.prob[pr.target].mean()), N=int(pr.target.sum()), bg_all=float(1-pr.prob.mean()), N_all=len(pr))
    out['packages'] = pk
    # 每顆事件在兩種背景下的機率
    z = np.load(OUT/'phi.npz'); j = np.arange(len(z['t'])) >= z['first']; dphi = z['adaptive']-z['uniform']; big = j & (z['m'] >= .5)
    c3 = catalog(3.0)[0]; out['events'] = dict(lon=c3.lon.to_numpy()[big].round(3).tolist(), lat=c3.lat.to_numpy()[big].round(3).tolist(), m=c3.mb.to_numpy()[big].round(1).tolist(), date=c3.time.dt.strftime('%Y-%m-%d').to_numpy()[big].tolist(), u=z['uniform'][big].round(3).tolist(), a=z['adaptive'][big].round(3).tolist())
    out['phi'] = dict(moved=float((dphi[j] > .5).mean()), lost=float((dphi[j] < -.5).mean()), mid_u=float(((z['uniform'][j] > .1) & (z['uniform'][j] < .9)).mean()), mid_a=float(((z['adaptive'][j] > .1) & (z['adaptive'][j] < .9)).mean()), hist_u=np.histogram(z['uniform'][j], np.linspace(0, 1, 21))[0].tolist(), hist_a=np.histogram(z['adaptive'][j], np.linspace(0, 1, 21))[0].tolist())
    rel = z['u'][j]*(T1-T0)*AREA/float(z['adaptive']@in_mass(z['x'], z['y'], z['h'])); out['phi']['density_ratio'] = np.percentile(rel, [5, 25, 50, 75, 95]).round(3).tolist()
    ns = lambda f, M, T, m0: f['KB']*np.exp(f['alpha']*(M-m0))*H(f['c'], T+f['c'], f['p'])   # 固定親代規模的直接子代數
    out['parent'] = {k: {f'{M}|{T}': float(ns(out['fits'][f'{k}_mc3.0'], M, T, 2.95)) for M in (3., 6.2) for T in (1, 7, 91.31)} for k in ('uniform', 'adaptive')}
    out['stai_ratio'] = {f'{M}|{T}': [ns(r['stai_adaptive'], M, T, 3.45)/ns(r['full_adaptive'], M, T, 3.45) for r in out['synthetic']['variable']] for M in (5., 6.) for T in (1, 30)}
    # 診斷
    dg = rd('diag.json')
    for k, v in dg.items(): S = np.array([w for w in v.pop('sims') if w], float); v['sim_q'] = np.percentile(S, [2.5, 50, 97.5], axis=0).round(4).tolist(); v['nsim'] = len(S)
    out['diag'] = dg
    # 計算量與截斷
    n = len(c3); out['cost'] = dict(n=n, pairs=int(sum(range(int(z['first']), n))), cut_pairs=out['em_variants']['pairs'])
    (ROOT/'book/_data/p06.json').write_text(json.dumps(out, ensure_ascii=False, default=float)); print((ROOT/'book/_data/p06.json').stat().st_size//1024, 'KB')
    for k in ('beta', 'sup_check', 'packages', 'phi', 'cost', 'em_variants'): print(k, json.dumps(out[k], default=float)[:1500])
    print({k: (v['bg'], v['lnL'], v['alpha'], v['p'], v.get('n1'), v.get('n91'), v.get('n8035')) for k, v in out['fits'].items()}); print({k: [v['ks'], v['max_count_gap'], v['observed'], v['sim_q'], v['nsim']] for k, v in dg.items()})
if __name__ == '__main__': globals()[sys.argv[1] if len(sys.argv) > 1 else 'build'](*sys.argv[2:])
