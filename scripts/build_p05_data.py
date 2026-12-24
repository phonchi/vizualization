"""第 5 頁（叢集律與條件強度）用到的數字與圖資料 → book/_data/p05.json。

以 PYTHONPATH=. data/cache/research_env/venv/bin/python 執行，約 1–2 分鐘；全部亂數種子固定。
資料：HORUS，收集區 S、深度 ≤ 40 km、取整規模；序列以參考主震為圓心、半徑 30 km。
"""
from pathlib import Path
import json, sys, time
import numpy as np
import statsmodels.api as sm
from numba import njit
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.stats import kstest, ks_2samp
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from gdms_toolkit import italy as it
import pandas as pd
cat = it.experiment_catalog(); out = {}; began = time.time()
MAIN = {'Amatrice': '2016-08-24', 'LAquila': '2009-04-06', 'Emilia': '2012-05-20', 'Norcia': '2016-10-30'}
def sequence(day, mc, R=30):
    d = pd.Timestamp(day); c = cat[(cat.time >= d) & (cat.time < d + pd.Timedelta(days=1))]; m = c.loc[c.mw.idxmax()]
    tau = ((cat.time - m.time).dt.total_seconds() / 86400).to_numpy()
    k = (np.hypot(cat.x_km - m.x_km, cat.y_km - m.y_km) <= R) & (cat.mb >= mc)
    return m, tau[k], cat.mb.to_numpy()[k]

# ---------------------------------------------------------------- Omori 工具
def integ(a, b, c, p):
    L = np.log((b + c) / (a + c)); x = (1 - p) * L
    return (a + c) ** (1 - p) * L * (np.expm1(x) / x if abs(x) > 1e-12 else 1.0)
def prof(t, S, T, c, p): return len(t) * np.log(len(t) / integ(S, T, c, p)) - p * np.log(t + c).sum() - len(t)
def fit(t, S, T, lo=1e-5, hi=100., starts=((.01, 1.), (.3, 1.3))):
    f = lambda z: -prof(t, S, T, np.exp(z[0]), z[1])
    r = min((minimize(f, [np.log(c), p], method='L-BFGS-B', bounds=[(np.log(lo), np.log(hi)), (.2, 5)]) for c, p in starts), key=lambda r: r.fun)
    c, p = np.exp(r.x[0]), r.x[1]
    return dict(N=len(t), K=len(t) / integ(S, T, c, p), c=c, p=p, lnL=-r.fun, edge=bool(c < 1.01 * lo or c > .99 * hi or p > 4.99))
def c_interval(t, S, T, r, lo=1e-5, hi=1000.):
    """c 的剖面概似 95% 界線（下降 1.92），對每個 c 連續最佳化 p；某一側到搜尋邊界仍未下降 1.92 時回傳 None。"""
    g = lambda u: -minimize_scalar(lambda p: -prof(t, S, T, np.exp(u), p), bounds=(.2, 30), method='bounded', options=dict(xatol=1e-7)).fun - r['lnL'] + 1.92
    mid = np.log(r['c']); a, b = np.log(lo), np.log(hi)
    return [float(np.exp(brentq(g, a, mid))) if g(a) < 0 < g(mid) else None, float(np.exp(brentq(g, mid, b))) if g(b) < 0 < g(mid) else None]
def fisher(K, c, p, S, T):
    u = np.linspace(np.log(S + c), np.log(T + c), 20001); s = np.exp(u); lam = K * s ** -p
    g = np.array([np.full_like(s, 1 / K), -p / s, -np.log(s)])
    return np.array([[np.trapezoid(a * b * lam * s, u) for b in g] for a in g])

# ---- 1 動機：Amatrice 前後的率與計數
m0, tau, mag = sequence(MAIN['Amatrice'], 3.0)
after = np.sort(tau[(tau > 0)])
d10 = np.histogram(after, np.arange(11))[0]; pre = int(((tau < 0) & (tau >= -365)).sum())
out['motive'] = dict(time=str(m0.time)[:19], mw=float(m0.mw), pre365=pre, first_hour=int((after <= 1/24).sum()), daily=d10.tolist(),
    mean=d10.mean(), var=d10.var(ddof=1), T_days=float(m0.t_days), hourly=np.histogram(after, np.arange(25) / 24)[0].tolist(),
    long_tau=tau[(tau > -365) & (tau <= 365)].round(5).tolist(), long_mag=mag[(tau > -365) & (tau <= 365)].tolist(),
    calm_rate=pre / 365, mtot=int(((tau > 0) & (tau <= 60)).sum()))
print('motive', {k: v for k, v in out['motive'].items() if 'long' not in k})

# ---- 2 Omori–Utsu：主例、標準誤、概似曲面
t60 = after[after <= 60]; f = fit(t60, 0, 60); J = fisher(f['K'], f['c'], f['p'], 0, 60); C = np.linalg.inv(J); se = np.sqrt(np.diag(C))
f.update(seK=se[0], sec=se[1], sep=se[2], cor=(C / np.outer(se, se)).tolist(), times=t60.round(6).tolist())
lc, pp = np.linspace(-3, -.4, 53), np.linspace(.78, 1.16, 58)
f['surface'] = dict(log10c=lc.tolist(), p=pp.tolist(), Z=[[round(prof(t60, 0, 60, 10 ** a, b) - f['lnL'], 4) for a in lc] for b in pp])
pc = [max(prof(t60, 0, 60, 10 ** a, b) for b in np.linspace(.7, 1.4, 141)) - f['lnL'] for a in lc]; f['profile_c'] = [round(v, 4) for v in pc]
f['c95'] = c_interval(t60, 0, 60, f)
out['omori'] = f; print({k: v for k, v in f.items() if k not in ('times', 'surface', 'profile_c')})

# ---- 3 不同門檻、不同起點、不同序列
rows = []
for name, day in MAIN.items():
    for mc in (3.0, 3.5, 4.0):
        _, a, _ = sequence(day, mc); a = np.sort(a[(a > 0) & (a <= 60)]); r = fit(a, 0, 60); s = np.sqrt(np.diag(np.linalg.inv(fisher(r['K'], r['c'], r['p'], 0, 60))))
        rows.append(dict(r, name=name, mc=mc, S=0, seK=s[0], sec=s[1], sep=s[2]))
for S in (.02, .1, .5, 1.):
    a = t60[t60 > S]; r = fit(a, S, 60)
    rows.append(dict(r, name='Amatrice', mc=3.0, S=S, c95=c_interval(a, S, 60, r)))
_, a, _ = sequence(MAIN['Emilia'], 3.0); a = np.sort(a[(a > .1) & (a <= 60)]); rows.append(dict(fit(a, .1, 60, hi=1000.), name='Emilia', mc=3.0, S=.1))
out['table'] = rows
for r in rows: print(r['name'], r['mc'], r['S'], 'N', r['N'], 'K %.2f c %.4f p %.3f' % (r['K'], r['c'], r['p']), [round(r[k], 4) for k in ('seK', 'sec', 'sep') if k in r], r.get('c95'), r['edge'])

# ---- 4 合成：短期不完整把 c 變大
rng = np.random.default_rng(505); inc = []
c0, p0, K0 = .002, 1.05, 45.; lamT = K0 * integ(0, 60, c0, p0)
def omori_sample(n, c, p, T): L = np.log((T + c) / c); u = rng.random(n); x = (1 - p) * L; return c * np.expm1(np.log1p(u * np.expm1(x)) / (1 - p))
res = {k: [] for k in ('full3.0', 'full3.5', 'full4.0', 'cut3.0', 'cut3.5', 'cut4.0')}
for _ in range(200):
    n = rng.poisson(lamT); s = np.sort(omori_sample(n, c0, p0, 60)); mm = 3 + rng.exponential(1 / np.log(10), n)
    seen = mm >= 6.2 - 4.5 - .75 * np.log10(np.maximum(s, 1e-9))
    for cut in (3., 3.5, 4.):
        for tag, k in (('full', mm >= cut), ('cut', (mm >= cut) & seen)):
            if k.sum() > 10: r = fit(s[k], 0, 60); res[f'{tag}{cut}'].append((r['c'], r['p'], k.sum()))
out['incomplete'] = dict(c=c0, p=p0, K=K0, expected=lamT, G=4.5, H=.75, M=6.2,
    result={k: dict(c=np.percentile([v[0] for v in V], [16, 50, 84]).tolist(), p=np.percentile([v[1] for v in V], [16, 50, 84]).tolist(), N=float(np.mean([v[2] for v in V]))) for k, V in res.items()})
print('incomplete', json.dumps(out['incomplete']['result']))

# ---- 5 log–log 最小平方與 MLE 的比較（真值已知）
Kt, ct, pt = 36.8, .02, 1.1; Lt = Kt * integ(0, 60, ct, pt); est = {k: [] for k in ('mle', 'daily', 'daily_plus', 'logbin', 'cum')}
edges = np.geomspace(.1, 60, 16); days = np.arange(1, 61)
for _ in range(400):
    s = np.sort(omori_sample(rng.poisson(Lt), ct, pt, 60)); est['mle'].append(fit(s, 0, 60)['p'])
    h = np.histogram(s, np.arange(61))[0]; k = h > 0; x = np.log10(days - .5)
    est['daily'].append(-np.polyfit(x[k], np.log10(h[k]), 1)[0]); est['daily_plus'].append(-np.polyfit(x, np.log10(h + 1), 1)[0])
    h = np.histogram(s, edges)[0]; k = h > 0; est['logbin'].append(-np.polyfit(np.log10(np.sqrt(edges[1:] * edges[:-1]))[k], np.log10((h / np.diff(edges))[k]), 1)[0])
    k = s > 1; est['cum'].append(1 - np.polyfit(np.log10(s[k]), np.log10(np.arange(1, len(s) + 1)[k]), 1)[0])
out['lsq'] = dict(K=Kt, c=ct, p=pt, expected=Lt, q={k: np.percentile(v, [2.5, 16, 50, 84, 97.5]).tolist() for k, v in est.items()}, mean={k: float(np.mean(v)) for k, v in est.items()}, sd={k: float(np.std(v)) for k, v in est.items()})
h = d10; full = np.histogram(t60, np.arange(61))[0]; k = full > 0
out['lsq']['amatrice'] = dict(daily=float(-np.polyfit(np.log10(days - .5)[k], np.log10(full[k]), 1)[0]), zero_days=int((~k).sum()))
print('lsq', out['lsq'])

# ---- 6 產能律與最大餘震（30 km、30 天、M≥2.5，1990–2021）
c25 = cat[(cat.year >= 1989) & (cat.mb >= 2.5)].reset_index(drop=True); t, x, y, m = (c25[k].to_numpy(float) for k in ('t_days', 'x_km', 'y_km', 'mb')); q = []
for i in np.where((m >= 4) & (c25.year >= 1990) & (t < t.max() - 30))[0]:
    d = np.hypot(x - x[i], y - y[i])
    if ((d <= 100) & (t < t[i]) & (t > t[i] - 365) & (m >= m[i])).any(): continue
    w = (d <= 30) & (t > t[i]) & (t <= t[i] + 30); q.append((m[i], int(w.sum()), m[w].max() if w.any() else None, str(c25.time[i])[:10]))
n_all = len(q); larger = [v for v in q if v[2] is not None and v[2] > v[0]]; keep = [v for v in q if v not in larger]
M, n = np.array([v[0] for v in keep]), np.array([v[1] for v in keep]); X = sm.add_constant(M - 4)
po = sm.GLM(n, X, family=sm.families.Poisson()).fit(); nb = sm.NegativeBinomial(n, X).fit(disp=0)
dm = np.array([v[0] - v[2] for v in keep if v[2] is not None and v[0] >= 5]); bins = [3.95, 4.25, 4.55, 4.95, 5.45, 7]
out['productivity'] = dict(n_main=n_all, n_larger=len(larger), larger=[(v[3], v[0], v[2]) for v in larger], n=len(keep), M=M.tolist(), count=n.tolist(), day=[v[3] for v in keep],
    group=[dict(lo=a, hi=b, N=int(k.sum()), mm=float(M[k].mean()), mean=float(n[k].mean()), median=float(np.median(n[k])), var=float(n[k].var(ddof=1)), zero=int((n[k] == 0).sum()), max=int(n[k].max())) for a, b in zip(bins, bins[1:]) for k in [(M > a) & (M <= b)]],
    poisson=dict(b0=po.params[0], alpha=po.params[1], se=po.bse[1], disp=po.pearson_chi2 / po.df_resid), nb=dict(b0=nb.params[0], alpha=nb.params[1], se=nb.bse[1], phi=nb.params[2]),
    dm=dict(values=dm.round(1).tolist(), n=len(dm), none=int(((M >= 5) & (n == 0)).sum()), mean=dm.mean(), sd=dm.std(ddof=1), median=float(np.median(dm))))
print({k: v for k, v in out['productivity'].items() if k not in ('M', 'count', 'day')})

# ---- 7 序列模型比較：Amatrice 起 200 天，含 Visso 與 Norcia
@njit
def hawkes(par, t, m, T, kind, main):
    """回傳 lnL、事件處累積 Λ。kind 0 指數、1 冪次；main=1：只有 main 標記的事件是來源。par=(mu,A,c,p,alpha)。"""
    mu, A, c, p, al = par; n = len(t); ll = 0.; comp = np.empty(n + 1)
    for i in range(1, n + 1):
        end = t[i] if i < n else T; lam = mu; cu = mu * end
        for j in range(i):
            if not main[j]: continue
            d = end - t[j]; w = A * np.exp(al * (m[j] - 3.0))
            if kind == 0: lam += w * np.exp(-d / c); cu += w * c * -np.expm1(-d / c)
            else:
                lam += w * (d + c) ** -p; L = np.log1p(d / c); z = (1 - p) * L
                cu += w * c ** (1 - p) * L * (np.expm1(z) / z if abs(z) > 1e-12 else 1.)
        if i < n: ll += np.log(lam)
        comp[i] = cu
    comp[0] = 0; return ll - comp[n], comp
k = (tau >= 0) & (tau <= 200); o = np.argsort(tau[k]); ts, ms = tau[k][o], mag[k][o]; T = 200.; N = len(ts) - 1
allon, first = np.ones(len(ts), bool), np.arange(len(ts)) == 0; big = ms >= 5.5; big[0] = True
def run(name, free, x0, kind, main, build):
    f = lambda z: -hawkes(np.array(build(z)), ts, ms, T, kind, main)[0]
    r = min((minimize(f, np.array(s, float), method='Nelder-Mead', options=dict(maxiter=6000, maxfev=6000, xatol=1e-5, fatol=1e-6, adaptive=True)) for s in x0), key=lambda r: r.fun)
    par = np.array(build(r.x)); ll, comp = hawkes(par, ts, ms, T, kind, main); g = np.diff(comp)[:N]; kt = kstest(g, 'expon')
    u = 1 - np.exp(-g); row = dict(k=free, lnL=ll, AIC=-2 * ll + 2 * free, par=par.tolist(), ks=kt.statistic, comp=comp[:-1].round(7).tolist(), ac1=float(np.corrcoef(u[1:], u[:-1])[0, 1]))
    print(name, {a: b for a, b in row.items() if a != 'comp'}); return row
e = np.exp; M7 = {}
row = dict(k=1, lnL=N * np.log(N / T) - N, par=[N / T]); row['AIC'] = -2 * row['lnL'] + 2; M7['poisson'] = row
M7['omori1'] = run('omori1', 3, [[3.5, -4, 1.], [3.5, -1, .5]], 1, first, lambda z: (0., e(z[0]), e(z[1]), z[2], 0.))
M7['omori_big'] = run('omori_big', 5, [[0, -1, -3, 1., 1.5], [-2, 0, -4, 1.1, 1.]], 1, big, lambda z: (e(z[0]), e(z[1]), e(z[2]), z[3], z[4]))
M7['hawkes_exp'] = run('hawkes_exp', 3, [[0, 0, -1], [-1, 2, -3], [-1, -2, 2]], 0, allon, lambda z: (e(z[0]), e(z[1]), e(z[2]), 0., 0.))
M7['hawkes_pow'] = run('hawkes_pow', 4, [[0, -2, -3, 1.1], [-1, -1, -5, 1.]], 1, allon, lambda z: (e(z[0]), e(z[1]), e(z[2]), z[3], 0.))
M7['etas'] = run('etas', 5, [[0, -3, -3, 1.1, 1.5], [-1, -4, -4, 1., 2.]], 1, allon, lambda z: (e(z[0]), e(z[1]), e(z[2]), z[3], z[4]))
out['models'] = dict(T=T, N=N, times=ts[1:].round(5).tolist(), mags=ms[1:].tolist(), big=[(float(a), float(b)) for a, b in zip(ts[big], ms[big])], fit=M7); print('poisson', row, 'big', out['models']['big'])

# ---- 8 前 60 天的 Omori 外推到 200 天
def cum(tt, q=out['omori']): return np.array([q['K'] * integ(0, v, q['c'], q['p']) for v in tt])
g = np.diff(np.r_[0, cum(t60)]); ks60 = kstest(g, 'expon'); u = 1 - e(-g)
boot = []
for _ in range(400):
    s = np.sort(omori_sample(rng.poisson(out['omori']['N']), out['omori']['c'], out['omori']['p'], 60)); r = fit(s, 0, 60, starts=((.02, 1.),)); G = np.diff(np.r_[0, [r['K'] * integ(0, v, r['c'], r['p']) for v in s]])
    uu = 1 - e(-G); boot.append((kstest(G, 'expon').statistic, np.corrcoef(uu[1:], uu[:-1])[0, 1], kstest(np.array([integ(0, v, r['c'], r['p']) for v in s]) / integ(0, 60, r['c'], r['p']), 'uniform').statistic, r['c'], r['p']))
boot = np.array(boot); pos = kstest(cum(t60) / 298., 'uniform')
out['residual'] = dict(ks=ks60.statistic, p_naive=ks60.pvalue, p_boot=float((boot[:, 0] >= ks60.statistic).mean()), crit_boot=float(np.quantile(boot[:, 0], .95)), crit_naive=1.358 / np.sqrt(len(g)),
    ac1=float(np.corrcoef(u[1:], u[:-1])[0, 1]), ac_boot=np.quantile(boot[:, 1], [.025, .975]).tolist(), pos_ks=pos.statistic, pos_naive=pos.pvalue, pos_boot=float((boot[:, 2] >= pos.statistic).mean()), pos_crit_boot=float(np.quantile(boot[:, 2], .95)),
    boot_c=np.percentile(boot[:, 3], [2.5, 16, 50, 84, 97.5]).tolist(), boot_p=np.percentile(boot[:, 4], [2.5, 16, 50, 84, 97.5]).tolist(), boot_sd=[boot[:, 3].std(), boot[:, 4].std()],
    expect200=float(cum([200])[0]), obs200=N, expect_60_200=float(cum([200])[0] - cum([60])[0]), obs_60_200=int((after[after <= 200] > 60).sum()), at_visso=[float(cum([63.6])[0]), int((after <= 63.6).sum())], gaps=g.round(5).tolist())
print('residual', {k: v for k, v in out['residual'].items() if k != 'gaps'})

# ---- 9 叢集 ≠ 觸發：二階特性相同的 Hawkes 與 Neyman–Scott
def hawkes_branch(mu, nu, a, T, burn=60.):
    gen = rng.uniform(-burn, T, rng.poisson(mu * (T + burn))); allp = [gen]
    while len(gen): gen = np.repeat(gen, rng.poisson(nu, len(gen))); gen = gen + rng.exponential(1 / a, len(gen)); gen = gen[gen < T]; allp.append(gen)
    s = np.sort(np.concatenate(allp)); return s[s >= 0]
def neyman(muc, mbar, th, T, burn=60.):
    c = rng.uniform(-burn, T, rng.poisson(muc * (T + burn))); k = rng.poisson(mbar, len(c)); s = np.repeat(c, k) + rng.exponential(1 / th, k.sum()); return np.sort(s[(s >= 0) & (s < T)])
@njit
def expll(mu, nu, a, t, T):
    A = 0.; ll = 0.; s = 0.
    for i in range(len(t)):
        if i: A = np.exp(-a * (t[i] - t[i - 1])) * (1 + A)
        ll += np.log(mu + nu * a * A); s += -np.expm1(-a * (T - t[i]))
    return ll - mu * T - nu * s
def fitexp(t, T):
    f = lambda z: -expll(e(z[0]), e(z[1]), e(z[2]), t, T)
    r = minimize(f, [np.log(len(t) / T / 2), np.log(.5), 0.], method='Nelder-Mead', options=dict(xatol=1e-5, fatol=1e-6, maxiter=2000)); return *np.exp(r.x), -r.fun
nu, a, mu = .5, 2., .5; R = mu / (1 - nu); th = a * (1 - nu); mbar = 2 * nu * (1 - nu / 2) / (1 - nu) ** 2; muc = R / mbar; TT = 100000.
H, S = hawkes_branch(mu, nu, a, TT), neyman(muc, mbar, th, TT); gh, gs = np.diff(H), np.diff(S); fano = {}
for w in (.5, 2, 10, 50): fano[str(w)] = [float(np.histogram(s, np.arange(0, TT + w, w))[0][:-1].var() / np.histogram(s, np.arange(0, TT + w, w))[0][:-1].mean()) for s in (H, S)] + [1 + 2 * mu * a * nu * (1 - nu / 2) / (1 - nu) ** 2 / R * (1 / th - (1 - e(-th * w)) / (th ** 2 * w))]
grid = np.geomspace(.002, 12, 60); rej = 0; fits = []
for _ in range(200): h_, s_ = hawkes_branch(mu, nu, a, 300.), neyman(muc, mbar, th, 300.); rej += ks_2samp(np.diff(h_), np.diff(s_)).pvalue < .05; fits.append(np.r_[fitexp(h_, 300.)[:3], fitexp(s_, 300.)[:3]])
keep_rng, rng = rng, np.random.default_rng(77)   # 兩份都來自同一機制時，KS 的實際拒絕率（間隔不獨立，名義 5% 不成立）
same = [float(np.mean([ks_2samp(np.diff(make()), np.diff(make())).pvalue < .05 for _ in range(400)])) for make in (lambda: hawkes_branch(mu, nu, a, 300.), lambda: neyman(muc, mbar, th, 300.))]
rng = keep_rng
fits = np.array(fits); fl = fitexp(H[H < 20000], 20000.), fitexp(S[S < 20000], 20000.)
step = np.sort(np.concatenate([rng.uniform(k * 50, k * 50 + 50, rng.poisson(50 * (.3 if k % 2 else 1.7))) for k in range(40)])); fc = fitexp(step, 2000.)
null = []
for _ in range(200): s = np.sort(rng.uniform(0, 2000, rng.poisson(2000))); null.append(fitexp(s, 2000.)[1])
out['cluster'] = dict(nu=nu, a=a, mu=mu, rate=R, th=th, mbar=mbar, muc=muc, n=[len(H), len(S)], fano=fano, grid=grid.tolist(), surv=[[float((g > v).mean()) for v in grid] for g in (gh, gs)], ks_big=ks_2samp(gh, gs).statistic, reject300=rej / 200, same300=same,
    cv=[float(g.std() / g.mean()) for g in (gh, gs)], fit300=np.median(fits, 0).tolist(), q300=np.percentile(fits, [16, 84], axis=0).tolist(), fitlong=[list(v) for v in fl], step=dict(n=len(step), fit=list(fc)), null_n95=float(np.quantile(null, .95)))
print('cluster', {k: v for k, v in out['cluster'].items() if k not in ('grid', 'surv')})

# ---- 10 前震：分支模擬疊加後的反 Omori
@njit
def etas_sim(mu, K, al, c, p, beta, T, mmax, seed):
    np.random.seed(seed); cap = 6_000_000; t = np.empty(cap); m = np.empty(cap); n = np.random.poisson(mu * T); par = np.full(cap, -1)
    for i in range(n): t[i] = np.random.random() * T
    i = 0
    while i < n:
        m[i] = -np.log(1 - np.random.random() * (1 - np.exp(-beta * mmax))) / beta
        for _ in range(np.random.poisson(K * np.exp(al * m[i]))):
            s = t[i] + c * ((1 - np.random.random()) ** (-1 / (p - 1)) - 1)
            if s < T and n < cap: t[n] = s; par[n] = i; n += 1
        i += 1
    return t[:n], m[:n]
beta = np.log(10); mm_ = 4.; al = .8 * beta; Kp = .5 / (beta / (beta - al) * (1 - e(-(beta - al) * mm_)) / (1 - e(-beta * mm_)))
T_ = 4e7; t, m = etas_sim(.02, Kp, al, .01, 1.2, beta, T_, mm_, 55); o = np.argsort(t); t, m = t[o], m[o]; ok = []
for i in np.where((m >= 2.) & (t > 200) & (t < T_ - 200))[0]:
    a_, b_ = np.searchsorted(t, [t[i] - 30, t[i] + 30]); w = m[a_:b_].copy(); w[i - a_] = -1
    if w.max(initial=-1) < m[i]: ok.append(i)
ed = np.geomspace(.01, 30, 17); before = np.zeros(16); aft = np.zeros(16); one = 0; mono = 0; many = 0
for i in ok:
    a_, b_ = np.searchsorted(t, [t[i] - 30, t[i] + 30]); lagb = t[i] - t[a_:i]; before += np.histogram(lagb, ed)[0]; aft += np.histogram(t[i + 1:b_] - t[i], ed)[0]
    one += (lagb <= 1).any(); h = np.histogram(lagb, [0, 1, 10, 30])[0]; big3 = len(lagb) >= 5; many += big3; mono += big3 and h[0] / 1 > h[1] / 9 > h[2] / 20
xm = np.sqrt(ed[1:] * ed[:-1]); rb, ra = before / np.diff(ed) / len(ok), aft / np.diff(ed) / len(ok); bg = len(t) / T_; sel = (xm > .05) & (xm < 10)
out['fore'] = dict(n=len(t), n_main=len(ok), K=Kp, alpha=al, c=.01, p=1.2, mu=.02, nbr=.5, rate=bg, x=xm.tolist(), before=rb.tolist(), after=ra.tolist(), n_before=before.tolist(), frac1=one / len(ok), many=int(many), mono=int(mono),
    slope=[float(np.polyfit(np.log10(xm[sel]), np.log10(v[sel] - bg), 1)[0]) for v in (rb, ra)]); print('fore', out['fore'])

# ---- 11 最大餘震：封閉式對模擬
b = 1.084; B = b * np.log(10); K1 = e(-(1.2 * B) - np.euler_gamma); sim = {}
for dmm in (2., 3., 4.):
    n = rng.poisson(K1 * e(B * dmm), 200000); mx = np.where(n > 0, -np.log(-np.expm1(np.log(rng.random(200000)) / np.maximum(n, 1))) / B, np.nan); v = dmm - mx; sim[str(dmm)] = dict(mean=float(np.nanmean(v)), sd=float(np.nanstd(v)), neg=float(np.mean(v < 0)), none=float((n == 0).mean()), cond=float(np.nanmean(v[v >= 0])))
out['bath'] = dict(b=b, beta=B, K=K1, sim=sim, sd=np.pi / np.sqrt(6) / B, p_larger=1 - e(-K1)); print('bath', out['bath'])
P = ROOT / 'book/_data/p05.json'; P.write_text(json.dumps(out, default=float)); print(P, P.stat().st_size, round(time.time() - began), 's')
