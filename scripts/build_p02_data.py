"""第 2 頁（計數、概似與模擬推論）用到的數字與圖資料 → book/_data/p02.json。

以 data/cache/research_env/venv/bin/python 執行，約 1 分鐘。資料取自 gdms_toolkit.italy（HORUS，測試區 R，取整規模 ≥ 5.0）。
"""
from pathlib import Path
import json, sys
import numpy as np
from scipy import optimize, stats
from scipy.special import gammaln
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from gdms_toolkit import italy as it, italy_models as im
cat = it.experiment_catalog(); big = cat[cat.in_R & (cat.mb >= 5.0) & (cat.mb < 7.5)]
full = big.groupby('year').size().reindex(range(1960, 2022), fill_value=0)
learn, test = full.loc[1990:2011].to_numpy(), full.loc[2012:2021].to_numpy()
N, T, n_obs, h = int(learn.sum()), 22, int(test.sum()), 10
pois, nb, chi2, z = stats.poisson, stats.nbinom, stats.chi2, stats.norm.ppf(.975)
out = dict(all=full.tolist(), learn=learn.tolist(), test=test.tolist(), N=N, n_obs=n_obs,
           days_learn=it.year_start_days(2012) - it.year_start_days(1990))
def var(a): return float(np.var(a, ddof=1))
out['moments'] = dict(mean=learn.mean(), var=var(learn), fano=var(learn)/learn.mean(), all_mean=full.mean(), all_var=var(full),
    disp_stat=21*var(learn)/learn.mean(), disp_p=chi2.sf(21*var(learn)/learn.mean(), 21))
# 過度離散的精確條件檢定：給定總數 N，各年是等機率多項分布；動態規劃累計「已用顆數、平方和」的機率
state = {(0, 0): 1.0}
for _ in range(T):
    new = {}
    for (u, s), w in state.items():
        for k_ in range(N - u + 1): new[u + k_, s + k_*k_] = new.get((u + k_, s + k_*k_), 0.0) + w*np.exp(-gammaln(k_ + 1))
    state = new
out['moments']['disp_exact'] = float(np.exp(gammaln(N + 1) - N*np.log(T))*sum(w for (u, s), w in state.items() if u == N and s >= (learn**2).sum()))

# ---- 1 區間：N 顆觀測下期望數的五種 95% 區間，以及各自的真實涵蓋率 ----
def intervals(n):
    n = float(n); f = lambda m: (n*np.log(m/n) if n else 0) - (m - n) + z*z/2
    prof = [optimize.brentq(f, 1e-12, n) if n else 0.0, optimize.brentq(f, max(n, 1e-9), 4*n + 20)]
    return dict(wald=[n - z*np.sqrt(n), n + z*np.sqrt(n)], logwald=[n*np.exp(-z/np.sqrt(n)), n*np.exp(z/np.sqrt(n))] if n else [0, 0],
        score=[n + z*z/2 - z*np.sqrt(n + z*z/4), n + z*z/2 + z*np.sqrt(n + z*z/4)], profile=prof,
        garwood=[chi2.ppf(.025, 2*n)/2 if n else 0.0, chi2.ppf(.975, 2*n + 2)/2])
out['intervals'] = intervals(N); out['zero'] = intervals(0)
grid = np.round(np.geomspace(1, 45, 260), 4); ns = np.arange(0, 130); tab = [intervals(k) for k in ns]
def cover(L, name): return float(sum(pois.pmf(k, L) for k in ns if tab[k][name][0] <= L <= tab[k][name][1]))
out['coverage'] = dict(grid=grid.tolist(), **{m: [cover(L, m) for L in grid] for m in ('wald', 'score', 'profile', 'garwood')})
out['cover27'] = {m: cover(27., m) for m in tab[1]}; out['cover3'] = {m: cover(3., m) for m in tab[1]}

# ---- 2 開場問題：逐層放寬假設 ----
L10 = N/T*h; sup = float(im.get_forecast('SUP').sum())
def fit_nb(y):
    """平均的 MLE 是樣本平均；只剩離散度 a = 1/tau 的一維最佳化。a→0 為 Poisson。"""
    m = y.mean(); p0 = pois.logpmf(y, m).sum()
    if m == 0: return m, 0.0, p0, p0
    g = lambda la: -nb.logpmf(y, np.exp(-la), 1/(1 + m*np.exp(la))).sum()
    r = optimize.minimize_scalar(g, bounds=(-12, 5), method='bounded', options=dict(xatol=1e-7))
    return (m, float(np.exp(r.x)), -r.fun, p0) if -r.fun > p0 else (m, 0.0, p0, p0)
m, a, l_nb, l_p = fit_nb(learn); tau = 1/a
nbsf = lambda k, mean, t: float(nb.sf(k - 1, t, t/(t + mean)))
rng = np.random.default_rng(20261224); B = 4000
# 第三層：負二項逐年獨立，學習期重新估計，再預測十年總數（參數不確定性一併算入）
sim = np.zeros(B)
for i in range(B):
    y = nb.rvs(tau, tau/(tau + m), size=T, random_state=rng); mm, aa, *_ = fit_nb(y)
    sim[i] = (rng.poisson(mm*h) if aa <= 0 else nb.rvs(h/aa, 1/(1 + mm*aa), random_state=rng)) if mm > 0 else 0
out['layers'] = dict(L10=L10, sup=sup, known=float(pois.sf(n_obs - 1, L10)), known_sup=float(pois.sf(n_obs - 1, sup)), lower=float(pois.cdf(n_obs, L10)),
    binom_one=float(stats.binom.sf(n_obs - 1, N + n_obs, h/(h + T))), binom_two=float(stats.binomtest(n_obs, N + n_obs, h/(h + T)).pvalue),
    bayes=nbsf(n_obs, (N + .5)/T*h, N + .5), nb=nbsf(n_obs, L10, h*tau), nb_var=L10 + L10**2/(h*tau), nb_boot=float((sim >= n_obs).mean()),
    pois95=[float(v) for v in pois.ppf([.025, .975], L10)], nb95=[float(v) for v in nb.ppf([.025, .975], h*tau, h*tau/(h*tau + L10))],
    bayes95=[float(v) for v in nb.ppf([.025, .975], N + .5, T/(T + h))])
k = np.arange(0, 46)
out['pred'] = dict(k=k.tolist(), pois=pois.pmf(k, L10).tolist(), bayes=nb.pmf(k, N + .5, T/(T + h)).tolist(), nb=nb.pmf(k, h*tau, h*tau/(h*tau + L10)).tolist())
# 兩期同率：負二項的概似比，再用虛無模型的參數式 bootstrap 校正
def nb2(y1, y2):
    """共用離散度；LR = 2[各自平均 − 共同平均]。"""
    def best(ms):
        g = lambda la: -sum(nb.logpmf(y, np.exp(-la), 1/(1 + mu*np.exp(la))).sum() for y, mu in zip((y1, y2), ms))
        r = optimize.minimize_scalar(g, bounds=(-12, 5), method='bounded'); return -r.fun, np.exp(r.x)
    ms1 = [max(y1.mean(), 1e-9), max(y2.mean(), 1e-9)]; pool = np.r_[y1, y2].mean()
    a1, a0 = best(ms1), best([pool, pool]); return 2*(a1[0] - a0[0]), a0[1], pool
lr, a0, pool = nb2(learn, test); lrp = 2*(pois.logpmf(learn, learn.mean()).sum() + pois.logpmf(test, test.mean()).sum() - pois.logpmf(np.r_[learn, test], pool).sum())
null = np.array([nb2(nb.rvs(1/a0, 1/(1 + pool*a0), size=T, random_state=rng), nb.rvs(1/a0, 1/(1 + pool*a0), size=h, random_state=rng))[0] for _ in range(2000)])
out['two_period'] = dict(lr_pois=lrp, p_pois=chi2.sf(lrp, 1), lr_nb=lr, p_nb=chi2.sf(lr, 1), p_nb_boot=float((1 + (null >= lr).sum())/2001), pool=pool, a0=a0)

# ---- 3 負二項：曲面、參數化、邊界上的概似比 ----
def l_mt(mean, t): return float(nb.logpmf(learn, t, t/(t + mean)).sum())
def l_tn(t, v): return float(nb.logpmf(learn, t, v).sum())
def hess(f, x, e=1e-4):
    x = np.array(x, float); d = len(x); H = np.zeros((d, d)); E = np.diag(np.maximum(abs(x), 1e-3)*e)
    for i in range(d):
        for j in range(d): H[i, j] = (f(*(x+E[i]+E[j])) - f(*(x+E[i]-E[j])) - f(*(x-E[i]+E[j])) + f(*(x-E[i]-E[j])))/(4*E[i, i]*E[j, j])
    return H
corr = lambda C: float(C[0, 1]/np.sqrt(C[0, 0]*C[1, 1]))
C1 = np.linalg.inv(-hess(l_mt, (m, tau))); nu = tau/(tau + m); C2 = np.linalg.inv(-hess(l_tn, (tau, nu)))
gm, gt = np.geomspace(.4, 4, 45), np.geomspace(.12, 6, 45); g1, g2 = np.geomspace(.12, 6, 60), np.linspace(.05, .92, 60)
prof_a = np.geomspace(.05, 12, 80); prof = [l_mt(m, 1/v) for v in prof_a]; fa = lambda v: l_mt(m, 1/v) - l_nb + z*z/2
aci = [optimize.brentq(fa, 1e-3, a), optimize.brentq(fa, a, 60)]
se_ln_mean = np.sqrt(C1[0, 0])/m; fm = lambda v: max(l_mt(v, t) for t in np.geomspace(.05, 30, 1500)) - l_nb + z*z/2
out['nb'] = dict(mean=m, tau=tau, a=a, nu=nu, lnL=l_nb, lnL_pois=l_p, lr=2*(l_nb - l_p), var=m + m*m/tau, tau_mom=m*m/(var(learn) - m),
    se_mean=float(np.sqrt(C1[0, 0])), se_tau=float(np.sqrt(C1[1, 1])), se_pois=float(np.sqrt(m/T)), corr_mt=corr(C1), corr_tn=corr(C2), a_ci=aci,
    mean_ci=[optimize.brentq(fm, .3, m), optimize.brentq(fm, m, 5)],
    surf_mt=dict(x=gm.tolist(), y=gt.tolist(), z=[[l_mt(u, t) - l_nb for u in gm] for t in gt]),
    surf_tn=dict(x=g1.tolist(), y=g2.tolist(), z=[[l_tn(t, v) - l_nb for t in g1] for v in g2]),
    prof=dict(a=prof_a.tolist(), d=(np.array(prof) - l_nb).tolist()))
lrs = []
for _ in range(5000):
    r = fit_nb(rng.poisson(m, T)); lrs.append(2*(r[2] - r[3]))
lrs = np.array(lrs); out['boundary'] = dict(zero=float((lrs < 1e-6).mean()), q95=float(np.quantile(lrs, .95)), reject384=float((lrs > 3.841).mean()), reject271=float((lrs > 2.706).mean()), mx=float(lrs.max()),
    hist=np.histogram(lrs, bins=np.arange(0, 10.25, .25), density=False)[0].tolist(), n=len(lrs))

# ---- 4 十年變異數：由年計數換算、直接數十年窗、以及 13 個窗的抽樣誤差 ----
dec = [int(full.loc[y:y + 9].sum()) for y in range(1962, 2012, 10)]
v0, m0 = 67.76, L10; t0 = m0**2/(v0 - m0)
s13 = nb.rvs(t0, t0/(t0 + m0), size=(20000, 13), random_state=rng).var(axis=1, ddof=1)
yr22 = nb.rvs(tau, tau/(tau + m), size=(20000, T), random_state=rng).var(axis=1, ddof=1)
out['decade'] = dict(counts=dec, mean=float(np.mean(dec)), var=var(dec), var_from_year=10*var(learn), var_nb_mle=10*(m + m*m/tau), tau_6776=sup**2/(v0 - sup),
    s13=[float(v) for v in np.quantile(s13, [.05, .5, .95])], yr22=[float(v) for v in np.quantile(yr22, [.05, .5, .95])])

# ---- 5 bootstrap 與其涵蓋率 ----
def blocks(y, L, size):
    n = len(y); s = rng.integers(0, n, size=(size, int(np.ceil(n/L)))); idx = (s[:, :, None] + np.arange(L)) % n
    return y[idx.reshape(size, -1)[:, :n]].mean(1)
nbt = 200000; bs = dict(year=blocks(learn, 1, nbt), block2=blocks(learn, 2, nbt), block3=blocks(learn, 3, nbt), pois=rng.poisson(m*T, nbt)/T,
    nb=nb.rvs(tau*T, tau/(tau + m), size=nbt, random_state=rng)/T)
out['boot'] = {k_: dict(se=float(v.std(ddof=1)), ci=[float(q) for q in np.quantile(v, [.025, .975])], hist=(np.histogram(v, bins=(2*np.arange(41) - .5)/T)[0]/nbt).tolist()) for k_, v in bs.items()}
out['acf1'] = float(np.corrcoef(learn[:-1], learn[1:])[0, 1])
rng = np.random.default_rng(55)
def cov_boot(gen, reps=10000, nb_=1000):
    hit = [0, 0]
    for _ in range(reps):
        y = gen(); b = y[rng.integers(0, T, (nb_, T))].mean(1); lo, hi = np.quantile(b, [.025, .975]); hit[0] += lo <= m <= hi
        i = intervals(y.sum())['garwood']; hit[1] += i[0]/T <= m <= i[1]/T
    return [v/reps for v in hit]
out['boot_cover'] = dict(pois=cov_boot(lambda: rng.poisson(m, T)), nb=cov_boot(lambda: nb.rvs(tau, tau/(tau + m), size=T, random_state=rng)))

# ---- 6 AIC：樂觀偏差的模擬（真模型 = 候選模型 = Poisson，或二參數對數線性） ----
rng = np.random.default_rng(66); y1, y2 = rng.poisson(m, (400000, T)), rng.poisson(m, (400000, T)); mh = np.maximum(y1.mean(1), 1e-9)[:, None]
ins, outs = pois.logpmf(y1, mh).sum(1), pois.logpmf(y2, mh).sum(1); out['optimism1'] = dict(mean=float((ins - outs).mean()), se=float((ins - outs).std()/400000**.5))

# ---- 7 事件間隔：指數與 Weibull（含最後一段截尾） ----
t = np.sort(big.loc[big.period == 'learning', 't_days'].to_numpy()); gap = np.diff(t); c = it.year_start_days(2012) - t[-1]
def lw(k_, s): return float(np.sum(np.log(k_/s) + (k_ - 1)*np.log(gap/s) - (gap/s)**k_) - (c/s)**k_)
def prof_k(k_): s = ((np.sum(gap**k_) + c**k_)/len(gap))**(1/k_); return lw(k_, s), s
r = optimize.minimize_scalar(lambda k_: -prof_k(k_)[0], bounds=(.05, 3), method='bounded', options=dict(xatol=1e-9)); kh = r.x; lwmax, sh = prof_k(kh)
kci = [optimize.brentq(lambda k_: prof_k(k_)[0] - lwmax + z*z/2, .05, kh), optimize.brentq(lambda k_: prof_k(k_)[0] - lwmax + z*z/2, kh, 3)]
out['gaps'] = dict(gap=gap.tolist(), censored=c, first=t[0] - it.year_start_days(1990), mean=float(gap.mean()), median=float(np.median(gap)), under10=int((gap < 10).sum()), under1=int((gap < 1).sum()),
    k=kh, scale=sh, k_ci=kci, lnL=lwmax, lnL_exp=prof_k(1.)[0], scale_exp=prof_k(1.)[1], lr=2*(lwmax - prof_k(1.)[0]))

# ---- 7b 頁面手算用的零星機率 ----
tg = it.target_events(cat); lam6 = L10*10**(-1.084)
out['misc'] = dict(n6=int((tg.mb >= 6).sum()), p6=float(pois.sf(3, lam6)), pois0=float(pois.pmf(0, m)), nb0=float(nb.pmf(0, tau, nu)), pois8=float(pois.sf(7, m)), nb8=float(nb.sf(7, tau, nu)),
    ls_pois=float(pois.logpmf(n_obs, L10)), ls_nb=float(nb.logpmf(n_obs, h*tau, h*tau/(h*tau + L10))), chibar=float(chi2.sf(2*(l_nb - l_p), 1)/2), bayes_ci=[float(v) for v in stats.gamma.ppf([.025, .975], N + .5)],
    p_aic=float(chi2.sf(2, 1)), p_two=2*float(pois.sf(n_obs - 1, L10)))
# ---- 8 預報窗：多重比較 ----
w = it.forecast_windows(); om = it.bin_targets(it.target_events(cat)).sum((1, 2)); lw_ = float(sup/40)
out['windows'] = dict(counts=om.tolist(), rate=lw_, p2=float(pois.sf(1, lw_)), any2=float(1 - pois.cdf(1, lw_)**40), exp2=float(40*pois.sf(1, lw_)), n2=int((om >= 2).sum()), zeros=int((om == 0).sum()), exp0=float(40*np.exp(-lw_)))

def clean(o):
    if isinstance(o, dict): return {k_: clean(v) for k_, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    return round(float(o), 10) if isinstance(o, (float, np.floating)) else int(o) if isinstance(o, np.integer) else o
(ROOT/'book/_data/p02.json').write_text(json.dumps(clean(out), ensure_ascii=False) + '\n')
show = {k_: v for k_, v in out.items() if k_ not in ('coverage', 'pred', 'all', 'boot')}
for d in show.values():
    if isinstance(d, dict): [d.pop(q, None) for q in ('surf_mt', 'surf_tn', 'prof', 'hist')]
print(json.dumps(clean(show), indent=0, ensure_ascii=False)); print({k_: (v['se'], v['ci']) for k_, v in out['boot'].items()})
