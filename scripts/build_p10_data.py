"""第 10 頁（檢驗）用到的數字與圖資料 → book/_data/p10.json。

以 data/cache/research_env/venv/bin/python 執行，約一分鐘；所有模擬只存抽中的格箱（稀疏）。
主結果逐窗評分（40 窗 × 177 格 × 25 箱）；「加總圖」先把 40 窗加成一張，僅供對照（含窗後更新）。
序列標籤為事後規則：與序列內任一目標相距 ≤ 50 km 且 ≤ 90 天者連成一串。
"""
from pathlib import Path
import itertools, json, sys
import numpy as np
from scipy import stats
from scipy.special import gammaln
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from gdms_toolkit import csep_teaching as ct, italy as it, italy_models as im
rng = np.random.default_rng(20261224); L = lambda a: np.asarray(a, float).tolist(); out = {}
cat = it.experiment_catalog(); tg = it.target_events(cat); win = it.forecast_windows(); om = it.bin_targets(tg, win); cells = it.testing_cells()
M = im.MODELS; F = {m: im.get_forecast(m) for m in M}; N = len(tg); T = {m: float(F[m].sum()) for m in M}
c = tg.cell.to_numpy(); k = np.floor((tg.mb.to_numpy() - 5) / .1 + .5).astype(int); w = np.searchsorted(win.t2, tg.t_days, side='right')
assert om.sum() == N == 25 and om[w, c, k].min() >= 1

# ---- 1 序列與逐事件對數率比 ----
def link(km, days):
    x, y, t = (tg[a].to_numpy() for a in ('x_km', 'y_km', 't_days')); lab = np.arange(N)
    for i in range(N):
        for j in range(i):
            if np.hypot(x[i]-x[j], y[i]-y[j]) <= km and abs(t[i]-t[j]) <= days: lab[lab == lab[i]] = lab[j]
    return np.unique(lab, return_inverse=True)[1]
seq = link(50, 90); G = seq.max() + 1; ng = np.bincount(seq)
out['link'] = {f'{a}/{b}': np.sort(np.bincount(link(a, b)))[::-1].tolist() for a in (30, 50, 70) for b in (30, 90, 180)}
lr = {m: np.log(F[m][w, c, k] / F['SUP'][w, c, k]) for m in M}; ls = {m: np.log(F[m].sum(0)[c, k] / F['SUP'].sum(0)[c, k]) for m in M}
out['events'] = dict(date=[str(a)[:10] for a in tg.time], mag=L(tg.mb), cell=c.tolist(), window=(w+1).tolist(), seq=seq.tolist(),
    ratio={m: L(lr[m]) for m in M}, ratio_sum={m: L(ls[m]) for m in M}, cellrate={m: L(F[m][w, c].sum(1)) for m in M}, lat=L(tg.lat), lon=L(tg.lon))
out['totals'] = T; out['window_exp'] = {m: L(F[m].sum((1, 2))) for m in M}; out['window_obs'] = om.sum((1, 2)).tolist(); out['window_start'] = [str(a)[:10] for a in win.start]
e = 44; out['emilia'] = {m: dict(before=float(F[m][1, e].sum()), windows=L(F[m][:, e].sum(1)), total=float(F[m][:, e].sum())) for m in M}

# ---- 2 一致性檢驗 ----
B = 10000
def runs(idx):
    """idx (B, n) → 每列 Σ ln ω!（同箱多顆的階乘）。"""
    s = np.sort(idx, 1); acc = np.zeros(len(s)); r = np.ones(len(s))
    for j in range(1, s.shape[1]): r = np.where(s[:, j] == s[:, j-1], r+1, 1); acc += np.log(r)
    return acc
def draw(p, size): cdf = np.cumsum(p.ravel()); return np.minimum(np.searchsorted(cdf/cdf[-1], rng.random(size), side='right'), p.size-1)
def windowed(rate, obs, b=B):
    """逐窗條件檢驗：固定每窗顆數，依該窗自己的率分配；rate (窗, 箱)。"""
    tot, sim = 0., np.zeros(b)
    for i in np.flatnonzero(obs.sum(1)):
        n = int(obs[i].sum()); lp = np.log(rate[i]/rate[i].sum()); tot += (obs[i]*lp).sum() - gammaln(obs[i]+1).sum()
        ix = draw(rate[i], (b, n)); sim += lp[ix].sum(1) - runs(ix)
    return float(np.mean(sim <= tot + 1e-9)), float(tot), sim
flat = lambda a: a.reshape(len(a), -1); keep = {}
out['tests'] = {}
for m in M:
    a, s = F[m], F[m].sum(0); n1, nb = ct.n_test(a, om), ct.n_test_nb(a, om, 67.76)
    qs, ts, ss = windowed(a.sum(2), om.sum(2)); qc, tc, sc = windowed(flat(a), flat(om)); keep[m] = ss
    agg = {q: f(s, om.sum(0), n_sim=B) for q, f in (('S', ct.s_test), ('M', ct.m_test), ('cL', ct.cl_test), ('L', ct.l_test))}; roll = {q: f(a, om, n_sim=B) for q, f in (('cL', ct.cl_test), ('L', ct.l_test))}
    ts_ = ct.cl_test(a.sum((1, 2)), om.sum((1, 2)), n_sim=B)
    out['tests'][m] = dict(N=[n1['delta1'], n1['delta2']], NB=[nb['delta1'], nb['delta2']], pois95=n1['interval'], nb95=nb['interval'], Sw=qs, cLw=qc, cL=roll['cL']['quantile'], L=roll['L']['quantile'],
        time=ts_['quantile'], agg={q: r['quantile'] for q, r in agg.items()}, Sw_obs=ts, Sagg_obs=agg['S']['statistic'], jpoll=ct.jpoll(a, om), jpoll_agg=ct.jpoll(s, om.sum(0)))
    for name, sim in (('Sw_hist', ss), ('Sagg_hist', agg['S']['simulated'])):
        h, ed = np.histogram(sim, 45); out['tests'][m][name] = [h.tolist(), L(ed)]
tau = {m: T[m]**2/(67.76-T[m]) for m in M}; out['nb'] = {m: dict(tau=tau[m], nu=T[m]/67.76) for m in M}
v = np.linspace(15, 160, 59); out['nbvar'] = dict(v=L(v), **{m: [float(stats.nbinom.sf(24, T[m]**2/(x-T[m]), T[m]/x)) for x in v] for m in M})
out['nbvar']['cross'] = {m: float(next(x for x in np.arange(T[m]+.05, 400, .05) if stats.nbinom.sf(24, T[m]**2/(x-T[m]), T[m]/x) > .025)) for m in M}

# ---- 3 叢集、格子、規模箱對檢定的影響 ----
big = np.array([max(np.flatnonzero(seq == g), key=lambda i: tg.mb[i]) for g in range(G)]); od = np.zeros_like(om); np.add.at(od, (w[big], c[big], k[big]), 1)
out['declustered'] = {m: dict(Sw=windowed(F[m].sum(2), od.sum(2))[0], Sagg=ct.s_test(F[m].sum(0), od.sum(0), n_sim=B)['quantile'], N=[float(stats.poisson.sf(G-1, T[m])), float(stats.poisson.cdf(G, T[m]))]) for m in M}
def subidx(s): return lambda x0, x1, x: np.minimum(((x-x0)/(x1-x0)*s).astype(int), s-1)
def fine_obs(s): f = subidx(s); C = cells.iloc[c]; return c*s*s + f(C.x0.to_numpy(), C.x1.to_numpy(), tg.x_km.to_numpy())*s + f(C.y0.to_numpy(), C.y1.to_numpy(), tg.y_km.to_numpy())
def cellsim(p, s, size): i = draw(p, size); return i, i*s*s + rng.integers(s*s, size=size)
out['grid'] = dict(split=[1, 2, 4, 8, 16], km=[42.426/s for s in (1, 2, 4, 8, 16)])
for m in ('SUP', 'PPE', 'EEPAS'):
    p = F[m].sum((0, 2)); p = p/p.sum(); lp = np.log(p); out['grid'][m] = []
    for s in (1, 2, 4, 8, 16):
        i, f = cellsim(p, s, (B, N)); sim = lp[i].sum(1) - runs(f); obs = lp[c].sum() - runs(fine_obs(s)[None])[0]; out['grid'][m].append(float(np.mean(sim <= obs+1e-9)))
out['grid']['pairs'] = [float(np.exp(0)*sum(np.bincount(fine_obs(s))*(np.bincount(fine_obs(s))-1)/2)) for s in (1, 2, 4, 8, 16)]
out['magbin'] = {m: {f'{b*.1:.1f}': ct.cl_test(F[m].sum(0).reshape(177, -1, b).sum(2), om.sum(0).reshape(177, -1, b).sum(2), n_sim=B)['quantile'] for b in (1, 5, 25)} for m in M}

# ---- 4 比較 ----
def compare(x, R, lab=None):
    lab = seq if lab is None else lab; n = len(x); g = lab.max()+1; I = x.mean() + R/n; s = x.std(ddof=1); se = s/n**.5; u = np.bincount(lab, x-x.mean()); sc = (g/(g-1)*(u**2).sum())**.5/n
    y = x + R/n; Y = np.bincount(lab, y); sg = np.array(list(itertools.product((1, -1), repeat=g))) if g <= 12 else rng.choice((1, -1), (20000, g)); tc = stats.t.ppf(.975, n-1); tg_ = stats.t.ppf(.975, g-1)
    ws = stats.rankdata(abs(y)); wp = ws[y > 0].sum(); z = (min(wp, n*(n+1)/2-wp)-n*(n+1)/4)/(n*(n+1)*(2*n+1)/24 - .5*sum(r**3-r for r in np.unique(ws, return_counts=True)[1])/24)**.5
    X = np.bincount(lab, x); C = np.bincount(lab); ix = rng.integers(g, size=(20000, g)); bs = (X[ix].sum(1)+R)/C[ix].sum(1)
    return dict(I=I, s=s, sum=float(x.sum()), sumsq=float((x**2).sum()), rate=R/n, se=se, t=I/se, p=2*stats.t.sf(abs(I/se), n-1), ci=[I-tc*se, I+tc*se], W=[float(wp), float(n*(n+1)/2-wp)], Wz=float(z), Wp=2*stats.norm.sf(abs(z)),
        shapiro=stats.shapiro(x).pvalue, cl_se=sc, cl_t=I/sc, cl_p=2*stats.t.sf(abs(I/sc), g-1), cl_ci=[I-tg_*sc, I+tg_*sc], flip=float(np.mean(abs(sg@Y) >= abs(Y.sum())-1e-9)), neff=n*(se/sc)**2, boot=L(np.percentile(bs, [2.5, 97.5])),
        loo=[float((x[lab != a].sum()+R)/(lab != a).sum()) for a in range(g)], seqsum=L(X), hist=[a.tolist() for a in np.histogram(bs, 50)])
pairs = [('PPE', 'SUP'), ('ETAS', 'SUP'), ('EEPAS', 'SUP'), ('EEPAS', 'PPE'), ('ETAS', 'PPE'), ('EEPAS', 'ETAS')]; out['pairs'] = {}
for a, b in pairs:
    r = compare(lr[a]-lr[b], T[b]-T[a]); q = compare(ls[a]-ls[b], T[b]-T[a]); d = np.array([ct.jpoll(F[a][i], om[i]) - ct.jpoll(F[b][i], om[i]) for i in range(40)]); d0 = d-d.mean()
    yr = tg.time.dt.year.to_numpy()-2012; yl = np.unique(yr, return_inverse=True)[1]; wl = np.unique(w, return_inverse=True)[1]
    r['blocks'] = {n_: dict(g=int(l.max()+1), boot=(z := compare(lr[a]-lr[b], T[b]-T[a], l))['boot'], cl_ci=z['cl_ci']) for n_, l in (('window', wl), ('year', yl))}
    r['dm'] = {str(h): (lambda v: [d.mean()/(v/40)**.5, 2*stats.norm.sf(abs(d.mean()/(v/40)**.5))])(np.mean(d0**2) + 2*sum((d0[l:]*d0[:-l]).sum()/40 for l in range(1, h+1))) for h in (0, 1, 2)}
    r['window_diff'] = L(d); r['agg'] = {x: q[x] for x in ('I', 'ci', 'p', 'cl_ci', 'Wp')}; out['pairs'][f'{a}-{b}'] = r
for key in ('p', 'cl_p', 'flip'):
    ps = [out['pairs'][f'{a}-{b}'][key] for a, b in pairs]; o = np.argsort(ps); h = np.maximum.accumulate([min(1, (6-i)*ps[j]) for i, j in enumerate(o)])
    for i, j in enumerate(o): out['pairs']['-'.join(pairs[j])]['holm_'+key] = float(h[i])
for m in M: assert abs(ct.information_gain(F[m], F['SUP'], om)['igpe'] - (out['pairs'][f'{m}-SUP']['I'] if m != 'SUP' else 0)) < 1e-9

# ---- 5 功效與型一誤差（真相由 PPE 與 EEPAS 的幾何內插產生，總數相同）----
a, b = (F[m].ravel()/T[m] for m in ('EEPAS', 'PPE')); la, lb = np.log(a), np.log(b)
def geo(th): q = np.exp(th*la+(1-th)*lb); return q/q.sum()
def tt(x, lab_n=None): n = x.shape[1]; return x.mean(1)/(x.std(1, ddof=1)/n**.5)
gain, power = [], []
sizes = [10, 25, 50, 100, 200, 400]; R_ = 4000
for th in (0, .25, .4, .55, .7, .85, 1):
    q = geo(th); d = np.log(q)-lb; gain.append(float((q*d).sum())); row = []
    for n in sizes:
        if th == 0: row.append(None); continue
        row.append(float(np.mean(abs(tt(d[draw(q, (R_, n))])) > stats.t.ppf(.975, n-1))))
    power.append(row)
out['power'] = dict(theta=[0, .25, .4, .55, .7, .85, 1], gain=gain, n=sizes, power=power)
lo, hi = 0., 1.
for _ in range(50): mid = (lo+hi)/2; lo, hi = (mid, hi) if (geo(mid)*(la-lb)).sum() < 0 else (lo, mid)
q0, d = geo(lo), la-lb; pool = np.sort(ng); res = {}
def clustered(q, d, g, reps, equal=False):
    n = rng.choice(pool, (reps, g)) if not equal else np.ones((reps, g), int); x = d[draw(q, (reps, g))]; return n, x
def reject(n, x, boot=0):
    tot = n.sum(1); m_ = (n*x).sum(1)/tot; s2 = (n*(x-m_[:, None])**2).sum(1)/(tot-1); t1 = m_/(s2/tot)**.5; g = n.shape[1]; u = n*(x-m_[:, None]); t2 = m_/((g/(g-1)*(u**2).sum(1))**.5/tot); r = [np.mean(abs(t1) > stats.t.ppf(.975, tot-1)), np.mean(abs(t2) > stats.t.ppf(.975, g-1))]
    if boot:
        hit = 0
        for i in range(len(n)): ix = rng.integers(g, size=(boot, g)); bs = (n[i][ix]*x[i][ix]).sum(1)/n[i][ix].sum(1); lo_, hi_ = np.percentile(bs, [2.5, 97.5]); hit += lo_ > 0 or hi_ < 0
        r.append(hit/len(n))
    return [float(z) for z in r]
out['size'] = dict(theta=lo, iid25=reject(*clustered(q0, d, 25, 4000, True)), **{f'g{g}': reject(*clustered(q0, d, g, 4000), 0) for g in (10, 20, 40, 80)}, boot10=reject(*clustered(q0, d, 10, 1500), 600), boot40=reject(*clustered(q0, d, 40, 1500), 600))
q1 = geo(1.); out['cpower'] = dict(g=[10, 20, 40, 80, 160], events=[2.5*g for g in (10, 20, 40, 80, 160)], p=[reject(*clustered(q1, d, g, 4000))[1] for g in (10, 20, 40, 80, 160)], ideal=[float(np.mean(abs(tt(d[draw(q1, (4000, int(2.5*g)))])) > stats.t.ppf(.975, 2.5*g-1))) for g in (10, 20, 40, 80, 160)])
# S 檢定的功效：真相 EEPAS（獨立事件），受檢 SUP／PPE；格子每邊切 s 段
sp = {m: F[m].sum((0, 2))/T[m] for m in M}; out['spower'] = dict(n=[25, 50, 100, 200, 400], split=[1, 2, 4, 8])
for m in ('SUP', 'PPE'):
    lp = np.log(sp[m]); out['spower'][m] = []
    for s in (1, 2, 4, 8):
        row = []
        for n in (25, 50, 100, 200, 400):
            i, f = cellsim(sp[m], s, (2000, n)); null = np.sort(lp[i].sum(1)-runs(f)); i, f = cellsim(sp['EEPAS'], s, (2000, n)); o_ = lp[i].sum(1)-runs(f)
            row.append(float(np.mean(np.searchsorted(null, o_+1e-9, side='right')/2000 <= .05)))
        out['spower'][m].append(row)

# ---- 6 分數、可靠度、PIT、Molchan ----
act = om > 0; out['scores'] = {}
for m in M:
    p = -np.expm1(-F[m]); pc = -np.expm1(-F[m].sum(2)); y = om.sum(2) > 0
    out['scores'][m] = dict(brier=float(((p-act)**2).sum()), brier_cell=float(((pc-y)**2).sum()), log_cell=float(np.where(y, np.log(pc), np.log1p(-pc)).sum()), linear=float(np.where(y, pc, 1-pc).sum()), poll=ct.jpoll(F[m], om), jbill=float(ct.bill(F[m], om).sum()), jbill_agg=float(ct.bill(F[m].sum(0), om.sum(0)).sum()), kagan=float(np.mean(lr[m]+np.log(1))/np.log(2)))
y = om.sum(2) > 0; out['scores']['ZERO'] = dict(brier_cell=float(y.sum()), linear=float((~y).sum())); out['n_active'] = [int(y.sum()), int(act.sum()), int((om.sum(0) > 0).sum()), int((om.sum((0, 2)) > 0).sum())]
out['reliability'] = {}; oc = om.sum(2).ravel()
for m in M:
    r = F[m].sum(2).ravel(); o = np.argsort(r, kind='stable'); cum = np.cumsum(r[o]); b_ = np.minimum((cum/cum[-1]*5).astype(int), 4); rows = [(int((b_ == i).sum()), float(r[o][b_ == i].sum()), int(oc[o][b_ == i].sum()), float(r[o][b_ == i].min()), float(r[o][b_ == i].max())) for i in range(5)]
    out['reliability'][m] = rows
nw = om.sum((1, 2)); out['pit'] = {}
for m in M:
    mu = F[m].sum((1, 2)); lo_, hi_ = stats.poisson.cdf(nw-1, mu), stats.poisson.cdf(nw, mu); u = lo_+rng.random((2000, 40))*(hi_-lo_); ks = np.array([stats.kstest(z, 'uniform').pvalue for z in u])
    out['pit'][m] = dict(lo=L(lo_), hi=L(hi_), ks=L(np.percentile(ks, [5, 50, 95])), below=float(np.mean(ks < .05)))
mu = np.full(40, T['EEPAS']/40); hit = {}
for f in (1, 1.5, 2, 3):
    n_ = rng.poisson(mu*f, (3000, 40)); u = stats.poisson.cdf(n_-1, mu)+rng.random((3000, 40))*stats.poisson.pmf(n_, mu); hit[str(f)] = [float(np.mean([stats.kstest(z, 'uniform').pvalue < .05 for z in u])), float(np.mean((stats.poisson.sf(n_.sum(1)-1, mu.sum()) < .025) | (stats.poisson.cdf(n_.sum(1), mu.sum()) < .025)))]
out['pit_power'] = hit; out['pit_zero'] = float(np.exp(-mu[0]))
out['molchan'] = {}
ev = w*177+c
for ref in ('SUP', 'PPE'):
    mu_ = F[ref].sum(2).ravel(); mu_ = mu_/mu_.sum(); out['molchan'][ref] = {}
    for m in M:
        r = F[m].sum(2).ravel()/(1 if ref == 'SUP' else F[ref].sum(2).ravel()/F['SUP'].sum(2).ravel()); r = np.round(r, 14); u, inv = np.unique(-r, return_inverse=True); tau_ = np.concatenate([[0], np.cumsum(np.bincount(inv, mu_))]); hit_ = np.concatenate([[0], np.cumsum(np.bincount(inv[ev], minlength=len(u)))/N]); area = float(np.sum(np.diff(tau_)*(hit_[1:]+hit_[:-1])/2))
        keep_ = np.unique(np.concatenate([[0, len(tau_)-1], np.flatnonzero(np.diff(hit_)), np.flatnonzero(np.diff(hit_))+1])); out['molchan'][ref][m] = dict(tau=L(tau_[keep_]), nu=L(1-hit_[keep_]), area=area)

big = seq == np.bincount(seq).argmax(); out['molchan_drop'] = {}
def area(r, mu_, e_): u, inv = np.unique(-np.round(r, 14), return_inverse=True); t_ = np.r_[0, np.cumsum(np.bincount(inv, mu_/mu_.sum()))]; h_ = np.r_[0, np.cumsum(np.bincount(inv[e_], minlength=len(u)))/len(e_)]; return float(np.sum(np.diff(t_)*(h_[1:]+h_[:-1])/2))
for ref in ('SUP', 'PPE'): v = F[ref].sum(2).ravel(); out['molchan_drop'][ref] = {m: area(F[m].sum(2).ravel()/v, v, ev[~big]) for m in ('ETAS', 'EEPAS')}

out['home'] = json.loads((ROOT/'book/_data/strengths.json').read_text())   # build_strengths_data.py 的結果（10.21 節）

# ---- 7 目錄式預報：平均相同、叢集不同 ----
def borel(n, size):
    g = np.ones(size, int); z = np.ones(size, int)
    while z.any(): z = rng.poisson(n*z); g += z
    return g
mu, n_, J = T['PPE'], .5, 10000; nb_ = rng.poisson(mu*(1-n_), J); own = np.repeat(np.arange(J), nb_); gs = borel(n_, nb_.sum()); cnt = np.bincount(own, gs, J).astype(int)
out['catalog'] = dict(mean=float(cnt.mean()), var=float(cnt.var()), delta1=float(np.mean(cnt >= 25)), delta2=float(np.mean(cnt <= 25)), theory_var=mu/(1-n_)**2, hist=np.bincount(np.minimum(cnt, 60), minlength=61).tolist())
# ---- 8 完整世代 ETAS 的 M≥2.5 逐窗計數（第 7 頁的模擬，data/cache/experiments/p07_short_term）----
W7 = json.loads((ROOT/'data/cache/experiments/p07_short_term/windows.json').read_text()); r7 = W7['rows']; o7, m7, q7 = (np.array([r[a] for r in r7]) for a in ('obs25', 'mean25', 'q')); hi7 = o7 > q7[:, 1]
out['m25'] = dict(start=[r['start'] for r in r7], obs=o7.tolist(), mean=L(m7), lo=L(q7[:, 0]), hi=L(q7[:, 1]), below=int((o7 < q7[:, 0]).sum()), above=int(hi7.sum()), high=[int(o7[hi7].sum()), float(m7[hi7].sum())], rest=[int(o7[~hi7].sum()), float(m7[~hi7].sum())],
    full5=W7['full_total'], full5w=[r['full'] for r in r7], delta1=float(stats.poisson.sf(24, W7['full_total'])), sd=float(sum(r['var25'] for r in r7)**.5))
(ROOT/'book/_data/p10.json').write_text(json.dumps(out, default=float)); print({q: len(json.dumps(v, default=float)) for q, v in out.items()})
