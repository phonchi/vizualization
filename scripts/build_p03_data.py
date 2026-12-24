"""第 3 頁（b 值與完整度）用到的數字與圖資料 → book/_data/p03.json。

以 data/cache/research_env/venv/bin/python 執行，約半分鐘。資料：HORUS，經 gdms_toolkit.italy 篩選；門檻一律寫箱心。
"""
from pathlib import Path
import json, sys
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import betabinom, chi2, norm
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from gdms_toolkit import italy as it, italy_models as im
DM, L = .1, np.log(10); cat = it.experiment_catalog(); R = cat[cat.in_R]; learn = R[R.period == 'learning']; out = {}
def b_fit(m, mc):
    x = m[m >= mc - DM/2]; u = x.mean() - mc; b = np.log1p(DM/u)/(DM*L)
    return b, L*b*b*x.std(ddof=1)/np.sqrt(len(x)), len(x)
def hist(m): return np.bincount(np.rint(m[m > 0]/DM).astype(int))

# ---- 1 各年代：直方圖、累積年率、b 對門檻 ----
ERAS = {'1960–1980': (1960, 1980, 4.0), '1981–1989': (1981, 1989, 3.0), '1990–2002': (1990, 2002, 2.5), '2005–2011': (2005, 2011, 1.8), '2012–2021': (2012, 2021, 1.8), '1990–2011': (1990, 2011, 2.5)}
out['eras'] = {}
for name, (a, z, mc) in ERAS.items():
    m = R.mb[R.year.between(a, z)].round(1).to_numpy(); k = hist(m); mcs = [round(i*.1, 1) for i in range(10, 49) if (m >= i*.1-.05).sum() >= 50]
    f = [b_fit(m, c) for c in mcs]
    out['eras'][name] = dict(years=z-a+1, lit_mc=mc, hist=k.tolist(), mcs=mcs, b=[q[0] for q in f], se=[q[1] for q in f], n=[q[2] for q in f])
E = out['eras']; at = lambda era, c: tuple(E[era][q][E[era]['mcs'].index(c)] for q in ('b', 'se', 'n'))
out['b_at'] = {f'{e}|{c}': at(e, c) for e in E for c in (1.8, 2.5, 3.0, 4.0) if c in E[e]['mcs']}
def stat(era, c): v = np.array(E[era]['hist'])[round(c*10):]; return int(v.sum()), int((np.arange(len(v))*v).sum())
def lr(a, b):
    """離散（幾何）模型的概似比；p_exact 是給定總超額格數後的條件檢定，雙尾取較小尾的 2 倍。"""
    (n1, s1), (n2, s2) = a, b; f = lambda n, s, r: n*np.log(1-r)+s*np.log(r); r0 = (s1+s2)/(n1+n2+s1+s2)
    v = 2*(f(n1, s1, s1/(n1+s1))+f(n2, s2, s2/(n2+s2))-f(n1, s1, r0)-f(n2, s2, r0)); bb = betabinom(s1+s2, n1, n2)
    return dict(lr=v, p=float(chi2.sf(v, 1)), p_exact=float(2*min(bb.cdf(s1), bb.sf(s1-1))))
out['lr_60_90_at25'] = lr(stat('1960–1980', 2.5), stat('1990–2011', 2.5)); out['lr_60_90_at_mc'] = lr(stat('1960–1980', 4.0), stat('1990–2011', 2.5)); out['lr_60_90_at4'] = lr(stat('1960–1980', 4.0), stat('1990–2011', 4.0))

# ---- 2 開場與 1.084 的來源 ----
m = learn.mb.round(1).to_numpy(); b, se, n = b_fit(m, 2.5); n5 = len(it.target_events(cat, 'learning'))
out['open'] = dict(n25=n, n5=n5, b=b, se=se, secant=np.log10(n/n5)/2.5, extrap=n*10**(-b*2.5), extrap_1084=n*10**(-1.084*2.5), zero=int((learn.mb == 0).sum()), heap={f'{c}': int((m == c).sum()) for c in (1.9, 2.0, 2.1)}, sig_median=float(learn.sig_mw[learn.mb >= 2.45].median()))

# ---- 3 Mc 隨年代：逐年 MaxC+0.2、三年窗 b 穩定（k=0..4 平均，差距小於一個標準誤） ----
def maxc(k): return k.argmax()*DM + .2
def stab(m):
    for i in range(8, 46):
        if (m >= i*DM-.05).sum() < 100: return None
        bi, si, _ = b_fit(m, i*DM); later = [b_fit(m, (i+s)*DM)[0] for s in range(5) if (m >= (i+s)*DM-.05).sum() > 20]
        if len(later) == 5 and abs(np.mean(later)-bi) <= si: return round(i*DM, 1)
yrs = list(range(1960, 2022)); pos = R[R.mb > 0]; by = {y: pos.mb[pos.year == y].round(1).to_numpy() for y in yrs}
tri = {y: np.concatenate([by[q] for q in range(max(1960, y-2), y+1)]) for y in yrs}
out['yearly'] = dict(year=yrs, n=[len(by[y]) for y in yrs], maxc=[round(maxc(hist(by[y])), 1) if len(by[y]) >= 100 else None for y in yrs], stab=[stab(tri[y]) if y >= 1962 else None for y in yrs])

# ---- 4 逐格 ----
g = learn[learn.mb > 0].groupby('cell').mb; mcell, ncell = [None]*177, [0]*177
for j, v in g:
    ncell[int(j)] = len(v)
    if len(v) >= 100: mcell[int(j)] = round(float(maxc(hist(v.to_numpy()))), 1)
out['cells'] = dict(mc=mcell, n=ncell)

# ---- 5 大震後的規模—時間圖 ----
def seq(day, days, n_max=None):
    d = cat[(cat.time >= day)].head(200000); main = d[(d.time < np.datetime64(day)+np.timedelta64(1, 'D'))]; main = main.loc[main.mb.idxmax()]
    tau = (d.time-main.time).dt.total_seconds()/86400; ok = (np.hypot(d.x_km-main.x_km, d.y_km-main.y_km) <= 50) & (tau > 0) & (tau <= days) & (d.mb > 0)
    return dict(main=float(main.mb), time=str(main.time)[:16], t=tau[ok].tolist(), m=d.mb[ok].round(1).tolist())
out['laquila'] = seq('2009-04-06', 30); out['norcia'] = seq('2016-10-30', 30)
for s in ('laquila', 'norcia'):
    t, mm = np.array(out[s]['t']), np.array(out[s]['m']); out[s]['frac_small'] = {lab: [int(((t > a) & (t <= z) & (mm < 2.45) & (mm >= 1.45)).sum()), int(((t > a) & (t <= z) & (mm >= 2.45)).sum())] for lab, a, z in (('0–1 h', 0, 1/24), ('1–6 h', 1/24, .25), ('6–24 h', .25, 1), ('1–7 d', 1, 7), ('7–30 d', 7, 30))}
    out[s]['t'] = [float(f'{v:.3g}') for v in t]   # 分組完成後才縮減精度，只供繪圖

# ---- 5b Norcia 前 1000 顆：b 對差值門檻，與合成餘震（p03_stai 的設定）對照 ----
H = it.load_horus(); H = H[(H.time >= '2016-10-30') & (H.time < '2016-11-02')]; mn = H.loc[H.mw.idxmax()]
far = 111.19*np.hypot(H.lat-mn.lat, (H.lon-mn.lon)*np.cos(np.radians(mn.lat))); q = H[(far <= 50) & (H.time >= mn.time)].head(1000).mb.round(1).to_numpy()
def simple(x, x0): x = x[x >= x0-DM/2]; v = np.log1p(DM/(x.mean()-x0))/(DM*L); return [v, v/np.sqrt(len(x)), len(x)]
dcs = [round(.1*i, 1) for i in range(1, 9)]; d = np.round(np.diff(q), 1); srng = np.random.default_rng(11)
def synth(n=9000, T=17/24, c=.01):
    t = np.sort(c*((1+T/c)**srng.random(n)-1)); v = np.floor((1.5-DM/2+srng.exponential(1/L, n))/DM+.5)*DM; return v[srng.random(n) < norm.cdf((v-(6.6-4.5-.75*np.log10(t)))/.2)]
sims = np.array([[simple(np.diff(v), c)[0] for c in dcs] for v in (synth() for _ in range(400))])
out['bpos'] = dict(dc=dcs, pos=[simple(d, c) for c in dcs], neg=[simple(-d, c) for c in dcs], sim_mean=sims.mean(0).tolist(), sim_sd=sims.std(0).tolist())

# ---- 6 KS：模擬時重估與不重估 b 的實際誤報率（名目 10%，N=300，b=1） ----
rng = np.random.default_rng(3); r0 = 10**-.1
def dist(h, r): return abs(1-r**np.arange(1, len(h)+1)-h.cumsum()/h.sum()).max()
def rhat(h): j = (np.arange(len(h))*h).sum()/h.sum(); return j/(1+j)
def pval(h, refit, sims=200):
    r, n = rhat(h), h.sum(); d0 = dist(h, r); s = [np.bincount(rng.geometric(1-r, n)-1) for _ in range(sims)]
    return np.mean([dist(x, rhat(x) if refit else r) >= d0 for x in s])
hs = [np.bincount(rng.geometric(1-r0, 300)-1) for _ in range(1000)]
out['ks_size'] = dict(refit=float(np.mean([pval(h, True) < .1 for h in hs])), fixed=float(np.mean([pval(h, False) < .1 for h in hs])))

# ---- 7 Weichert：省略沒有事件的規模箱會差多少 ----
pre = R[R.year <= 2011]; mm, yy = pre.mb.round(1).to_numpy(), pre.year.to_numpy(); grid = np.arange(25, 75); start = np.select([grid >= 40, grid >= 30], [1960, 1981], 1990)
k = np.array([((np.rint(mm/DM) == q) & (yy >= s)).sum() for q, s in zip(grid, start)]); T = 2012-start
def weichert(keep):
    w = lambda b: T[keep]*10**(-b*(grid[keep]-25)*DM); return minimize_scalar(lambda b: -(k[keep]*np.log(w(b)/w(b).sum())).sum(), bounds=(.5, 2), method='bounded').x
out['weichert'] = dict(all_bins=weichert(k >= 0), nonempty=weichert(k > 0), n_empty=int((k == 0).sum()))

# ---- 8 對後面模型的影響 ----
P = im.PARAMS['EEPAS']; imp = {}
for v in (.977, 1.084, 1.184):
    B = v*L; edges = it.magnitude_edges(); mass = np.exp(-B*(edges[:-1]-5))-np.exp(-B*(edges[1:]-5))
    imp[f'{v}'] = dict(beta=B, p6=float(np.exp(-B)), m6_share=float(mass[10:].sum()), eta=(1-P['mu'])*np.exp(-B*(P['aM']+B*P['sM']**2/2)))
out['impact'] = imp
(ROOT/'book/_data/p03.json').write_text(json.dumps(out, ensure_ascii=False, default=float)+'\n')
show = {k: v for k, v in out.items() if k in ('b_at', 'open', 'bpos', 'ks_size', 'weichert', 'impact') or k.startswith('lr')}; print(json.dumps(show, ensure_ascii=False, indent=1, default=float))
print(out['yearly']); print([v for v in mcell if v is None].__len__(), np.unique([v for v in mcell if v], return_counts=True))
for s in ('laquila', 'norcia'): print(s, out[s]['main'], len(out[s]['t']), out[s]['frac_small'])
