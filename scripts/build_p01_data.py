"""第 1 頁（預報問題與實驗規格）用到的數字與圖資料 → book/_data/p01.json。

以 scripts/heavy.sh data/cache/research_env/venv/bin/python 執行；預設沿用既有區塊、只補缺的（版本擾動約 1 分鐘），加 --all 全部重算（約 6 分鐘，其中每日子窗計分約 3 分鐘）。預報一律呼叫 gdms_toolkit.italy_models，不另寫模型。
洩漏實驗的分數是 Poisson 聯合對數概似，除以目標數，與「誠實」版相減（自然對數，每顆目標）。
"""
from pathlib import Path
import json, sys
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from gdms_toolkit import italy as it, italy_models as im
h, cat, cells, win = it.load_horus(), it.experiment_catalog(), it.testing_cells(), it.forecast_windows()
tg, tl = it.target_events(cat), it.target_events(cat, 'learning'); om, N = it.bin_targets(tg), len(tg)
TARGET = ROOT/'book/_data/p01.json'
out = json.loads(TARGET.read_text()) if TARGET.exists() and '--all' not in sys.argv else {}
def score(F, o=om): return float((o * np.log(F)).sum() - F.sum())          # 逐窗、逐格箱
def gain(F, G): return (score(F) - score(G)) / N
def shape_gain(F, G): return float((om * np.log((F / F.sum()) / (G / G.sum()))).sum() / N)   # 兩份都縮放到相同總數
if 'cells' not in out:

    # ---- 1 篩選漏斗，以及測試期 M>=5 由 41 顆變 25 顆的去向 ----
    steps, f = [], h; add = lambda name, g: (steps.append([name, len(g), int((g.mb >= 5).sum())]), g)[1]
    f = add('全目錄', f); f = add('時間在 2021 年底以前', f[f.time < '2022-01-01']); f = add('排除非地震事件', f[f.is_earthquake])
    f = add('在收集區 S 內', f[f.in_cpti15]); f = add('深度 ≤ 40 km', f[f.depth <= 40]); f = add('取整規模 ≥ 2.5（模型輸入）', f[f.mb >= 2.5])
    out['funnel'] = steps
    g = h[(h.time >= '2012') & (h.time < '2022') & (h.mb >= 5)]; x, y = it.lonlat_to_km(g.lon, g.lat); g = g.assign(cell=it.cell_of(x, y))
    inS = g[g.in_cpti15]
    out['testing_m5'] = dict(all=len(g), S=len(inS), deep=int((inS.depth > 40).sum()), sea=int(((inS.depth <= 40) & (inS.cell < 0)).sum()), target=N,
        dropped=[[str(r.time)[:10], r.lat, r.lon, r.depth, r.mw, int(r.cell)] for r in inS[(inS.depth > 40) | (inS.cell < 0)].itertuples()])
    near = cat[cat.in_R & (cat.period == 'testing') & cat.mw.between(4.845, 5.055)].sort_values('mw')
    out['near'] = [[str(r.time)[:16], r.mw, r.sig_mw, r.mb, r.cell] for r in near.itertuples()]
    out['raw_ge5'] = dict(learning=int((tl.mw >= 5).sum()), testing=int((tg.mw >= 5).sum()), learning_mb=len(tl), testing_mb=N)
    out['sigma'] = dict(median=float(h.sig_mw.median()), targets=[float(tg.sig_mw.min()), float(tg.sig_mw.max())])

    # ---- 2 非地震事件的發生時刻（UTC） ----
    hr = lambda s: np.bincount(h.time[s].dt.hour, minlength=24)
    flag, eq_ = ~h.is_earthquake, h.is_earthquake
    A, B_ = hr(flag), hr(eq_ & (h.time >= '2012-05-01'))
    P05 = hr(eq_ & (h.time >= '2005') & (h.time < '2012-05-01') & h.mw.between(1, 2))
    out['hours'] = dict(flag=A.tolist(), quake=B_.tolist(), before=P05.tolist(), share=[float(v[7:15].sum()/v.sum()) for v in (A, B_, P05)], n_flag=int(flag.sum()),
        in_S=int((flag & h.in_cpti15).sum()), in_S_ge25=int((flag & h.in_cpti15 & (h.mb >= 2.5)).sum()), first=str(h.time[flag].min())[:10],
        biggest=[str(h.time[flag & (h.mw == h.mw[flag].max())].iloc[0])[:16], float(h.mw[flag].max())])

    # ---- 3 時刻與深度的佔位值、重複列 ----
    S = h[eq_ & h.in_cpti15 & (h.time < '2022')]
    dup = h.duplicated(['time', 'lat', 'lon'])
    out['quality'] = dict(midnight=int((h.time == h.time.dt.normalize()).sum()), midnight_last=str(h.time[h.time == h.time.dt.normalize()].max())[:10], dup=int(dup.sum()), dup_midnight=int((dup & (h.time == h.time.dt.normalize())).sum()),
        dup_etna=int((dup & (h.time >= '2018-12-25') & (h.time < '2018-12-27')).sum()), depth0=int((S.depth == 0).sum()), depth10=int((S.depth == 10).sum()), n_S=len(S), deep=int((S.depth > 40).sum()), zero_mw=int((cat.mw == 0).sum()))

    # ---- 4 邊界效應：來源只取 R 內，或取整個 S ----
    c5 = cells[['x0', 'y0']].round(1); key = set(map(tuple, c5.to_numpy()))
    L = it.SPEC.cell_side_km
    neigh = np.array([sum((round(a + dx * L, 1), round(b + dy * L, 1)) in key or any(abs(a + dx * L - p) < 1 and abs(b + dy * L - q) < 1 for p, q in key)
                          for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1))) for a, b in c5.to_numpy()])
    edge = neigh < 4
    res = {'n_edge': int(edge.sum())}
    for name, fn, kw in (('PPE', im.ppe_forecast, {}), ('EEPAS', im.eepas_forecast, {}), ('ETAS', im.etas_forecast, {})):
        full = im.get_forecast(name).sum((0, 2)); cut = fn(cat[cat.in_R].reset_index(drop=True), win).sum((0, 2))
        if name != 'ETAS': assert np.allclose(fn(cat, win).sum((0, 2)), full, rtol=1e-6)
        r = cut / full
        res[name] = dict(full=full.sum(), cut=cut.sum(), edge=float(cut[edge].sum() / full[edge].sum()), inner=float(cut[~edge].sum() / full[~edge].sum()), worst=float(r.min()), worst_cell=int(r.argmin()), ratio=r.tolist())
    out['edge'] = res

    # ---- 5 洩漏實驗 ----
    ppe, etas, sup = (im.get_forecast(k) for k in ('PPE', 'ETAS', 'SUP'))
    leak = {'base': dict(PPE=gain(ppe, sup), ETAS=gain(etas, sup))}
    c2 = cat.copy(); c2['t_days'] = np.where(c2.mb >= 5, 0.0, c2.t_days)          # 所有來源都「已經發生」
    fut = im.ppe_forecast(c2, win); leak['future'] = dict(total=[ppe.sum(), fut.sum()], gain=gain(fut, ppe), shape=shape_gain(fut, ppe))
    # 同一個洩漏換一組較窄的平滑距離，誠實版與洩漏版都重算
    leak['by_d'] = []
    for d in (3., 5., 10., 20., 30., 50.):
        p = dict(im.PARAMS['PPE'], d=d); a, b = im.ppe_forecast(cat, win, params=p), im.ppe_forecast(c2, win, params=p)
        leak['by_d'].append([d, shape_gain(a, ppe), shape_gain(b, ppe)])
    json.dump(leak, sys.stdout, indent=1); print()

    # 「逐日更新」冒充「三個月前發出」
    days = pd.DataFrame(dict(t1=(win.t1.to_numpy()[:, None] + np.arange(91) * win.t2.iloc[0].__sub__(win.t1.iloc[0]) / 91).ravel())); days['t2'] = days.t1 + it.SPEC.window_days / 91
    daily = im.etas_forecast(cat[cat.mb >= 2.5].reset_index(drop=True), days).reshape(40, 91, 177, 25).sum(1)
    chk = im.etas_forecast(cat[cat.mb >= 2.5].reset_index(drop=True), win); leak['etas_check'] = float(abs(chk - etas).max())
    leak['daily'] = dict(total=[etas.sum(), daily.sum()], gain=gain(daily, etas), shape=shape_gain(daily, etas))
    print(leak['daily'], leak['etas_check'])
    out['leak'] = leak

    # ---- 6 選區：只靠 2012 年以後的 M>=4 才有資格的格 ----
    b4 = cat[cat.in_R & (cat.mb >= 4)]; pre, post = set(b4.cell[b4.year < 2012]), set(b4.cell[b4.year >= 2012])
    out['cells'] = dict(pre=len(pre), only_post=sorted(map(int, post - pre)), none=177 - len(pre | post), targets=int(tg.cell.isin(post - pre).sum()), per_target=float(np.log(177 / 174)))

# ---- 7 目錄版本：同一批目標，只換模型看到的來源規模 ----
if 'version' not in out:
    raw = [pd.read_csv(it.ITALY_DIR/f'HORUS_Ita_Catalog{k}.txt', sep='\t', header=0, usecols=range(15), dtype=str, keep_default_na=False) for k in ('', '_o')]
    mw = [r.iloc[:, 9].astype(float).to_numpy() for r in raw]; q = raw[0].iloc[:, :6].astype(float).to_numpy()
    sec = pd.to_datetime(dict(year=q[:, 0].astype(int), month=q[:, 1].astype(int), day=q[:, 2].astype(int))) + pd.to_timedelta(q[:, 3]*3600 + q[:, 4]*60 + np.clip(q[:, 5], 0, 59.999), unit='s')
    order = pd.DataFrame(dict(time=sec)).sort_values('time').index.to_numpy()
    assert np.allclose(mw[0][order], h.mw)
    keep = (h.is_earthquake & h.in_cpti15 & (h.depth <= 40) & (h.time < '2022-01-01')).to_numpy(); mo = mw[1][order][keep]
    assert len(mo) == len(cat); rnd = lambda v: np.floor(v*10 + .5)/10
    c_o = cat.assign(mb=rnd(mo)); ver = dict(moved=int((abs(c_o.mb - cat.mb) > .01).sum()), n=len(cat), ge25=[int((cat.mb >= 2.5).sum()), int((c_o.mb >= 2.5).sum())],
        targets=[[len(it.target_events(v, p)) for p in ('learning', 'testing')] for v in (cat, c_o)])
    base = {k: im.get_forecast(k) for k in ('PPE', 'EEPAS')}; fn = dict(PPE=im.ppe_forecast, EEPAS=im.eepas_forecast)
    for k in fn:
        F = fn[k](c_o, win); ver[k] = dict(total=float(F.sum()), gain=gain(F, base[k]))
    rng = np.random.default_rng(12); ver['noise'] = {}
    for k, reps in (('PPE', 20), ('EEPAS', 6)):
        rows = []
        for _ in range(reps):
            c_n = cat.assign(mb=rnd(cat.mw + rng.normal(0, .2, len(cat)))); c_n.loc[c_n.mb > 7.4, 'mb'] = 7.4
            F = fn[k](c_n, win); rows.append([float(F.sum()), gain(F, base[k]), shape_gain(F, base[k])])
        ver['noise'][k] = rows
    out['version'] = ver; print(ver)
# ---- 8 正文引用的零星計數 ----
if 'extra' not in out:
    yc = lambda m, a, b: float(((cat.mb >= m) & cat.year.between(a, b)).sum() / (b - a + 1))
    wi = np.searchsorted(win.t1, tg.t_days, side='right'); em = (tg.time >= '2012-05-20') & (tg.time < '2012-06-01'); ce = (tg.time >= '2016-08-24') & (tg.time < '2017-02-01')
    out['extra'] = dict(S=len(cat), R=int(cat.in_R.sum()), m5_S=int((cat.mb >= 5).sum()), m5_R=int((cat.in_R & (cat.mb >= 5)).sum()), src_S=int((cat.mb >= 2.5).sum()), src_R=int((cat.in_R & (cat.mb >= 2.5)).sum()),
        per_year={str(m): [yc(m, 1960, 1969), yc(m, 2010, 2019)] for m in (2.5, 4.0)}, windows_hit=int(len(set(wi))), emilia=int(em.sum()), central=int(ce.sum()), cells_hit=int(tg.cell.nunique()),
        totals={k: float(im.get_forecast(k).sum()) for k in im.MODELS}, smallest=float(min(im.get_forecast(k).min() for k in im.MODELS)), occupied=int((om > 0).sum()), active_max=int(om.sum(2).max()), area=float(cells.area_km2.sum()), area_S=float(abs(np.sum(it.collection_polygon().x_km.values[:-1]*it.collection_polygon().y_km.values[1:]-it.collection_polygon().x_km.values[1:]*it.collection_polygon().y_km.values[:-1]))/2))
    print(out['extra'])
# ---- 9 每日更新對每季更新：兩者都投影到同一組子窗（每季 91 個，各 91.31/91 天），逐子窗計分 ----
if 'subwin' not in out:
    src = cat[cat.mb >= 2.5].reset_index(drop=True); step = it.SPEC.window_days / 91; P = im.PARAMS['ETAS']
    sub = pd.DataFrame(dict(t1=(win.t1.to_numpy()[:, None] + np.arange(91)*step).ravel())); sub['t2'] = sub.t1 + step
    A = im.etas_forecast(src, sub)                                          # 每個子窗開始時更新歷史
    sp = im.etas_space_matrix(src, cells, P); ti = src.t_days.to_numpy(); prod = P['K']*np.exp(P['alpha']*(src.mb.to_numpy() - P['m_c'])); gr = im._gr_bin_mass(it.magnitude_edges(), P['m_c'])
    bg = im.etas_forecast(src.assign(t_days=1e9), win)[0]/91                # 沒有任何歷史時只剩背景
    H = lambda x: (x + P['c'])**(1 - P['p'])
    B = np.empty_like(A)                                                    # 歷史停在季初，但保留它自己的 Omori 衰減
    for i in range(len(sub)):
        a, b, use = sub.t1[i], sub.t2[i], ti < win.t1[i//91]
        B[i] = bg + (sp[use]*(prod[use]*(H(a - ti[use]) - H(b - ti[use]))/(P['p'] - 1))[:, None]).sum(0)[:, None]*gr
    Q = im.get_forecast('ETAS'); assert np.allclose(B.reshape(40, 91, 177, 25).sum(1), Q, rtol=1e-6)
    U = np.repeat(Q/91, 91, axis=0)                                         # 另一種投影：平均分到每個子窗
    k = np.searchsorted(sub.t1, tg.t_days, side='right') - 1; mb = np.rint(tg.mb.to_numpy()*10).astype(int) - 50; c = tg.cell.to_numpy()
    assert ((tg.t_days.to_numpy() >= sub.t1.to_numpy()[k]) & (tg.t_days.to_numpy() < sub.t2.to_numpy()[k])).all()
    lr = np.log(A[k, c, mb]/B[k, c, mb]); fresh = np.array([((ti >= win.t1[q//91]) & (ti < sub.t1[q]) & (src.mb >= 5)).any() for q in k])
    out['subwin'] = dict(step=step, total=[float(A.sum()), float(B.sum())], gain=float((lr.sum() - A.sum() + B.sum())/N), logratio=float(lr.mean()), gain_uniform=float((np.log(A[k, c, mb]/U[k, c, mb]).sum() - A.sum() + U.sum())/N),
        each=[[str(t)[:16], float(v)] for t, v in zip(tg.time, lr)], ge1=int((lr > np.log(2)).sum()))
    print(out['subwin'])

# ---- 10 審查後補算 ----
if 'review' not in out:
    e = np.array(out['edge']['PPE']['ratio']); e2 = np.array(out['edge']['EEPAS']['ratio']); key = cells[['x0', 'y0']].to_numpy(); L = it.SPEC.cell_side_km
    ed = np.array([sum((np.abs(key - (q + np.array(v)*L)).max(1) < 1).any() for v in ((1, 0), (-1, 0), (0, 1), (0, -1))) for q in key]) < 4; assert ed.sum() == out['edge']['n_edge']
    rng = np.random.default_rng(12); rnd = lambda v: np.floor(v*10 + .5)/10; grp = {'<4.9': cat.mb < 4.85, '4.9': (cat.mb > 4.85) & (cat.mb < 4.95), '5.0': (cat.mb > 4.95) & (cat.mb < 5.05), '>5.0': cat.mb > 5.05}; inc = {g: [] for g in grp}
    for _ in range(20):
        nb = np.minimum(rnd(cat.mw + rng.normal(0, .2, len(cat))), 7.4)
        for g, sel in grp.items(): inc[g].append(float(im.ppe_forecast(cat.assign(mb=np.where(sel, nb, cat.mb)), win).sum() - im.get_forecast('PPE').sum()))
    G = {k: im.get_forecast(k) for k in im.MODELS}
    out['review'] = dict(edge_mean=dict(PPE=[float(e[ed].mean()), float(e[~ed].mean())], EEPAS=[float(e2[ed].mean()), float(e2[~ed].mean())]), inc={g: float(np.mean(v)) for g, v in inc.items()},
        logratio={k: float((om*np.log(G[k]/G['SUP'])).sum()/N) for k in ('PPE', 'ETAS', 'EEPAS')}, neg_depth=[[str(r.time)[:19], r.depth, r.mb, int(r.cell)] for r in cat[cat.depth < 0].itertuples()],
        y2016=int(((cat.year == 2016) & (cat.mb >= 2.5)).sum()), y2010=int(((cat.year == 2010) & (cat.mb >= 2.5)).sum()), flag_before2022=int(((~h.is_earthquake) & (h.time < '2022')).sum()), flag_mb=[int(((~h.is_earthquake) & (h.mb >= 2.5)).sum()), float(h.mw[~h.is_earthquake].max())])
    print(out['review'])
# ---- 11 測試期 25 顆對論文 27 顆：換回較早的 ML→Mw 換算式（2010 年底前仍在用的那一條）----
if 'target27' not in out:
    o = pd.read_csv(it.ITALY_DIR/'HORUS_Ita_DataOrigin_o.txt', sep='\t', header=0, usecols=[0, 1, 2, 3, 4, 5, 18, 19, 22, 27, 28, 29], names=['y', 'mo', 'd', 'h', 'mi', 's', 'src', 'ml', 'mt', 'how', 'mw', 'sig'], low_memory=False)
    o = o[(o.y >= 2009) & (o.y <= 2021) & (o.how.astype(str).str.strip() == 'Ml') & o.src.astype(str).str.contains('ISID')]
    o[['ml', 'mw', 'sig']] = o[['ml', 'mw', 'sig']].apply(pd.to_numeric, errors='coerce'); o = o.dropna(subset=['ml', 'mw'])
    o['time'] = pd.to_datetime(dict(year=o.y.astype(int), month=o.mo.astype(int), day=o.d.astype(int))) + pd.to_timedelta(o.h*3600 + o.mi*60 + o.s.clip(0, 59.999), unit='s')
    old, new = lambda m: 1.066*m - .164, lambda m: 1.035*m - .030
    hit = lambda f, a, b: int((abs(o.mw - f(o.ml)) < 6e-4)[(o.y >= a) & (o.y <= b)].sum())
    m = cat.assign(key=cat.time.dt.round('10ms')).merge(o.assign(key=o.time.dt.round('10ms')).drop_duplicates('key')[['key', 'ml', 'mw', 'sig']].rename(columns=dict(mw='mw_o', sig='sig_o')), on='key', how='left'); assert len(m) == len(cat)
    sel = m.ml.notna() & (m.year >= 2011); m2 = m.assign(mw=np.where(sel, old(m.ml), m.mw)); m2['mb'] = np.where(sel, np.floor(m2.mw*10 + .5 + 1e-9)/10, m.mb)
    T2 = it.target_events(m2); extra = T2[~T2.time.isin(tg.time)]; o2 = om.copy()
    for r in extra.itertuples(): o2[np.searchsorted(win.t1, r.t_days, side='right') - 1, r.cell, int(round(r.mb*10)) - 50] += 1
    ig = lambda w, k: float((w*np.log(im.get_forecast(k)/im.get_forecast('SUP'))).sum() - im.get_forecast(k).sum() + im.get_forecast('SUP').sum())/float(w.sum())
    out['target27'] = dict(n=[len(it.target_events(m2, 'learning')), len(T2)], lost=int((~tg.time.isin(T2.time)).sum()), extra=[[str(r.time)[:19], int(r.cell)] for r in extra.itertuples()],
        ml_only=[[str(r.time)[:19], float(r.ml), float(r.mw_o), float(old(r.ml)), float(r.sig_o)] for r in m[sel & m.in_R & (m.ml >= 4.75)].itertuples()],
        fits=dict(old=[hit(old, 2009, 2010), hit(old, 2011, 2021)], new=[hit(new, 2009, 2010), hit(new, 2011, 2021)]),
        gain25={k: ig(om, k) for k in ('PPE', 'ETAS', 'EEPAS')}, gain27={k: ig(o2, k) for k in ('PPE', 'ETAS', 'EEPAS')})
    print(out['target27'])
# ---- 12 收集區的深度分布 ----
if 'depth' not in out:
    s = h[h.is_earthquake & h.in_cpti15 & (h.time < '2022')]; d = s[s.depth > 40]; b = s[s.mb >= 5]
    out['depth'] = dict(hist=np.histogram(s.depth.clip(lower=0), bins=np.arange(0, 101))[0].tolist(), n=len(s), deep=len(d), deep_abroad=float((~d.in_italy).mean()), over100=int((s.depth > 100).sum()),
        m5=[len(b), int((b.depth > 40).sum())], negative=[[str(r.time)[:16], r.depth, r.mw] for r in s[s.depth < 0].itertuples()], first=[str(h.time.iloc[0])[:10], float(h.depth.iloc[0]), float(h.mw.iloc[0])])
    print(out['depth'])
TARGET.write_text(json.dumps(out, ensure_ascii=False, indent=0, default=float) + '\n')
