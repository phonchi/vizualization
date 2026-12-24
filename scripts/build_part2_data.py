"""第二部的統計示例：地下水與地磁小時資料（循序掃描一次 tgz）→ book/_data/part2.json。經 scripts/heavy.sh 以 .venv 執行。"""
import io, json, sys, tarfile, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy import signal
warnings.filterwarnings('ignore'); ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT)]
import gdms_toolkit as gt
from gdms_toolkit.download import CACHE_DIR
C = CACHE_DIR/'part2_hourly.pkl'; L = lambda a, n=4: [None if not np.isfinite(v) else round(float(v), n) for v in np.asarray(a, float)]; out = {}
if not C.exists():
    fr = {}
    with tarfile.open(CACHE_DIR/'edu-gw-hualien2024.tgz', 'r|gz') as tar:
        for m in tar:
            n = Path(m.name).name
            if m.isfile() and n[:8].isdigit() and '.' in n: d = pd.read_csv(io.BytesIO(tar.extractfile(m).read()), index_col='Time', parse_dates=True); d.columns = ['w', 'p', 'tb', 'tu']; d = d.replace({9999.: np.nan, 88.: np.nan}); fr.setdefault(n.split('.')[1], []).append(d[['w', 'p']].resample('1min').mean())
    pd.to_pickle({k: pd.concat(v).sort_index() for k, v in fr.items()}, C)
G = pd.read_pickle(C)
for v in G.values(): v.index = v.index-pd.Timedelta(hours=8)      # 檔內是臺灣時間，轉 UTC
print({k: (len(v), str(v.index[0]), str(v.index[-1]), int(v.w.isna().sum())) for k, v in G.items()})
EQ = pd.Timestamp('2024-04-02 23:58:11')
TIDE = dict(M2=12.4206012, S2=12., N2=12.65834751, K1=23.93447213, O1=25.81933871); acf = lambda r, l=1: float(np.corrcoef(r[l:], r[:-l])[0, 1])
def fit(X, y, lags=48):
    V = np.linalg.inv(X.T@X); b = V@X.T@y; r = y-X@b; n, k = X.shape; u = X*r[:, None]; S = u.T@u
    for l in range(1, lags+1): g = u[l:].T@u[:-l]; S += (1-l/(lags+1))*(g+g.T)
    return dict(b=float(b[0]), se=float(np.sqrt(V[0, 0]*(r@r)/(n-k))), nw=float(np.sqrt((V@S@V)[0, 0])), rho=acf(r), R2=float(1-r.var()/y.var()), n=n), b, r
q = G['TUN'].resample('1h').mean(); pre = q.loc[:'2024-04-02 22:00'].dropna(); y, p = pre.w.to_numpy(), pre.p.to_numpy(); t = (pre.index-pre.index[0]).total_seconds().to_numpy()/3600; one = np.ones(len(t)); tc = (t-t.mean())/t.std(); H = [f(2*np.pi*t/v) for v in TIDE.values() for f in (np.cos, np.sin)]
reg = {}; reg['only'], _, r0 = fit(np.column_stack([p-p.mean(), one]), y); reg['trend'], _, _ = fit(np.column_stack([p-p.mean(), one, tc, tc**2]), y); reg['tide'], b2, r2 = fit(np.column_stack([p-p.mean(), one, tc, tc**2]+H), y); hp = lambda x: x-pd.Series(x).rolling(48, center=True, min_periods=48).mean().to_numpy(); yy, pp = hp(y), hp(p); k = np.isfinite(yy); reg['highpass'], _, r3 = fit(np.column_stack([pp[k]-pp[k].mean(), one[k]]+[h[k] for h in H]), yy[k]); reg['diff'], _, _ = fit(np.column_stack([np.diff(p)-np.diff(p).mean(), one[1:]]+[np.diff(h) for h in H]), np.diff(y))
out['reg'] = reg; out['amp'] = {k: float(np.hypot(*b2[4+2*i:6+2*i])) for i, k in enumerate(TIDE)}; out['tun'] = dict(t=[str(a)[:16] for a in q.index], w=L(q.w, 2), p=L(q.p, 2)); out['resid'] = dict(only=L(r0, 3), tide=L(r2, 3), acf_only=[acf(r0, l) for l in range(1, 73)], acf_hp=[acf(r3, l) for l in range(1, 73)])
# 虛假迴歸：與地下水無關的隨機漫步
rng = np.random.default_rng(2); ts = []
for _ in range(2000): a, b = rng.standard_normal((2, 791)).cumsum(1); a -= a.mean(); s = (a@(b-b.mean()))/(a@a); e = b-b.mean()-s*a; ts.append(s/np.sqrt((e@e)/789/(a@a)))
out['spurious'] = dict(rate=float(np.mean(np.abs(ts) > 1.96)), med=float(np.median(np.abs(ts))))
# 頻譜：不同視窗長度能否分開 M2 與 S2
z = pre.w-np.polyval(np.polyfit(t, y, 2), t); out['psd'] = {}
for days in (4, 16, 32): n = days*24; f, P = signal.welch(z.to_numpy(), fs=1, nperseg=n, nfft=8192, detrend='linear'); m = (f > 1/14) & (f < 1/11); out['psd'][str(days)] = dict(period=L(1/f[m], 3), P=L(P[m], 4), seg=int((len(z)-n)//(n//2)+1))
# 氣壓日變化的相位（檔內時間，判定時區用）
u = G['TUN'].p.dropna(); u = u-u.rolling(1440, center=True).mean(); hr = (u.index+pd.Timedelta(hours=8)).hour; out['tide_p'] = L(u.groupby(hr).mean(), 3)
# 主震階變（前後各 30 分鐘平均、中間空 20 分鐘），對照震前每一分鐘的同一統計量；到時與振盪用 1 秒資料
W = gt.load_stations('GW').drop_duplicates('station_code').set_index('station_code'); out['step'] = {}; ev = dict(lat=23.8757, lon=121.5735, depth=19.7)
for st in ('TUN', 'DON', 'NAB', 'CHI'):
    m = G[st].w.rolling(30).mean(); d = (m.shift(-40)-m.shift(10)); e0 = pd.Timestamp('2024-04-02 23:58'); bg = d.loc[:'2024-04-02 22:30'].dropna(); r = gt.read_groundwater(CACHE_DIR/'edu-gw-hualien2024.tgz', st, start='2024-04-02', end='2024-04-03', resample=None).water_level_cm; r.index = r.index.tz_localize(None)
    q = r.loc[EQ-pd.Timedelta('20min'):EQ]; sd = float((q-q.rolling(60).median()).std()); z = r.loc[EQ:EQ+pd.Timedelta('10min')]-q.iloc[-60:].median(); first = z[z.abs() > max(8*sd, .1)].index[0]; la, lo = W.loc[st, ['lat', 'lon']].astype(float); dist = float(np.hypot((la-ev['lat'])*111.2, (lo-ev['lon'])*111.2*np.cos(np.radians(24)))); dt = (first-EQ).total_seconds()
    s1 = r.diff(); ratio = float(s1.loc[EQ:EQ+pd.Timedelta('5min')].std()/s1.loc[EQ-pd.Timedelta('10min'):EQ].std()); tide = lambda x: float((x-x.rolling(1440, center=True).mean()).std())
    out['step'][st] = dict(ev=float(d[e0]), n=len(bg), q95=float(np.percentile(bg.abs(), 95)), mx=float(bg.abs().max()), exceed=int((bg.abs() >= abs(d[e0])).sum()), dist=dist, dt=dt, v=float(np.hypot(dist, ev['depth'])/dt), p2p=float(z.max()-z.min()), ratio=ratio, sd_pre=tide(G[st].w.loc['2024-03-20':'2024-04-01']), sd_post=tide(G[st].w.loc['2024-04-05':'2024-04-17'])); print(st, out['step'][st])
# 地磁
def mag(f, s): return gt.read_geomagnetic(CACHE_DIR/f'edu-mag-{f}.tgz', s, resample='1min')
c2 = CACHE_DIR/'part2_mag.pkl'
if not c2.exists(): pd.to_pickle({'XCG': mag('hualien2024', 'XCG'), 'CSG': mag('csg', 'CSG')}, c2)
M = pd.read_pickle(c2); F = pd.DataFrame({k: v.F_calc for k, v in M.items()}).dropna(); H1 = F.resample('1h').mean().dropna(); H1.index = H1.index.tz_localize(None) if H1.index.tz else H1.index; a, b = H1.XCG-H1.XCG.mean(), H1.CSG-H1.CSG.mean(); s = float((a@b)/(b@b)); e = (a-s*b).to_numpy(); z = (e-e.mean())/e.std(); n = len(e)
out['mag'] = dict(n=n, corr=float(np.corrcoef(a, b)[0, 1]), slope=s, sd=dict(raw=float(a.std()), diff=float((a-b).std()), reg=float((a-s*b).std())), rho=acf(e), neff=n*(1-acf(e))/(1+acf(e)), n2=int((abs(z) > 2).sum()), days2=len(set(H1.index.date[abs(z) > 2])), days=len(set(H1.index.date)), t=[str(x)[:16] for x in H1.index], z=L(z, 3), a=L(a, 2), b=L(b, 2))
# 多重比較與 AR(1) 的有效樣本
rho = .9; sim = np.zeros((4000, 408)); sim[:, 0] = rng.standard_normal(4000)
for i in range(1, 408): sim[:, i] = rho*sim[:, i-1]+np.sqrt(1-rho**2)*rng.standard_normal(4000)
tt = sim.mean(1)/(sim.std(1, ddof=1)/408**.5); out['ar1'] = dict(reject=float(np.mean(abs(tt) > 1.966)), sd=float(sim.mean(1).std()*408**.5), theory=float(np.sqrt((1+rho)/(1-rho))))
# 共變量要多少目標：λ=λ0 exp(θz-θ²/2)，z~N(0,1) 在目標上平均 θ；LR 檢定 80% 功效
from scipy.stats import norm
out['cov'] = {str(g): dict(theta=float(np.sqrt(2*g)), n=float((norm.ppf(.975)+norm.ppf(.8))**2/(2*g))) for g in (.02, .05, .1, .2, .5)}
(ROOT/'book/_data/part2.json').write_text(json.dumps(out, default=float)); print(json.dumps({k: out[k] for k in ('reg', 'amp', 'spurious', 'ar1', 'cov')}, default=float)); print({k: v for k, v in out['mag'].items() if not isinstance(v, list)}); print({k: (v['seg'],) for k, v in out['psd'].items()})
