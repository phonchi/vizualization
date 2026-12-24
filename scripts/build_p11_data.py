"""第 11 頁：加法與乘法混合、權重估計與其不確定性、危害換算 → book/_data/p11.json。經 scripts/heavy.sh 以研究環境執行。"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import ndtr
ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT)]
from gdms_toolkit import italy, italy_models as im
CAT = italy.experiment_catalog(); M = ('ETAS', 'EEPAS', 'PPE'); rng = np.random.default_rng(1125); out = {}; L = lambda a, n=5: np.round(np.asarray(a, float), n).tolist(); W = np.linspace(0, 1, 101)
def load(period, win):
    g = italy.target_events(CAT, period); om = italy.bin_targets(g, win); i = np.argwhere(om > 0); n = om[om > 0]; F = {m: im.get_forecast(m, period) for m in (*M, 'SUP')}
    t, x, y = g.t_days.to_numpy(), g.x_km.to_numpy(), g.y_km.to_numpy(); p = np.arange(len(g))
    for a in range(len(g)):
        for b in range(a):
            if abs(t[a]-t[b]) <= 90 and np.hypot(x[a]-x[b], y[a]-y[b]) <= 50: p[p == p[a]] = p[b]
    one = [italy.bin_targets(g.iloc[[k]], win) for k in range(len(g))]; r = {m: np.array([F[m][o > 0][0] for o in one]) for m in F}; return dict(N=len(g), T={m: float(F[m].sum()) for m in F}, r=r, seq=np.unique(p, return_inverse=True)[1], F=F, day=[str(z)[:10] for z in g.time])
Lr, Te = load('learning', im.learning_windows()), load('testing', italy.forecast_windows())
def ll(w, d, a='ETAS', b='EEPAS', k=None): k = np.ones(d['N']) if k is None else k; w = np.atleast_1d(w)[:, None]; return (k*np.log(w*d['r'][a]+(1-w)*d['r'][b])).sum(1)-(w[:, 0]*d['T'][a]+(1-w[:, 0])*d['T'][b])
for n, d in (('learning', Lr), ('testing', Te)): out[n] = dict(N=d['N'], n_seq=int(d['seq'].max()+1), T=d['T'], day=d['day'], seq=d['seq'].tolist(), r={m: L(v, 9) for m, v in d['r'].items()}, ll={a+'-'+b: L(ll(W, d, a, b)) for a, b in (('ETAS', 'EEPAS'), ('ETAS', 'PPE'), ('EEPAS', 'PPE'))}, single={m: float(np.log(d['r'][m]).sum()-d['T'][m]) for m in d['r']})
out['w'] = L(W)
# EM：三個固定成分，含總量差（Λ 相減後的 Poisson 混合）；w_k ← Σ r_ik / Σ… 先示範總量相同版本
def em(R, w, it=400):
    H = [w.copy()]; S = []
    for _ in range(it): q = w*R; z = q.sum(1, keepdims=True); S.append(float(np.log(z).sum())); w = (q/z).mean(0); H.append(w.copy())
    return w, np.array(H), np.array(S)
sh = lambda d: np.column_stack([d['r'][m]/d['T'][m] for m in M]); w, H, S = em(sh(Lr), np.ones(3)/3); out['em'] = dict(w=L(w), path=L(H[[0, 1, 2, 5, 10, 20, 50, 100, 200, 400]]), it=[0, 1, 2, 5, 10, 20, 50, 100, 200, 400], ll=L(S[[0, 1, 2, 5, 10, 20, 50, 100, 200, 399]]), hist=L(H[:101], 4)); R2 = sh(Lr)[:, :2]; w2, H2, S2 = em(R2, np.array([.5, .5])); out['em']['two'] = dict(w=L(w2), path=L(H2[[0, 1, 2, 5, 10, 50]]))
q, qt = sh(Lr), sh(Te); out['shape'] = dict(learn={m: float(np.log(q[:, i]).mean()) for i, m in enumerate(M)}, test={m: float(np.log(qt[:, i]).mean()) for i, m in enumerate(M)}, learn_mix=float(np.log(q@w).mean()), test_mix=float(np.log(qt@w).mean()), test_equal=float(np.log(qt.mean(1)).mean()), test_sup=float(np.log(Te['r']['SUP']/Te['T']['SUP']).mean()))
# 兩成分（原始率）權重：剖面區間、序列 bootstrap、留一序列、測試期事後最佳
c = ll(W, Lr); fine = np.linspace(0, 1, 2001); cf = ll(fine, Lr); hat = float(fine[cf.argmax()]); ok = fine[cf >= cf.max()-1.92]; G = Lr['seq'].max()+1; B = []
for _ in range(4000): k = np.bincount(rng.integers(G, size=G), minlength=G)[Lr['seq']]; ex = k.sum()/Lr['N']; w_ = W[:, None]; v = (k*np.log(w_*Lr['r']['ETAS']+(1-w_)*Lr['r']['EEPAS'])).sum(1)-ex*(W*Lr['T']['ETAS']+(1-W)*Lr['T']['EEPAS']); B.append(W[v.argmax()])
B = np.array(B); ct = ll(fine, Te); out['weight'] = dict(hat=hat, prof=[float(ok[0]), float(ok[-1])], boot=L(np.percentile(B, [2.5, 50, 97.5])), hist=np.histogram(B, 20, (0, 1))[0].tolist(), at0=float((B < .005).mean()), test_best=float(fine[ct.argmax()]), loo=[float(W[ll(W, Lr, k=(Lr['seq'] != g).astype(float)).argmax()]) for g in range(G)], total=hat*Te['T']['ETAS']+(1-hat)*Te['T']['EEPAS'])
gain = lambda d, a, b: float((ll(a, d)[0]-ll(b, d)[0])/d['N']); out['weight']['gain'] = {n: dict(vsE=gain(d, hat, 0), vsT=gain(d, hat, 1), eqE=gain(d, .5, 0), eqT=gain(d, .5, 1), bestE=float((ll(fine, d).max()-ll(0, d)[0])/d['N'])) for n, d in (('learning', Lr), ('testing', Te))}
z = np.log((hat*Te['r']['ETAS']+(1-hat)*Te['r']['EEPAS'])/Te['r']['EEPAS']); s_ = Te['seq']; X, nn = np.bincount(s_, z), np.bincount(s_); ix = rng.integers(0, len(X), (20000, len(X))); D_ = Te['T']['EEPAS']-out['weight']['total']; out['weight']['test_ci_vsE'] = L(np.percentile((X[ix].sum(1)+D_)/nn[ix].sum(1), [2.5, 97.5])); out['weight']['per_event'] = L(z)
zt = np.log((hat*Te['r']['ETAS']+(1-hat)*Te['r']['EEPAS'])/Te['r']['ETAS']); X = np.bincount(s_, zt); Dt = Te['T']['ETAS']-out['weight']['total']; out['weight']['test_ci_vsT'] = L(np.percentile((X[ix].sum(1)+Dt)/nn[ix].sum(1), [2.5, 97.5]))
for m in ('ETAS', 'EEPAS'): q_ = np.log(out['weight']['total']/Te['T'][m])-(out['weight']['total']-Te['T'][m])/Te['N']; out['weight'].setdefault('split', {})[m] = [float(q_), out['weight']['gain']['testing']['vsT' if m == 'ETAS' else 'vsE']-float(q_)]
lb = {m: out['learning']['single'][m] for m in ('ETAS', 'EEPAS')}; dd = lb['ETAS']-lb['EEPAS']; out['bma'] = dict(diff=dd, pE=float(1/(1+np.exp(dd))), test_diff=out['testing']['single']['ETAS']-out['testing']['single']['EEPAS'])
# 乘法混合：EEPAS × (ETAS/EEPAS)^θ，逐窗逐格規模箱，重新正規化到加權幾何平均的總量→用固定總量 T_EEPAS
TH = np.linspace(-.5, 1.5, 41); out['mult'] = dict(theta=L(TH))
for n, d in (('learning', Lr), ('testing', Te)):
    a, b = np.log(d['F']['ETAS']/d['T']['ETAS']), np.log(d['F']['EEPAS']/d['T']['EEPAS']); x = np.log(d['r']['ETAS']/d['T']['ETAS']); y = np.log(d['r']['EEPAS']/d['T']['EEPAS']); v = [float(np.mean(t*x+(1-t)*y)-np.log(np.exp(t*a+(1-t)*b).sum())) for t in TH]; out['mult'][n] = L(np.array(v)-y.mean()); wv = [float(np.mean(np.log(t*np.exp(x)+(1-t)*np.exp(y)))-y.mean()) for t in W]; out['mult'][n+'_add'] = L(wv)
i, j = int(np.argmax(out['mult']['learning'])), int(np.argmax(out['mult']['learning_add'])); out['mult']['pick'] = dict(theta=float(TH[i]), learn=out['mult']['learning'][i], test=out['mult']['testing'][i], w=float(W[j]), learn_add=out['mult']['learning_add'][j], test_add=out['mult']['testing_add'][j])
# 合成檢查：真相一半一半時，混合勝過兩個成分；真相是單一成分時沒有增益
P = np.array([.7, .2, .1]); Q = np.array([.1, .2, .7]); kl = lambda a, b: float((a*np.log(a/b)).sum()); mid = (P+Q)/2; out['toy'] = dict(P=P.tolist(), Q=Q.tolist(), mid=mid.tolist(), vsP=kl(mid, P), geo=(np.sqrt(P*Q)/np.sqrt(P*Q).sum()).tolist())
# 需要多少目標才能把權重估準：由學習期形狀的真相 w=.5 產生
pa, pb = (Lr['F'][m].ravel()/Lr['T'][m] for m in ('ETAS', 'EEPAS')); tr = .5*pa+.5*pb; cdf = np.cumsum(tr); cdf /= cdf[-1]; out['wsize'] = {}
for n in (25, 100, 400, 1600):
    e = []
    for _ in range(400): k = np.searchsorted(cdf, rng.random(n)); e.append(W[np.log(W[:, None]*pa[k]+(1-W[:, None])*pb[k]).sum(1).argmax()])
    out['wsize'][str(n)] = L(np.percentile(e, [2.5, 50, 97.5]), 3)
out['home'] = {k: {a: v[a] for a in ('weights', 'totals', 'C', 'C2', 'N')} for k, v in json.loads((ROOT/'book/_data/strengths.json').read_text()).items() if k in ('holdout', 'final')}
# 危害：主震後 91 天、Norcia 所在格的 M≥5 率 → 場址 20 km 的 PGA 超越機率（合成地動式）
f = Te['F']['ETAS'][19]; cell = int(f.sum(1).argmax()); lam = f[cell]; me = italy.magnitude_edges(italy.SPEC); mc = (me[:-1]+me[1:])/2; gm = lambda m: -4.0+1.0*m-1.3*np.log(20+10.); a0 = np.geomspace(.01, 1, 60); nu = lambda l: np.array([(l*ndtr((gm(mc)-np.log(a))/.65)).sum() for a in a0]); out['hazard'] = dict(a=L(a0), cell=cell, lam=float(lam.sum()), **{m: L(nu(Te['F'][m][19][cell]), 8) for m in Te['F']}, med5=float(np.exp(gm(5.05))), med6=float(np.exp(gm(6.05))), at01={m: float((Te['F'][m][19][cell]*ndtr((gm(mc)-np.log(.1))/.65)).sum()) for m in Te['F']})
(ROOT/'book/_data/p11.json').write_text(json.dumps(out, default=float)); show = {k: out[k] for k in ('weight', 'bma', 'shape', 'toy', 'wsize')}; print(json.dumps(show, default=float)); print(out['em']['w'], out['em']['path'], out['em']['ll'], out['em']['two']); print(out['mult']['pick'], out['learning']['single'], out['testing']['single'], out['learning']['T'], out['learning']['n_seq']); print({k: v for k, v in out['hazard'].items() if not isinstance(v, list)})
