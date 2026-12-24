"""以序列為單位：群聚標準誤、區塊 bootstrap 與留一序列。"""
import json
import numpy as np
from scipy import stats
from gdms_toolkit import italy_models as im

E = json.load(open('book/_data/p10.json'))['events']
seq = np.array(E['seq'])                              # 50 km、90 天連成的序列標籤
lr = {m: np.array(v) for m, v in E['ratio'].items()}  # 對 SUP 的逐事件對數率比
T = {m: im.get_forecast(m).sum() for m in im.MODELS}
rng = np.random.default_rng(1)
size, G, N = np.bincount(seq), seq.max() + 1, len(seq)
pick = rng.integers(G, size=(100000, G))               # 每次抽 10 個序列，可重複

print('序列大小', size)
for a, b in (('PPE', 'SUP'), ('ETAS', 'SUP'), ('EEPAS', 'SUP'), ('EEPAS', 'PPE')):
    x, shift = lr[a] - lr[b], T[b] - T[a]
    gain, S = x.mean() + shift/N, np.bincount(seq, x)
    resid = S - size*x.mean()                         # 每個序列的殘差總和
    se_iid = x.std(ddof=1)/np.sqrt(N)
    se = np.sqrt(G/(G - 1)*(resid**2).sum())/N
    half = stats.t.ppf(.975, G - 1)*se
    boot = (S[pick].sum(1) + shift)/size[pick].sum(1)
    lo, hi = np.percentile(boot, [2.5, 97.5])
    loo = (S.sum() - S + shift)/(N - size)
    print(f'{a:5s} 對 {b}: {gain:.3f}  SE {se_iid:.3f} -> {se:.3f}  n_eff={N*(se_iid/se)**2:.1f}'
          f'  t區間[{gain-half:.2f}, {gain+half:.2f}]  bootstrap[{lo:.2f}, {hi:.2f}]  去掉2016-17: {loo[7]:.3f}')
