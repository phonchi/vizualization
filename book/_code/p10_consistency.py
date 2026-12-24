"""逐窗條件的 S 檢定：每窗顆數固定，位置依該窗發報的率抽。"""
import numpy as np
from scipy.special import gammaln
from gdms_toolkit import csep_teaching as ct, italy, italy_models as im

rng = np.random.default_rng(1)
omega = italy.bin_targets(italy.target_events(italy.experiment_catalog()))   # 窗 × 格 × 規模箱


def windowed_test(rate, obs, n_sim=20000):
    score, sim = 0., np.zeros(n_sim)
    for i in np.flatnonzero(obs.sum(1)):               # 沒有地震的窗不影響條件檢驗
        n, p = obs[i].sum(), rate[i]/rate[i].sum()
        score += (obs[i]*np.log(p)).sum() - gammaln(obs[i] + 1).sum()
        cells = rng.choice(p.size, size=(n_sim, n), p=p)
        cells.sort(axis=1)
        run = np.ones(n_sim)
        sim += np.log(p)[cells].sum(1)
        for j in range(1, n):                          # 同格第 r 顆扣 ln r，累加即 ln ω!
            run = np.where(cells[:, j] == cells[:, j-1], run + 1, 1)
            sim -= np.log(run)
    return np.mean(sim <= score + 1e-9)


print('模型    逐窗 S   逐窗 cL  | 合併時間 cL    L      M')
for m in im.MODELS:
    f = im.get_forecast(m)
    qs = windowed_test(f.sum(2), omega.sum(2))
    qc = windowed_test(f.reshape(40, -1), omega.reshape(40, -1))
    cl, l, mag = (t(f, omega, n_sim=2000)['quantile'] for t in (ct.cl_test, ct.l_test, ct.m_test))
    print(f'{m:6s} {qs:7.3f}  {qc:7.3f}  | {cl:9.3f}  {l:7.3f}  {mag:6.3f}')
