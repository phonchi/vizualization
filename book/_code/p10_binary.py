"""二元 S 檢定：先把率縮放到活躍格數，再模擬相同數量的活躍格。"""
import numpy as np
from gdms_toolkit import italy, italy_models as im

rng = np.random.default_rng(1)
omega = italy.bin_targets(italy.target_events(italy.experiment_catalog()))
active = omega.sum((0, 2)) > 0
A = active.sum()


def binary_s(rate, normalize, n_sim=2000):
    lam = rate*(A/rate.sum() if normalize else 1)
    gain = np.log(-np.expm1(-lam)) + lam            # 一格由空變成活躍，分數改變多少
    # Gumbel 技巧：等於依率逐一抽、抽過的格不再放回
    key = np.log(rate) + rng.gumbel(size=(n_sim, rate.size))
    pick = np.argpartition(-key, A, axis=1)[:, :A]
    return np.mean(gain[pick].sum(1) <= gain[active].sum() + 1e-9)


def windowed(rate, hit, n_sim=2000):                # 逐窗版：每窗固定自己的活躍格數
    score, sim = 0., np.zeros(n_sim)
    for r, h in zip(rate, hit):
        if h.any():
            lam = r*h.sum()/r.sum()
            gain = np.log(-np.expm1(-lam)) + lam
            key = np.log(r) + rng.gumbel(size=(n_sim, r.size))
            pick = np.argpartition(-key, h.sum(), axis=1)[:, :h.sum()]
            score, sim = score + gain[h].sum(), sim + gain[pick].sum(1)
    return np.mean(sim <= score + 1e-9)


print(f'{omega.sum()} 顆目標：十年加總有 {A} 個活躍格，逐窗有 {(omega.sum(2) > 0).sum()} 個')
print('模型    逐窗 q | 十年加總：縮放 q  不縮放 q')
for m in im.MODELS:
    f = im.get_forecast(m).sum(2)
    r = f.sum(0)
    print(f'{m:6s} {windowed(f, omega.sum(2) > 0):.3f}  |  {binary_s(r, True):12.3f}  {binary_s(r, False):8.3f}')
