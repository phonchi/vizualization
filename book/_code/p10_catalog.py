"""平均相同的兩份預報：Poisson 格箱，與會叢集的模擬目錄。"""
import numpy as np
from scipy.stats import poisson
from gdms_toolkit import italy_models as im

rng = np.random.default_rng(1)
rate = im.get_forecast('PPE').sum((0, 2))                 # 177 格的十年期望數
mu, n, J = rate.sum(), .5, 10000                          # n：每顆平均直接引發 0.5 顆


def family_size(size):                                    # 一個家族的總顆數（Borel 分布）
    total = alive = np.ones(size, int)
    while alive.any():
        alive = rng.poisson(n*alive)
        total = total + alive
    return total


roots = rng.poisson(mu*(1 - n), J)                        # 背景減半，總期望才會維持 mu
count = np.bincount(np.repeat(np.arange(J), roots), family_size(roots.sum()), J)
print(f'期望 {mu:.2f}；模擬平均 {count.mean():.2f}，變異 {count.var():.1f}，理論變異 {mu/(1-n)**2:.1f}')
print(f'Poisson    P(N>=25) = {poisson.sf(24, mu):.4f}   95% 範圍 {poisson.ppf([.025, .975], mu)}')
print(f'叢集目錄   P(N>=25) = {np.mean(count >= 25):.4f}   95% 範圍 {np.percentile(count, [2.5, 97.5])}')
