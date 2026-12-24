"""N 檢定：用相鄰兩項的比值累加尾端，再與 SciPy 核對。"""
from math import exp, lgamma, log
from scipy.stats import nbinom, poisson
from gdms_toolkit import italy_models as im

n_obs, var = 25, 67.76


def poisson_upper(mu, n):                      # P(N >= n)：從第 n 項往上加
    term = total = exp(-mu + n*log(mu) - lgamma(n + 1))
    first = term
    while term > 1e-17:
        n += 1
        term *= mu/n                           # 相鄰兩項的比值是 mu/(k+1)
        total += term
    return first, total


print('模型      期望   P(N=25)   d1 手算   d1 SciPy  d2       | 負二項 tau   d1      d2')
for m in im.MODELS:
    mu = im.get_forecast(m).sum()
    first, up = poisson_upper(mu, n_obs)
    tau, nu = mu**2/(var - mu), mu/var
    print(f'{m:6s} {mu:7.3f}  {first:.2e}  {up:.2e}  {poisson.sf(n_obs-1, mu):.2e}  {poisson.cdf(n_obs, mu):.4f}'
          f'   | {tau:7.3f}  {nbinom.sf(n_obs-1, tau, nu):.4f}  {nbinom.cdf(n_obs, tau, nu):.4f}')
