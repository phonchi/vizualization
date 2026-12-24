"""statsmodels：常態假設下的功效與所需顆數。"""
from math import ceil
from statsmodels.stats.power import TTestPower

solve = TTestPower().solve_power
gain, sd = .381, .952                               # 取自前一個分頁的輸出
print('25 顆的功效', round(solve(effect_size=gain/sd, nobs=25, alpha=.05), 3))
for g in (.1, .2, .381, .7):
    n = solve(effect_size=g/sd, power=.8, alpha=.05)
    print(f'真實 IGPE {g:.3f}：80% 功效需要 {ceil(n)} 顆獨立目標')
