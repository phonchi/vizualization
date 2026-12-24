"""只更新產能：Gamma 先驗 × Poisson 計數，封閉解（scipy.stats）"""
import numpy as np
from scipy.stats import nbinom

a, b, c, p, r = -2.1429, .98337, .014409, .75235, .35660   # 義大利 1990–2011 通式
M, T = 6.2, 7.0
omori = lambda S, T: ((T + c)**(1 - p) - (S + c)**(1 - p)) / (1 - p)

# Amatrice：發報時刻、已記錄 M≥max(2.95, Mc(t)) 的顆數、通式對同一範圍的期望數、之後 7 天的實際顆數
data = [("主震當下", 0, 0, 0., 191), ("1 小時", 1/24, 27, 4.448, 158),
        ("1 天", 1, 127, 27.882, 66), ("7 天", 7, 184, 56.008, 41)]
for name, s, n, E, seen in data:
    generic = 10**(a + b * (M - 2.95)) * omori(s, s + T)
    factor = (r + n) / (r + E)                    # 後驗平均的倍率
    mean = generic * factor
    size = r + n                                  # 預測分布：負二項
    lo, hi = nbinom.ppf([.025, .975], size, size / (size + mean))
    weight = E / (r + E)                          # 資料所占的權重
    print(f"{name}：通式 {generic:5.1f}，倍率 {factor:.2f}（資料權重 {weight:.2f}），"
          f"更新後 {mean:5.1f} [{lo:.0f}, {hi:.0f}]，實際 {seen}")
