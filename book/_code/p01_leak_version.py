# 用事後修訂的規模重播，會高估多少？理想世界：餘震率 = K exp(alpha m)，參數已知，只有速報規模有誤差。
import numpy as np

rng = np.random.default_rng(5)
n = 200_000                                  # 主震個數
mean = 20.0                                  # 每個主震平均 20 顆目標餘震

def per_event(L, y):
    """Poisson 對數分數（省略與模型無關的項），除以目標總數。"""
    return (y*np.log(L) - L).sum()/y.sum()

print("alpha  規模誤差   公式 exp(s^2/2)-1    模擬")
for alpha, sd in ((1.12, 0.2), (1.12, 0.3), (2.496, 0.2), (2.496, 0.3)):
    y = rng.poisson(mean, n)                                      # 真正的率，修訂後的規模給得出來
    prelim = mean*np.exp(alpha*rng.normal(0, sd, n))              # 當時手上的規模
    loss = per_event(np.full(n, mean), y) - per_event(prelim, y)
    theory = np.exp((alpha*sd)**2/2) - 1
    print(f"{alpha:<6} {sd:.1f}        {theory:.3f}               {loss:.3f}")
