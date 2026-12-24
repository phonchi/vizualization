# 門檻以上真的是指數分布嗎？Lilliefors 檢定（先把取整規模隨機攤回箱內）
import numpy as np
from seismostats.analysis import ClassicBValueEstimator
from gdms_toolkit import italy

cat = italy.experiment_catalog()
cat = cat[cat.in_R & (cat.mb > 0)]
np.random.seed(2)
est = ClassicBValueEstimator()

def line(m, thresholds):
    cells = []
    for mc in thresholds:
        est.calculate(m, mc=mc, delta_m=0.1)
        cells.append(f"{mc}: {est.p_lilliefors(n=100):.3f} (N={est.n})")
    return "  ".join(cells)

for a, z in ((1960, 1980), (1990, 2002), (2005, 2011), (2012, 2021)):
    m = cat.mb[cat.year.between(a, z)].round(1).to_numpy()
    print(f"{a}–{z}  " + line(m, (2.0, 2.5, 3.0, 4.0)))

rng = np.random.default_rng(6)                      # 對照：完整的離散 GR 樣本
m = np.round((rng.geometric(1 - 10**-0.1, 10000) - 1) * 0.1 + 2.0, 1)
print("合成 b=1    " + line(m, (2.0, 2.5, 3.0, 4.0)))
