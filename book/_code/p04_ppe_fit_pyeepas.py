# 同一個概似，改呼叫 PyEEPAS（GitHub commit 3bc8b258）的函式。
import json, sys
import numpy as np
sys.path.insert(0, "data/cache/upstream/PyEEPAS_3bc8b258")
from ppe_optimization import optimization_ppe

D = json.load(open("book/_data/p04.json"))["ppe_input"]   # 與左邊分頁相同的來源、目標與方格
ti, mi, xi, yi = np.array(D["source"]).T
tk, mk, xk, yk = np.array(D["target"]).T
cell = np.array(D["cells"])                              # x0, x1, y0, y1
X, Y = cell[:, [0, 0, 1, 1]], cell[:, [2, 2, 3, 3]]       # 套件讀第 0、2 欄當左右界
T0, T1, beta = 10958.0, 18993.0, 1.084 * np.log(10)       # 1990-01-01、2012-01-01

def loglik(a, d, s):
    return -optimization_ppe(cell, a, d, s, xk, yk, mk, tk, xi, yi, mi, ti, 5.0, X, Y, None,
                             beta, 50, 2.45, profile_opts={"verbose": False}, T1=T0, T2=T1,
                             spatial_samples=50)

for a, d, s in ((0.62, 30.0, 9e-13), (0.6161, 29.639, 1e-15), (0.6161, 29.639, 1e-7), (0.6161, 29.639, 1e-6)):
    print(f"a={a:.4f}  d={d:6.3f}  s={s:.0e}  lnL={loglik(a, d, s):9.3f}")
