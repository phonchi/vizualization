# 取整與分箱的三個陷阱：銀行家捨入、二進位小數、直方圖邊界。
import numpy as np
from gdms_toolkit import italy as it

for v in (2.45, 4.95, 5.05, 5.25):
    print(v, " np.round →", np.round(v, 1), "  int(10m+0.5)/10 →", np.floor(v*10 + 0.5)/10)
h = it.load_horus(); cat = it.experiment_catalog()
cent = np.rint(h.mw*100).astype(int)                      # 用整數百分位當標準答案
exact = np.floor_divide(cent + 5, 10)
print("工具箱取整與整數算法不同的筆數", int((np.rint(h.mb*10).astype(int) != exact).sum()))
print("S 內 M>=2.5：int 規則", int((cat.mb >= 2.5).sum()), " np.round", int((np.round(cat.mw, 1) >= 2.5).sum()),
      " 不取整", int((cat.mw >= 2.5).sum()))

for period in ("learning", "testing"):
    g = cat[cat.in_R & (cat.period == period)]
    print(period, "目標：int 規則", int((g.mb >= 5.0).sum()), " np.round", int((np.round(g.mw, 1) >= 5.0).sum()))

one = np.arange(50, 75) / 10                              # 每個規模箱剛好放一顆：5.0, 5.1, …, 7.4
print("floor((m-5)/0.1)   ", np.floor((one - 5) / 0.1).astype(int))
print("histogram+linspace ", np.histogram(one, np.linspace(5, 7.5, 26))[0])
print("histogram+取整邊界 ", np.histogram(one, it.magnitude_edges())[0])

m = cat.mb[cat.mb >= 2.5]
bad = np.histogram(m, np.arange(2.5, 7.05, 0.1))[0][:6]
good = np.bincount(np.rint(m*10).astype(int) - 25)[:6]    # 整數分箱，沒有邊界問題
print("HORUS 2.5–3.0  arange 邊界", bad)
print("HORUS 2.5–3.0  整數分箱   ", good)
