# 用 pandas 從原始檔讀 HORUS，逐步篩選，並記下每一步剩幾筆。
import numpy as np, pandas as pd
from gdms_toolkit import italy as it

cols = "year month day hour minute second lat lon depth mw sig geo_ita geo_cpti type iside".split()
raw = pd.read_csv(it.RAW_CATALOG, sep="\t", header=0, names=cols, usecols=range(15),
                  dtype=str, keep_default_na=False)
raw = raw.apply(lambda s: s.str.strip())
num = raw[cols[:11]].astype(float)                       # 前 11 欄是數字，後 4 欄是旗標
base = pd.to_datetime(num[["year", "month", "day"]].astype(int))
time = base + pd.to_timedelta(num.hour*3600 + num.minute*60 + num.second, unit="s")   # UTC
m10 = np.floor(num.mw*10 + 0.5).astype(int)              # 規模存成「十分之一級」的整數
x, y = it.lonlat_to_km(num.lon, num.lat)
cell = it.cell_of(x, y)

keep = np.ones(len(raw), bool)
def step(name, cond):
    global keep
    keep = keep & np.asarray(cond)
    print(f"{name:<16}{keep.sum():>8,} 筆，其中 M>=5 {int((keep & (m10 >= 50)).sum()):>4}")
step("全目錄", keep)
step("2021 年底以前", time < "2022-01-01")
step("排除非地震", raw.type != "x")
step("收集區 S 內", raw.geo_cpti == "*")
step("深度 <= 40 km", num.depth <= 40)
R = keep & (cell >= 0) & (m10 >= 50) & (m10 < 75)
yr = time.dt.year
print("學習期目標", int((R & yr.between(1990, 2011)).sum()), "  測試期目標", int((R & (yr >= 2012)).sum()))
