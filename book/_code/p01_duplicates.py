# 找重複列：完全相同的時刻與震央，以及「幾秒內、幾公里內」的可疑配對。
import numpy as np
from gdms_toolkit import italy as it

h = it.load_horus().sort_values("time").reset_index(drop=True)
same = h.duplicated(["time", "lat", "lon"])
midnight = h.time == h.time.dt.normalize()
print("時刻與震央完全相同的多餘列", int(same.sum()), "；其中時刻是 00:00:00 的", int((same & midnight).sum()))
print("時刻恰為 00:00:00 的列", int(midnight.sum()), "，最晚", h.time[midnight].max().date())
e = h[(h.time >= "2018-12-25 04:14") & (h.time < "2018-12-25 04:28") & h.duplicated(["time", "lat", "lon"], keep=False)]
print(e[["time", "lat", "lon", "mw", "iside"]].to_string(index=False))

near = h[(h.time >= "2012-05-20 02:06") & (h.time < "2012-05-20 02:07") & (h.mw > 4.8)]
print(near[["time", "lat", "lon", "depth", "mw", "iside"]].to_string(index=False))

x, y = it.lonlat_to_km(h.lon, h.lat)
use = np.flatnonzero((h.mb >= 2.5) & h.in_cpti15 & h.is_earthquake & (h.depth <= 40) & (h.time < "2022"))
t = h.time.to_numpy()[use]
xy = np.c_[x, y][use]
sec = (t - t[0]) / np.timedelta64(1, "s")                 # 已依時間排序
for a, b in ((0, 0.01), (2, 10), (5, 30), (10, 30)):
    last = np.searchsorted(sec, sec + a, side="right")    # 每筆往後看 a 秒，列出所有配對
    pairs = [(i, j) for i in range(len(sec)) for j in range(i + 1, last[i]) if np.hypot(*(xy[i] - xy[j])) <= b]
    print(f"M>=2.5 相隔 <= {a:>2} 秒且 <= {b:g} km：{len(pairs)} 對，牽涉 {len({k for p in pairs for k in p})} 筆")
u = h.iloc[use]
rep = u.duplicated(["time", "lat", "lon"], keep=False)
print("M>=2.5 完全重合：多餘", int(u.duplicated(["time", "lat", "lon"]).sum()), "筆，共", u[rep].groupby(["time", "lat", "lon"]).ngroups, "組")
tg = it.experiment_catalog().query("in_R and mb >= 5.0")
print("研究區內 M>=5 的", len(tg), "顆中，時刻與位置重複的", int(tg.duplicated(["time", "lat", "lon"]).sum()), "顆")
