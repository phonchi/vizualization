# 發報時間軸：窗、截止時刻，以及每顆目標落在哪一窗。
import numpy as np, pandas as pd
from gdms_toolkit import italy as it

T0 = pd.Timestamp("1960-01-01"); start = (pd.Timestamp("2012-01-01") - T0).days
total = (pd.Timestamp("2022-01-01") - pd.Timestamp("2012-01-01")).days
n = int(total // 91.31)
t1 = start + 91.31*np.arange(n); t2 = t1 + 91.31
print(f"測試期 {total} 天，{n} 窗共 {n*91.31:.1f} 天，剩 {total - n*91.31:.1f} 天")
day = lambda d: (T0 + pd.to_timedelta(d, unit="D")).strftime("%Y-%m-%d %H:%M")
for w in (0, 18, 19, 39):
    print(f"第 {w+1:>2} 窗 發報 {day(t1[w])} 結束 {day(t2[w])}  PPE／EEPAS 截止 {day(t1[w]-50)}")
t = it.target_events(it.experiment_catalog())
w = np.searchsorted(t1, t.t_days, side="right") - 1       # 左閉右開：t1 <= t < t2
print("有目標的窗：", {int(k)+1: int(v) for k, v in zip(*np.unique(w, return_counts=True))})
print("落在空檔、沒被評分的目標：", int((t.t_days >= t2[-1]).sum()))
lag = t.t_days.to_numpy() - t1[w]
print(f"目標離發報時刻 {lag.min():.1f}–{lag.max():.1f} 天；離 50 天截止 {lag.min()+50:.1f}–{lag.max()+50:.1f} 天")
