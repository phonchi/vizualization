# 2016-10-30 Norcia 餘震：規模差估 b。選法依 Tinti 與 Gasperini（2024）
import numpy as np
from gdms_toolkit import italy

cat = italy.load_horus()
day = cat[(cat.time >= "2016-10-30") & (cat.time < "2016-11-02")]
main = day.loc[day.mw.idxmax()]
rad = np.pi / 180
dist = 111.19 * np.hypot(day.lat - main.lat,
                         (day.lon - main.lon) * np.cos(main.lat * rad))
seq = day[(dist <= 50) & (day.time >= main.time)].head(1000)   # 含主震
m = seq.mb.round(1).to_numpy()
hours = (seq.time.iloc[-1] - main.time).total_seconds() / 3600
print(f"主震 {main.time:%F %T} Mw {main.mb}；1000 顆涵蓋 {hours:.1f} 小時")

dm, L = 0.1, np.log(10)
def b_grid(x, x0):
    """x 為格點上的值，只留 ≥ x0 者，用幾何分布精確式。"""
    x = x[x >= x0 - dm / 2]
    b = np.log(1 + dm / (x.mean() - x0)) / (dm * L)
    return f"{b:.3f}±{b/np.sqrt(len(x)):.3f} (N={len(x):3d})"

print("\n直接用規模")
for mc in (2.0, 2.5, 3.0, 3.5):
    print(f"  Mc={mc}: {b_grid(m, mc)}")
d = np.round(np.diff(m), 1)
pairs = np.round(m[1::2] - m[::2], 1)                         # 不重疊配對
print("差值門檻   正差               負差               絕對差（不重疊）")
for dc in (0.1, 0.3, 0.5):
    print(f"  {dc}   {b_grid(d, dc)}  {b_grid(-d, dc)}  {b_grid(abs(pairs), dc)}")
