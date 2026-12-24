# 圓形演算法的核心：對每個（半徑、時窗）算前後兩段活動率差的 Z 值，取最大者。
import numpy as np
from gdms_toolkit import italy as it

def z_value(N1, N2, dT1, dT2):
    return (N2*dT1 - N1*dT2) / np.sqrt(N2*dT1**2 + N1*dT2**2)

cat = it.experiment_catalog()

def best_psi(main, exclude, mc=3.5, R_max=100, min_n=10):
    r = np.hypot(cat.x_km - main.x_km, cat.y_km - main.y_km).to_numpy()
    use = ((cat.t_days < main.t_days) & (cat.mb >= mc - 1e-9)).to_numpy()
    t, m, r = cat.t_days.to_numpy()[use], cat.mb.to_numpy()[use], r[use]
    best = None
    for R in np.arange(10, R_max + 1, 5):
        for span in np.geomspace(1, main.t_days / 365.25, 60) * 365.25:
            s = (r < R) & (t > main.t_days - span)
            if s.sum() < min_n: continue
            if exclude and m[s].max() > main.mb - 0.5: continue   # 窗內不可有相近大震
            ts, q, t0 = t[s], m[s] - mc + 0.1, main.t_days - span
            A = np.r_[0, np.cumsum(q)]
            i = np.argmin(A[:-1] - A[-1] * (ts - t0) / span)      # C(t) 最低點
            if i < 3 or len(ts) - i < 3: continue
            Z = z_value(i, len(ts) - i, ts[i] - t0, main.t_days - ts[i])
            if best is None or Z > best[0]: best = Z, R, span, main.t_days - ts[i], i, len(ts) - i
    return best

if __name__ == "__main__":
    print(f"六顆事件小例：Z = {z_value(3, 3, 640, 360):.2f}")
    for day in ["1997-09-26", "2009-04-06", "2012-05-20", "2016-08-24", "2016-10-30"]:
        main = cat[cat.time.dt.strftime("%Y-%m-%d") == day].sort_values("mw").iloc[-1]
        for exclude in (False, True):
            hit = best_psi(main, exclude)
            tag = f"{day} Mw {main.mb:.1f} {'排除大震' if exclude else '不排除　'}"
            if hit is None: print(tag, "無合格解"); continue
            Z, R, span, TP, n1, n2 = hit
            print(f"{tag} Z={Z:4.1f}  R={R:3.0f} km  T_P={TP:6.1f} 天  "
                  f"前段 {(span-TP)/365.25:4.1f} 年 {n1:3d} 顆  後段 {n2:3d} 顆")
