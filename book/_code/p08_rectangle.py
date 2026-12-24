# 矩形演算法（Christophersen 等 2024，精簡重寫；R=100 km、mc=3.0 為本站設定），用在義大利目錄。
import numpy as np
from gdms_toolkit import italy as it

cat = it.experiment_catalog()

def split(t, m, t0, t1, mc):
    """C(t) 最低點對應的事件序號 i，以及前後兩段的累積速率比 r。"""
    A = np.r_[0, np.cumsum(m - mc + 0.1)]
    i = np.argmin(A[:-1] - A[-1] * (t - t0) / (t1 - t0))
    prior, after = A[i] / (t[i] - t0), (A[-1] - A[i]) / (t1 - t[i])
    return i, after / prior if prior > 0 else np.inf

def evaluate(t, m, t0, main, base):
    """逐步提高門檻，直到前段再少就不足 3 顆；通過接受準則才回傳。"""
    best = None
    for mc in np.arange(base, m.max(), 0.1):
        keep = m >= mc - 1e-9
        th, mh = t[keep], m[keep]
        if len(th) < 10: break
        i, r = split(th, mh, t0, main.t_days, mc)
        if i < 3: break
        best = th[i], np.sort(mh[i:])[-3:].mean(), np.sort(mh[:i])[-3:].mean(), r, len(th) - i
    if best is None: return None
    onset, MP, M0, r, n = best
    TP, span = main.t_days - onset, main.t_days - t0
    ok = 0.4 <= TP / span <= 0.6 and n >= 3                 # 起點落在時窗中央 20%
    ok &= main.mb - MP > 0.4 and MP - M0 > 0.4 and r > 3    # 規模與活動率都要提高
    return (TP, MP, r) if ok else None

def detect(main, R_max=100.0, mc=3.0):
    dist = np.maximum(abs(cat.x_km - main.x_km), abs(cat.y_km - main.y_km)).to_numpy()
    base = max(mc, main.mb - 2.5)
    use = (cat.t_days < main.t_days) & (cat.mb >= base - 1e-9) & (dist < R_max)
    T, M, D = cat.t_days[use].to_numpy(), cat.mb[use].to_numpy(), dist[use]
    found = {}
    for span in main.t_days * 0.95 ** np.arange(240):       # 時窗逐次乘 0.95
        t0, R = main.t_days - span, R_max
        for _ in range(80):                                 # 半徑逐次乘 0.95
            s = (T > t0) & (D < R); R *= 0.95
            if s.sum() < 10: break
            if M[s].max() > main.mb - 0.5: continue         # 窗內不可已有相近的大震
            t, m, d = T[s], M[s], D[s]
            i, _ = split(t, m, t0, main.t_days, base)
            if len(t) - i < 3: continue
            side = max(R / 0.95 / 2, d[i:].max() + 0.5)     # 收緊到前兆所在的方框
            hit = evaluate(t[d <= side], m[d <= side], t0, main, base)
            if hit:
                TP, MP, r = hit; key = round(TP), round(MP, 2)
                if key not in found or r > found[key][3]: found[key] = TP, (2*side)**2, MP, r
    final = {}
    for TP, AP, MP, r in found.values():                    # T_P 與 r 相同時留面積最小者
        key = round(TP), round(r, 3)
        if key not in final or AP < final[key][1]: final[key] = TP, AP, MP, r
    return np.array(list(final.values()))                   # 欄位：T_P, A_P, M_P, r

if __name__ == "__main__":
    for day in ["1997-09-26", "2009-04-06", "2012-05-20", "2016-08-24", "2016-10-30"]:
        main = cat[cat.time.dt.strftime("%Y-%m-%d") == day].sort_values("mw").iloc[-1]
        d = detect(main); text = f"{day} Mw {main.mb:.1f}：{len(d):2d} 組"
        if len(d) > 2:
            b = np.polyfit(np.log10(d[:, 0]), np.log10(d[:, 1]), 1)[0]
            text += (f"，T_P {d[:,0].min():.0f}–{d[:,0].max():.0f} 天，"
                     f"A_P {d[:,1].min():.0f}–{d[:,1].max():.0f} km²，斜率 {b:+.2f}")
        print(text)
