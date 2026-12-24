# Mw 換算的誤差怎麼傳遞：由 HORUS 的 DataOrigin 檔反推換算式，再算門檻附近的目標會不會翻面。
import numpy as np, pandas as pd
from scipy.stats import norm
from gdms_toolkit import italy as it

o = pd.read_csv(it.ITALY_DIR/"HORUS_Ita_DataOrigin_o.txt", sep="\t", dtype=str, keep_default_na=False)
o = o.apply(lambda s: s.str.strip())
for kind, col, err, src in (("Ml", "ML", "er.3", "source.3"), ("Md", "Md", "er.2", "source.2")):
    s = o[(o["source.6"] == kind) & (o[src] == "ISIDE")]
    x, y, ex, ey = (pd.to_numeric(s[c]) for c in (col, "Mw/Mpry", err, "er.6"))
    near = x.between(2.0, 3.0); b, a = np.polyfit(x[near], y[near], 1)
    q = near & (abs(x - 2.0) < 0.051); se, sy = ex[q].median(), ey[q].median()
    print(f"{kind}：Mw = {b:.3f} {kind} {a:+.3f}  原始誤差 {se:.2f} → 傳遞 {b*se:.3f}，"
          f"記錄的總誤差 {sy:.3f}，其餘 {np.sqrt(sy**2-(b*se)**2):.3f}")

cat = it.experiment_catalog(); t = cat[cat.in_R & (cat.period == "testing") & (cat.mw >= 4.5)]
p = norm.sf((4.95 - t.mw) / t.sig_mw)                     # 重新量一次仍然 >= 4.95 的機率
inside = t.mw >= 4.95
print(f"目前的目標 {inside.sum()} 顆，其中期望有 {(1-p[inside]).sum():.2f} 顆會掉出去")
print(f"M4.50–4.94 有 {(~inside).sum()} 顆，其中期望有 {p[~inside].sum():.2f} 顆會跨進來")
u = np.random.default_rng(1).normal(t.mw, t.sig_mw, (20000, len(t)))
n = (u >= 4.95).sum(axis=1)
print(f"擾動 20,000 次：平均 {n.mean():.1f} 顆，95% 範圍 {np.percentile(n, 2.5):.0f}–{np.percentile(n, 97.5):.0f}")
