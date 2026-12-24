# HORUS 學習期（1990–2011、測試區 R）：b 值隨門檻怎麼變
import numpy as np
from gdms_toolkit import italy

cat = italy.experiment_catalog()
m = cat.loc[cat.in_R & (cat.period == "learning"), "mb"].round(1).to_numpy()
dm, L = 0.1, np.log(10)

def b_exact(x, mc):
    """x：取整規模；mc：最低箱的箱心。回傳 b、Shi–Bolt 標準誤、筆數。"""
    x = x[x >= mc - dm / 2]
    n, u = len(x), x.mean() - mc
    b = np.log(1 + dm / u) / (dm * L)
    return b, L * b**2 * x.std(ddof=1) / np.sqrt(n), n

for mc in (2.0, 2.5, 3.0, 3.5, 4.0, 4.5):
    b, se, n = b_exact(m, mc)
    print(f"Mc={mc}: N={n:6d}  b={b:.3f} ± {se:.3f}  外推 M≥5：{n * 10**(-b * (5 - mc)):5.1f} 顆")

x = m[m >= 2.45]
u = x.mean() - 2.5
print(f"\nMc=2.5：未修正 {1/(L*u):.4f}，Utsu {1/(L*(u+dm/2)):.4f}，精確 {b_exact(m, 2.5)[0]:.4f}")
n25, n5 = (m >= 2.45).sum(), ((m >= 4.95) & (m < 7.5)).sum()
print(f"割線斜率：log10({n25}/{n5})/2.5 = {np.log10(n25 / n5) / 2.5:.4f}")
