# 完整規模隨年代改變時，怎麼用上全部資料？HORUS、測試區 R、1960–2011
import numpy as np
from scipy.optimize import minimize_scalar
from gdms_toolkit import italy

cat = italy.experiment_catalog()
cat = cat[cat.in_R & (cat.year <= 2011)]
m, year = cat.mb.round(1).to_numpy(), cat.year.to_numpy()
dm, L = 0.1, np.log(10)
table = [(1960, 4.0), (1981, 3.0), (1990, 2.5)]    # Lolli 等（2020）的名目下限

# 甲：每顆減掉「當時」的 Mc，超額合併。只要求 b 不變，不管各期的率
mc = np.select([year >= y for y, _ in table[::-1]], [c for _, c in table[::-1]])
j = np.rint((m - mc) / dm); j = j[j >= 0]
b = np.log(1 + 1 / j.mean()) / (dm * L)
print(f"合併超額：b = {b:.3f} ± {b/np.sqrt(len(j)):.3f}（N = {len(j)}）")

# 乙：Weichert（1980）。每個規模箱有自己的觀測年數，並假設各箱的率固定
grid = np.arange(25, 75)
start = np.select([grid >= 40, grid >= 30], [1960, 1981], 1990)
T = 2012 - start
k = np.array([((np.rint(m / dm) == g) & (year >= s)).sum() for g, s in zip(grid, start)])
def nll(b):
    w = T * 10 ** (-b * (grid - 25) * dm)
    return -(k * np.log(w / w.sum())).sum()
bw = minimize_scalar(nll, bounds=(0.5, 2), method="bounded").x
print(f"Weichert：b = {bw:.3f}（N = {k.sum()}）")

print("\n期間         Mc    b      M≥4 每年")
for (y0, c), y1 in zip(table, (1981, 1990, 2012)):
    x = m[(year >= y0) & (year < y1)]
    e = x[x >= c - .05]; e = np.log(1 + dm / (e.mean() - c)) / (dm * L)
    print(f"{y0}–{y1-1}   {c}  {e:.3f}   {(x >= 3.95).sum() / (y1 - y0):.1f}")
