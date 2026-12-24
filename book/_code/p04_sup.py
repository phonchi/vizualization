# SUP：學習期 27 顆 → 率 → 一格、一窗、25 個規模箱的期望數
import numpy as np

n_obs, days_learn = 27, 8035.0            # 1990-01-01 到 2012-01-01
n_cells, window, b = 177, 91.31, 1.084
edges = np.arange(5.0, 7.51, 0.1)         # 25 個規模箱的邊界

rate = n_obs / days_learn                 # 全區每天幾顆（最大概似）
tail = 10 ** (-b * (edges - 5.0))         # M >= 各邊界的比例
share = tail[:-1] - tail[1:]              # 每個箱分到的比例

cell_total = rate * window / n_cells * share.sum()
print(f"全區每天 {rate:.6f} 顆，標準誤 {np.sqrt(n_obs) / days_learn:.6f}")
print(f"規模箱比例總和 {share.sum():.5f}，學習期總數 {n_obs * share.sum():.3f}")
print(f"一格一窗 {cell_total:.6f} 顆；其中 5.0-5.1 箱 {rate * window / n_cells * share[0]:.6f}")
print(f"40 窗、177 格合計 {cell_total * 177 * 40:.3f} 顆")
