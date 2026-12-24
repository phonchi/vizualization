# 同一份預報的三種讀法：期望數、機率、率。第 20 窗、Norcia 所在的格（編號 87）。
import numpy as np
from gdms_toolkit import italy as it, italy_models as im

win, cells = it.forecast_windows(), it.testing_cells()
F = im.get_forecast("EEPAS")                       # (窗, 格, 規模箱) = (40, 177, 25)
w, j = 19, 87                                      # 程式由 0 起算，第 20 窗的索引是 19
cell, whole = F[w, j].sum(), F[w].sum()            # 規模箱加總；再把格子加總
days, area = it.SPEC.window_days, cells.area_km2[j]
print("陣列", F.shape, "共", f"{F.size:,}", "個期望數")
print(f"窗 {win.start[w]:%Y-%m-%d} 到 {win.end[w]:%Y-%m-%d}，格面積 {area:.0f} km2")
print(f"這一格  期望數 {cell:.4f}  至少一顆的機率 {1-np.exp(-cell):.4f}")
print(f"全區    期望數 {whole:.3f}   至少一顆的機率 {1-np.exp(-whole):.3f}")
print(f"這一格的率 {cell/days/area:.2e} 顆/天/km2，換成每年每萬 km2 {cell/days*365.25/area*1e4:.3f} 顆")
print("分到前三個規模箱", np.round(F[w, j, :3], 5))
omega = it.bin_targets(it.target_events(it.experiment_catalog()))
print("事後數到", omega[w, j].sum(), "顆（全區", omega[w].sum(), "顆）")
