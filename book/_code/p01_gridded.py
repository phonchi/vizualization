# CSEP 十欄格式：自己寫、自己讀，並檢查總數、箱數與重疊。
import numpy as np, pandas as pd
from pathlib import Path
from gdms_toolkit import italy as it, italy_models as im

# 深度下限取 -5 km：測試期有一顆目標的深度是 -0.2 km（深度由海平面起算）
w = 19                                                     # 一個檔只裝一個時間窗
F, cells, edge = im.get_forecast("EEPAS")[w], it.testing_cells(), it.magnitude_edges()
rows = [(c.x0, c.x1, c.y0, c.y1, -5, 40, edge[k], edge[k+1], F[c.cell, k], 1)
        for c in cells.itertuples() for k in range(25)]    # 規模箱變動最快，再換下一格
out = Path("data/cache/experiments/p01"); out.mkdir(parents=True, exist_ok=True)
np.savetxt(out/"EEPAS_window20.dat", rows, fmt=["%.6f"]*4 + ["%g"]*2 + ["%.1f"]*2 + ["%.8e", "%d"])

names = "x0 x1 y0 y1 z0 z1 m0 m1 rate flag".split()
d = pd.read_csv(out/"EEPAS_window20.dat", sep=r"\s+", header=None, names=names)
print(d.head(3).to_string(index=False))
print("列數", len(d), "= 177 x 25：", len(d) == 177*25, "  總期望數", round(d.rate.sum(), 6), "原陣列", round(F.sum(), 6))
print("讀回後與原陣列最大相對差", f"{np.max(abs(d.rate.to_numpy().reshape(177, 25)/F - 1)):.1e}")
print("負值", int((d.rate < 0).sum()), " 零值", int((d.rate == 0).sum()), " 重複的格箱", int(d.duplicated(["x0", "y0", "m0"]).sum()))
