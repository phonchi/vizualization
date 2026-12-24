# 同一批資料改用 SeismoStats 1.0.1
import numpy as np
from seismostats.analysis import ClassicBValueEstimator, UtsuBValueEstimator
from gdms_toolkit import italy

cat = italy.experiment_catalog()
m = cat.loc[cat.in_R & (cat.period == "learning"), "mb"].round(1).to_numpy()

est = ClassicBValueEstimator()            # 名稱叫 classic，內容是離散精確式
for mc in (2.0, 2.5, 3.0, 3.5, 4.0, 4.5):  # mc 傳箱心，套件自己處理半箱
    est.calculate(m, mc=mc, delta_m=0.1)
    print(f"Mc={mc}: N={est.n:6d}  b={est.b_value:.3f} ± {est.std:.3f}")

utsu = UtsuBValueEstimator()
utsu.calculate(m, mc=2.5, delta_m=0.1)
print(f"\nMc=2.5：Utsu {utsu.b_value:.4f}")

wrong = ClassicBValueEstimator()          # 忘記告訴套件規模有取整
wrong.calculate(m[m >= 2.45], mc=2.5, delta_m=0)
print(f"delta_m=0（當成連續）：{wrong.b_value:.4f}")
