"""STEP 的兩個組合規則：成分用 AIC 權重平均，事件之間取最大值（教學示範）"""
import json
import numpy as np

steps = json.load(open("book/_data/p07.json"))["rj"]["step"]    # Amatrice，30 km，三個成分的 lnL
print("lnL 與 AIC 權重：通式（0 個參數）、序列（3）、四個象限各有產能（6）")
for s in steps:
    aic = 2 * np.array([0, 3, 6]) - 2 * np.array(s["lnL"])
    w = np.exp(-(aic - aic.min()) / 2)
    w /= w.sum()
    print(f"{s['lag']:5.2f} 天 n = {s['n']:3d}：ΔAIC = {np.round(aic - aic.min(), 1)}，權重 = {np.round(w, 4)}；"
          f"未來 7 天 通式 {s['next7'][0]:.0f}、序列 {s['next7'][1]:.0f}、實際 {s['obs']}")

# 同一地點，三顆主震各自給一條通式曲線（加州參數，M≥3，2016-10-31 當天起 1 天）
a, b, c, p = -1.67, .91, .05, 1.08
rate = [10**(a + b * (M - 3)) * ((t + c)**(1 - p) - (t + 1 + c)**(1 - p)) / (p - 1)
        for M, t in [(6.2, 68.2), (6.1, 4.5), (6.6, 1.0)]]
print("Amatrice、Visso、Norcia 各貢獻", np.round(rate, 2), f"；取最大 {max(rate):.2f}，相加 {sum(rate):.2f}")
