"""漏測補償：記到的事件替同時刻漏掉的小事件多負一份責任（Norcia 主震後）"""
import numpy as np
from gdms_toolkit import italy, italy_models

P = italy_models.PARAMS["ETAS"]; K, c, p, alpha = P["K"], P["c"], P["p"], P["alpha"]
beta, e = italy.BETA, 1 - p
cat = italy.experiment_catalog(); cat = cat[cat.mb >= 2.5]
main = cat[(cat.time.dt.date.astype(str) == "2016-10-30") & (cat.mb == 6.6)].iloc[0]
tau = (cat.t_days - main.t_days).to_numpy(); m = cat.mb.to_numpy()
near = np.hypot(cat.x_km - main.x_km, cat.y_km - main.y_km).to_numpy() <= 30
for hours in (1, 6, 24):
    lag = hours / 24
    k = near & (tau > 1e-6) & (tau < lag)
    Mc = np.maximum(2.5, 6.6 - 4.5 - .75 * np.log10(tau[k]))    # Helmstetter 等（2006）
    seen = m[k] >= Mc
    weight = np.where(seen, np.exp((beta - alpha) * (Mc - 2.5)), 0)
    direct = K * np.exp(alpha * (m[k] - 2.5)) * ((lag + 1 - tau[k] + c)**e - (lag - tau[k] + c)**e) / e
    print(f"{hours:2d} 小時：記到 {k.sum():3d} 顆（低於 Mc 的 {(~seen).sum():3d}），補償後相當於 {weight.sum():5.0f} 顆；"
          f"它們未來 1 天的直接子代 {direct.sum():5.1f} → {(direct * weight).sum():5.1f}")
