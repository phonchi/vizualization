# scipy.stats 內建的截尾資料介面，floc=0 固定位置參數。
import sys; from pathlib import Path; sys.path.insert(0, str(Path.cwd()))
import numpy as np
from scipy.stats import CensoredData, weibull_min
from gdms_toolkit import italy

t = italy.target_events(italy.experiment_catalog(), "learning").t_days.to_numpy()
gap, tail = np.diff(t), italy.year_start_days(2012) - t[-1]
data = CensoredData(uncensored=gap, right=[tail])
k, _, s = weibull_min.fit(data, floc=0)
print(f"處理截尾：k={k:.4f}，尺度 {s:.2f} 天")
k, _, s = weibull_min.fit(gap, floc=0)
print(f"丟掉截尾：k={k:.4f}，尺度 {s:.2f} 天")
