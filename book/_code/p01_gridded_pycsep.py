# 用 pyCSEP 0.8.2 讀同一個檔。讀進來的是每格每箱的期望數，不含時間。
import subprocess, sys, warnings
from pathlib import Path
warnings.filterwarnings("ignore")
import numpy as np, csep
from csep.utils.time_utils import strptime_to_utc_datetime as when
from gdms_toolkit import italy_models as im

path = "data/cache/experiments/p01/EEPAS_window20.dat"
if not Path(path).exists():                              # 檔案由 pandas 分頁的程式產生
    subprocess.run([sys.executable, "book/_code/p01_gridded.py"], check=True, stdout=subprocess.DEVNULL)
fc = csep.load_gridded_forecast(path, name="EEPAS 第 20 窗", start_date=when("2016-09-30 21:21:36.0"),
                                end_date=when("2016-12-31 04:48:00.0"))
F = im.get_forecast("EEPAS")[19]
print("pyCSEP", csep.__version__, " 陣列", fc.data.shape, " 格數", fc.region.num_nodes, " 規模箱", len(fc.magnitudes))
print("總期望數", round(fc.event_count, 6), " 與原陣列一致：", np.allclose(fc.data, F, rtol=1e-7))
print("最大的格", int(fc.spatial_counts().argmax()), " 期望", round(fc.spatial_counts().max(), 4))
bad = path.replace("window20.dat", "header.dat")
open(bad, "w").write("LON_0 LON_1 LAT_0 LAT_1 Z_0 Z_1 MAG_0 MAG_1 RATE FLAG\n" + open(path).read())
try: csep.load_gridded_forecast(bad)
except ValueError as e: print("加上表頭就讀不進來：", type(e).__name__)
