# SeismoStats 的三種 Mc 估計法（套件沒有 GFT）
import contextlib, io
import numpy as np
from seismostats.analysis import (estimate_mc_maxc, estimate_mc_b_stability,
                                  estimate_mc_ks)
from gdms_toolkit import italy

cat = italy.experiment_catalog()
cat = cat[cat.in_R & (cat.mb > 0)]
test = np.arange(10, 46) / 10                 # 明確指定候選門檻 1.0–4.5
np.random.seed(1)                             # KS 的模擬用舊式全域亂數

print("期間        MaxC（未加 0.2）  b穩定    KS")
for a, z in ((1960, 1980), (1981, 1989), (1990, 2002), (2003, 2004), (2005, 2011),
             (1990, 2011)):
    m = cat.mb[cat.year.between(a, z)].round(1).to_numpy()
    peak, _ = estimate_mc_maxc(m, fmd_bin=0.1, correction_factor=0)
    with contextlib.redirect_stdout(io.StringIO()):   # 1.0.1 會印出除錯訊息
        stab, info = estimate_mc_b_stability(m, 0.1, mcs_test=test)
    ks, _ = estimate_mc_ks(m, 0.1, mcs_test=test, n=400)
    print(f"{a}–{z}      {peak:.1f}          {stab:.1f}    {ks:.1f}")

# np.arange 的浮點誤差：Mc = 1.7 時取到六個門檻，套件卻仍除以 5
for mc in (1.6, 1.7, 1.8):
    print(f"Mc={mc}：np.arange 取到 {len(np.arange(mc, mc + 0.5, 0.1))} 個門檻")
