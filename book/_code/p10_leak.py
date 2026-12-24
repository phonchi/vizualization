"""滾動預報先加成一張十年圖再評分，會把窗後的更新算進去。"""
import numpy as np
from gdms_toolkit import csep_teaching as ct, italy, italy_models as im

omega = italy.bin_targets(italy.target_events(italy.experiment_catalog()))
F = {m: im.get_forecast(m) for m in im.MODELS}
cell, w = 44, 1                                        # Emilia 所在格；第 2 窗（2012-04-01 起）
print('這一格的 M>=5 期望數    第 2 窗     40 窗合計   合計中來自第 3 窗以後')
for m, f in F.items():
    r = f[:, cell].sum(1)
    print(f'{m:6s}                 {r[w]:.6f}   {r.sum():.4f}      {r[2:].sum()/r.sum():.1%}')
print('\n對 SUP 的 IGPE           逐窗評分    先加總再評分')
for m in ('PPE', 'ETAS', 'EEPAS'):
    a = ct.information_gain(F[m], F['SUP'], omega)['igpe']
    b = ct.information_gain(F[m].sum(0), F['SUP'].sum(0), omega.sum(0))['igpe']
    print(f'{m:6s}                   {a:7.4f}     {b:7.4f}')
