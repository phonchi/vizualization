"""三個快速檢查：KKT 條件、成分之間的分歧、危害的反聚合。"""
import json
import numpy as np
from scipy.stats import norm
from gdms_toolkit import italy_models as im

D = json.load(open('book/_data/p11.json'))
names, w = ('ETAS', 'EEPAS', 'PPE'), np.array(D['em']['w'])
q = np.column_stack([np.array(D['learning']['r'][m])/D['learning']['T'][m] for m in names])
for m, value in zip(names, (q/(q@w)[:, None]).mean(0)):
    print(f'KKT  {m:5s} 目標箱上對混合的平均率比 {value:.3f}')

cell = {m: im.get_forecast(m).sum((0, 2)) for m in names[:2]}      # 十年、每格
ratio = np.log(cell['ETAS']/cell['ETAS'].sum()) - np.log(cell['EEPAS']/cell['EEPAS'].sum())
print(f'分歧  兩模型逐格比值的中央 90%：{np.exp(np.percentile(ratio, 5)):.2f}–{np.exp(np.percentile(ratio, 95)):.2f} 倍')

mid = np.linspace(5, 7.5, 26)[:-1] + .05
for m in names[:2]:
    rate = im.get_forecast(m)[19, 92]                              # Amatrice 所在格的 25 個規模箱
    for a in (.05, .1, .3):
        part = rate*norm.sf((np.log(a) + 4 - mid + 1.3*np.log(30))/.65)
        part /= part.sum()
        print(f'{m:5s} PGA>{a:4.2f} g：M5.0–5.5 占 {part[:5].sum():.0%}，M5.5–6.5 占 {part[5:15].sum():.0%}，'
              f'M6.5–7.5 占 {part[15:].sum():.0%}，平均規模 {(part*mid).sum():.2f}')
