"""用 EM 估計加法混合的權重：成分固定，只更新權重。"""
import json
import numpy as np

D = json.load(open('book/_data/p11.json'))
names = ('ETAS', 'EEPAS', 'PPE')


def shares(period):                                  # 每顆目標所在箱的「形狀」：期望數 / 該模型總數
    d = D[period]
    return np.column_stack([np.array(d['r'][m])/d['T'][m] for m in names])


R, w = shares('learning'), np.ones(3)/3
for step in range(401):
    joint = w*R                                      # E 步：每顆地震由哪個成分產生
    score = np.log(joint.sum(1)).sum()
    if step in (0, 1, 10, 100, 400):
        print(f'{step:4d}  權重 {np.round(w, 3)}  對數概似 {score:.3f}')
    w = (joint/joint.sum(1, keepdims=True)).mean(0)  # M 步：責任的平均

T = shares('testing')
for lab, v in (('學得的權重', w), ('等權重', np.ones(3)/3), *((n, e) for n, e in zip(names, np.eye(3)))):
    print(f'測試期 {lab:6s} 每顆 {np.log(T@v).mean():.3f}')
