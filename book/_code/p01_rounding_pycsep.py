# pyCSEP 的分箱函式會加上數值容忍度。
import numpy as np
from csep.utils.calc import bin1d_vec
from gdms_toolkit import italy as it

one = np.arange(50, 75) / 10
left = np.linspace(5, 7.4, 25)                            # 只給左邊界
k = bin1d_vec(one, left, right_continuous=True)
print("每箱各一顆：", np.bincount(k, minlength=25))

m = it.experiment_catalog().mb
m = m[m >= 2.5].to_numpy()
edges = np.arange(2.5, 7.05, 0.1)                         # 有浮點誤差的邊界
k = bin1d_vec(m, edges, right_continuous=True)
print("HORUS 2.5–3.0：", np.bincount(k)[:6])

big = bin1d_vec(np.array([7.4, 8.2]), left, right_continuous=True)
print("最後一箱沒有上限：M 7.4、8.2 都進第", big, "箱")
low = bin1d_vec(np.array([4.95]), left, right_continuous=True)
print("原始值 4.95 直接分箱：", low, "（-1 表示在範圍外）")
