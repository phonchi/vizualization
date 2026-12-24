# C(t)：累積規模異常。六顆事件的小例子，單位為天與規模單位。
import numpy as np

t = np.array([100, 260, 420, 640, 760, 900.])   # 事件時間
m = np.array([2.6, 2.5, 2.7, 3.1, 3.4, 3.2])    # 規模
ts, tf, mc = 0.0, 1000.0, 2.5                    # 分析期間與門檻

q = m - mc + 0.1                 # 每顆事件的規模超額
A = np.cumsum(q)                 # 尚未扣除趨勢的累積量
k = A[-1] / (tf - ts)            # 全段平均累積速率

before = A - q - k * (t - ts)    # 跳升前（左極限）
after = A - k * (t - ts)         # 跳升後
for row in zip(t, m, q, before, after):
    print("t=%4.0f  m=%.1f  q=%.1f  C(t-)=%+.3f  C(t)=%+.3f" % row)

i = before.argmin()              # 最小值一定出現在某次跳升之前
u = t[i]
r_prior = (A[i] - q[i]) / (u - ts)
r_after = (A[-1] - A[i] + q[i]) / (tf - u)
print(f"k = {k:.5f}/天；最低點在 t = {u:.0f}，C = {before[i]:.3f}")
print(f"前段速率 {r_prior:.5f}，後段速率 {r_after:.5f}，比值 r = {r_after / r_prior:.2f}")
print("恆等式檢查：", np.isclose(before[i], (u-ts)*(tf-u)/(tf-ts)*(r_prior-r_after)))
