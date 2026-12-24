"""K 的換算與三種分支比（Biondini 等 2023，表 3，ETAS-SUP）"""
import numpy as np
from scipy.integrate import quad

K_B, c, p, alpha, b = 0.029, 0.004, 1.042, 1.12, 1.08
beta = b * np.log(10)

# 未正規化 K_B (t+c)^-p  →  正規化 K g(t)
K = K_B * c**(1 - p) / (p - 1)
print(f"K = {K:.4f}（K_B 的 {K / K_B:.1f} 倍），K_B = {K_B}")

average = beta / (beta - alpha)                 # E[exp(alpha (m - m0))]，GR 無上限
G = lambda T: 1 - (1 + T / c)**(1 - p)          # 時間核在 T 天內的比例
print(f"beta = {beta:.4f}，規模平均倍數 = {average:.4f}")
for name, T in [("1 天", 1), ("91.31 天", 91.31), ("365.25 天", 365.25),
                ("10 年", 3652.5), ("22 年", 22 * 365.25), ("無限", np.inf)]:
    print(f"n({name}) = {K * G(T) * average:.4f}，時間核收到 {G(T):.3f}")

# 有規模上限：規模密度要重新正規化，再對產能積分
def n_trunc(M_max, m0=2.5):
    L = M_max - m0
    s = lambda u: beta * np.exp(-beta * u) / (1 - np.exp(-beta * L))
    return quad(lambda u: K * np.exp(alpha * u) * s(u), 0, L)[0]

for M_max in (5.5, 6.5, 7.5, 8.5):
    print(f"M_max = {M_max}：n = {n_trunc(M_max):.4f}")

T1 = c * ((1 - 1 / (K * average))**(-1 / (p - 1)) - 1)
print(f"n(T) 到達 1 需要 {T1 / 365.25:,.0f} 年")
