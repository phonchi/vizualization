"""完整期望：把每一代的累積期望數和時間核做卷積，再逐代相加"""
import numpy as np

K_B, c, p, alpha, beta, m0 = .029, .004, 1.042, 1.12, 1.084 * np.log(10), 2.5
L = 7.5 - m0                                                    # 規模上限 7.5
mult = beta / (beta - alpha) * (1 - np.exp(-(beta - alpha) * L)) / (1 - np.exp(-beta * L))
I = lambda s: ((s + c)**(1 - p) - c**(1 - p)) / (1 - p)         # ∫_0^s (u+c)^-p du

s = np.r_[0, np.geomspace(1e-5, 365.25, 300)]                   # 發報後經過的天數
U = (np.arange(1500) + .5) / 1500
wait = ((c**(1-p) + U * ((s[:, None] + c)**(1-p) - c**(1-p)))**(1/(1-p)) - c)   # 等待時間的分位點
A = [K_B * np.exp(alpha * (6.2 - m0)) * I(s)]                   # 第一代：M6.2 剛發生
while A[-1][-1] > 1e-6 * A[0][-1]:
    earlier = np.interp(np.clip(s[:, None] - wait, 0, None), s, A[-1])
    A.append(K_B * mult * I(s) * earlier.mean(axis=1))          # 下一代
A = np.array(A)
print("窗長      第一代   第二代   第三代   全部     比值   n(T)  1/(1−n(T))")
for T in (1, 7, 30, 91.31, 365.25):
    g = [np.interp(T, s, row) for row in A]
    n = K_B * mult * I(T)
    print(f"{T:6.1f} 天 {g[0]:7.2f} {g[1]:8.2f} {g[2]:8.2f} {sum(g):8.2f} {sum(g)/g[0]:7.2f} {n:7.3f} {1/(1-n):7.2f}")
