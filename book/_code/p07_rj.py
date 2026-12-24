"""Reasenberg–Jones：期望數與機率（通式參數，不看當下序列）"""
import numpy as np

def omori(S, T, c, p):                       # ∫_S^T (t+c)^-p dt
    return ((T + c)**(1 - p) - (S + c)**(1 - p)) / (1 - p)

def expected(Mm, M, S, T, a, b, c, p):       # 主震後 S 到 T 天，規模 ≥ M 的顆數
    return 10**(a + b * (Mm - M)) * omori(S, T, c, p)

sets = {"加州": (-1.67, .91, .05, 1.08), "日本": (-1.83, .85, .3, 1.3),
        "義大利（本站）": (-2.1429, .98337, .014409, .75235)}
print("主震後 7 天內，出現同規模或更大地震")
for name, s in sets.items():
    L = expected(0, 0, 0, 7, *s)
    print(f"  {name}：積分 {omori(0, 7, *s[2:]):.4f}，期望 {L:.4f}，機率 {1 - np.exp(-L):.1%}")

print("規模 6.2 主震，加州參數")
for S, T in [(0, 1), (0, 7), (1, 8), (7, 14), (30, 37)]:
    L = [expected(6.2, M, S, T, *sets["加州"]) for M in (3, 5, 6.2)]
    P = [1 - np.exp(-v) for v in L]
    print(f"  第 {S}–{T} 天：M≥3 {L[0]:6.1f} 顆；M≥5 {L[1]:.3f} 顆，{P[1]:.1%}；M≥6.2 {P[2]:.2%}")
