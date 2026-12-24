# 指數核的遞迴 O(n)、直接加總 O(n²)，以及用幾個指數核逼近 Omori 核。
import time
import numpy as np
from scipy.special import gammaln

rng = np.random.default_rng(5)
mu, A, d = 0.5, 1.0, 2.0

def direct(t, phi):                       # 任何核都能用，成本隨 n² 成長
    return np.array([phi(x - t[:i]).sum() for i, x in enumerate(t)])

def recursive(t, d):                      # S_i = exp(-d Δt)(1 + S_{i-1})
    S, s = np.zeros(len(t)), 0.0
    for i in range(1, len(t)):
        s = np.exp(-d * (t[i] - t[i-1])) * (1 + s); S[i] = s
    return S

for n in (1000, 4000, 16000):
    t = np.sort(rng.uniform(0, n, n))
    a = time.perf_counter(); x = direct(t, lambda u: np.exp(-d * u))
    b = time.perf_counter(); y = recursive(t, d); c = time.perf_counter()
    print(f"n = {n:6d}  直接 {b-a:6.2f} s  遞迴 {c-b:6.3f} s  最大差 {np.abs(x-y).max():.0e}")

# Omori 核是指數核的 Gamma 混合：(1+τ/c)^(-p) = ∫ e^(-rτ) Gamma(r; 形狀 p, 率 c) dr
cc, p = 0.02, 1.1
u = np.linspace(-18, 8, 30)               # ln r 的等距節點
r = np.exp(u); w = np.exp(p * np.log(cc) + p * u - cc * r - gammaln(p)) * (u[1] - u[0])
tau = np.geomspace(1e-3, 1e3, 200)
err = (w @ np.exp(-np.outer(r, tau))) / (1 + tau / cc)**-p - 1
print(f"30 個指數核逼近 Omori：0.001–1000 天內最大相對誤差 {np.abs(err).max():.1e}")
