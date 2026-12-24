"""三顆事件的 EM：責任矩陣、M 步的封閉解、概似是否上升"""
import numpy as np

t = np.array([1.0, 1.2, 5.0]); dm = np.array([2.0, 0.0, 0.5]); T = 10.0
c, p, alpha = 0.1, 1.2, 1.5                       # 固定形狀，只估 mu 與 K
g = lambda s: (p - 1) / c * (1 + s / c)**(-p)
G = lambda s: 1 - (1 + s / c)**(1 - p)
unit = np.exp(alpha * dm)                         # K = 1 時的產能
A = np.array([[unit[i] * g(t[j] - t[i]) if i < j else 0 for i in range(3)] for j in range(3)])
exposure = (unit * G(T - t)).sum()                # K = 1 時的期望後代數

def loglik(mu, K):
    return np.log(mu + K * A.sum(1)).sum() - mu * T - K * exposure

mu, K = 0.2, 0.2
for step in range(200):
    lam = mu + K * A.sum(1)
    phi, rho = mu / lam, K * A / lam[:, None]     # E 步
    if step == 0:
        print("列＝事件 j；欄＝背景、親代 1、親代 2")
        print(np.c_[phi, rho[:, :2]].round(3))
    if step < 4:
        print(f"第 {step} 次：mu={mu:.4f} K={K:.4f} lnL={loglik(mu, K):.4f}")
    mu, K = phi.sum() / T, rho.sum() / exposure   # M 步
lam = mu + K * A.sum(1)
print(f"收斂：mu={mu:.4f} K={K:.4f} lnL={loglik(mu, K):.4f}")
print(f"背景 {np.sum(mu / lam):.3f} 顆＝mu T；背景＋觸發期望 {mu * T + K * exposure:.3f}")
