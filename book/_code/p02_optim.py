# 同一個概似、不同參數化與演算法：從四個起點出發，看誰到得了最高點。
import numpy as np
from scipy.optimize import minimize
from scipy.stats import nbinom

y = np.array([1,1,0,0,0,1,1,6,4,0,0,0,2,1,1,0,0,0,1,8,0,0])

def raw(p):                                     # (tau, nu)：沒有轉換
    tau, nu = p
    if tau <= 0 or not 0 < nu < 1:
        return 1e10                             # 出界就給一面牆
    return -nbinom.logpmf(y, tau, nu).sum()

def logs(q):                                    # (ln mu, ln tau)
    mu, tau = np.exp(np.clip(q, -30, 30))
    return -nbinom.logpmf(y, tau, tau / (tau + mu)).sum()

starts = [(0.5, 0.3), (5, 0.8), (50, 0.5), (0.01, 0.99)]    # (tau, nu)
for label, f, to in (("(tau, nu)", raw, lambda t, n: (t, n)),
                     ("(ln mu, ln tau)", logs, lambda t, n: np.log((t*(1-n)/n, t)))):
    for method in ("Nelder-Mead", "L-BFGS-B"):
        cells = []
        for s in starts:
            r = minimize(f, to(*s), method=method)
            cells.append(f"{r.fun:9.4f}/{r.nfev:3d}{'' if r.success else '!'}")
        print(f"{label:16s}{method:12s}", " ".join(cells))
print("每格：-lnL／函數呼叫次數，! 代表演算法自己回報失敗；正解 33.0997")
