# 對數線性率 Λ_t = exp(a + b·x_t)：自己寫 Newton 法，並看時間原點如何影響脊線。
import numpy as np
from scipy.stats import poisson

y = np.array([1,1,0,0,0,1,1,6,4,0,0,0,2,1,1,0,0,0,1,8,0,0])
year = np.arange(1990, 2012)

def newton(x, tol=1e-10):
    X = np.c_[np.ones(len(x)), x]
    beta = np.array([np.log(y.mean()), 0.0])
    for step in range(1, 50):
        mu = np.exp(X @ beta)
        score = X.T @ (y - mu)                  # 一階導數
        info = X.T @ (mu[:, None] * X)          # 觀測資訊＝Fisher 資訊
        move = np.linalg.solve(info, score)
        beta = beta + move
        if np.abs(move).max() < tol:
            break
    cov = np.linalg.inv(info)
    se = np.sqrt(np.diag(cov))
    return beta, se, cov[0, 1] / se.prod(), np.linalg.cond(info), step

for name, x in (("西元年", year), ("年－1990", year - 1990), ("年－2000.5", year - 2000.5)):
    b, se, r, cond, step = newton(x.astype(float))
    ll = poisson.logpmf(y, np.exp(b[0] + b[1] * x)).sum()
    print(f"{name:9s} a={b[0]:8.3f}({se[0]:.3f}) b={b[1]:.4f}({se[1]:.4f}) "
          f"相關={r:+.6f} 條件數={cond:.1e} 步數={step} lnL={ll:.4f}")
