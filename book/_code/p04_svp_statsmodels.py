# statsmodels 的核密度：先核對同一點的密度，再看留一法選出什麼帶寬。
import numpy as np
from scipy.stats import gaussian_kde
from statsmodels.nonparametric.kernel_density import KDEMultivariate
from gdms_toolkit import italy as it

R = it.experiment_catalog().query("in_R and mb >= 3.5 and period == 'learning'")
P = R[["x_km", "y_km"]].to_numpy()
q, s = np.array([7101.2, 4754.8]), 15.0                  # cell 87 的格心

own = np.mean(np.exp(-((P - q) ** 2).sum(1) / (2 * s * s))) / (2 * np.pi * s * s)
kde = KDEMultivariate(P, var_type="cc", bw=[s, s])
print(f"同一點的密度：自己寫 {own:.4e}，statsmodels {kde.pdf(q[None]):.4e}")

r2 = ((P[:, None] - P[None]) ** 2).sum(-1)
np.fill_diagonal(r2, np.inf)                             # 留一法：扣掉自己
grid = np.geomspace(0.3, 60, 40)
with np.errstate(divide="ignore"):
    loo = [np.log(np.exp(-r2 / (2*h*h)).sum(1) / (2*np.pi*h*h)).mean() for h in grid]
print(f"留一法最佳 sigma = {grid[int(np.argmax(loo))]:.1f} km（{len(P)} 顆 M>=3.5）")
print("statsmodels 內建 cv_ml：", np.round(KDEMultivariate(P, "cc", bw="cv_ml").bw, 1), "km（x、y 各一）")

g = gaussian_kde(P.T)                                    # SciPy 的核沿資料的橢圓伸展
print("gaussian_kde 預設核的標準差：", np.round(np.sqrt(np.diag(g.covariance)), 1), "km")
