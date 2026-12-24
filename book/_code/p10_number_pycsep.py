"""pyCSEP 的 N 檢定：Poisson 與負二項。"""
from csep.core import binomial_evaluations as be, poisson_evaluations as pe
from gdms_toolkit import italy_models as im

for m in im.MODELS:
    mu = im.get_forecast(m).sum()
    d1, d2 = pe._number_test_ndarray(mu, 25)
    b1, b2 = be._nbd_number_test_ndarray(mu, 25, 67.76)
    print(f'{m:6s} Poisson d1={d1:.2e} d2={d2:.4f}   負二項 d1={b1:.4f} d2={b2:.4f}')
