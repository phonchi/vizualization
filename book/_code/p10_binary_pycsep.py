"""pyCSEP 0.8.2 的二元 S 檢定（底層函式）。"""
from csep.core.binomial_evaluations import _binary_likelihood_test as binary_test
from gdms_toolkit import italy, italy_models as im

omega = italy.bin_targets(italy.target_events(italy.experiment_catalog())).sum((0, 2))
for m in im.MODELS:
    r = im.get_forecast(m).sum((0, 2))
    kw = dict(num_simulations=1000, seed=1, normalize_likelihood=True)
    asis = binary_test(r, omega, **kw)[0]
    scaled = binary_test(r*(omega > 0).sum()/r.sum(), omega, **kw)[0]
    print(f'{m:6s} 原樣輸入 q={asis:.3f}   先自行縮放 q={scaled:.3f}')
