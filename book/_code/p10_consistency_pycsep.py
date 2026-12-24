"""pyCSEP 0.8.2：把 (窗×格, 規模箱) 直接交給底層的 Poisson 概似檢驗。"""
from csep.core.poisson_evaluations import _poisson_likelihood_test as likelihood_test
from gdms_toolkit import italy, italy_models as im

omega = italy.bin_targets(italy.target_events(italy.experiment_catalog()))
kw = dict(num_simulations=1000, seed=1)
print('模型    合併時間 cL    L      M')
for m in im.MODELS:
    f = im.get_forecast(m)
    rate, obs = f.reshape(-1, 25), omega.reshape(-1, 25)
    cl = likelihood_test(rate, obs, use_observed_counts=True, normalize_likelihood=False, **kw)[0]
    l = likelihood_test(rate, obs, use_observed_counts=False, normalize_likelihood=False, **kw)[0]
    mag = likelihood_test(rate.sum(0), obs.sum(0), use_observed_counts=True, normalize_likelihood=True, **kw)[0]
    print(f'{m:6s} {cl:9.3f}  {l:7.3f}  {mag:6.3f}')
