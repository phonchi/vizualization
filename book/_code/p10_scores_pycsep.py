"""pyCSEP 的 Brier 分數：輸入期望數，內部換成至少一顆的機率。"""
from csep.core.brier_evaluations import _brier_score_ndarray
from gdms_toolkit import italy, italy_models as im

omega = italy.bin_targets(italy.target_events(italy.experiment_catalog())).sum(2)
for m in im.MODELS:
    s = _brier_score_ndarray(im.get_forecast(m).sum(2), omega)      # 正向定義：-2 × 平均平方誤差
    print(f'{m:6s} pyCSEP {s:.8f}   換回平方誤差和 {-s*omega.size/2:.4f}')
