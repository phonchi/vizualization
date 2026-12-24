# 從 K 個都比真相差的模型中，用測試期挑最好的一個：表面分數與真實分數。
import numpy as np
from gdms_toolkit import italy_models as im

rng = np.random.default_rng(11)
truth = im.get_forecast("PPE").sum(axis=(0, 2))    # 把 PPE 的空間分布當成真相
truth /= truth.sum()
print("   K   測試期分數   換一批地震   選中者看起來贏過真相的比例")
for K in (1, 5, 20, 100):
    seen, fresh = [], []
    for _ in range(2000):
        m = truth*np.exp(rng.normal(0, 0.5, (K, 177)))
        m /= m.sum(axis=1, keepdims=True)
        x = np.log(m/truth)                                # 每格的對數率比，真相得 0 分
        test = rng.multinomial(25, truth)
        g = x @ test/25
        k = g.argmax()
        seen.append(g[k])
        fresh.append((truth*x[k]).sum())
    wins = np.mean(np.array(seen) > 0)
    print(f"{K:>4}     {np.mean(seen):+.3f}       {np.mean(fresh):+.3f}        {wins:.0%}")
