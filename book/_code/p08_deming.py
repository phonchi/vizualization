# 同一組二階矩，誤差變異比 R 不同，Deming 斜率就不同。
import numpy as np

Sxx, Syy, Sxy = 1.0, 0.8, -0.6

def deming(R):
    d = Syy - R * Sxx
    return (d + np.sqrt(d**2 + 4 * R * Sxy**2)) / (2 * Sxy)

print(f"OLS y 對 x        {Sxy/Sxx:+.3f}")
for R in (4.0, 1.0, Syy/Sxx, 0.25):
    print(f"Deming R={R:<5.2f}    {deming(R):+.3f}")
print(f"反向線換回原座標  {Syy/Sxy:+.3f}")
print(f"RMA               {-np.sqrt(Syy/Sxx):+.3f}")
