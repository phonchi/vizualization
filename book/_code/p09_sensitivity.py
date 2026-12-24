"""b 值、規模與參數各動一點，預報會變多少。"""
import numpy as np
from scipy.special import ndtr

grid = 5 + (np.arange(250) + .5)/100
source = np.arange(2.5, 7, .1)                      # 來源規模，依 GR 加權


def etas(b=1.084, shift=0, K=.029, alpha=1.12, p=1.042, days=91.3125):
    beta = b*np.log(10)
    omori = (.004**(1 - p) - (days + .004)**(1 - p))/(p - 1)
    count = np.exp(-1.084*np.log(10)*(source - 2.5))   # 來源目錄固定不變
    gr = np.exp(-beta*2.5) - np.exp(-beta*5)
    return (count*K*np.exp(alpha*(source + shift - 2.5))).sum()*omori*gr


def eepas(b=1.084, shift=0, aM=1.22, sM=.25, mu=.18):
    beta = b*np.log(10)
    eta = (1 - mu)*np.exp(-beta*(aM + beta*sM**2/2))
    delta = ndtr((grid - aM - 2.45 - beta*sM**2)/sM)
    count = np.exp(-1.084*np.log(10)*(source - 2.5))
    z = (grid - aM - source[:, None] - shift)/sM
    mag = (np.exp(-.5*z**2)/(sM*np.sqrt(2*np.pi))/delta).sum(1)*.01
    return eta*(count*mag).sum()


for name, f, tests in (
        ('ETAS', etas, dict(b=1.134, shift=.1, alpha=1.22, p=1.092)),
        ('EEPAS', eepas, dict(b=1.134, shift=.1, aM=1.32, sM=.30))):
    for key, value in tests.items():
        print(f'{name:5s} {key:5s} → {value:<5}  預報變為 {f(**{key: value})/f():.2f} 倍')
