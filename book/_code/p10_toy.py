"""三格、兩顆地震：把所有可能的目錄列出來，S 檢定不必模擬。"""
from itertools import product
from math import factorial, log, prod

p = (.5, .3, .2)
N = 2
table = []
for w in product(range(N + 1), repeat=3):
    if sum(w) != N:
        continue
    prob = factorial(N)*prod(q**k/factorial(k) for q, k in zip(p, w))
    poll = sum(-N*q + k*log(N*q) - log(factorial(k)) for q, k in zip(p, w))
    table.append((poll, w, prob))
table.sort()
total = 0
print('目錄         jPOLL    機率    分位數 q')
for poll, w, prob in table:
    total += prob
    print(w, f'{poll:9.4f}  {prob:.3f}   {total:.3f}')
