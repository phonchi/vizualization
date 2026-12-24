import re,glob,subprocess; from concurrent.futures import ThreadPoolExecutor
U={}
for f in glob.glob('book/*.md')+glob.glob('book/*.py'):
    if '/_' in f: continue
    for u in re.findall(r'https?://[^\s)>\]"\'`}]+',open(f).read()): U.setdefault(u.rstrip('.,;，。'),set()).add(f[5:])
def g(u):
    r=subprocess.run(['curl','-sL','-A','Mozilla/5.0','-o','/dev/null','-m','15','-w','%{http_code}',u],capture_output=True,text=True); return u,r.stdout
with ThreadPoolExecutor(12) as p: R=list(p.map(g,U))
from collections import Counter; print(len(U),Counter(c for _,c in R))
for u,c in R:
    if c not in('200','403','202','418','401'): print(c,u,sorted(U[u]))
