from bs4 import BeautifulSoup; from pathlib import Path; from urllib.parse import unquote; import json
H=Path('book/_build/html'); S={}; bad=[]
def soup(p):
    if p not in S: S[p]=BeautifulSoup(p.read_text(),'html.parser')
    return S[p]
toc=[p for p in H.glob('*.html')]
n=0
for p in toc:
    for a in soup(p).select('article a[href], main a[href]'):
        h=a['href']
        if h.startswith(('http','mailto','javascript')) or not h: continue
        f,_,k=h.partition('#'); q=(H/unquote(f)) if f else p; n+=1
        if not q.exists(): bad.append((p.name,h)); continue
        if k and q.suffix=='.html' and not soup(q).find(id=unquote(k)): bad.append((p.name,h))
print(len(toc),n,'壞連結',bad[:20])
import re
for o,(new,t) in json.load(open('book/_data/redirects.json')).items(): print(o, re.search(r'url=([^"]+)"',(H/f'{o}.html').read_text()).group(1))
