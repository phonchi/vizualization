import sys,re; sys.path.insert(0,'.')
import numpy as np,pandas as pd, gdms_toolkit.italy as it
L=open('data/cache/ext/biondini/thesis.txt').read().split('\n')[7677:7793]
rows=[list(map(float,m.groups())) for l in L if (m:=re.match(r'\s*(\d{4})\s+(\d+)\s+(\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d\.\d)\s',l))]
t=pd.DataFrame(rows,columns='y mo d lat lon m'.split()); x,y=it.lonlat_to_km(t.lon.to_numpy(),t.lat.to_numpy()); t['cell']=it.cell_of(x,y)
h=it.load_horus(); c=it.experiment_catalog()
for a,b in ((1990,2011),(2012,2019)):
    s=t[t.y.between(a,b)]; r=s[s.cell>=0]; T=it.target_events(c,'learning' if a==1990 else 'testing'); T=T[T.time.dt.year<=2019]
    print(a,b,'thesis',len(s),'in R',len(r),'site(<=2019)',len(T))
    used=set()
    for q in s.itertuples():
        g=h[(h.time.dt.year==q.y)&(h.time.dt.month==q.mo)&(h.time.dt.day==q.d)&((h.lat-q.lat).abs()<.0006)&((h.lon-q.lon).abs()<.0006)]
        k=g.index[g.mw.argmax()] if len(g) else None
        inT = len(g)>0 and (T.time==g.mw.pipe(lambda z:g.time[k])).any(); used.add(g.time[k] if len(g) else None)
        if not inT: print('  thesis only',int(q.y),int(q.mo),int(q.d),q.lat,q.lon,q.m,'cell',q.cell,'| ours',[(str(z.time),z.mw,z.depth) for z in g.itertuples()])
    for z in T.itertuples():
        if z.time not in used: print('  site only',z.time,z.lat,z.lon,z.mw,z.cell)
T=it.target_events(c); print('site 2020-21',(T.time.dt.year>=2020).sum())
