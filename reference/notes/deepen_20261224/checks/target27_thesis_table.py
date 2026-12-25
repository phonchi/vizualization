import sys,re,io,subprocess; sys.path.insert(0,'.')
import numpy as np,pandas as pd, gdms_toolkit.italy as it
L=open('data/cache/ext/biondini/thesis.txt').read().split('\n')[7677:7793]
t=pd.DataFrame([list(map(float,m.groups())) for l in L if (m:=re.match(r'\s*(\d{4})\s+(\d+)\s+(\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d\.\d)\s',l))],columns='y mo d lat lon m'.split())
s=subprocess.run(['awk','-F\t','$1+0>=1981 && ($20+0>=4.5||$29+0>=4.5) {print $1+0"|"$2+0"|"$3+0"|"$7+0"|"$8+0"|"$19"|"$20+0"|"$22"|"$28"|"$29+0}','data/cache/italy/HORUS_Ita_DataOrigin_o.txt'],capture_output=True,text=True).stdout
o=pd.read_csv(io.StringIO(s),sep='|',header=None,names='y mo d lat lon src ml mt how mw'.split())
r1=lambda v:np.floor(v*10+.5+1e-9)/10
n=0
for q in t[t.y>=1990].itertuples():
    g=o[(o.y==q.y)&(o.mo==q.mo)&(o.d==q.d)&((o.lat-q.lat).abs()<.0006)&((o.lon-q.lon).abs()<.0006)]
    g=g.loc[g.mw.idxmax()]; same=r1(g.mw)==q.m; n+=same
    if not same or 'Ml' in str(g.how): print(int(q.y),int(q.mo),int(q.d),q.lat,'論文',q.m,'現行',round(g.mw,3),'方法',g.how.strip(),'ML',g.ml,'1.066式',round(1.066*g.ml-.164,3))
print('一致',n,'/',(t.y>=1990).sum())
