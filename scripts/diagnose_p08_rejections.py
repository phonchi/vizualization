"""矩形演算法各時空窗的拒絕原因（第 8 頁 8.3 節的數字來源）。"""
import sys; sys.path.insert(0,'book/_code')
import numpy as np, collections
import p08_rectangle as r
cat=r.cat
def diag(day,R_max=100.,mc=3.):
    main=cat[cat.time.dt.strftime('%Y-%m-%d')==day].sort_values('mw').iloc[-1]
    dist=np.maximum(abs(cat.x_km-main.x_km),abs(cat.y_km-main.y_km)).to_numpy(); base=max(mc,main.mb-2.5)
    use=(cat.t_days<main.t_days)&(cat.mb>=base-1e-9)&(dist<R_max); T,M,D=cat.t_days[use].to_numpy(),cat.mb[use].to_numpy(),dist[use]
    c=collections.Counter(); bigspan=[]; 
    for span in main.t_days*0.95**np.arange(240):
        t0=main.t_days-span; R=R_max
        for _ in range(80):
            s=(T>t0)&(D<R); R*=.95
            if s.sum()<10: c['<10 顆']+=1; break
            if M[s].max()>main.mb-.5: c['最大規模過大']+=1; continue
            t,m,d=T[s],M[s],D[s]; i,_=r.split(t,m,t0,main.t_days,base)
            if len(t)-i<3: c['前兆<3']+=1; continue
            side=max(R/.95/2,d[i:].max()+.5); t,m=t[d<=side],m[d<=side]
            best=None
            for q in np.arange(base,m.max(),.1):
                k=m>=q-1e-9; th,mh=t[k],m[k]
                if len(th)<10: break
                i,rr=r.split(th,mh,t0,main.t_days,q)
                if i<3: break
                best=(th[i],np.sort(mh[i:])[-3:].mean(),np.sort(mh[:i])[-3:].mean(),rr,len(th)-i)
            if best is None: c['前段<3']+=1; continue
            on,MP,M0,rr,n=best; f=(main.t_days-on)/span
            fails=[]
            if not .4<=f<=.6: fails.append('起點不在中央')
            if not main.mb-MP>.4: fails.append('Mm-MP')
            if not MP-M0>.4: fails.append('MP-M-')
            if not rr>3: fails.append('r')
            c['+'.join(fails) or '通過']+=1
    print(day,main.mb,'base',base,len(T),sum(c.values()),c.most_common(12))
    b=cat[use&(cat.mb>main.mb-.5)]; print('   過大事件',[(str(a)[:10],m) for a,m in zip(b.time,b.mb)])
for d in ('1997-09-26','2016-10-30','2009-04-06'): diag(d)
