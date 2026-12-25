import re,glob,os,sys
S=sys.argv[1]; old={os.path.basename(f):open(f).read() for f in glob.glob(S+'/old/*')}; now={os.path.basename(f):open(f).read() for f in glob.glob('book/*.py')+glob.glob('book/*.md') if not os.path.basename(f).startswith('_')}
N='\n'.join(now.values())
T={'深度40km理由':'40 ?(km|公里)','隨機森林':'隨機森林|random forest','L’Aquila Ψ回溯':"L.Aquila",'前置時間固定EEPAS':'固定前置|FLEEPAS|lead time','Cox':'Cox','自我修正/應力釋放':'自我修正|self-correct','共軛':'共軛','延遲前瞻':'延遲前瞻|延遲.{0,6}前瞻|delayed','部分前瞻':'部分前瞻','data snooping':'偷看|snooping','標記點過程':'標記點過程|marked','冪次律':'冪次','對數常態':'對數常態','暖機':'暖機','投影':'投影','震源hypocentre':'震源','運作預報OEF':'作業化|OEF','隨機種子':'種子|seed','餘震 EAS':'EAS','貢獻D.7.1':'貢獻','補到背景/時變':'補償','重新分格':'重新分格|分格','全分布':'整個分布|完整分布|全分布','抽樣分布':'抽樣分布','參數式bootstrap':'參數式','非參數bootstrap':'非參數|無母數','預測不確定':'預測區間|預測不確定','等待hazard':'危害率|hazard','右設限':'右設限','CPTI':'歷史地震目錄|CPTI','氣象署/使用者':'使用者','自動校準檢定':'配對','保序':'保序|單調'}
for k,p in T.items():
    a={f:len(re.findall(p,t,re.I)) for f,t in old.items()}; b={f:len(re.findall(p,t,re.I)) for f,t in now.items()}
    g=lambda d:' '.join(f'{f.split(".")[0][:12]}:{n}' for f,n in d.items() if n)
    print(f'{k} | 線上 {sum(a.values())} | 現在 {sum(b.values())} → {g(b)[:150]}')
u=lambda t:set(x.rstrip('.,)').lower() for x in re.findall(r'https?://[^\s)\]"\'<>]+',t))
O=set().union(*map(u,old.values())); W=u(N)
print('\n連結 線上',len(O),'現在',len(W),'線上有現在沒有',len(O-W))
for x in sorted(O-W): print(x,[f.split('_')[0]+('_'+f.split('_')[1] if f[0]=='a' else '') for f,t in old.items() if x in t.lower()], end=' :: '); print(next((l.strip()[:110] for t in old.values() for l in t.split('\n') if x in l.lower()),''))
