"""依閱讀順序列出每個名詞第一次出現的位置與上下文，供人工判斷是否先介紹。"""
import re
from pathlib import Path
B=Path(__file__).resolve().parents[4]/'book'
pages=[B/'00_intro.md']+[B/'_src'/f'{n}.md' for n in 'p01_forecast_experiment p02_counts_likelihood p03_catalog_statistics p04_spatial_baselines p05_clustering_intensity p06_etas p07_short_term p08_psi_eepas p09_model_comparison p10_testing p11_ensembles_research'.split()]
T='Omori|Båth|Gutenberg|GR 律|產能|主震|餘震|前震|除叢|叢集|觸發|背景率|背景地震|分支比|條件強度|Hawkes|自激發|補償子|thinning|ETAS|EEPAS|PPE|SVP|SUP|STEP|R[–-]J|Reasenberg|Ψ|前兆|CSEP|pyCSEP|RELM|N 檢定|S 檢定|T 檢定|W 檢定|cL|IGPE|IGPA|資訊增益|機率增益|概似|對數概似|剖面概似|Fisher|Hessian|AIC|BIC|bootstrap|負二項|過度離散|Poisson|b 值|完整規模|M_c|MaxC|b-positive|核|帶寬|HORUS|ISIDe|CPTI15|矩張量|Mw|M_L|DOI|Molchan|ROC|Brier|KL 散度|適當評分|EM|E 步|隨機除叢|simplETAS|Janus|EAS|FLEEPAS|混合效應|階層貝氏|RMA|Deming|Jacobian|後驗|先驗|共軛|期望數|格箱|發報|擬前瞻|暖機|收集區|測試區|作業化|OEF|UCERF3|HKJ|RSQSim|反聚合|GMPE|PGA|危害曲線|顯著水準|p 值|虛無模型|信賴區間|分位數|功效|KS|Wilks|Newton|L-BFGS|Voronoi|Nelder|凹函數|KKT|規模箱|級聯|世代|第一代'.split('|')
def clean(t):
    t=re.sub(r'```\{pycell\}.*?```','',t,flags=re.S); t=re.sub(r'^%!.*$','',t,flags=re.M); t=re.sub(r'^@tabs.*$','',t,flags=re.M); return t.split('## 參考資料')[0]
txt=[(p.stem,clean(p.read_text())) for p in pages]
for term in T:
    pat=re.compile((r'(?<![A-Za-z])' if term[0].isascii() else '')+(term if term=='R[–-]J' else re.escape(term))+(r'(?![A-Za-z])' if term[-1].isascii() else ''))
    bold=re.compile(r'\*\*[^*\n]{0,24}'+pat.pattern+r'[^*\n]{0,24}\*\*')
    first=dfn=None
    for n,t in txt:
        def loc(m): 
            h=re.findall(r'^#{1,3} (.+)$',t[:m.start()],re.M); return f"{n[:3]}「{h[-1][:16] if h else ''}」", t[max(0,m.start()-45):m.end()+45].replace('\n',' ')
        if first is None and (m:=pat.search(t)): first=(n,m.start(),*loc(m))
        if dfn is None and (m:=bold.search(t)): dfn=(n,m.start(),*loc(m))
    if first: 
        flag='=' if dfn and dfn[0]==first[0] and dfn[1]<=first[1]<=dfn[1]+40 else ('早' if dfn else '無粗體定義')
        print(f"[{flag}] {term} | 首見 {first[2]} …{first[3]}… | 定義 {dfn[2] if dfn else '-'}")
