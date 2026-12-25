# 10. 檢驗：預報與觀測相符嗎，誰比較好

測試期 2012–2021 年實際發生 25 顆 M≥5。同一段時間，四份預報的期望數是 SUP 12.25、PPE 14.01、ETAS 7.50、EEPAS 14.44，全部偏少。四個想法完全不同的模型一起少報，這是模型錯了，還是那十年運氣特別？而且，既然都少報，還能不能說哪一個比較好？
%! eq(D['totals']['SUP'],12.25,2) and eq(D['totals']['PPE'],14.01,2) and eq(D['totals']['ETAS'],7.50,2) and eq(D['totals']['EEPAS'],14.44,2) and sum(D['window_obs'])==25

前面幾頁告訴我們怎麼**產生**預報，沒有告訴我們怎麼**判斷**它。這一頁處理兩種不同的判斷。**一致性檢驗**（consistency test）一次只看一個模型，問「如果這個模型是對的，觀測算不算罕見」。**比較檢驗**（comparative test）一次看兩個模型，問「誰替實際發生的地震配了較高的率」。一致的模型可能沒什麼用，被拒絕的模型也可能是目前最好的，兩種問題要分開回答。

先講結論，方便對照後面的細節。用 Poisson 計數判斷，四個模型都太少；換成容許叢集的負二項，大部分的矛盾就消失。逐事件平均，ETAS、EEPAS、PPE 都比 SUP 好，若把 25 顆當成 25 個獨立樣本，三者都「顯著」。但是這 25 顆只來自 10 個地震序列，把序列當成單位以後，三個顯著都不見了。資料的份量，比模型的名字更能決定這一頁的結論。

這也指出了出路：想看見模型的優勢，就要設計一場看得見優勢的考試。10.21 節把 ETAS 放回它擅長的場合，每天更新、目標降到規模 4，結果在兩段獨立的時期都明確勝過平滑地震圖（把過去小地震抹成固定地圖），最終期平均每顆地震的率高出約 9 倍。同一節也會看到，換了考場不保證每個模型都贏。

10.3 到 10.9 節是一致性檢驗，10.10 到 10.14 節是比較與功效，10.15 到 10.19 節談評分規則、模擬目錄、校準與本站實驗的限制，最後把本站成績和 Biondini 等（2023）並列，換一個考場重考，並整理成檢查清單。Poisson、負二項、p 值與模擬誤差的推導在{doc}`第 2 頁 <p02_counts_likelihood>`，這裡直接使用。

```{pycell}
from gdms_toolkit.viz import setup_plotly
setup_plotly()
```

```{pycell}
import json
from pathlib import Path
import numpy as np
import plotly.graph_objects as go
from IPython.display import HTML, display
from plotly.subplots import make_subplots
from scipy.stats import nbinom, poisson
import gdms_toolkit
from gdms_toolkit import italy
from gdms_toolkit.viz import ACCENT, PALETTE, QUAKE_COLOR, apply_layout, show_diagram
D = json.loads((Path(gdms_toolkit.__file__).resolve().parents[1]/'book/_data/p10.json').read_text())
MODELS = ('SUP', 'PPE', 'ETAS', 'EEPAS'); COL = dict(SUP='#7b8794', PPE=PALETTE[2], ETAS=PALETTE[1], EEPAS=ACCENT); GRAY = '#7b8794'
```

## 10.1 先看差距在什麼時候出現

```{pycell}
fig = go.Figure(); x = D['window_start']
for m in MODELS: fig.add_scatter(x=x, y=np.cumsum(D['window_exp'][m]), name=m, line=dict(color=COL[m], shape='hv'))
fig.add_scatter(x=x, y=np.cumsum(D['window_obs']), name='實際', line=dict(color=QUAKE_COLOR, shape='hv', width=3))
fig.update_xaxes(title_text='窗首'); fig.update_yaxes(title_text='累積 M≥5 顆數')
apply_layout(fig, title='40 個三個月窗：累積期望數與實際顆數', height=420, legend=dict(orientation='h', y=-.22)); fig
```

實際的線有兩段陡升：2012 年第 2 窗 7 顆，2016 年 7 月到 2017 年 3 月的三個窗合計 10 顆。這四個窗占了 17 顆，其餘 36 個窗只有 8 顆，28 個窗完全沒有目標地震。模型的線則大致平穩上升。
%! D['window_obs'][1]==7 and sum(D['window_obs'][18:21])==10 and sum(D['window_obs'])-17==8 and D['window_obs'].count(0)==28

把地震連成序列可以看得更清楚。規則是：兩顆目標地震相距 50 公里以內、間隔 90 天以內就連在一起，一路連下去。25 顆得到 **10 個序列**，大小是 7、10 與八個 1。規則是看過資料以後才寫的，所以要檢查敏感度：距離用 30 到 70 公里、時間用 30 到 180 天，序列數在 8 到 12 之間。兩個主要活動時段始終明顯，但把連結時間縮短到 30 天，2016–17 年那 10 顆會拆成兩三個序列。
%! sorted(D['link']['50/90'])==[1]*8+[7,10] and min(len(v) for v in D['link'].values())==8 and max(len(v) for v in D['link'].values())==12

### 期望數本身的兩個註記

ETAS 的 7.50 要特別小心。本站的快取（事先算好存檔的 ETAS 預報）只含背景與發報時已知事件的第一代子代（它們直接引發的地震），沒有算窗內的後代。{doc}`第 7 頁 <p07_short_term>`用同一組參數模擬全部世代，40 窗合計是 14.65 顆。快取的期望數只有完整值的一半，實際與期望相差的 17.5 顆裡，約四成是這個近似造成的，不能算到 ETAS 模型頭上。
%! eq(D['m25']['full5'],14.65,2) and eq(25-D['totals']['ETAS'],17.5,1) and eq(100*(D['m25']['full5']-D['totals']['ETAS'])/(25-D['totals']['ETAS']),41,0)

另一個註記是學習期的率。SUP 的率就是學習期 27 顆除以 22 年，期望當然接近 12。測試期的頻率是學習期的兩倍，任何以長期平均定總量的模型都會少報。Biondini 等（2023）的七個模型也全部少報，他們提出的理由相同。

## 10.2 每個檢驗都在做同一件事

### 量的正規化、窗、虛無模型

「檢驗沒過」有很多可能的原因，先把三件常被混在一起的事分開。

**第一條軸是核的正規化**：模型內部的核積分是不是 1，參數代表什麼。這是{doc}`第 5 頁 <p05_clustering_intensity>`到{doc}`第 8 頁 <p08_psi_eepas>`的工作，屬於數學正確性，和資料無關。**第二條軸是有限窗預報**：把率積分到指定的窗、格、規模箱，得到期望數 $\Lambda_{wjk}$，並決定窗內更新與後代怎麼處理。本站 ETAS 少掉的 7.14 顆就出在這條軸。**第三條軸是檢驗的虛無模型**：除了期望數，還要假設計數怎麼波動、箱與箱是否獨立。期望數正確而波動假設錯誤，檢驗照樣會拒絕。
%! eq(D['m25']['full5']-D['totals']['ETAS'],7.14,2)

檢驗的虛無假設永遠是一整包：「期望數正確**而且**計數服從某分布**而且**箱與箱的相依結構如檢驗所設**而且**目錄正確」。p 值小，只說這一包和資料不合。

### 共同的骨架

每個一致性檢驗都是同一套做法：先假設模型是對的，用它模擬很多份「可能的十年」，再看真實的十年落在其中哪裡；落在很邊邊，就說不一致。差別只在模擬時哪些量固定、哪些量重抽。

```{pycell}
show_diagram("d16_csep_tests_flow", caption="先決定固定哪些量，再決定模擬哪些量。切換 N、S、M、cL、L 比較。")
```

記號沿用{doc}`第 1 頁 <p01_forecast_experiment>`：$\omega_{wjk}$ 是第 $w$ 窗、第 $j$ 格、第 $k$ 規模箱的實際顆數，$N=\sum\omega_{wjk}$，$\Lambda=\sum\Lambda_{wjk}$。本站有 $40\times177\times25=177{,}000$ 個箱。
%! 40*177*25==177000

## 10.3 N 檢定：總數合理嗎

### 兩個尾端

**N 檢定**（number test）只看總數。假設模型是對的，總數 $N$ 服從平均 $\Lambda$ 的 Poisson 分布。算兩個機率，都把觀測值算進去：

$$
\delta_1=P(N\ge N_{\rm obs}),\qquad \delta_2=P(N\le N_{\rm obs}).
$$

$\delta_1$ 很小表示實際比預報多太多，模型**低估**；$\delta_2$ 很小表示模型**高估**。雙尾、總水準 5% 時，任一個小於 0.025 就算不一致。因為兩邊都含觀測值，$\delta_1+\delta_2=1+P(N=N_{\rm obs})$，會大於 1。

### 四個模型的總數都偏少

以 SUP 為例：模型說十年約 12 顆，實際來了 25 顆。如果模型是對的，來 25 顆以上的機率只有 0.09%。

```{admonition} 手算：0.09% 怎麼來
:class: dropdown
不必逐項算階乘。Poisson 相鄰兩項的比值是 $\Lambda/(k+1)$，所以算出 $P(25)$ 之後連乘即可。以 SUP 的 $\Lambda=12.249$ 為例：

$$
\ln P(25)=-12.249+25\ln12.249-\ln25!=-12.249+62.637-58.004=-7.616,\quad P(25)=4.92\times10^{-4}.
$$

下一項乘 $12.249/26=0.471$ 得 $2.32\times10^{-4}$，再乘 $12.249/27$ 得 $1.05\times10^{-4}$，接著是 $0.46$、$0.19$、$0.08$、$0.03\times10^{-4}$……總和是 $\delta_1=9.1\times10^{-4}$。五、六項就夠了，因為比值小於一半。另一個尾端不用重算，$\delta_2=1-\delta_1+P(25)=1-0.00091+0.00049=0.9996$。
%! eq(1-.00091+.00049,.9996,4) and eq(D['tests']['SUP']['N'][1],.9996,4)
%! (lambda m: eq(25*np.log(m),62.637,2) and eq(sum(np.log(i) for i in range(1,26)),58.004,3) and eq(-m+25*np.log(m)-sum(np.log(i) for i in range(1,26)),-7.616,2) and eq(m/26,.471,3))(D['totals']['SUP']) and eq(4.924*.47112,2.32,2) and eq(2.3197*12.249/27,1.05,2) and eq(1.0524*12.249/28,.46,2) and eq(.4604*12.249/29,.19,2) and eq(.1945*12.249/30,.08,2) and eq(.0794*12.249/31,.03,2)
%! eq(D['tests']['SUP']['N'][0]*1e4,9.1,1)
```

| 模型 | $\Lambda$ | $\delta_1$ | $\delta_2$ | Poisson 中央 95% |
|---|---|---|---|---|
| SUP | 12.25 | 0.0009 | 0.9996 | 6–20 |
| PPE | 14.01 | 0.0051 | 0.9974 | 7–22 |
| ETAS（第一代） | 7.50 | $4\times10^{-7}$ | 1.0000 | 3–13 |
| EEPAS | 14.44 | 0.0072 | 0.9961 | 8–22 |

%! (lambda t: all(eq(t[m]['N'][0],a,4) and eq(t[m]['N'][1],b,4) and list(t[m]['pois95'])==c for m,a,b,c in (('SUP',.0009,.9996,[6,20]),('PPE',.0051,.9974,[7,22]),('EEPAS',.0072,.9961,[8,22]))) and eq(t['ETAS']['N'][0]*1e7,4,0) and list(t['ETAS']['pois95'])==[3,13])(D['tests'])

四個 $\delta_1$ 都小於 0.025。ETAS 若改用全部世代的 14.65 顆，$\delta_1$ 變成 0.0085，仍然偏少，和 PPE、EEPAS 屬於同一個量級，拒絕的結論也相同。
%! eq(D['m25']['delta1'],.0085,4)

@tabs 逐項累加與 SciPy=p10_number; pyCSEP=p10_number_pycsep
%! '9.08e-04  9.08e-04' in out('p10_number') and 'd1=0.0469' in out('p10_number_pycsep')

### 滾動預報的總數能不能當成 Poisson

這裡有一個常被略過的細節。逐窗更新的模型，$\Lambda_w$ 依賴第 $w$ 窗之前發生的地震，所以 $\sum_w\Lambda_w$ 本身也是隨機的，總數就不再是固定平均的 Poisson。還能成立的是比較弱的結論。若每窗在給定歷史 $H_w$ 後的期望與變異都是 $\Lambda_w$，則

$$
E\Bigl[N-\sum_w\Lambda_w\Bigr]=0,\qquad
\operatorname{Var}\Bigl(N-\sum_w\Lambda_w\Bigr)=E\Bigl[\sum_w\Lambda_w\Bigr].
$$

第一式由逐窗取條件期望得到；第二式因為不同窗的殘差互不相關，交叉項消失（後面那窗的殘差，給定前面全部歷史後平均為零）。所以標準化差距 $(25-14.44)/\sqrt{14.44}=2.8$ 仍有意義，Poisson 尾端則是近似。第一式也說明：**模型正確時，發報多頻繁都不會讓總數產生偏差**，頻率影響的是預報的解析度與資訊增益。
%! eq((25-D['totals']['EEPAS'])/D['totals']['EEPAS']**.5,2.8,1)

## 10.4 換成負二項：同樣的平均，更大的波動

### 變異數從哪裡來

地震成群發生，計數的變異會大於平均。{doc}`第 2 頁 <p02_counts_likelihood>`由 Gamma 混合 Poisson 推得負二項；給定平均 $\Lambda$ 與變異數 $v>\Lambda$，兩個參數是

$$
\tau=\frac{\Lambda^2}{v-\Lambda},\qquad \nu=\frac{\Lambda}{v}.
$$

平均取自模型，變異數必須來自測試期以外的資料。Biondini 等（2023）用歷史目錄 CPTI15 在 1882–2011 年的不重疊十年窗，得到 $v=67.76$。EEPAS 代入得 $\tau=14.437^2/(67.76-14.437)=3.909$、$\nu=0.2131$。四個模型的 $\delta_1$ 變成 SUP 0.084、PPE 0.108、ETAS 0.047、EEPAS 0.116，全部大於 0.025。
%! eq(14.437**2/(67.76-14.437),3.909,3) and eq(14.437/67.76,.2131,4) and all(eq(D['tests'][m]['NB'][0],a,3) for m,a in (('SUP',.084),('PPE',.108),('ETAS',.047),('EEPAS',.116)))

```{pycell}
fig = make_subplots(1, 2, subplot_titles=('Poisson', '負二項，v = 67.76'), shared_yaxes=True, horizontal_spacing=.05)
for c, key in ((1, 'pois95'), (2, 'nb95')):
    for m in MODELS:
        a, b = D['tests'][m][key]; fig.add_scatter(x=[a, b], y=[m, m], mode='lines', line=dict(color=COL[m], width=6), showlegend=False, row=1, col=c)
        fig.add_scatter(x=[D['totals'][m]], y=[m], mode='markers', marker=dict(color='white', size=9, line=dict(color=COL[m], width=2)), showlegend=False, row=1, col=c)
    fig.add_vline(x=25, line_color=QUAKE_COLOR, line_dash='dash', row=1, col=c); fig.update_xaxes(range=[-1, 36], title_text='十年 M≥5 顆數', row=1, col=c)
apply_layout(fig, title='中央 95% 範圍（圓點：期望數；紅虛線：實際 25 顆）', height=360); fig
```

所以開場的問題有了部分答案：四個模型的平均都偏低，但在有叢集的世界裡，25 顆還不算離奇。模型的期望數一顆也沒有增加，改變的是我們承認的波動。

### 手算負二項的一項

負二項也能從一項推到下一項，比值換成 $(k+\tau)(1-\nu)/(k+1)$。以 EEPAS 為例，先算 25 顆的機率：

$$
\begin{aligned}
\ln P(25)&=\ln\frac{\Gamma(25+\tau)}{\Gamma(\tau)\,25!}+\tau\ln\nu+25\ln(1-\nu)\\
&=7.90-6.04-5.99=-4.13,\qquad P(25)=0.01606.
\end{aligned}
$$

下一項的比值是 $28.909\times0.7869/26=0.875$。Poisson 在同一個位置的比值只有 $14.437/26=0.555$。尾巴的厚薄就藏在這個比值裡：Poisson 每走一步剩一半多，負二項還剩將近九成，所以要加很多項才收斂。本例 $\tau>1$，比值會逐步下降，因此等比級數 $0.01606/(1-0.875)=0.128$ 是上界，逐項加完是 $\delta_1=0.116$。另一尾是 $1-0.11562+0.01606=0.9004$。
%! (lambda t,n: eq(t*np.log(n),-6.044,3) and eq(25*np.log(1-n),-5.99,2) and eq(7.90-6.04-5.99,-4.13,2) and eq((25+t)*(1-n)/26,.875,3))(D['nb']['EEPAS']['tau'],D['nb']['EEPAS']['nu']) and eq(14.437/26,.555,3) and eq(.01606/.125,.128,3) and eq(1-.11562+.01606,.9004,4) and eq(sum(D['tests']['EEPAS']['NB'])-1,.01606,5)

### 變異數要多大才不拒絕

變異數本身很不確定（{doc}`第 2 頁 <p02_counts_likelihood>`以模擬估計，若真值就是 67.76，13 個十年窗算出的變異數有九成落在 23 到 142 之間）。因此直接問：$v$ 至少要多大，$\delta_1$ 才會超過 0.025？答案是 EEPAS 21.9、PPE 23.3、SUP 29.3、ETAS（第一代）43.4。HORUS 自己的五個十年窗變異數是 25.7，用它的話，SUP 與 ETAS 會被拒絕，PPE 與 EEPAS 不會。
%! (lambda c: eq(c['EEPAS'],21.9,1) and eq(c['PPE'],23.3,1) and eq(c['SUP'],29.3,1) and eq(c['ETAS'],43.4,1))(D['nbvar']['cross'])

```{pycell}
fig = go.Figure()
for m in MODELS: fig.add_scatter(x=D['nbvar']['v'], y=D['nbvar'][m], name=m, line_color=COL[m])
fig.add_hline(y=.025, line_dash='dash', line_color=GRAY, annotation_text='0.025'); fig.add_vline(x=67.76, line_dash='dot', line_color=GRAY, annotation_text='67.76')
fig.update_xaxes(title_text='假設的十年變異數 v'); fig.update_yaxes(title_text='δ₁ = P(N ≥ 25)')
apply_layout(fig, title='N 檢定的結論取決於變異數', height=390, legend=dict(orientation='h', y=-.25)); fig
```

```{admonition} 常見誤用：失敗之後才換分布
:class: pitfall
在常用的範圍內，分布越寬，越難拒絕任何模型。變異數要在看測試結果以前選好，並註明來源。看到 25 顆之後再把 $v$ 調大，幾乎所有模型都能留下，檢驗也就沒有內容。
```

### 總數接近，不代表校準良好

反過來的陷阱更容易被忽略。{doc}`第 7 頁 <p07_short_term>`模擬了 40 個窗的 M≥2.5 顆數，並給出每窗的 95% 範圍。若模型校準良好，大約 2 個窗會落在範圍外。實際是 22 個：18 窗低於下界，4 窗高於上界。
%! D['m25']['below']==18 and D['m25']['above']==4 and 40*.05==2

```{pycell}
w = D['m25']; x = w['start']; mu = np.array(w['mean']); fig = go.Figure()
fig.add_scatter(x=x, y=np.array(w['hi'])/mu, line=dict(width=0), showlegend=False, hoverinfo='skip'); fig.add_scatter(x=x, y=np.array(w['lo'])/mu, fill='tonexty', fillcolor='rgba(235,104,52,.25)', line=dict(width=0), name='模擬的 95% 範圍')
fig.add_scatter(x=x, y=np.array(w['obs'])/mu, mode='markers', marker=dict(color=QUAKE_COLOR, size=8), name='實際／期望'); fig.add_hline(y=1, line_color=GRAY)
fig.update_yaxes(type='log', title_text='與期望數的比', tickvals=[.5, 1, 2, 5, 10], ticktext=['0.5', '1', '2', '5', '10']); fig.update_xaxes(title_text='窗首')
apply_layout(fig, title='ETAS 完整模擬：M≥2.5 逐窗顆數', height=400, legend=dict(orientation='h', y=-.22)); fig
```

高於上界的 4 個窗，實際 5,529 顆，期望 955 顆，少報到 5.8 倍；其餘 36 個窗，實際 5,010 顆，期望 6,571 顆，反而多報三成。把 40 窗加起來，實際是期望的 1.4 倍，看起來只是「有點少」。相反方向的錯誤在總數裡互相抵消了。只報十年總數的 N 檢定，看不見這種失敗。
%! D['m25']['high'][0]==5529 and eq(D['m25']['high'][1],955,0) and eq(5529/955.2,5.8,1) and D['m25']['rest'][0]==5010 and eq(D['m25']['rest'][1],6571,0) and eq(6571/5010,1.3,1) and eq((5529+5010)/(955.2+6571),1.4,1)

## 10.5 從計數到形狀：條件概似

### 固定總數以後剩下什麼

要檢查位置與規模，先要一個把 177,000 個箱濃縮成一個數的統計量。假設各箱獨立、服從 Poisson，**聯合 Poisson 對數概似**是

$$
\text{jPOLL}=\sum_b\bigl[-\Lambda_b+\omega_b\ln\Lambda_b-\ln\omega_b!\bigr].
$$

單一箱的項稱為 POLL。這個分數同時受總數和分配影響。想只看分配，就把總數固定在 $N=n$。用條件機率的定義，分子是各箱 Poisson 的乘積，分母是總數的 Poisson 機率：

$$
P(\boldsymbol\omega\mid N=n)
=\frac{\prod_be^{-\Lambda_b}\Lambda_b^{\omega_b}/\omega_b!}{e^{-\Lambda}\Lambda^{n}/n!}
=\frac{n!}{\prod_b\omega_b!}\prod_b\pi_b^{\omega_b},\qquad \pi_b=\frac{\Lambda_b}{\Lambda}.
$$

所有 $e^{-\Lambda_b}$ 與總量都消去，剩下**多項分布**（multinomial distribution）。把整張預報乘以任何常數，結果不變。S（位置）、M（規模）、cL（位置與規模一起）三個檢定都建立在這個式子上，差別在先把哪些方向加總。

### 手算：三格、兩顆

三格的機率是 0.5、0.3、0.2，總共兩顆地震，可能的目錄只有六種，全部列得出來。兩顆都落在第三格時，縮放後的期望數是 $(1,0.6,0.4)$，jPOLL $=-2+2\ln0.4-\ln2=-4.526$，機率 $0.2^2=0.04$。兩顆分別落在第一、二格時，jPOLL $=-2+\ln1+\ln0.6=-2.511$，機率 $2\times0.5\times0.3=0.30$。
%! eq(-2+2*np.log(.4)-np.log(2),-4.526,3) and eq(-2+np.log(.6),-2.511,3)

@tabs 列出全部目錄=p10_toy
%! '0.130' in out('p10_toy') and '(2, 0, 0)   -2.6931  0.250   0.700' in out('p10_toy')

**分位數分數**（quantile score）$q$ 是「參考分布中，分數不高於觀測值的比例」。分數低代表契合差，所以這類檢驗是單尾：$q\le0.05$ 才算不一致。若觀測到 $(0,2,0)$，$q=0.04+0.09=0.13$，不拒絕；觀測到 $(0,0,2)$，$q=0.04$，拒絕。

表中有個不直覺的地方。$(2,0,0)$ 把兩顆都放在機率最高的格子，分數卻輸給一格一顆的 $(1,1,0)$。原因是 $-\ln\omega_b!$：同一格兩顆扣 $\ln2$。10.6 節會看到，這一項在真實資料裡主宰了結果。

箱太多就列不完，改用模擬：依 $\pi_b$ 抽 $n$ 顆，算分數，重複 $B$ 次。每次只需記住抽中的箱，記憶體是 $B\times n$ 而非 $B\times177{,}000$。1,000 次模擬若存下整個陣列要 1.4 GB，存抽中的箱只要 0.2 MB。
%! eq(1000*177000*8/1e9,1.4,1) and eq(1000*25*8/1e6,.2,1)

## 10.6 S 檢定：位置合理嗎

**S 檢定**只看位置。把顆數固定成實際發生的數目，照模型的地圖隨機撒點很多次，每次算一個分數（概似，越高越符合模型）。真實地震的分數若比 95% 的模擬都低，就表示地震落在模型認為不太會發生的地方。$q$ 是「模擬分數不高於真實分數」的比例，所以 $q$ 太小就是不一致。

本站每三個月更新一次預報，因此要**一窗一窗**比，不能先把十年加成一張圖。加總圖裡已經混進地震發生之後才調高的率，等於事後給自己加分。

### 滾動預報要逐窗做

**S 檢定**（spatial test）把規模加總，只看位置。對一次發布十年的預報，作法是固定 25 顆，依十年地圖抽位置。本站的預報每三個月更新一次，要不要先把 40 窗加成一張地圖？這個選擇看似只是整理資料，其實改變了答案。

看 Emilia 所在的格子。2012 年 4 月 1 日起的窗裡，它發生 6 顆 M≥5。發報時，ETAS 給它 0.00077 顆，比 SUP 的 0.00173 還低，因為附近沒有近期活動。地震發生之後，ETAS 立刻把下一窗提高到 0.109，之後慢慢衰減，40 窗加起來是 0.406，是 SUP 的 5.9 倍。先加總再評分，等於用地震**之後**才調高的率，去獎勵模型「預報」了這些地震。
%! eq(D['emilia']['ETAS']['before'],.00077,5) and eq(D['emilia']['SUP']['before'],.00173,5) and eq(D['emilia']['ETAS']['windows'][2],.109,3) and eq(D['emilia']['ETAS']['total'],.406,3) and eq(D['emilia']['ETAS']['total']/D['emilia']['SUP']['total'],5.9,1)

```{pycell}
fig = go.Figure()
for m in MODELS: fig.add_scatter(x=D['window_start'], y=D['emilia'][m]['windows'], name=m, line=dict(color=COL[m], shape='hv'))
fig.add_vline(x='2012-05-20', line_color=QUAKE_COLOR, line_dash='dash'); fig.add_annotation(x='2012-05-20', y=np.log10(.2), text='6 顆 M≥5 都發生在第 2 窗', showarrow=False, xanchor='left', xshift=6)
fig.update_yaxes(type='log', title_text='該格每窗期望數', tickvals=[.0005, .001, .01, .1], ticktext=['0.0005', '0.001', '0.01', '0.1']); fig.update_xaxes(title_text='窗首')
apply_layout(fig, title='Emilia 所在格：地震之後才升高的率', height=400, legend=dict(orientation='h', y=-.22)); fig
```

因此本頁的主結果採**逐窗條件**的 S 檢定：每一窗的顆數 $n_w$ 固定，位置只依該窗發報時的地圖抽，統計量把 40 窗的分數相加。這裡還有一個近似：模擬時沿用**實際歷史**產生的 40 張地圖，沒有讓每份模擬目錄反過來改寫下一窗的預報。對 SUP 這種不更新的模型沒有影響；對會更新的模型，$q$ 是「固定已發布的預報」之下的診斷值，名義的 5% 沒有經過驗證。cL 與 L 也一樣。

$$
T_S=\sum_{w:\,n_w>0}\Bigl[\sum_j\omega_{wj}\ln\pi_{wj}-\sum_j\ln\omega_{wj}!\Bigr],\qquad \pi_{wj}=\frac{\Lambda_{wj}}{\sum_j\Lambda_{wj}} .
$$

### 結果

| 模型 | 逐窗 S 的 $q$ | 加總圖的 $q$（含窗後更新） | 讀法 |
|---|---|---|---|
| SUP | <0.001 | <0.001 | 不一致 |
| PPE | 0.002 | 0.43 | 逐窗才看得出不一致 |
| ETAS（第一代） | 0.43 | 1.00 | 未拒絕 |
| EEPAS | 0.04 | 0.13 | 略低於 0.05 |

%! (lambda t: t['SUP']['Sw']<.001 and t['SUP']['agg']['S']<.001 and eq(t['PPE']['Sw'],.002,3) and eq(t['PPE']['agg']['S'],.43,2) and eq(t['ETAS']['Sw'],.43,2) and t['ETAS']['agg']['S']>.995 and eq(t['EEPAS']['Sw'],.042,3) and eq(t['EEPAS']['agg']['S'],.13,2))(D['tests'])

兩欄的差別很大。加總圖上 PPE 沒有問題，逐窗則明顯不合；ETAS 的 1.00 看似完美，其實來自事後更新。EEPAS 的 0.04 在界線附近，四個模型一起看時（10.13 節）不算有力的證據。

```{pycell}
fig = make_subplots(2, 2, subplot_titles=[f"{m}，q " + ('< 0.001' if D['tests'][m]['Sw'] < .001 else f"= {D['tests'][m]['Sw']:.3f}") for m in MODELS], horizontal_spacing=.1, vertical_spacing=.18)
for i, m in enumerate(MODELS):
    h, e = D['tests'][m]['Sw_hist']; e = np.array(e); r, c = i//2+1, i % 2+1
    fig.add_bar(x=(e[1:]+e[:-1])/2, y=h, width=.5 if m == 'SUP' else None, marker_color=COL[m], showlegend=False, row=r, col=c); fig.add_vline(x=D['tests'][m]['Sw_obs'], line_color=QUAKE_COLOR, line_dash='dash', row=r, col=c)
fig.update_xaxes(title_text='空間分數', row=2); fig.update_yaxes(title_text='模擬次數', col=1)
apply_layout(fig, title='逐窗 S 檢定：10,000 份模擬的分數，紅虛線為實際', height=580, bargap=.05); fig
```

@tabs 逐窗 S 與 cL=p10_consistency; pyCSEP 底層函式=p10_consistency_pycsep

```{admonition} 程式核對：模擬次數與 pyCSEP 的差別
:class: dropdown
表中採 10,000 次模擬，分頁程式用另一組亂數，逐窗 S 只在第三位小數不同。教學版與 pyCSEP 的 cL、L、M 也只差模擬誤差（$B=1{,}000$、$q=0.1$ 時標準誤約 0.009）。pyCSEP 的 cL 不先把率縮放到觀測總數，教學版會縮放；固定總數時，縮放只讓觀測與模擬加上同一個常數，$q$ 不變。逐窗版目前要自己寫。
```
%! eq((.1*.9/1000)**.5,.009,3)

### 為什麼叢集會被處罰

SUP 給每格相同的機率 $1/177$。逐窗分數的 $\sum\omega\ln\pi$ 對任何目錄都是 $25\ln(1/177)$，完全不隨位置改變。會變的只剩 $-\sum\ln\omega!$。實際目錄裡，第 2 窗一格 6 顆，第 19 窗一格 2 顆，第 20、21 窗各一格 4 顆，合計扣

$$
\ln6!+\ln2!+2\ln4!=6.579+0.693+6.356=13.63 .
$$

SUP 認為這種重複應該極少。兩顆落在同一格的機率是 $1/177$；同一窗內可配成的對數是 $21+1+6+6=34$，所以期望只有 $34/177=0.19$ 對同格，實際有 $15+1+6+6=28$ 對。S 檢定拒絕 SUP，靠的是「地震會擠在一起」，並沒有直接用到「擠在哪裡」。
%! eq(np.log(720)+np.log(2)+2*np.log(24),13.63,2) and eq(34/177,.19,2) and 15+1+6+6==28

這種擠在一起，有一部分是同一序列的地震互相引發。虛無模型卻假設固定總數以後每顆獨立抽位置，獨立性不成立時，一個空間分布正確的模型也會被拒絕得太頻繁。作為敏感度檢查，每個序列只留最大的一顆，剩下 10 顆重做逐窗 S：SUP 的 $q$ 變成 1.00，PPE 0.13，ETAS 0.49，EEPAS 0.52，沒有一個被拒絕。只剩 10 顆，功效（真有差異時看得出來的機率）也大幅下降，而且「最大的一顆」是事後才知道的，所以這個結果只說明拒絕的來源，不能當成模型合格的證明。
%! (lambda d: eq(d['SUP']['Sw'],1,2) and eq(d['PPE']['Sw'],.13,2) and eq(d['ETAS']['Sw'],.49,2) and eq(d['EEPAS']['Sw'],.52,2))(D['declustered'])

## 10.7 M、cL 與 L 檢定

### M 檢定：大小的比例

**M 檢定**（magnitude test）把時間與空間加總，固定 25 顆，只抽規模箱。SUP、PPE、ETAS 都用同一個 $b=1.084$ 的 GR 分布，規模形狀完全一樣，所以 $q$ 都是 0.24。EEPAS 的規模分布由前兆核（來源預告更大地震的那一項）加上兩成左右的 PPE 背景組成，$q=0.10$。四個都沒有被拒絕。Biondini 等（2023）的模型都以 GR 為前提，M 檢定全部沒有拒絕，因此沒有逐一列出。

用 25 顆檢查規模比例，能力很有限。以 $b$ 的標準誤 $b/\sqrt N$ 粗估，$1.08/\sqrt{25}=0.22$，$b$ 差 0.2 幾乎看不出來。
%! all(eq(D['tests'][m]['agg']['M'],.24,2) for m in ('SUP','PPE','ETAS')) and eq(D['tests']['EEPAS']['agg']['M'],.10,2) and eq(1.084/5,.22,2)

### cL 檢定：全部方向一起看

**cL 檢定**（conditional likelihood test）固定總數，保留位置與規模的配對。它抓得到「大地震放錯地區」這種只看邊際分布會漏掉的錯。逐窗條件的 $q$ 約為 SUP 0.11、PPE 0.27、ETAS 0.71、EEPAS 0.14。
%! all(eq(D['tests'][m]['cLw'],a,2) for m,a in (('SUP',.11),('PPE',.27),('ETAS',.71),('EEPAS',.14)))

SUP 的 S 檢定 $q<0.001$，cL 卻是 0.11，看起來矛盾。原因是規模箱把地震拆開了：同一格的 6 顆分散在不同規模箱，24 個有地震的箱裡只有一個裝了 2 顆，階乘的懲罰幾乎消失。同一時間，規模帶來的隨機起伏使參考分布變寬，位置的訊號被稀釋。
%! D['n_active'][1]==24

```{admonition} 兩種 cL：每窗固定顆數，或十年固定顆數
:class: dropdown
正文用的是**逐窗條件** cL：每個窗的顆數都固定成實際值，只檢查窗內的位置與規模。另一種做法只固定十年總數 25 顆，讓地震落在哪個窗也由模型決定，於是連**時間分配**一起檢查。

兩者的虛無假設不同，$q$ 不能互相比較。論文或軟體只寫「cL 檢定」時，要先問它固定的是每窗顆數還是全期顆數。
```

### L 檢定：為什麼少用

**L 檢定**（likelihood test）連總數也重新抽：先抽 $N\sim\text{Poisson}(\Lambda)$，再抽位置與規模。它的 $q$ 是 SUP 0.001、PPE 0.004、ETAS <0.001、EEPAS 0.004，全部拒絕，和 N 檢定說的是同一件事。實際顆數比預報多，多出來的每一顆都使 jPOLL 再低一截，所以 L 檢定主要在重複 N 檢定，還分不出是總數還是形狀的問題。Bayona 等（2022）因此改用 cL。
%! eq(D['tests']['SUP']['L'],.001,3) and eq(D['tests']['PPE']['L'],.004,3) and D['tests']['ETAS']['L']<.001 and eq(D['tests']['EEPAS']['L'],.004,3)

L 檢定的方向還有一個陷阱。預報顆數高估時，實際顆數少，jPOLL 反而偏高，單尾的 L 檢定不會拒絕。數量問題應該交給雙尾的 N 檢定。

## 10.8 二元概似與零率

### 只問有沒有

既然同箱多顆會被重罰，可以換一個問題：這個箱**有沒有**地震？在 Poisson 之下，至少一顆的機率是 $1-e^{-\Lambda_b}$，**二元對數概似**（BILL）是

$$
\text{BILL}_b=X_b\ln(1-e^{-\Lambda_b})-(1-X_b)\Lambda_b,\qquad X_b=\mathbf 1\{\omega_b\ge1\}.
$$

$\omega_b=0$ 時它等於 POLL。$\omega_b=1$ 時，$\ln(1-e^{-\Lambda})-(\ln\Lambda-\Lambda)\approx\Lambda/2$，率很小時沒有差別。$\omega_b\ge2$ 才分道揚鑣：以 $\Lambda=0.07$、$\omega=6$ 為例，POLL $=-0.07+6\ln0.07-\ln720=-22.6$，BILL $=\ln(1-e^{-0.07})=-2.69$。模擬也要改成固定**活躍箱**（active bin，至少有一顆的箱）的數目。抽法是另外規定的：依率一個一個抽，抽過的箱不再抽。這是 CSEP 採用的規則，不能由上面的公式直接推出。Bayona 等（2022）提出這套檢驗，用來降低對叢集的敏感度。
%! eq(-.07+6*np.log(.07)-np.log(720),-22.6,1) and eq(np.log(1-np.exp(-.07)),-2.69,2)

@tabs 自己寫=p10_binary; pyCSEP=p10_binary_pycsep
%! 'EEPAS  0.503' in out('p10_binary') and 'PPE    0.351' in out('p10_binary') and 'SUP    原樣輸入 q=0.230' in out('p10_binary_pycsep')

左邊程式的「逐窗」欄才是預報成績；pyCSEP 分頁與「十年加總」欄都用加總圖，含有窗後更新，只用來核對實作。

逐窗的二元 S 檢定有 13 個活躍格，四個模型都沒有被拒絕。把 Poisson 版的結果擺在旁邊，SUP 由 <0.001 變成 1.000。它現在是**退化**的檢定：每格機率相同，不管哪 13 格活躍，分數都一樣，所以永遠不會拒絕。二元化去掉了叢集懲罰，也去掉了 SUP 唯一會被抓到的破綻。
%! D['n_active'][0]==13 and '逐窗有 13 個' in out('p10_binary')

程式輸出還透露兩個實作細節。第一，pyCSEP 0.8.2 對 SUP 給出 0.230，我們給 1.000。理論上所有模擬分數完全相等，差別出在浮點捨入：加總次序不同，最後幾位就不同（pyCSEP 的 1,000 個模擬分數相差不到 $3\times10^{-13}$），它直接比大小，我們留了微小的容差。看到接近退化的分布，先畫直方圖再相信 $q$。第二，論文的二元 S 檢定要先把率縮放到活躍格數；pyCSEP 0.8.2 的函式接受這個選項，但在這條路徑裡沒有使用它。以本站的資料，縮放與否只改變第二位小數，但想重現論文時應先自行縮放。

### 期望數是零的箱

只要一顆地震落在 $\Lambda_b=0$ 的箱，$\ln0=-\infty$，不論其他地方多準，整份預報的分數就是負無限大。這在模擬目錄轉成格箱時很常見，10,000 份裡一次都沒出現的格子會得到 0。常見的補救是混入一點底率：

$$
\Lambda_b'=(1-\varepsilon)\Lambda_b+\varepsilon\Lambda_b^{\rm ref}.
$$

代價可以算出上限。原本率為正的箱，$\Lambda_b'\ge(1-\varepsilon)\Lambda_b$，所以每顆地震的對數率最多損失 $-\ln(1-\varepsilon)$，$\varepsilon=0.01$ 時只有 0.010（參考模型的總率不同時，總量項還會有小幅改變）。原本是零的箱，分數由負無限大變成「參考模型的分數加上 $\ln0.01=-4.6$」。底率與 $\varepsilon$ 要在看到資料前決定，並寫進預報規格。刪掉零率箱裡的地震再評分，等於把模型最嚴重的失敗藏起來。
%! eq(-np.log(.99),.010,3) and eq(np.log(.01),-4.6,1)

## 10.9 格子、規模箱與時間窗也是檢定的一部分

### 規模箱變粗

SUP 每窗的率固定，沒有事後更新的問題，適合單獨觀察分箱的影響。同一份 SUP、同一批地震，十年加總的 cL 檢定，規模箱寬 0.1 時 $q=0.10$，改成 0.5 是 0.017，全部合併成一箱時小於 0.001。模型一個數字都沒變，結論由不拒絕變成拒絕。
%! eq(D['magbin']['SUP']['0.1'],.10,2) and eq(D['magbin']['SUP']['0.5'],.017,3) and D['magbin']['SUP']['2.5']<.001

### 格子變細

把 177 個 42 公里的格子各切成 $2\times2$、$4\times4$、$8\times8$，率平均分給小格，再用合成資料測**功效**：假設地震獨立地依 EEPAS 的十年地圖發生，SUP 被 S 檢定拒絕的比例是多少？

```{pycell}
S = D['spower']; fig = make_subplots(1, 2, subplot_titles=('受檢模型：SUP', '受檢模型：PPE'), shared_yaxes=True, horizontal_spacing=.05); dash = ['solid', 'dash', 'dot', 'dashdot']
for c, m in ((1, 'SUP'), (2, 'PPE')):
    for i, s in enumerate(S['split']): fig.add_scatter(x=S['n'], y=S[m][i], name=f'{42.4/s:.0f} km 格', legendgroup=s, showlegend=c == 1, line=dict(color=[ACCENT, PALETTE[1], PALETTE[2], GRAY][i], dash=dash[i]), mode='lines+markers', row=1, col=c)
    fig.add_hline(y=.05, line_color='#7b8794', line_dash='dot', row=1, col=c); fig.update_xaxes(type='log', title_text='獨立目標顆數', tickvals=S['n'], ticktext=[str(n) for n in S['n']], row=1, col=c)
fig.update_yaxes(title_text='拒絕比例（功效）', range=[0, 1.03], col=1); apply_layout(fig, title='真相是 EEPAS 地圖時，S 檢定抓得到錯的模型嗎', height=420, legend=dict(orientation='h', y=-.25)); fig
```

25 顆、42 公里格，功效是 0.54；格子切到 11 公里，只剩 0.04。格子越細，每格越不可能重複，SUP 越難露出破綻。圖上的 5% 只是名義水準：SUP 的分數在細格上只有幾種可能的值，虛無假設成立時，11 公里格的實際拒絕率只有約 0.5%。所以 0.04 仍高於誤判率，但用處不大。Khawaja 等（2023）在全球 0.1° 網格上看到同樣的現象：空間均勻的模型通過了 S 檢定，他們估計要 32,000 顆以上 M≥5.95 才有足夠的檢定力，約需 300 年。用資料決定大小的多解析度網格則能大幅改善。

「解析度越高，檢驗越嚴格」在這裡是錯的。格子大小屬於檢定的設計，要和顆數一起決定，並在看資料前固定。
%! eq(D['spower']['SUP'][0][0],.54,2) and eq(D['spower']['SUP'][2][0],.04,2) and eq(42.4/4,11,0)

```{admonition} 進階：不同網格算出的分數，為什麼不能直接相比
:class: dropdown
假設所有箱的體積相同，記為 $\Delta V$，而且格子細到每個有地震的箱都只有一顆，這時 $\Lambda_b\approx\lambda(x_b)\Delta V$。代入 jPOLL：

$$
\text{jPOLL}\approx\sum_{i=1}^{N}\ln\lambda(x_i)-\int\lambda\,dx+N\ln\Delta V .
$$

前兩項是第 5 頁的點過程對數概似，最後一項只和格子大小有關（各箱體積不同時，改成逐顆相加 $\ln\Delta V$）。除以 $N$ 以後它仍在，變成 $\ln\Delta V$。所以「每顆地震的平均分數」換了網格就會平移，不能跨網格比較。同一個網格上兩模型相減，這一項才會消掉。

還有一個相關的陷阱：有些軟體的分數省略 $\ln\omega_b!$。兩模型相減時沒有影響，但一致性檢定要排序不同的模擬目錄，各份目錄重複落箱的情形可能不同，省略之後 $q$ 就可能改變。
```

### 總表：每個檢驗固定什麼、抽什麼

| 檢驗 | 虛無假設（一整包） | 固定／模擬 | 不一致的方向 |
|---|---|---|---|
| N，Poisson | 總數服從 Poisson($\Lambda$) | 解析，不必模擬 | $\delta_1$ 或 $\delta_2<0.025$ |
| N，負二項 | 平均 $\Lambda$、變異 $v$ | 解析；$v$ 由外部給定 | 同上 |
| S | 位置依 $\pi_j$ 獨立抽 | 固定顆數；抽格 | $q\le0.05$ |
| M | 規模依 $\pi_k$ 獨立抽 | 固定顆數；抽規模箱 | $q\le0.05$ |
| cL | 位置×規模依 $\pi_{jk}$ 獨立抽 | 固定顆數；抽格箱 | $q\le0.05$ |

剩下三種的虛無假設性質不同，另列一張。

| 檢驗 | 虛無假設（一整包） | 固定／模擬 | 不一致或有差異的方向 |
|---|---|---|---|
| L | 各箱獨立 Poisson | 抽總數，再抽格箱 | $q\le0.05$ |
| 二元 S／cL | 活躍箱依率抽出，不重複 | 固定活躍箱數；抽箱 | $q\le0.05$ |
| T、W | 兩模型的平均（中位）增益為 0 | 率固定；差異視為獨立樣本 | 雙尾 p<0.05 |

表中的 0.05 是單一檢定的名義水準。虛無假設的每個條件都成立時，誤判率才不超過 5%；統計量離散時還會更低，例如 SUP 的 Poisson N 檢定實際只有 3.2%。

## 10.10 每事件資訊增益

### 想法與公式

{doc}`第 2 頁 <p02_counts_likelihood>`2.18 節已經介紹過每事件資訊增益。想法很簡單：看每顆真正發生的地震，A 事先給的率是 B 的幾倍，取對數後平均，再扣掉 A 靠「總數報得多」占的便宜。一致性檢驗沒有告訴我們選誰。10.6 節裡，ETAS 的 $q=0.43$ 高於 EEPAS 的 0.04，也不表示 ETAS 比較好：$q$ 是模型和**自己**的模擬相比，每個模型用不同的尺。一份把率攤得很平的預報，對自己要求很低，可以輕易得到漂亮的 $q$。用 $q$ 排模型的名次沒有依據。

比較兩個模型時，用同一批地震算兩份 jPOLL 再相減，$\ln\omega_b!$ 完全相同，因此消掉：

$$
\text{jPOLL}_A-\text{jPOLL}_B=\sum_b\omega_b\ln\frac{\Lambda_{A,b}}{\Lambda_{B,b}}-(\Lambda_A-\Lambda_B).
$$

$\omega_b=0$ 的箱在第一項沒有貢獻，所以可以改成對地震加總。令第 $i$ 顆所在箱的對數率比是 $x_i=\ln[\Lambda_A(i)/\Lambda_B(i)]$，除以顆數，得到**每事件資訊增益**（information gain per earthquake，IGPE；Rhoades 等 2011）：

$$
\text{IGPE}_{A:B}=\bar x-\frac{\Lambda_A-\Lambda_B}{N}.
$$

第一項獎勵在地震發生處給高率，第二項收回「到處都報高」的好處。階乘消失很重要：S 檢定裡的叢集懲罰，在比較時不存在。

本站的結果，都和 SUP 比：

| 模型 | 每顆地震多得的分數 | 換成倍數 |
|---|---|---|
| PPE | 0.397 | 1.5 倍 |
| EEPAS | 0.699 | 2.0 倍 |
| ETAS | 1.054 | 2.9 倍 |

%! all(eq(D['pairs'][m+'-SUP']['I'],v,3) and eq(np.exp(v),r,1) for m,v,r in (('PPE',.397,1.5),('EEPAS',.699,2.0),('ETAS',1.054,2.9)))
倍數是分數取指數，可以讀成：扣掉總數的影響後，平均每顆真正發生的地震，這個模型事先給的率是 SUP 的幾倍。三個月的窗裡 ETAS 最高，和第 7 頁看到的一致：它反應最快。

### 總量與形狀各貢獻多少

令 $\Lambda_A=r\Lambda_B$。把兩個模型都縮放成相同總數，增益就只剩形狀，$I_c=\bar x-\ln r$；其餘是總量的貢獻：

$$
\text{IGPE}=\underbrace{(\bar x-\ln r)}_{I_c}+\underbrace{\ln r-\frac{\Lambda_B}{N}(r-1)}_{I_r}.
$$

ETAS 對 SUP：$\bar x=0.8645$、$r=7.502/12.249=0.6125$、$\ln r=-0.4903$。形狀增益 $0.8645+0.4903=1.355$，總量增益 $-0.4903+0.1899=-0.300$，合計 1.054。ETAS 的位置與時間資訊其實更好，被偏低的總量拖累了 0.30。
%! (lambda x,a,b: eq(x,.8645,4) and eq(a/b,.6125,4) and eq(np.log(a/b),-.4903,4) and eq(x-np.log(a/b),1.355,3) and eq((b-a)/25,.1899,4) and eq(np.log(a/b)+(b-a)/25,-.300,3) and eq(x+(b-a)/25,1.054,3))(np.mean(D['events']['ratio']['ETAS']),D['totals']['ETAS'],D['totals']['SUP'])

補上後代會怎樣？完整期望約是第一代的 1.95 倍。若粗略地把所有箱都乘 1.952，每顆多得 $\ln1.952=0.669$，總量項多扣 $7.144/25=0.286$，IGPE 增加 0.38。這只是估算：第 7 頁說過各格的倍率不同，活躍格略低於平均，實際的增加會小一些。無論如何，本頁的 ETAS 成績應讀成**第一代近似的成績**。
%! eq(np.log(1.952),.669,3) and eq(7.144/25,.286,3) and eq(np.log(1.952)-7.144/25,.38,2) and eq(D['m25']['full5']/D['totals']['ETAS'],1.952,3)

```{admonition} 進階：扣掉參數個數的增益 IGPEc
:class: dropdown
在**學習期**比較參數個數不同的模型時，參數多的天生占便宜。Rhoades 等（2014）用第 2 頁的 AICc 扣掉這個好處：

$$
\text{IGPEc}=\frac{\text{AICc}_B-\text{AICc}_A}{2N}.
$$

AICc 是 $-2\ln L$ 加懲罰，所以除以 $2N$ 之後，單位就和 IGPE 相同。例如 27 顆、A 有 3 個參數、B 有 1 個，懲罰項是 $2k+2k(k+1)/(N-k-1)$，分別為 7.04 與 2.16，因此 A 每顆要先多贏 $(7.04-2.16)/54=0.09$ 才算打平。

它和上面的 $I_c$ 名字很像，意思不同：$I_c$ 拿掉總量的影響，IGPEc 扣掉參數個數的影響。在獨立的測試期評分時，參數已經凍結，不需要再扣。
```
%! eq(6+24/23,7.04,2) and eq(2+4/25,2.16,2) and eq((7.04-2.16)/54,.09,2)

### 逐窗評分與先加總再評分

10.6 節的加總問題在比較時同樣嚴重。

@tabs 同一批預報、兩種評分=p10_leak
%! '0.3970      0.9009' in out('p10_leak') and '1.0544      1.5344' in out('p10_leak') and '0.6987      0.8656' in out('p10_leak')

先把 40 窗加成一張圖，三個模型的增益都變大，PPE 由 0.40 變成 0.90，還超過了 EEPAS。手算 Emilia 那一格就看得到原因：ETAS 逐窗的 $x=\ln(0.000768/0.00173)=-0.81$，加總後變成 $\ln(0.4063/0.0692)=+1.77$，6 顆地震各多拿 2.6 分。加總圖的率有 99.6% 來自第 3 窗以後，也就是地震已經發生之後。加總圖仍可以描述十年的率分布，**不能拿來評分**。

只有在期初一次發布十年預報時，十年地圖才是合法的評分對象，那是另一種預報，要用不同的截止時間重新計算。以下全部採逐窗評分。
%! eq(np.log(.000768/.00173),-.81,2) and eq(np.log(.4063/.0692),1.77,2) and eq(1.77+.81,2.6,1) and '99.6%' in out('p10_leak')

## 10.11 T 檢定與 W 檢定

### 手算：EEPAS 對 PPE

**配對 T 檢定**把 25 個 $x_i$ 當成獨立樣本，檢查平均增益是否為零。配對的好處是同一顆地震對兩個模型「都很難」或「都很容易」的部分會相消。步驟如下。

1. 由 25 顆算出 $\sum x_i=7.970$、$\sum x_i^2=15.140$，平均 $\bar x=0.3188$。
2. 總量項 $(14.010-14.437)/25=-0.0171$，所以 IGPE $=0.3188-0.0171=0.3017$。
3. 樣本變異 $s^2=(15.140-7.970^2/25)/24=12.600/24=0.5250$，$s=0.7246$。
4. 標準誤 $s/\sqrt{25}=0.1449$，$t=0.3017/0.1449=2.08$。
5. 自由度 24 的 97.5% 分位是 2.064，區間 $0.3017\pm2.064\times0.1449=[0.003,\ 0.601]$。

%! (lambda p: eq(p['sum'],7.970,3) and eq(p['sumsq'],15.140,3) and eq(p['sum']/25,.3188,4) and eq(p['rate'],-.0171,4) and eq(p['I'],.3017,4) and eq(p['sumsq']-p['sum']**2/25,12.600,3) and eq(p['s']**2,.5250,4) and eq(p['s'],.7246,4) and eq(p['se'],.1449,4) and eq(p['t'],2.08,2) and eq(p['ci'][0],.003,3) and eq(p['ci'][1],.601,3))(D['pairs']['EEPAS-PPE'])

總量項被當成固定的數，只平移中心，不影響寬度。

### W 檢定

**W 檢定**（Wilcoxon signed-rank test）只用排名。把每個 $x_i$ 加上總量項得到 $y_i$，依 $|y_i|$ 排名，正值的排名和是 $W_+$。虛無假設是 $y_i$ 的分布對稱於 0，此時每個排名以一半機率屬於正號：

$$
E[W_+]=\frac{N(N+1)}4,\qquad \operatorname{Var}(W_+)=\frac{N(N+1)(2N+1)}{24}.
$$

EEPAS 對 PPE 的 $W_+=241$、$W_-=84$。平均是 162.5，沒有同分時標準差是 $\sqrt{1381.25}=37.2$，$z=(84-162.5)/37.2=-2.11$，p 值 0.035。W 檢定不需要常態，但需要對稱與獨立，而且它檢查的是分布是否對稱於零，不直接等於平均增益。
%! D['pairs']['EEPAS-PPE']['W']==[241,84] and 25*26/4==162.5 and eq(25*26*51/24,1381.25,2) and eq(1381.25**.5,37.2,1) and eq((84-162.5)/1381.25**.5,-2.11,2) and eq(D['pairs']['EEPAS-PPE']['Wp'],.035,3)

@tabs 逐步計算=p10_compare; pyCSEP=p10_compare_pycsep
%! 'IGPE= 0.3017  [ 0.0026, 0.6008]' in out('p10_compare') and 'IGPE= 0.3017  [ 0.0026, 0.6008]' in out('p10_compare_pycsep')

兩份程式一致。PPE 對 SUP 的 W p 值差在第四位（0.0477 與 0.0475）。同格同窗的地震本應同分，浮點捨入卻把其中幾顆拆開，影響了同分校正；先四捨五入到十位小數，兩邊都得到 0.0474。

| 比較 | IGPE | 95% t 區間 | T 的 p 值 | W 的 p 值 |
|---|---|---|---|---|
| PPE 對 SUP | 0.40 | 0.04 – 0.75 | 0.031 | 0.048 |
| ETAS 對 SUP | 1.05 | 0.24 – 1.87 | 0.013 | 0.073 |
| EEPAS 對 SUP | 0.70 | 0.29 – 1.10 | 0.002 | 0.006 |
| EEPAS 對 PPE | 0.30 | 0.00 – 0.60 | 0.048 | 0.035 |
| ETAS 對 PPE | 0.66 | 0.12 – 1.19 | 0.018 | 0.25 |
| EEPAS 對 ETAS | −0.36 | −0.94 – 0.23 | 0.22 | 0.53 |

%! all(eq(D['pairs'][k]['I'],i,2) and eq(D['pairs'][k]['ci'][0],a,2) and eq(D['pairs'][k]['ci'][1],b,2) and eq(D['pairs'][k]['p'],p,d) and eq(D['pairs'][k]['Wp'],q,e) for k,i,a,b,p,d,q,e in (('PPE-SUP',.40,.04,.75,.031,3,.048,3),('ETAS-SUP',1.05,.24,1.87,.013,3,.074,3),('EEPAS-SUP',.70,.29,1.10,.002,3,.006,3),('EEPAS-PPE',.30,.00,.60,.048,3,.035,3),('ETAS-PPE',.66,.12,1.19,.018,3,.25,2),('EEPAS-ETAS',-.36,-.94,.23,.22,2,.53,2)))

ETAS 的增益最大，W 檢定卻不顯著。平均被少數很大的正值拉高，用排名就看不出優勢。遇到 T 與 W 意見不同，下一步是把 25 個值畫出來。

## 10.12 25 顆，還是 10 個序列？

### 逐事件圖

```{pycell}
E = D['events']; fig = make_subplots(3, 1, shared_xaxes=True, subplot_titles=[f'{m} 對 SUP' for m in MODELS[1:]], vertical_spacing=.07); lab = [f'{i+1}' for i in range(25)]
seqc = [PALETTE[1] if s == 1 else QUAKE_COLOR if s == 7 else '#a9b7bd' for s in E['seq']]
for r, m in enumerate(MODELS[1:], 1):
    fig.add_bar(x=lab, y=E['ratio'][m], marker_color=seqc, customdata=np.c_[E['date'], E['mag']], hovertemplate='%{customdata[0]}，M%{customdata[1]}<br>x = %{y:.2f}<extra></extra>', showlegend=False, row=r, col=1); fig.add_hline(y=0, line_color=GRAY, row=r, col=1)
for c, n in ((PALETTE[1], 'Emilia 2012（7 顆）'), (QUAKE_COLOR, '義大利中部 2016–17（10 顆）'), ('#a9b7bd', '單獨的 8 顆')): fig.add_bar(x=[None], y=[None], marker_color=c, name=n, row=1, col=1)
fig.update_xaxes(title_text='目標地震（依時間）', row=3); fig.update_yaxes(title_text='對數率比 x'); apply_layout(fig, title='誰貢獻了增益', height=640, legend=dict(orientation='h', y=-.12)); fig
```

三個模型的優勢幾乎都來自 2016–17 年的義大利中部序列。ETAS 的 25 個 $x$ 總和是 21.6，其中這 10 顆貢獻 29.0，其餘 15 顆合計是負的。這合乎機制：Amatrice 發生後，ETAS 把附近的率提高，後續的大震落在高率區。Emilia 的 7 顆則在同一個窗內接連發生，窗首的預報沒有任何線索，ETAS 每顆都輸給 SUP。
%! (lambda p: eq(p['sum'],21.6,1) and eq(p['seqsum'][7],29.0,1) and p['sum']-p['seqsum'][7]<0)(D['pairs']['ETAS-SUP']) and all(D['events']['ratio']['ETAS'][i]<0 for i in range(1,8))

最快的診斷是**留一序列**：每次拿掉一個序列重算 IGPE。拿掉 2016–17 年，PPE 對 SUP 由 0.40 變成 −0.27，ETAS 由 1.05 變成 −0.18，EEPAS 由 0.70 變成 0.12。拿掉任何一個其他序列，三個增益都維持在正值。
%! eq(D['pairs']['PPE-SUP']['loo'][7],-.27,2) and eq(D['pairs']['ETAS-SUP']['loo'][7],-.18,2) and eq(D['pairs']['EEPAS-SUP']['loo'][7],.12,2) and all(min(v for g,v in enumerate(D['pairs'][k]['loo']) if g!=7)>0 for k in ('PPE-SUP','ETAS-SUP','EEPAS-SUP'))

### 常態性與獨立性，哪一個比較要緊

T 檢定教科書上的條件是常態與獨立。$x_i$ 確實不常態：以 Shapiro–Wilk 檢定（看資料像不像常態分布）檢查 EEPAS 對 PPE，p 值只有 0.0003，最大的單一貢獻來自 Etna 那一顆的 3.04。不過平均值對偏離常態相當有容忍度，10.14 節用真實的率分布抽 25 顆獨立目標，名義 5% 的 T 檢定在沒有差異時拒絕 5.2%，幾乎沒有走樣。
%! eq(D['pairs']['EEPAS-PPE']['shapiro'],.0003,4) and eq(D['pairs']['EEPAS-PPE']['seqsum'][9],3.04,2) and eq(100*D['size']['iid25'][0],5.2,1)

獨立性就沒有這種容忍度。同一序列的十顆地震若分數完全相同，資料裡其實只有一個數字，寫了十遍；標準誤卻照十個獨立樣本縮小。換成不需要常態的 W 檢定也救不了，因為排名同樣假設樣本獨立。先處理獨立性，常態性擺在後面。

### 有效樣本數

T 檢定的標準誤假設 25 個 $x_i$ 互相獨立。同一序列的地震常落在相近的格子與窗，$x$ 彼此相關；同格同窗的地震更是完全相同或非常接近。平均值的變異數其實是

$$
\operatorname{Var}(\bar x)=\frac1{N^2}\Bigl[\sum_i\operatorname{Var}(x_i)+2\sum_{i<j}\operatorname{Cov}(x_i,x_j)\Bigr].
$$

只假設**不同序列**獨立，可以把共變異留在序列內估計。先算每個序列的殘差總和 $u_g=\sum_{i\in g}(x_i-\bar x)$，**群聚標準誤**（cluster-robust standard error）是

$$
\text{SE}_{\rm cl}=\frac1N\sqrt{\frac{G}{G-1}\sum_{g=1}^{G}u_g^2},\qquad G=10 .
$$

對 ETAS 手算兩個大序列：Emilia 的 $u=-5.970-7\times0.8645=-12.02$，2016–17 的 $u=29.042-10\times0.8645=20.40$。十個 $u_g^2$ 加起來是 574.7，$\text{SE}_{\rm cl}=\sqrt{574.7\times10/9}/25=1.011$，而 T 檢定用的是 0.393。**有效樣本數**定義為「多少個獨立樣本會給出同樣的標準誤」，$25\times(0.393/1.011)^2=3.8$。
%! (lambda S,n,xb: eq(S[1]-7*xb,-12.02,2) and eq(S[7]-10*xb,20.40,2) and eq(sum((s-k*xb)**2 for s,k in zip(S,n)),574.7,1) and eq((574.7*10/9)**.5/25,1.011,3))(D['pairs']['ETAS-SUP']['seqsum'],[1,7,1,1,1,1,1,10,1,1],D['pairs']['ETAS-SUP']['sum']/25) and eq(D['pairs']['ETAS-SUP']['se'],.393,3) and eq(25*(.393/1.011)**2,3.8,1)

PPE 對 SUP 的有效樣本數是 3.3，EEPAS 對 SUP 是 4.5。25 顆目標提供的資訊，只相當於四顆左右獨立的地震。
%! eq(D['pairs']['PPE-SUP']['neff'],3.3,1) and eq(D['pairs']['EEPAS-SUP']['neff'],4.5,1)

### 以序列為單位重抽

第二種作法是**區塊 bootstrap**（block bootstrap）：每次從 10 個序列中可重複地抽 10 個，整個序列一起進出，顆數 $N^*$ 會跟著變。令 $X_g=\sum_{i\in g}x_i$，星號代表抽中的序列，第 $b$ 次的增益是 $\bigl(\sum_{g}X_g^*+\Lambda_B-\Lambda_A\bigr)/N^*$，重複 20,000 次取 2.5% 與 97.5% 分位。

用手推一次就知道區間為什麼變寬。某一次重抽完全沒抽到 2016–17 年序列的機率是 $(9/10)^{10}=0.35$，所以有三分之一以上的重抽，少了貢獻最多的那 10 顆。假設這次恰好抽到其餘九個序列各一次，再多抽一次 Emilia，EEPAS 對 SUP 的對數率比總和是 $(19.655-15.718)-1.714=2.223$，總量項 $12.249-14.437=-2.188$，顆數 $15+7=22$，增益只剩 $(2.223-2.188)/22=0.002$。反過來，抽到 2016–17 年兩次、其他八個單顆序列各一次時，總和是 $2\times15.718+(19.655-15.718+1.714)=37.09$，顆數 28，增益是 1.25。同一份資料，換一種抽法就從 0 變成 1.25。
%! eq(.9**10,.35,2) and (lambda p,k: eq(p['sum']-p['seqsum'][7]+p['seqsum'][1],2.223,3) and eq(k,-2.188,3) and eq((p['sum']-p['seqsum'][7]+p['seqsum'][1]+k)/22,.002,3) and eq(p['sum']+p['seqsum'][7]-p['seqsum'][1],37.09,2) and eq((p['sum']+p['seqsum'][7]-p['seqsum'][1]+k)/28,1.25,2))(D['pairs']['EEPAS-SUP'],D['totals']['SUP']-D['totals']['EEPAS'])

@tabs 群聚標準誤與區塊 bootstrap=p10_cluster; statsmodels 群聚迴歸=p10_cluster_statsmodels
%! '群聚 SE 1.011  [-1.23, 3.34]  p=0.324' in out('p10_cluster_statsmodels') and 'n_eff=3.8' in out('p10_cluster')

```{pycell}
fig = go.Figure(); keys = ['PPE-SUP', 'ETAS-SUP', 'EEPAS-SUP', 'EEPAS-PPE', 'ETAS-PPE', 'EEPAS-ETAS']; lab = [k.replace('-', ' 對 ') for k in keys]
for j, (f, name, col) in enumerate(((lambda p: p['ci'], '25 顆獨立（T 檢定）', ACCENT), (lambda p: p['cl_ci'], '10 個序列，群聚 t', PALETTE[1]), (lambda p: p['boot'], '10 個序列，bootstrap', PALETTE[2]))):
    P = [D['pairs'][k] for k in keys]; I = [p['I'] for p in P]; y = np.arange(6)[::-1]+.22*(1-j)
    fig.add_scatter(x=I, y=y, mode='markers', name=name, marker=dict(color=col, size=8), error_x=dict(type='data', symmetric=False, array=[f(p)[1]-p['I'] for p in P], arrayminus=[p['I']-f(p)[0] for p in P], color=col, thickness=2))
fig.add_vline(x=0, line_color=GRAY, line_dash='dash'); fig.update_yaxes(tickvals=list(range(6))[::-1], ticktext=lab); fig.update_xaxes(title_text='IGPE（自然對數）')
apply_layout(fig, title='同一個增益，三種 95% 區間', height=480, legend=dict(orientation='h', y=-.2), hovermode='closest'); fig
```

**結論確實改變了。** 對 SUP 的三個比較，T 檢定全部顯著；改以序列為單位，兩種區間全部包含 0。bootstrap 的下界是 PPE −0.38、ETAS −0.54、EEPAS −0.12。兩種區間的假設略有不同：群聚 t 把顆數當成固定，bootstrap 讓顆數跟著重抽改變；讓前者也計入這個變動，標準誤由 0.48、1.01、0.46 變成 0.49、0.98、0.47，結論不變。點估計沒有變，仍然偏向 ETAS 與 EEPAS，只是證據比 25 顆看起來少得多。
%! eq(D['pairs']['PPE-SUP']['boot'][0],-.38,2) and 'bootstrap[-0.52, 2.41]' in out('p10_cluster') and eq(D['pairs']['EEPAS-SUP']['boot'][0],-.12,2) and all(D['pairs'][k]['cl_ci'][0]<0<D['pairs'][k]['cl_ci'][1] for k in ('PPE-SUP','ETAS-SUP','EEPAS-SUP'))

EEPAS 對 PPE 是有意思的例外。兩者在大序列上的分數接近，群聚標準誤與獨立標準誤恰好都是 0.145，bootstrap 區間 0.13–0.86 不含 0，群聚 t 區間 −0.03–0.63 含 0。兩種區間意見不同，而且十個 $u_g^2$ 的總和裡，63% 來自 2018 年 12 月 26 日 Etna 東側的一顆 M5.1，拿掉它以後增益由 0.30 降到 0.19。這是值得追蹤的跡象，還談不上結論。
%! (lambda p: eq(p['cl_se'],.145,3) and eq(p['boot'][0],.13,2) and 'bootstrap[0.13, 0.85]' in out('p10_cluster') and eq(p['cl_ci'][0],-.03,2) and eq(p['cl_ci'][1],.63,2) and eq(100*(p['seqsum'][9]-p['sum']/25)**2/sum((s-k*p['sum']/25)**2 for s,k in zip(p['seqsum'],[1,7,1,1,1,1,1,10,1,1])),63,0) and eq(p['loo'][9],.19,2))(D['pairs']['EEPAS-PPE']) and D['events']['date'][24]=='2018-12-26'

### 換一個區塊，換一種檢定

區塊怎麼切也是選擇。改以每顆地震所屬的窗（12 個有地震的窗）為單位，EEPAS 對 SUP 的 bootstrap 區間變成 0.09–1.35，不含 0；以曆年（5 個有地震的年）為單位是 0.06–1.59。2016–17 的序列被切成好幾塊，塊與塊之間仍然相關，沒有地震的窗又沒有參與重抽，所以這兩種區間只能當敏感度檢查。切塊的原則是把相依的東西留在同一塊裡。
%! (lambda b: b['window']['g']==12 and eq(b['window']['boot'][0],.09,2) and eq(b['window']['boot'][1],1.35,2) and b['year']['g']==5 and eq(b['year']['boot'][0],.06,2) and eq(b['year']['boot'][1],1.59,2))(D['pairs']['EEPAS-SUP']['blocks'])

Brehmer 等（2025）從另一個方向批評 T 檢定。他們證明 IGPE 是合理的評分，但 T 檢定的變異數設定不對，因為它忽略時空相依，也漏掉沒有地震的箱與時段對變異的貢獻。他們建議改用 **Diebold–Mariano 檢定**：每個時間窗算一個總分差 $d_w$，沒有地震的窗也算在內，檢查 40 個 $d_w$ 的平均是否為零，標準誤可以納入相鄰窗的自相關。

@tabs 以窗為單位=p10_dm_statsmodels
%! 'EEPAS 對 SUP: 總分差  17.47   lag 0: z=1.79 p=0.073' in out('p10_dm_statsmodels')

對 SUP 的三個比較都沒有達到 0.05，和序列層級的結論相同。EEPAS 對 PPE 的 p 值在 0.034 到 0.054 之間，隨納入的延遲改變。Brehmer 等的測試有五千多個每日發布的窗，我們只有 40 個，而且分數差高度偏斜，常態近似並不可靠，這裡只當成旁證。

## 10.13 比較很多次，以及「顯著」與「重要」

### 多重比較

四個模型有六對比較。即使所有模型一樣好，每一對各用 5%，六對裡至少一對被誤判的機率通常會超過 5%；若六個檢定互相獨立，是 $1-0.95^6=0.26$。**Holm 校正**（Holm correction）把 p 值由小到大排，最小的乘 6，次小的乘 5，依此類推，並要求結果不得遞減。只要每個 p 值本身有效，它就能控制「至少誤判一次」的機率，不要求檢定互相獨立，這裡的六對共用同一批地震，正好需要這一點。
%! eq(1-.95**6,.26,2)

| 比較 | T 檢定 p | Holm 校正後 | 群聚 t 的 p | 群聚 p 再校正 |
|---|---|---|---|---|
| EEPAS 對 SUP | 0.0016 | 0.009 | 0.16 | 0.82 |
| ETAS 對 SUP | 0.013 | 0.065 | 0.32 | 1.00 |
| ETAS 對 PPE | 0.018 | 0.072 | 0.26 | 1.00 |
| PPE 對 SUP | 0.031 | 0.094 | 0.43 | 1.00 |
| EEPAS 對 PPE | 0.048 | 0.096 | 0.068 | 0.41 |
| EEPAS 對 ETAS | 0.22 | 0.22 | 0.56 | 1.00 |

%! all(eq(D['pairs'][k]['holm_p'],h,3) and eq(D['pairs'][k]['cl_p'],c,d) and eq(D['pairs'][k]['holm_cl_p'],e,2) for k,h,c,d,e in (('EEPAS-SUP',.009,.16,2,.82),('ETAS-SUP',.065,.32,2,1),('ETAS-PPE',.072,.26,2,1),('PPE-SUP',.094,.43,2,1),('EEPAS-PPE',.096,.068,3,.41),('EEPAS-ETAS',.223,.56,2,1)))

第二行的算法是 $0.0130\times5=0.065$，第三行是 $0.0181\times4=0.072$。校正修不好失準的 p 值，而 10.14 節會看到叢集資料上的 T 檢定 p 值並不準，所以上表是名義結果。在獨立假設下，校正以後只剩 EEPAS 對 SUP 小於 0.05；以序列為單位則一個都不剩。一致性檢驗也要校正：四個模型的逐窗 S，SUP 與 PPE 校正後仍不一致（PPE $0.0016\times3=0.005$），EEPAS 由 0.04 變成 0.08。
%! eq(D['pairs']['ETAS-SUP']['p']*5,.065,3) and eq(D['pairs']['ETAS-PPE']['p']*4,.072,3) and eq(D['tests']['PPE']['Sw']*3,.005,3) and eq(D['tests']['EEPAS']['Sw']*2,.08,2)

校正的範圍要包含所有**看過**的比較。試了六種目標門檻、三種窗長，只報告最好的一種並乘以 1，等於沒有校正。

### 顯著是樣本問題，重要是用途問題

IGPE 的單位是自然對數。增益 $I$ 代表平均每顆地震的率（幾何平均，扣除總量差以後）高出 $e^I$ 倍：0.30 是 1.35 倍，0.70 是 2.0 倍，1.05 是 2.9 倍。$I=0.02$ 只有 1.02 倍，用途上幾乎沒有差別。但只要逐事件標準差是 0.95、有 8,700 顆獨立目標，它的 $t$ 就會到 1.96。
%! eq(np.exp(.30),1.35,2) and eq(np.exp(.70),2.0,1) and eq(np.exp(1.05),2.9,1) and eq(np.exp(.02),1.02,2) and eq((1.96*.95/.02)**2,8700,-2)

反過來，本站的 ETAS 對 SUP 若真有 2.9 倍，對實務可能非常重要，25 顆卻無法確認。所以報告時要給增益、倍率與區間，讓讀者自己判斷大小；p 值只回答「和零相比，雜訊夠不夠小」。

## 10.14 功效：沒有拒絕，可能只是看不見

### 25 顆能偵測多大的差異

**檢定力**（power，本頁也稱功效）是真實差異存在時判定顯著的機率。先假設 EEPAS 就是真相，而且目標彼此獨立，從它的率抽 25 顆，做「EEPAS 對 PPE」的 T 檢定，重複 4,000 次。真實增益是兩者的 KL 散度（第 2 頁）0.381，偵測到的比例只有大約 0.48。真實增益較小的曲線，是把真相設在 EEPAS 與 PPE 之間的某個混合，再拿那個混合和 PPE 比（全部採雙尾）：

```{pycell}
P = D['power']; fig = make_subplots(1, 2, subplot_titles=('獨立目標：T 檢定', '每個序列 2.5 顆：群聚 t，增益 0.38'), horizontal_spacing=.1)
for i, col in ((3, GRAY), (4, PALETTE[2]), (5, PALETTE[1]), (6, ACCENT)): fig.add_scatter(x=P['n'], y=P['power'][i], name=f"真實增益 {P['gain'][i]:.2f}", line_color=col, mode='lines+markers', row=1, col=1)
C = D['cpower']; fig.add_scatter(x=C['events'], y=C['p'], name='成群的目標', line_color=QUAKE_COLOR, mode='lines+markers', row=1, col=2); fig.add_scatter(x=C['events'], y=C['ideal'], name='同顆數但獨立', line=dict(color=ACCENT, dash='dash'), mode='lines+markers', row=1, col=2)
for c in (1, 2): fig.add_hline(y=.8, line_dash='dot', line_color=GRAY, row=1, col=c); fig.add_vline(x=25, line_dash='dot', line_color=GRAY, row=1, col=c)
fig.update_xaxes(type='log', title_text='目標顆數', tickvals=[10, 25, 50, 100, 200, 400], ticktext=['10', '25', '50', '100', '200', '400']); fig.update_yaxes(title_text='功效', range=[0, 1.03], col=1); fig.update_yaxes(range=[0, 1.03], col=2)
apply_layout(fig, title='需要幾顆目標，才看得出差別', height=440, legend=dict(orientation='h', y=-.25)); fig
```

真實增益 0.10 時，25 顆的功效只有 0.16；0.17 時是 0.24。增益 0.38 要到 50 顆才有 0.81，100 顆才有 0.99。
%! (lambda P: eq(P['gain'][6],.381,3) and abs(P['power'][6][1]-.48)<.01 and eq(P['gain'][3],.10,2) and eq(P['power'][3][1],.16,2) and eq(P['gain'][4],.17,2) and eq(P['power'][4][1],.24,2) and eq(P['power'][6][2],.81,2) and eq(P['power'][6][3],.99,2))(D['power'])

@tabs 模擬功效=p10_power; 常態近似與所需顆數=p10_power_statsmodels
%! '真實 IGPE 0.381：80% 功效需要 51 顆' in out('p10_power_statsmodels') and '功效 0.480' in out('p10_power')

### 手算所需顆數

常態近似下，雙尾 5%、功效 80% 需要

$$
N\approx\Bigl[\frac{(1.96+0.84)\,s}{I}\Bigr]^2 .
$$

$s=0.952$、$I=0.381$ 得 $(2.80\times0.952/0.381)^2=49$，用 t 分布修正後是 51。增益減半，顆數變四倍：$I=0.2$ 要 180 顆，$I=0.1$ 要 714 顆。測試期平均每年 2.5 顆，180 顆是 72 年。
%! eq((2.8*.952/.381)**2,49,0) and '需要 180 顆' in out('p10_power_statsmodels') and '需要 714 顆' in out('p10_power_statsmodels') and 180/2.5==72

### 成群的目標再打折

真實資料沒有 25 顆獨立目標。改成抽 10 個序列，每個序列的大小從實際的 1、7、10 抽，序列內每顆都得到相同的 $x$。先看**沒有差異**時會怎樣：名義 5% 的 T 檢定誤判 43%。改用群聚 t 仍有 15%，序列 bootstrap 13%；序列增加到 80 個，群聚 t 才回到 6.4%。
%! (lambda s: eq(100*s['g10'][0],43,0) and eq(100*s['g10'][1],15,0) and eq(100*s['boot10'][2],13,0) and eq(100*s['g80'][1],6.4,1))(D['size'])

這個結果同時約束兩邊。T 檢定的「顯著」在叢集資料上不可信；而以序列為單位的區間，在只有 10 個、大小懸殊的序列時也偏窄，5% 是名義值。所以 10.12 節 EEPAS 對 PPE 的 bootstrap 區間不含 0，不能當成正式的 5% 檢定結果。「序列內完全相同」是刻意設定的極端情況，真實資料的誤判率不知道，但不會是可以放心的 5%。

有差異時，群聚 t 在 10 個序列的功效是 0.27，而其中還含有偏高的誤判率；到 160 個序列才有 0.91。瓶頸是序列數，在同一個序列裡多收幾顆餘震幫助有限。
%! eq(D['cpower']['p'][0],.27,2) and eq(D['cpower']['p'][4],.91,2)

```{admonition} 重點整理：「沒有拒絕」不能讀成「模型正確」
:class: keypoint
沒有拒絕，至少有三種可能：模型接近真相；模型錯了但資料太少；檢驗的設計對這種錯誤沒有反應。報告時要附上功效，或附上仍被資料容許的差異範圍。例如 EEPAS 對 ETAS 的 T 區間是 −0.94 到 0.23，資料既容許 ETAS 好上 2.6 倍，也容許 EEPAS 好上 1.3 倍，「沒有顯著差異」遠遠談不上「一樣好」。
```
%! eq(np.exp(.943),2.6,1) and eq(np.exp(.2315),1.3,1)

## 10.15 適當評分規則

### 什麼樣的分數不會鼓勵說謊

評分會反過來影響預報者的行為。**適當評分規則**（proper scoring rule）是指：預報者相信機率是 $\theta$ 時，誠實報 $\theta$ 能得到最好的期望分數。只有誠實才最好，稱為**嚴格適當**。

**對數分數**：令 $P$ 是預報的機率。事件發生得 $\ln P$，沒發生得 $\ln(1-P)$。真實機率 $\theta$ 之下，期望分數對 $P$ 微分：

$$
\frac{d}{dP}\bigl[\theta\ln P+(1-\theta)\ln(1-P)\bigr]=\frac{\theta}{P}-\frac{1-\theta}{1-P}=\frac{\theta-P}{P(1-P)} .
$$

$P<\theta$ 時為正，$P>\theta$ 時為負，所以唯一的最大值在 $P=\theta$。

**Brier 分數**（越小越好）是 $(P-y)^2$，$y$ 是 1 或 0。期望值配方後是

$$
\theta(1-P)^2+(1-\theta)P^2=(P-\theta)^2+\theta(1-\theta),
$$

最小值也在 $P=\theta$。第二項是事件本身的不確定性，誰來預報都一樣。

**期望數的對數分數**在第 2 頁 2.18 節已經證明。這裡只強調它用了什麼條件。實際顆數平均是 $\mu$ 時，POLL 的期望值中和 $\Lambda$ 有關的部分是 $-\Lambda+\mu\ln\Lambda$，微分得 $\mu/\Lambda-1$，最大值在 $\Lambda=\mu$。整個推導只用到平均，沒有用到「顆數服從 Poisson」。所以在有叢集時，同一份目錄上的總分差仍然適合拿來比較模型；除以共同的顆數 $N$ 得到 IGPE，不會改變排名（但 $N$ 本身是隨機的，跨目錄平均 IGPE 時不能直接套用這個性質）。不成立的是用獨立 Poisson 去算 p 值與誤差棒。這是 Brehmer 等（2025）的重點之一。

### 一個不適當的分數

有人會想用「報給實際結果的機率」當分數：發生得 $P$，沒發生得 $1-P$。期望值是 $\theta P+(1-\theta)(1-P)$，對 $P$ 微分得 $2\theta-1$，是常數。只要 $\theta<1/2$，最佳策略就是報 $P=0$。地震機率幾乎都遠小於一半，這個分數會獎勵「永遠不會有地震」。

@tabs 三種分數=p10_scores; pyCSEP 的 Brier=p10_scores_pycsep
%! '7067.00' in out('p10_scores') and '12.8126' in out('p10_scores') and '換回平方誤差和 12.8126' in out('p10_scores_pycsep')

用 7,080 個窗格評分，線性分數果然讓「全部報 0」贏過四個模型。對數分數給它負無限大，因為 13 個窗格真的發生了。Brier 分數（這裡把 7,080 格的平方誤差加總）是 13.00，和最好的 ETAS 12.81 只差 1.4%。
%! eq(100*(1-D['scores']['ETAS']['brier_cell']/13),1.4,1) and D['scores']['ZERO']['linear']>max(D['scores'][m]['linear'] for m in D['totals'])

### 為什麼低機率事件多用對數分數

真實機率 0.002，一份預報報 0.001，和誠實的預報相比，每格每窗的期望損失，Brier 是第一式，對數分數是第二式：

$$
(0.001-0.002)^2=1.0\times10^{-6},\qquad 0.002\ln2+0.998\ln\tfrac{0.998}{0.999}=3.9\times10^{-4}.
$$

Brier 看絕對差，0.001 與 0.002 對它幾乎相同；對數分數看倍數，差兩倍就是差兩倍。地震預報關心倍率，所以 CSEP 以對數分數為主。代價是它對零率毫不留情。Brier 永遠有限，適合當對照，兩者排名一致時結論更有說服力。本站的對數分數排名是 ETAS、EEPAS、PPE、SUP，Brier 的排名相同。
%! eq((.002*np.log(2)+.998*np.log(.998/.999))*1e4,3.9,1) and sorted(D['totals'],key=lambda m:-D['scores'][m]['log_cell'])==['ETAS','EEPAS','PPE','SUP']==sorted(D['totals'],key=lambda m:D['scores'][m]['brier_cell'])

早期 CSEP 也用過 parimutuel gambling score，讓所有預報下注分彩池。Serafini 等（2022）證明，比較的預報超過兩份時它不適當，Biondini 等（2023）因此不採用。

## 10.16 參考模型、ROC 與 Molchan 圖

### 參考模型決定故事

IGPE 是相對的。本站以 SUP 為參考，ETAS 得 1.05，EEPAS 得 0.70；以 PPE 為參考，只剩 0.66 與 0.30。參考模型越弱，增益越大。勝過空間均勻的模型，只說明「地震不是均勻分布」。要主張前兆或觸發機制有用，參考至少要包含平滑後的過去地震（PPE 或 SVP），最好連短期叢集也包含（ETAS）。
%! eq(D['pairs']['ETAS-PPE']['I'],.66,2) and eq(D['pairs']['EEPAS-PPE']['I'],.30,2)

### 警報圖

把所有窗格依率由高到低排，發布警報的範圍逐漸擴大，畫出「警報占的比例 $\tau_A$」和「漏報比例 $\nu_A$」，就是 **Molchan 圖**（Molchan diagram）。曲線越靠左下越好，沒有技巧的預報沿對角線。換成假警報率與命中率就是 **ROC 曲線**。

```{pycell}
fig = make_subplots(1, 2, subplot_titles=('警報比例以體積計（參考：均勻）', '警報比例以 PPE 的率計'), shared_yaxes=True, horizontal_spacing=.05)
for c, ref in ((1, 'SUP'), (2, 'PPE')):
    for m in MODELS:
        v = D['molchan'][ref][m]; fig.add_scatter(x=v['tau'], y=v['nu'], name=m, legendgroup=m, showlegend=c == 1, line_color=COL[m], row=1, col=c)
    fig.update_xaxes(title_text='警報比例', row=1, col=c)
fig.update_yaxes(title_text='漏報比例', col=1); apply_layout(fig, title='Molchan 圖：40 窗 × 177 格', height=440, legend=dict(orientation='h', y=-.22)); fig
```

曲線上方的面積是**面積技巧分數**（area skill score），以均勻為參考時，PPE 0.69、EEPAS 0.81、ETAS 0.84，沒有技巧是 0.50。右圖換成以 PPE 為參考：警報改依「模型的率除以 PPE 的率」排序，成本以 PPE 的率計算。PPE 自己回到 0.50，EEPAS 0.78、ETAS 0.84，兩者仍有明顯的額外資訊。
%! eq(D['molchan']['SUP']['PPE']['area'],.69,2) and eq(D['molchan']['SUP']['EEPAS']['area'],.81,2) and eq(D['molchan']['SUP']['ETAS']['area'],.84,2) and eq(D['molchan']['PPE']['EEPAS']['area'],.78,2) and eq(D['molchan']['PPE']['ETAS']['area'],.84,2)

這類圖有三個限制。第一，它只用**排名**，以左圖來說，把所有率乘以 100 或平方，曲線完全不變，因此看不到校準與總量，ETAS 少報一半在圖上毫無痕跡。第二，格子等大、事件稀少時，ROC 的橫軸近似於假設參考是空間均勻，容易讓任何平滑模型顯得很好；Molchan 圖可以換參考。第三，曲線的信賴帶通常假設目標獨立，25 顆成群時會畫得太窄。用 0 到 $\tau_{\max}$ 的部分面積（再除以 $\tau_{\max}$）時，沒有技巧的基準是 $\tau_{\max}/2$，也不再是 0.5。

這張圖也有穩健的好消息。拿掉 2016–17 年那 10 顆重算，左圖 ETAS 0.74、EEPAS 0.71，右圖 ETAS 0.77、EEPAS 0.78，仍然遠高於 0.50。兩個模型排出來的高低次序，在其他 15 顆上也有用。
%! (lambda z: eq(z['SUP']['ETAS'],.74,2) and eq(z['SUP']['EEPAS'],.71,2) and eq(z['PPE']['ETAS'],.77,2) and eq(z['PPE']['EEPAS'],.78,2))(D['molchan_drop'])

## 10.17 用模擬目錄直接檢驗

### 省掉 Poisson 假設

格箱檢驗的麻煩幾乎都來自「各箱獨立 Poisson」。**模擬目錄預報**（catalog-based forecast）直接交出 $J$ 份合成目錄，參考分布就從這些目錄統計出來，叢集自然包含在內。Savran 等（2022）把這套做法寫進 pyCSEP。對任何統計量 $T$，

$$
\delta_1=\frac1J\sum_{r=1}^J\mathbf1\{T_r\ge T_{\rm obs}\},\qquad \delta_2=\frac1J\sum_{r=1}^J\mathbf1\{T_r\le T_{\rm obs}\}.
$$

### 同樣的平均，不同的答案

取 PPE 的十年加總地圖（只借它的平均來示範，不是評分），$\Lambda=14.01$，做兩份預報。第一份是獨立 Poisson。第二份把背景減半，每顆地震再平均引發 $n=0.5$ 顆，後代留在同一格並可繼續引發。家族平均大小 $1/(1-n)=2$，所以總期望仍是 14.01；變異數是 $\Lambda/(1-n)^2=56.0$，推導見{doc}`第 7 頁 <p07_short_term>`7.10 節。

```{pycell}
h = np.array(D['catalog']['hist'])/10000; k = np.arange(46); fig = go.Figure()
fig.add_scatter(x=k, y=poisson.pmf(k, D['totals']['PPE']), name='格箱 Poisson', mode='lines+markers', line_color=ACCENT); fig.add_bar(x=k, y=h[:46], name='叢集的模擬目錄', marker_color=PALETTE[1], opacity=.6)
fig.add_vline(x=25, line_color=QUAKE_COLOR, line_dash='dash', annotation_text='實際 25'); fig.update_xaxes(title_text='十年 M≥5 顆數'); fig.update_yaxes(title_text='機率')
apply_layout(fig, title='平均都是 14.0，寬度差兩倍', height=400, legend=dict(orientation='h', y=-.22)); fig
```

@tabs 兩份預報的 N 檢定=p10_catalog; pyCSEP 的 N、S、M=p10_catalog_pycsep
%! '理論變異 56.0' in out('p10_catalog') and '0.0051' in out('p10_catalog') and '0.0941' in out('p10_catalog') and 'd1=0.102' in out('p10_catalog_pycsep')

看到 25 顆以上的機率，Poisson 是 0.005，叢集版是 0.09。期望數完全相同，N 檢定的結論相反。pyCSEP 分頁另外列出 S 與 M；那張地圖含有窗後更新，S 的分位數只用來示範函式，不能當成 PPE 的成績。這個 $n=0.5$ 是為了示範而設，沒有用資料估計，所以不能據此說 PPE 加上叢集就合格。

pyCSEP 的對應函式在 `csep.core.catalog_evaluations`：`number_test`、`spatial_test`、`magnitude_test`、`pseudolikelihood_test`，還有把多次預報的分位數合起來檢查的 `calibration_test`。使用時注意三件事。`spatial_test` 會移除落在零率格的地震並標示 undersampled，這個標示要一起報告。每窗 $J$ 份只能分辨到 $1/J$；要估準 0.001 左右的機率，一萬份仍有三成的相對誤差。S 檢定使用對數率的平均值，和格箱版的 $-\ln\omega!$ 不同，兩者的分位數不能互相比較。

模擬目錄也不是萬靈丹。它檢驗的是「模型連同它的叢集方式」，叢集參數設錯，一樣會被拒絕，或者因為過寬而永遠不被拒絕。{doc}`第 7 頁 <p07_short_term>`的完整 ETAS 就有 18 個窗落在下界以下。

## 10.18 校準：機率說到做到嗎

### 可靠度圖

**校準**（calibration）有兩層。平均校準是指：所有報 $\Lambda$ 的場合，長期平均真的發生 $\Lambda$ 顆。分布校準更嚴格，要求整個計數分布都對；下面的 PIT 檢查的是後者。先看平均校準。做法是把 7,080 個窗格依率排序，分成五組，讓每組的期望數相同，再比較實際與期望。等寬分組不適合，因為絕大多數窗格的率都擠在零附近。

```{pycell}
fig = make_subplots(2, 2, subplot_titles=MODELS, horizontal_spacing=.1, vertical_spacing=.17)
for i, m in enumerate(MODELS):
    R = D['reliability'][m]; e = [q[1] for q in R]; o = [q[2] for q in R]; r, c = i//2+1, i % 2+1; lab = [f'{j+1}' for j in range(5)]
    lo, hi = poisson.ppf(.025, e), poisson.ppf(.975, e)
    fig.add_bar(x=lab, y=o, marker_color=QUAKE_COLOR, opacity=.75, name='實際', showlegend=i == 0, row=r, col=c)
    fig.add_scatter(x=lab, y=e, mode='markers', marker=dict(color=COL[m], size=9), error_y=dict(type='data', symmetric=False, array=hi-e, arrayminus=e-lo, color=COL[m]), name='期望與 Poisson 95%', showlegend=i == 0, row=r, col=c)
fig.update_xaxes(title_text='率由低到高的五組', row=2); fig.update_yaxes(title_text='顆數', col=1); apply_layout(fig, title='等期望數分組的可靠度', height=560, legend=dict(orientation='h', y=-.13)); fig
```

每組期望只有 1.5 到 2.9 顆，Poisson 的 95% 範圍從 0 到 6 左右，而一個序列就能讓某一組多出 10 顆。SUP 的率全部相同，排序沒有意義，分組只反映時間先後：13 顆落在第一組，正是 2012–2013 年。五個點不足以畫出可信的校準曲線，圖的用途是指出「多出來的地震落在哪種率的格子」。較穩定的作法是以保序迴歸代替分組並附一致性帶（Dimitriadis 等 2021），但它同樣解決不了只有 10 個序列的問題。
%! [q[2] for q in D['reliability']['SUP']][0]==13 and min(q[1] for m in D['totals'] for q in D['reliability'][m])>1.49 and max(q[1] for m in D['totals'] for q in D['reliability'][m])<2.9 and sum(D['window_obs'][:8])==13

```{admonition} 進階：Brier 分數拆成三塊
:class: dropdown
**Brier 分數**是機率與結果（有＝1、沒有＝0）差的平方，再取平均，越小越好。把報出相同機率 $P_k$ 的 $n_k$ 次放在一組，組內實際發生比例是 $\bar y_k$，全部的發生比例是 $\bar y$，$N=\sum_kn_k$ 是預報的總次數（本頁是 7,080 個窗格，不是地震顆數）。組內平方差拆成 $(P_k-\bar y_k)^2+\bar y_k(1-\bar y_k)$，交叉項因為組內殘差和為零而消失，整理後得到

$$
\text{Brier}=\underbrace{\sum_k\tfrac{n_k}{N}(P_k-\bar y_k)^2}_{\text{可靠度}}
-\underbrace{\sum_k\tfrac{n_k}{N}(\bar y_k-\bar y)^2}_{\text{解析度}}
+\underbrace{\bar y(1-\bar y)}_{\text{不確定性}} .
$$

可靠度問「說到做到嗎」，越小越好；解析度問「分得出高低風險嗎」，越大越好；不確定性由事件本身決定，和預報無關。每次都報同一個機率的人，解析度一定是零，就算那個機率剛好等於實際比例。

這個等式要求同組的機率完全相同。把連續的機率隨便分箱、再用箱平均代替，等號不一定成立。
```

### PIT

另一種工具是**機率積分轉換**（probability integral transform，PIT）：把觀測值代入預報的累積分布，校準良好時，結果均勻分布在 0 與 1 之間。計數是離散的，要在 $P(N<n)$ 與 $P(N\le n)$ 之間補一個均勻亂數。

低率讓它幾乎失效。SUP 每窗期望 0.306 顆，掛零的機率是 $e^{-0.306}=0.74$，掛零時 PIT 就是 0 到 0.74 之間的純亂數。40 窗裡有 28 窗如此，檢查的大半是我們自己產生的亂數。
%! eq(D['totals']['SUP']/40,.306,3) and eq(np.exp(-D['totals']['SUP']/40),.74,2)

@tabs 隨機化 PIT 的穩定度=p10_pit
%! '28 ／ 40' in out('p10_pit') and '0.013 0.141 0.354' in out('p10_pit')

同一份預報、同一批地震，只換補上的亂數，ETAS 的 KS 檢定（比較兩條累積分布曲線的最大差距）p 值中央 90% 就從 0.01 到 0.35。功效也低：以獨立 Poisson 合成資料測試，每窗平均 0.36 顆，真實率是預報的 2 倍時，40 窗的 PIT 檢查能發現的機率是 0.70，單純的 N 檢定是 0.88。以低率事件做 PIT，應重複隨機化並報告整個分布，或改用下修門檻後的計數。門檻降到 M≥2.5，10.4 節那張逐窗範圍圖立刻顯示 22 個窗出界。
%! eq(D['pit_power']['2'][0],.70,2) and eq(D['pit_power']['2'][1],.88,2)

## 10.19 這個實驗沒有檢驗到什麼

**窗內更新。** 本站的率在三個月內固定。2012 年 5 月 20 日的 Emilia 主震之後，5 月 29 日又有大震，窗首的預報對兩者一視同仁。S、M、cL、L 與比較檢驗評的都是「每季發布一次」的產品，不能用來評價 ETAS 每日更新的能力。更新頻率不會讓正確模型的總數產生偏差，但會改變解析度與資訊增益。

**參數不確定性。** $\Lambda$ 被當成已知的數。學習期只有 27 顆，光是總率的相對標準誤就有 $1/\sqrt{27}=19\%$，換成十年期望是 $12.25\pm2.4$，而且這還假設地震獨立。在這裡把它納入，參考分布通常會變寬，$\delta_1$ 也會變大。{doc}`第 2 頁 <p02_counts_likelihood>`的後驗預測就是一種做法。
%! eq(100/27**.5,19,0) and eq(12.25/27**.5,2.4,1)

**事後選擇。** 本頁很多決定是看過 2012–2021 年資料以後做的：序列的連結規則、逐窗評分、報哪些敏感度。模型本身的參數以 2011 年以前的資料估計，但論文發表在 2023 年，研究者早就知道 Emilia 與 Amatrice。這屬於**擬前瞻**（pseudo-prospective）實驗，有比真正的前瞻檢驗樂觀的風險。Bayona 等（2022）的例子很有警示作用：加州的混合模型在回溯資料上每顆有 0.2 到 0.5 的增益，用 2011–2020 年的前瞻資料檢驗，優勢沒有重現。

**一個地區、一段時間。** Bayona 等（2023）用同一套全球模型 GEAR1 做前瞻檢驗，它在紐西蘭的各模型中排第一，在加州排第二，在義大利排第三。同一個模型換了地區，名次就跟著換，而義大利只有 11 顆目標。不要從本站的 25 顆推論其他地區。

## 10.20 成績單，以及和論文的對照

### 本站四個模型

```{pycell}
T = D['tests']; f = lambda v: '<0.001' if v < .001 else f'{v:.3f}'
rows = [('N，Poisson δ₁', [f(T[m]['N'][0]) for m in MODELS]), ('N，負二項 δ₁', [f(T[m]['NB'][0]) for m in MODELS]), ('逐窗 S', [f(T[m]['Sw']) for m in MODELS]), ('M', [f(T[m]['agg']['M']) for m in MODELS]), ('逐窗 cL', [f(T[m]['cLw']) for m in MODELS]), ('L', [f(T[m]['L']) for m in MODELS]),
        ('對 SUP 的 IGPE', ['0'] + [f"{D['pairs'][m+'-SUP']['I']:.2f}" for m in MODELS[1:]]), ('T 檢定 95% 區間', ['']+['{:.2f} – {:.2f}'.format(*D['pairs'][m+'-SUP']['ci']) for m in MODELS[1:]]), ('以序列為單位，群聚 t', ['']+['{:.2f} – {:.2f}'.format(*D['pairs'][m+'-SUP']['cl_ci']).replace('-', '−') for m in MODELS[1:]]), ('去掉 2016–17 序列', ['0'] + [f"{D['pairs'][m+'-SUP']['loo'][7]:.2f}".replace('-', '−') for m in MODELS[1:]])]
display(HTML('<table><thead><tr><th>項目</th>' + ''.join(f'<th>{m}</th>' for m in MODELS) + '</tr></thead><tbody>' + ''.join(f'<tr><td>{a}</td>' + ''.join(f'<td>{x}</td>' for x in b) + '</tr>' for a, b in rows) + '</tbody></table>'))
```

可以說的話有四句。

1. 四個模型的總數都偏低，用 Poisson 判斷不一致，用歷史變異數的負二項則沒有被拒絕。ETAS 少報的顆數約四成來自沒有計算後代。
2. 位置方面，SUP 與 PPE 在獨立假設下不一致；把同序列的地震合併以後，資料少到無法拒絕任何一個。
3. 逐事件平均，三個模型都比 SUP 好，但優勢集中在 2016–17 年的一個序列。以序列為單位，沒有一個差異能和零分開。
4. 這些結果適用於義大利、2012–2021 年、三個月窗、M≥5、第一代近似的 ETAS。

不能說的是「EEPAS 通過檢驗，所以正確」、「ETAS 與 EEPAS 沒有顯著差異，所以一樣好」，或「ETAS 最好，所以十年預報也該用它」。

### 和 Biondini 等（2023）並列

論文檢驗七個模型，本站的四份預報採用其中四個的參數，所以三個月窗的總數可以直接核對。

| 模型 | 論文三個月窗期望數 | 本站 |
|---|---|---|
| SUP | 12.27 | 12.25 |
| PPE | 14.03 | 14.01 |
| ETAS-SUP | 8.36 | 7.50 |
| EEPAS-NW | 14.41 | 14.44 |

三個模型差不到 0.3%，ETAS 差一成。後者的原因還沒有逐項查明，可能來自歷史目錄、空間積分與近似方式的差別，所以本站的 ETAS 不能當成論文 ETAS 的重現。論文的目標是 27 顆，本站是 25 顆，因為規模資料的版本不同，門檻旁邊的地震有進有出（{doc}`第 1 頁 <p01_forecast_experiment>` 1.16 節）；論文用二元 cL、S 與每活躍箱的資訊增益，本站以 Poisson 版為主，數值不能逐項相減。結論的方向可以比較。
%! eq(D['totals']['SUP'],12.25,2) and max(abs(12.249/12.27-1),abs(14.010/14.03-1),abs(14.437/14.41-1))<.003 and eq(1-7.502/8.36,.10,2)

論文發現，三個月窗以 ETAS 最好；六個月以上，EEPAS 較好。以主震加餘震為目標時，兩個 EEPAS 版本對 SUP 的區間在五種窗長都高於零（論文圖 8）；論文指出，它們作為最佳模型的優勢只在五年與十年窗達到顯著。只看九顆主震時，排名的趨勢相同，但**任何窗長都不顯著**。作者也提醒目標太少，結論要保留。所有模型的期望數都低於實際顆數；用負二項時（全部目標的變異數 67.76，只取主震時 35.94），全部沒有被拒絕，和 10.4 節一致。

本站三個月窗的點估計也是 ETAS 最高，與論文同向。本站沒有做更長的窗，因此不能支持或反對「EEPAS 在長窗較好」。把 40 個三個月窗加總，也不能代替論文的十年窗：論文的十年預報在期初一次發布，看不到期間的任何地震。

{doc}`第 9 頁 <p09_model_comparison>`已經把這些模型的假設與行為並排比較，{doc}`第 11 頁 <p11_ensembles_research>`接著把它們混合起來，並討論混合的檢驗與決策用途。

## 10.21 換一個看得出優勢的考場

前面的考試對模型並不公平。25 顆目標、10 個序列，功效本來就低；ETAS 只准三個月更新一次，還少算後代。沒有顯著，有一部分是考試的問題。所以這一節重新設計實驗，讓每個模型在它的機制該發揮的場合受檢。

### 改考場，不改評分標準

重新設計有一條界線。可以增加資料、換成合適的時間尺度、把判準寫得更清楚；不能試過很多設定，再只報告贏的那一個。本節的作法是把規格與判準先寫成檔案、存進版本紀錄，然後才計算。

目標降到 M≥4.0，最終期就有 276 顆、95 個序列。參數先用 1990–2003 年估計，在 2004–2011 年驗證；再用 1990–2011 年重估，對 2012–2021 年算一次。判定「優勢確立」要同時滿足三件事：兩段時期同號；最終期以曆季為區塊的 95% 區間不含 0；去掉最大的序列後仍為正。2012–2021 年的地震在本站早已看過，所以這仍是回溯評估。

比較三個主場：

- **A，短期**：每天更新、含全部世代的 ETAS，對不隨時間改變的平滑地震圖 SVP。
- **B，中長期**：EEPAS 對 PPE，每年發報一次，兩者都用 M≥4.0 重新估計。
- **C，混合**：ETAS、EEPAS、PPE 的加權平均，對單獨的 ETAS；權重只由 2004–2011 年決定。

看完驗證期後，在計算最終期以前修訂過一次。B 的 M≥4.0 目標裡餘震太多，PPE 的平滑距離縮到 2.8 公里，EEPAS 也有參數貼在邊界，兩個長期模型都在擬合餘震。Rhoades（2007）在南加州降低目標門檻時，也遇過參數去遷就餘震的情形。因此增加 **B2**：目標改成「新序列的第一顆」，也就是之前 90 天、50 公里內沒有 M≥4.0。這個條件發報時就能判斷，不需要未來的資料。原來的 B 保留。

### 結果

| 比較（主要指標） | 驗證期每顆增益 | 最終期每顆增益 | 優勢確立 |
|---|---|---|---|
| A：ETAS 對 SVP | 1.70 [0.38, 3.01] | 2.22 [0.54, 3.33] | 是 |
| B：EEPAS 對 PPE | 0.06 [−0.24, 0.55] | −0.02 [−0.28, 0.47] | 否 |
| B2：同上，只看新序列 | 0.09 [0.00, 0.20] | −0.05 [−0.19, 0.09] | 否 |
| C：混合對 ETAS | 0.00（樣本內） | −0.02 [−0.04, 0.02] | 否 |

%! (lambda H: all(all(eq(u,w,2) for u,w in zip([z['I']]+z['quarter'],v)) for z,v in [(H['holdout']['A']['4.0'],[1.70,.38,3.01]),(H['final']['A']['4.0'],[2.22,.54,3.33]),(H['holdout']['B']['1 年']['4.0'],[.06,-.24,.55]),(H['final']['B']['1 年']['4.0'],[-.02,-.28,.47]),(H['holdout_new']['B2']['1 年']['4.0'],[.09,.00,.20]),(H['final_new']['B2']['1 年']['4.0'],[-.05,-.19,.09]),(H['final']['C']['4.0'],[-.02,-.04,.02])]))(D['home']) and D['home']['final']['N']==276 and D['home']['final']['n_seq']==95 and eq(D['home']['fit']['2004']['ppe']['d'],2.8,1)

**ETAS 的短期優勢很清楚。** 最終期每顆 2.22，換成率是 $e^{2.22}=9.2$ 倍；四個比較一起做 Holm 校正，p 值約 0.0004（20,000 次重抽，下限設為 0.0001）。去掉有 109 顆目標的最大序列，增益仍有 1.67，也就是 5.3 倍。改用 M≥4.5 與 M≥5.0 的子集，增益是 2.39 與 2.76，方向一致。最值得注意的是 M≥5.0：同樣是那 25 顆地震，10.12 節每季更新時以序列為單位看不出差異，這裡的序列區塊區間是 0.68 到 4.66，不再包含 0。兩次考試不只更新頻率不同：這裡還計入全部世代、重新估計參數，參考模型也由 SUP 換成 SVP，所以進步不能全算在每日更新上。

也要說出它的弱點。M≥4.0 以序列為區塊的區間是 −0.13 到 3.35，下界略低於 0，因為最大的序列占了四成目標；這是事前規定的輔助指標，不影響判定，但表示優勢的**大小**仍不確定。
%! (lambda f: eq(np.exp(f['4.0']['I']),9.2,1) and f['4.0']['p']==1e-4 and eq(f['4.0']['drop_big'],1.67,2) and eq(np.exp(f['4.0']['drop_big']),5.3,1) and f['4.0']['n_big']==109 and eq(f['4.5']['I'],2.39,2) and eq(f['5.0']['I'],2.76,2) and eq(f['5.0']['seq'][0],.68,2) and eq(f['5.0']['seq'][1],4.66,2) and eq(f['4.0']['seq'][0],-.13,2) and eq(f['4.0']['seq'][1],3.35,2))(D['home']['final']['A'])

```{pycell}
H = D['home']; fig = make_subplots(1, 2, subplot_titles=('驗證期 2004–2011（122 顆）', '最終期 2012–2021（276 顆）'), horizontal_spacing=.1)
for c, (k, y0) in enumerate((('holdout', 2004), ('final', 2012)), 1):
    for key, z, col in (('ETAS 對平滑地震圖', H[k]['A']['4.0'], COL['ETAS']), ('EEPAS 對 PPE（1 年窗）', H[k]['B']['1 年']['4.0'], COL['EEPAS'])):
        fig.add_scatter(x=y0+(np.arange(len(z['cum']))+1)/4, y=z['cum'], name=key, line=dict(color=col, shape='hv'), showlegend=c == 1, row=1, col=c)
    fig.add_hline(y=0, line_color=GRAY, line_dash='dash', row=1, col=c)
fig.update_xaxes(title_text='年'); fig.update_yaxes(title_text='累積對數分數差', col=1)
apply_layout(fig, title='優勢在什麼時候累積（M≥4.0，往上表示前者較好）', height=430, legend=dict(orientation='h', y=-.22)); fig
```

圖上的橘線在大序列期間跳升，平靜時緩慢變動。這就是叢集模型的價值所在：它在最需要資訊的那幾週贏得最多。

**EEPAS 的結果說明為什麼要留一段最終期。** B2 在驗證期的區間剛好不含 0，而且窗越長增益越大（3 個月 0.08、1 年 0.09、5 年 0.12），和中長期前兆的想法完全吻合。如果停在這裡，我們會寫下一個漂亮而錯誤的結論；到了最終期，三種窗長的增益都略低於 0。
%! (lambda h,f: eq(h['3 個月']['4.0']['I'],.08,2) and eq(h['1 年']['4.0']['I'],.09,2) and eq(h['5 年']['4.0']['I'],.12,2) and all(f[k]['4.0']['I']<0 for k in f))(D['home']['holdout_new']['B2'],D['home']['final_new']['B2'])

這也不等於 EEPAS 沒有用。這裡為了增加顆數，把它的目標降到規模 4，前兆就要靠規模 3 左右的小地震，參數又貼到邊界，離它最擅長的大地震很遠。已發表的結果正好指出這一點。日本本土的研究（Rhoades 2011）目標更多，EEPAS 對 PPE 的機率增益隨目標規模上升：M4 級 1.27 倍（1,040 顆）、M4.5 級 1.52 倍、M5 以上 **2.77 倍**（148 顆）。M4 級的優勢本來就小，義大利的 95 顆新序列很難看得出來。

EEPAS 真正的主場是規模 5 以上、範圍夠大的區域。證據有三項：上述日本結果（擬合資料上的增益，以 AIC 扣除參數）；加州與關東約十年的測試期，等權版每顆目標比 PPE 多 0.71 與 0.23（{doc}`第 8 頁 <p08_psi_eepas>` 8.14 節）；以及本站 M≥5 的 Molchan 圖，以 PPE 為參考時面積是 0.78，去掉最大的序列仍是 0.78。本站 M≥5 每顆 0.30 的增益方向相同，只是顆數還不夠確認。

混合模型的權重是 ETAS 0.905、EEPAS 0.095、PPE 0，它沒有勝過單獨的 ETAS，但對 EEPAS、PPE 與 SVP 的增益是 2.18、2.37 與 2.20。在每日更新的 M≥4.0 預報裡，資訊幾乎都來自 ETAS。
%! np.round(D['home']['holdout']['weights'],3).tolist()==[.905,.095,.0] and all(eq(D['home']['final']['C2'][k]['4.0']['I'],v,2) for k,v in (('EEPAS',2.18),('PPE',2.37),('SVP',2.20)))

### 可以怎麼寫進論文

「每天更新、含全部世代的 ETAS，在 2004–2011 與 2012–2021 兩段沒有參與估計的時期，對 M≥4.0 的每顆增益是 1.70 與 2.22，優於平滑地震圖。」這句話有設計、有兩段時期、有數字。後面要接著交代：評估是回溯的，以序列為單位時不確定性更大，而且同時做了另外三個比較，沒有一個確立。**把沒有成功的比較一起寫出來，成功的那一個才有說服力。**

設計自己的實驗時，可以照同樣的次序增加功效：先降低目標門檻增加序列數，再選模型機制該起作用的時間尺度，然後挑一個夠強的參考模型，最後固定判準、保留一段資料。近似處也要記下來：這裡的 ETAS 讓後代落在與直接子代相同的格子分布，EEPAS 與 PPE 在混合中每 30 天更新一次。

## 10.22 選擇指南與報告清單

### 從結果的組合找原因

單看一個 $q$ 很難知道模型哪裡錯。把檢驗並排，組合本身就有診斷價值。

| 看到的組合 | 優先懷疑 | 下一步 |
|---|---|---|
| Poisson N 拒絕，負二項 N 不拒絕 | 計數的波動假設，或總率略低 | 逐窗看是否只有少數窗出界 |
| N 正常，S 拒絕 | 空間分配，或同序列的重複 | 比較二元 S 與合併序列後的結果 |
| S 拒絕，cL 不拒絕 | 訊號被規模箱稀釋 | 合併規模箱再算一次 |
| S、M 都正常，cL 拒絕 | 位置與規模的搭配 | 分區畫規模分布 |
| L 拒絕，cL 不拒絕 | 總數 | 回頭看 N 檢定 |

本站的 SUP 同時符合第一、三、五列：總量偏低、空間均勻的假設錯誤，而 cL 沒有把後者揭露出來。ETAS 符合第一列與第五列，加上已知的後代遺漏，優先要修的是總量，空間分配沒有發現問題。這種並排讀法有實證上的理由。Bayona 等（2022）由 HKJ 模型（加州的平滑地震模型）模擬上千次，計算各檢驗分位數之間的相關，N 與 S 是 0.01，N 與 cL 是 0.03，S 與 cL 卻有 0.86。數量和形狀提供兩份不同的資訊，S 與 cL 則高度重複，兩個都拒絕時不應算成兩份獨立證據。

表格給的是檢查的次序，無法代替檢查；同一個組合也可能由好幾種原因共同造成。

### 選哪一種檢驗

| 想回答的問題 | 建議 | 附帶報告 |
|---|---|---|
| 總數合理嗎 | N 檢定，Poisson 與負二項並列 | 變異數的來源與敏感度 |
| 位置合理嗎 | 逐窗 S，二元 S，合併序列後再做一次 | 格子大小、功效 |
| 規模比例合理嗎 | M | 目標顆數；模型是否共用同一個 GR |
| 哪個模型較好 | IGPE 與區間，逐事件圖，留一序列 | 參考模型、總量與形狀的分解 |
| 差異可靠嗎 | 以序列為單位的群聚 t 或 bootstrap，Diebold–Mariano 檢定 | 序列規則、序列數、多重比較 |

另外三種情況要換工具。

| 情況 | 建議 | 理由 |
|---|---|---|
| 短窗、餘震很多 | 模擬目錄檢驗 | 獨立 Poisson 明顯不成立 |
| 有零率箱 | 事前混入底率，附 Brier | 對數分數為負無限大 |
| 目標極少 | 只報估計與區間，另以較低門檻檢查校準 | 顯著檢定的功效太低 |

### 論文裡的檢查清單

報告檢驗結果時，逐項確認：

- 預報：區域、格子、規模範圍與分箱、窗長、發布次數、資料截止時間；率是否在窗內更新；是否包含窗內的後代。
- 目標：總顆數、活躍箱數、獨立序列數，以及序列的定義規則與敏感度。
- 每個檢驗：虛無假設的全部內容、固定與模擬的量、單尾或雙尾、水準、模擬次數與亂數種子、軟體版本。
- 滾動預報：逐窗評分，或說明為什麼可以加總。
- 比較：參考模型、IGPE、區間、逐事件圖、最大序列的影響。
- 多重性：總共做了幾個比較，用什麼校正；哪些決定是看過資料才做的。
- 功效：以這些目標能偵測多大的差異。
- 文字：寫「在這些假設下沒有被拒絕」，不寫「通過」或「正確」；區分前瞻、擬前瞻與回溯。
- 重現：預報陣列、目標目錄、程式與零率的處理方式。

### 對照表與速查

| 檢驗 | 對叢集的反應 | 容易誤讀的地方 |
|---|---|---|
| N（Poisson） | 太常拒絕 | 總數接近不等於逐窗校準 |
| N（負二項） | 已部分納入 | 變異數取得大，幾乎不會拒絕 |
| S | 同格重複被重罰 | 格子變細會失去功效 |
| 二元 S | 較不敏感 | 均勻模型永遠不被拒絕 |
| T、W | 標準誤太小 | 顯著來自少數序列 |

| 量 | 式子 | 提醒 |
|---|---|---|
| N 的尾端 | $\delta_1=P(N\ge N_{\rm obs})$，$\delta_2=P(N\le N_{\rm obs})$ | $\delta_1$ 小是低估 |
| 負二項 | $\tau=\Lambda^2/(v-\Lambda)$，$\nu=\Lambda/v$ | $v$ 事先決定 |
| 條件分布 | $n!\prod_b(\pi_b^{\omega_b}/\omega_b!)$ | 總量消去 |
| IGPE | $\bar x-(\Lambda_A-\Lambda_B)/N$ | 不需要 Poisson |
| 群聚標準誤 | $\frac1N\sqrt{\frac{G}{G-1}\sum u_g^2}$ | $G$ 小時仍偏小 |
| 所需顆數 | $[2.8\,s/I]^2$ | 指獨立目標 |

## 參考資料與延伸閱讀

建議先讀 Zechar 的入門，再讀 Biondini 等的應用，最後看 Khawaja 與 Brehmer 對方法的檢討。

- Zechar（2010），[Evaluating earthquake predictions and earthquake forecasts: a guide for students and new researchers](https://www.corssa.org/en/articles/theme_6/)，CORSSA。免費全文。N、M、S、L 檢驗的入門，附清楚的步驟。
- [pyCSEP 理論說明](https://docs.cseptesting.org/getting_started/theory.html)。免費。格箱與模擬目錄兩類檢驗的公式，和函式名稱直接對應。
- Rhoades 等（2011），[Efficient testing of earthquake forecasting models](https://doi.org/10.2478/s11600-011-0013-5)，*Acta Geophysica* 59(4), 728–747。T 檢定、W 檢定與每事件資訊增益的出處。
- Biondini、Rhoades 與 Gasperini（2023），[Application of the EEPAS earthquake forecasting model to Italy](https://doi.org/10.1093/gji/ggad123)。[免費機構典藏](https://www.earth-prints.org/handle/2122/17084)。七個模型、三個月到十年的多種窗長，第 10.20 節的對照來源。
- Bayona 等（2022），[Prospective evaluation of multiplicative hybrid earthquake forecasting models in California](https://doi.org/10.1093/gji/ggac018)。免費全文。二元檢驗的動機與公式，也是回溯優勢消失的例子。
- Bayona 等（2023），[Are Regionally Calibrated Seismicity Models More Informative than Global Models?](https://doi.org/10.1785/0320230006)。免費全文。同一個模型在加州、紐西蘭、義大利的名次不同。
- Khawaja 等（2023），[Statistical power of spatial earthquake forecast tests](https://doi.org/10.1093/gji/ggad030)。[免費典藏](https://gfzpublic.gfz.de/pubman/item/item_5015770_1)。格子大小與 S 檢定功效。
- Savran 等（2022），[pyCSEP: A Python Toolkit for Earthquake Forecast Developers](https://doi.org/10.1785/0220220033)。軟體論文，說明模擬目錄檢驗如何放寬 Poisson 假設。
- Serafini 等（2022），[Ranking earthquake forecasts using proper scoring rules](https://doi.org/10.1093/gji/ggac124)。低機率事件的適當評分。
- Graham 等（2024），[New Features in the pyCSEP Toolkit for Earthquake Forecast Development and Evaluation](https://doi.org/10.1785/0220240197)。Brier、ROC 與 Molchan 圖。
- Brehmer 等（2025），[Comparative evaluation of earthquake forecasting models: An application to Italy](https://doi.org/10.1785/0220240209)。[免費預印本](https://arxiv.org/abs/2405.10712)。T 檢定的問題與 Diebold–Mariano 替代方案。
- Dimitriadis、Gneiting 與 Jordan（2021），[Stable reliability diagrams for probabilistic classifiers](https://doi.org/10.1073/pnas.2016191118)。以保序迴歸畫可靠度圖。
- Gneiting 與 Raftery（2007），[Strictly proper scoring rules, prediction, and estimation](https://doi.org/10.1198/016214506000001437)。適當評分的標準文獻。
