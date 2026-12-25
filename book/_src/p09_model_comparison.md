# 9. 模型總比較：每個模型為什麼存在，各自擅長什麼

義大利某處剛發生一顆 M4。未來五十年，它會讓測試區多出幾顆 M≥5？ETAS 的答案是 0.016 顆，其中四分之一集中在第一週。EEPAS 的答案是 0.026 顆，前十年幾乎沒有，貢獻落在第十年以後。同一顆地震，兩個模型都說它有影響，總量也差不多，時間卻差了三個數量級。
%! (lambda h: eq(h['ETAS'][1][7],.016,3) and eq(h['EEPAS'][1][7],.026,3) and .24<h['ETAS'][1][1]/h['ETAS'][1][7]<.26 and h['EEPAS'][1][6]/h['EEPAS'][1][7]<.01)(D['horizon'])

這就是本頁的主題。前八頁一次介紹一個模型，這裡把它們放在一起，回答三個問題：每個模型是為了補上前一個的什麼缺口；面對同一顆地震、同一段歷史，它們的反應差在哪裡；你手上的問題該用哪一個。公式的推導在各模型自己的頁面，評分方法在{doc}`第 10 頁 <p10_testing>`。

先給結論。**每個模型都有自己的主場。** ETAS 擅長地震發生後的幾小時到幾個月；EEPAS 把十年以前的中小地震變成今天的長期訊息；PPE 用不到一百顆大地震就畫出一張穩定的危險地圖；SUP 只有一個數字，卻是所有增益的起算點。它們回答的問題不同，所以比「哪個模型最好」更有用的問法是「這個問題是誰的主場」。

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
import gdms_toolkit
from gdms_toolkit.viz import ACCENT, PALETTE, QUAKE_COLOR, apply_layout, show_diagram
D = json.loads((Path(gdms_toolkit.__file__).resolve().parents[1]/'book/_data/p09.json').read_text())
MODELS = ('SUP', 'PPE', 'ETAS', 'EEPAS'); COL = dict(SUP='#7b8794', PPE=PALETTE[2], ETAS=PALETTE[1], EEPAS=ACCENT); GRAY = '#7b8794'; YR = 365.25
```

## 9.1 同一個骨架，填進不同的零件

所有模型都在寫同一個東西：給定歷史 $H_t$，下一刻在 $(x,y)$ 發生規模 $m$ 地震的率。寫成一個共同的樣子：

$$
\lambda(t,x,y,m\mid H_t)=\underbrace{\lambda_0(t,x,y,m)}_{\text{background}}
+\sum_{i:\,t_i<t-\tau_d} \underbrace{w(m_i)}_{\text{productivity}}\;
\underbrace{f(t-t_i\mid m_i)}_{\text{time}}\;
\underbrace{h(x-x_i,y-y_i\mid m_i)}_{\text{space}}\;
\underbrace{g(m\mid m_i)}_{\text{magnitude}} .
$$

$w$ 是產能係數，$f$ 決定何時出現，$h$ 決定出現在哪裡，$g$ 決定多大。只有當 $f$、$h$、$g$ 都正規化到積分為 1 時，$w$ 才直接等於「一顆地震總共帶來幾顆」；ETAS 的 Omori 核（餘震率隨時間下降的那條曲線）習慣上不正規化，要再乘上它的積分（9.5 節）。EEPAS 的 $g$ 這裡已除以門檻補償（補回收不到的小震貢獻，8.8 節） $\Delta(m)$。$\tau_d$ 是資料延遲：PPE 與 EEPAS 等 50 天，ETAS 不等。每個模型只是替這五格選了不同的函數。這裡的 $f$、$h$、$g$ 依序是時間、空間、規模；第 6 頁依 ETAS 文獻寫成 $g$、$f$、$s$。

| | 背景 $\lambda_0$ | 產能 $w$ | 時間 $f$ |
|---|---|---|---|
| SUP | 常數 | 0 | — |
| SVP | 平滑地震圖 | 0 | — |
| PPE | 極小的常數 $s$ | $a(m_i-m_T)$，只有 M≥5 | $1/(t-t_0)$，與 $t_i$ 無關 |
| ETAS | $\nu\times$ 背景圖 | $Ke^{\alpha(m_i-m_c)}$ | Omori，冪次衰減 |
| EEPAS | $\mu_E\times$ PPE | $\eta$，等權版各規模相同 | 對數常態，數年到百年 |

| | 空間 $h$ | 規模 $g$ | 來源規模 |
|---|---|---|---|
| SUP | 均勻 | GR | — |
| SVP | Gaussian，$\sigma$ 約 10 公里 | GR | M≥2.5，只用一次 |
| PPE | Cauchy，$d=30$ 公里 | GR | M≥5 |
| ETAS | 冪次，核心隨規模放大 | GR，與 $m_i$ 無關 | M≥2.5 |
| EEPAS | Gaussian，寬度隨規模放大 | 常態，中心在 $m_i+1.22$ | M≥2.5 |

表裡最值得看的是最後一欄的 $g$。前四個模型的規模分布都和來源無關：一顆 M3 與一顆 M6 觸發出的地震，大小比例相同。只有 EEPAS 讓「多大的地震」帶有「接下來會多大」的訊息。這是它和其他模型在結構上最深的差別，也是「依尺度」三個字的意思。

```{pycell}
show_diagram('d20_model_family', caption='四個基本模型與混合：線的方向表示資訊怎麼傳遞。')
```

本頁會用到幾個不同的規模門檻，先分清楚：$m_c=2.5$ 是 ETAS 的參考規模，$m_0=2.45$ 是 EEPAS 來源的下限（取整後同樣是 M≥2.5），$m_T=5$ 是預報目標的門檻，也剛好是 PPE 權重的參考規模。

## 9.2 動機鏈一：從常數走到觸發

一個模型若說不清楚自己補了什麼缺口，就沒有存在的必要。這一節與下一節把各頁的動機接成兩條線。

**SUP：先要有一個零點。** 27 顆學習期目標、33 萬平方公里、22 年，除出一個率，就能發出預報。它的假設是每個地方、每個時刻都一樣。這顯然不對，但任何模型都應該先證明自己比它好。失敗的地方是空間：地震明顯集中在亞平寧山脈與東阿爾卑斯。

**SVP：地震會在老地方發生。** 把一萬多顆小地震抹成一張圖，問題變成「抹多寬」。它只多一個參數，就抓住大部分的空間差異。代價是圖被少數大餘震區主導，而且畫好以後不再變動。

**PPE：大地震附近比較危險，而且要更新。** Jackson 與 Kagan（1999）的想法是只看大地震，用很寬的核。新的大震滿 50 天，地圖就改。代價是它看不見規模 5 以下的地震，更新時也只是在震央附近抬高一塊，不管那顆地震是昨天還是三十年前發生的。

**Omori 與 R–J：大震之後，率是有曲線的。** Amatrice 之後五週，PPE 毫無反應，實際的率卻高了幾個數量級。R–J（Reasenberg–Jones 模型）把 Omori 律（餘震大約以 $1/t$ 減少）與 GR 律（規模越大數量越少）相乘，主震當下就能給出機率。失敗的地方是它要先指定「誰是主震」，序列中若再來一顆更大的，就得重新開始。

**STEP：每顆地震都給一條曲線。** 它替每顆事件算一條 R–J，再以每格的最大值合成地圖，不必事先指定主震。代價是取最大值而非相加，失去了「總率等於各來源貢獻之和」的分支結構（每顆地震各自帶出後代，像家族樹）：仍然可以替它算概似、評分，但不能說某顆地震平均帶來幾顆獨立的後代，也不能直接用分支過程模擬。

**ETAS：取消主震與餘震的分別。** 每顆地震都依同一條規則觸發後代，後代再觸發後代。概似、模擬、診斷全部有了共同的基礎。它解釋不了的，是大地震**之前**可能存在的長期升高：在 ETAS 裡，前震只是剛好觸發出一顆更大的後代。

每一步都用一個新的假設換取一個能力。後面的模型沒有取代前面的：SVP 成為 ETAS 的背景，R–J 仍是大震後第一個小時最實用的工具。

## 9.3 動機鏈二：從尺度走到前兆

另一條線從不同的觀察出發。Evison 與 Rhoades 整理大地震之前的目錄，發現小地震的率與規模常在幾年到幾十年前一起升高。以前兆期間最大三顆的平均規模為自變數，主震規模、前兆時間的對數、前兆面積的對數，都近似落在一條直線上，散布不小。這就是 Ψ 現象（{doc}`第 8 頁 <p08_psi_eepas>`）。

**Ψ：看見現象，但不能預報。** 它要等大地震發生，才能回頭辨識前兆從哪裡開始。

**EEPAS：放棄辨識。** 既然事前不知道哪一群小震是前兆，就讓每顆地震都依尺度關係預告一點更大的地震，再把貢獻加起來。它因此能寫成點過程、能算概似、能發報。代價是把真正的前兆與無關的地震一起算進去，靠數量取勝。

**EAS：目標裡混了餘震。** EEPAS 的構想針對主震，實際的目標目錄卻有餘震。EAS 把未來主震的餘震也算進去，讓前兆參數不必去遷就它們。

**混合：兩條線合流。** ETAS 看的是「剛才發生了什麼」，EEPAS 看的是「這幾十年累積了什麼」。兩者用到同一份目錄的不同部分，直覺上可以互補。Rhoades 與 Gerstenberger（2009）把 STEP 與 EEPAS 加權平均，在加州得到比單一模型更高的分數：最佳組合是 0.58 份 STEP 加 0.42 份 EEPAS，相對 STEP 的平均機率增益是 2.72 倍，相對 EEPAS 也超過 2 倍。只多一個權重參數，就換到這樣的進步。這是擬合資料上的成績，但足以說明兩種時間尺度真的能互補。互補有多少，取決於預報窗長與目標規模，{doc}`第 11 頁 <p11_ensembles_research>`會算給你看。

| 步驟 | 前者解釋不了什麼 | 新增的假設 | 付出的代價 |
|---|---|---|---|
| SUP → SVP | 空間集中 | 小地震指出大地震的位置 | 帶寬要選，餘震區過重 |
| SVP → PPE | 不更新 | 大震附近長期較危險 | 看不見中小地震 |
| PPE → R–J | 幾天內的暴增 | Omori、產能、GR 可以相乘 | 要指定主震 |
| R–J → ETAS | 多個主震、二次餘震 | 所有地震同一套規則 | 長窗需要模擬，參數互相代替 |
| 尺度關係 → EEPAS | 只能事後辨識 | 每顆地震都是前兆 | 需要很長的目錄 |
| ETAS＋EEPAS → 混合 | 各看一段時間尺度 | 率可以加權平均 | 權重要另外的資料來估 |

## 9.4 時間：同一顆地震，何時產生影響

把一顆來源放在 Amatrice 的震央，只改變它的規模，追蹤它讓測試區 M≥5 的率增加多少。ETAS 的時間反應含全部世代；空間則簡化為每一代落在測試區內的比例都和第一代相同（M6 是 0.99），沒有計入後代往外擴散。參數都來自 Biondini 等（2023）表 3，沒有重新估計。

```{pycell}
R = D['resp']; t = np.array(R['tau'])/YR; fig = make_subplots(1, 3, subplot_titles=('來源 M4', '來源 M5', '來源 M6'), shared_yaxes=True, horizontal_spacing=.03)
for c, i in enumerate((1, 2, 3), 1):
    for k, m in (('ETAS', 'ETAS'), ('EEPAS', 'EEPAS'), ('PPE', 'PPE')):
        y = np.array(R['rate'][k][i])*YR; y[y < 1e-9] = np.nan
        if np.isfinite(y).any(): fig.add_scatter(x=t, y=y, name=m, line=dict(color=COL[m]), legendgroup=m, showlegend=c == 3, row=1, col=c)
fig.update_xaxes(type='log', range=[-5, 2], tickvals=[1/365.25/24, 1/365.25, 1/12, 1, 10], ticktext=['1 時', '1 天', '1 月', '1 年', '10 年'], tickangle=0); fig.update_yaxes(type='log', range=[-7, 3.2], tickvals=[1e-6, 1e-4, 1e-2, 1, 100], ticktext=['10⁻⁶', '10⁻⁴', '0.01', '1', '100']); fig.update_yaxes(title_text='每年增加的 M≥5 顆數', col=1)
apply_layout(fig, title='一顆地震的影響，隨時間怎麼變', height=430, legend=dict(orientation='h', y=-.2)); fig
```

三條線的形狀完全不同。

**ETAS 從第一秒開始下降。** 沒有等待，沒有高峰。橫軸是對數，這條線仍然幾乎筆直，因為超過 $c$（這裡約 6 分鐘）之後，Omori 就是冪次律，看不到特徵時間。

**EEPAS 有一個高峰，位置由來源規模決定。** 對數常態的高峰略早於中位數，這組參數下早約一成。中位等待是 $10^{a_T+b_Tm_i}$ 天。M4 是 $10^{2.55+1.4}=10^{3.95}=8{,}913$ 天，約 24 年；M5 是 55 年；M6 是 122 年，已經超過本站目錄的長度。
%! eq(10**3.95,8913,0) and '24.4 年' in out('p09_response_scipy') and '54.6 年' in out('p09_response_scipy') and '122.3 年' in out('p09_response_scipy')

**PPE 沒有峰，衰減也極慢。** 時間項 $1/(t-t_0)$ 從 1960 年算起，和這顆來源發生多久無關。滿 50 天後，它在地圖上占一個固定的位置，十年只降低約 15%。
%! eq(20690/(20690+3652.5),.85,2)
M4 圖上沒有 PPE，因為它看不見 M<5；M5.0 的權重 $a(m_i-5)$ 剛好為零，也沒有。

ETAS 與 EEPAS 在哪裡交會？對 M4 來源，約第 11 年以後 EEPAS 的率超過 ETAS，一直到第 51 年；高峰附近是 ETAS 的 11 倍。M5 來源約是第 30 到 95 年。M6 來源在圖上的一百年內沒有交會，ETAS 的長尾巴始終較高。
%! (lambda r,t: all((lambda a,b: abs(t[np.flatnonzero(b>a)[0]]/365.25-lo)<.6 and abs(t[np.flatnonzero(b>a)[-1]]/365.25-hi)<.6)(np.array(r['rate']['ETAS'][i]),np.array(r['rate']['EEPAS'][i])) for i,lo,hi in [(1,11.5,51),(2,30,94)]) and (np.array(r['rate']['EEPAS'][3])<np.array(r['rate']['ETAS'][3])).all() and 10.8<np.max(np.array(r['rate']['EEPAS'][1]))/np.array(r['rate']['ETAS'][1])[np.argmax(r['rate']['EEPAS'][1])]<11.5)(D['resp'],np.array(D['resp']['tau']))

**中等地震在 EEPAS 裡特別有價值，大地震在 ETAS 裡特別有價值。** 這句話是兩個模型分工的核心。

## 9.5 手算：一顆 M4 與一顆 M6

用計算機核對上一張圖。只算直接貢獻，先不計後代，也不管落在測試區外的部分。

先認符號。ETAS：$K$ 是門檻規模的地震平均帶來幾顆，$\alpha$ 是規模越大帶來越多的速度，$c$ 與 $p$ 是 Omori 律的起始延遲與衰減快慢。EEPAS：$\eta$ 是每顆來源的份量，$\mu_E$ 是分給背景的比例，$a_M$ 是目標平均比來源大多少，$\sigma_M$ 是規模的散布，$a_T+b_Tm$ 是等待天數的對數中心。$\beta=b\ln10$，$b$ 是 GR 律的 b 值。

### ETAS：M6 的前七天

產能 $Ke^{\alpha(m-2.5)}=0.029\times e^{1.12\times3.5}=0.029\times50.40=1.4616$。Omori 積分

$$
\int_0^7(\tau+0.004)^{-1.042}\,\mathrm d\tau
=\frac{0.004^{-0.042}-7.004^{-0.042}}{0.042}
=\frac{1.2610-0.9215}{0.042}=8.083 .
$$

相乘得到 $11.81$ 顆 M≥2.5。其中 M5.0–7.5 的比例是 $10^{-1.084\times2.5}-10^{-1.084\times5}=0.001946$，所以是 $0.0230$ 顆 M≥5。
%! eq(np.exp(3.92),50.40,2) and eq(.029*np.exp(3.92),1.4616,4) and eq(.004**-.042,1.2610,4) and eq(7.004**-.042,.9215,4) and abs((.004**-.042-7.004**-.042)/.042-8.083)<.002 and '11.81' in out('p09_response_scipy') and eq(10**(-1.084*2.5)-10**(-1.084*5),.001946,6) and '0.022992' in out('p09_response')

### EEPAS：M4 的第十到五十年

產能 $\eta=(1-\mu_E)e^{-\beta(a_M+\beta\sigma_M^2/2)}$。$\beta=2.496$，括號內是 $1.22+0.078=1.298$，所以 $\eta=0.82\times e^{-3.240}=0.0321$。

時間核取兩個端點的標準分數。十年是 3,652.5 天，$\log_{10}=3.5626$，$z=(3.5626-3.95)/0.15=-2.583$；五十年是 $\log_{10}18262.5=4.2616$，$z=2.077$。中間的質量是 $0.9811-0.0049=0.9762$。

M4 來源期待的規模是 $4+1.22=5.22$，散布 0.25，落在 5.0–7.5 的質量（含門檻補償）是 0.811。三者相乘：$0.0321\times0.976\times0.811=0.0254$ 顆。
%! (lambda b: eq(b,2.496,3) and eq(b*.25**2/2,.078,3) and eq(b*(1.22+b*.25**2/2),3.240,3) and eq(.82*np.exp(-b*(1.22+b*.25**2/2)),.0321,4))(1.084*np.log(10)) and eq(np.log10(3652.5),3.5626,4) and eq((np.log10(3652.5)-3.95)/.15,-2.583,3) and eq((np.log10(18262.5)-3.95)/.15,2.077,3) and eq(norm.cdf(2.077),.9811,4) and eq(norm.cdf(-2.583),.0049,4) and eq(D['magmass'][1],.811,3) and '0.025417' in out('p09_response')

兩個數字幾乎相同：一顆 M6 在 ETAS 的前七天，約等於一顆 M4 在 EEPAS 的第十到五十年。差別在數量：M4 的個數是 M6 的 $10^{1.084\times2}\approx147$ 倍，所以把整份目錄加總後，EEPAS 的長期率並不小。
%! abs(10**(1.084*2)-147)<1

下面的程式把手算推廣到三種規模與三段時間；第二個分頁用 `scipy.stats` 的現成分布重寫，可以看出這些核都有熟悉的名字：Omori 是 Lomax 分布（尾巴很長的一種分布），ETAS 的 $r^2$ 也是 Lomax，EEPAS 的時間核是對數常態，距離是 Rayleigh。

@tabs 自己寫=p09_response; scipy.stats=p09_response_scipy

## 9.6 規模：誰在供應率

換一個角度。固定發報時刻（2016 年 9 月 30 日，Amatrice 之後五週），把下一窗的期望數依來源規模與來源年齡拆開。這裡只拆歷史地震的貢獻：ETAS 是第一代觸發項，EEPAS 是前兆項，兩者的背景都不算在內。

```{pycell}
S = D['share']; fig = make_subplots(1, 2, subplot_titles=('依來源規模', '依來源發生至今多久'), horizontal_spacing=.12)
for c, (a, b) in enumerate((('mag', 'bymag'), ('age', 'byage')), 1):
    for m in ('PPE', 'ETAS', 'EEPAS'): fig.add_bar(x=S[a], y=100*np.array(S[b][m]), name=m, marker_color=COL[m], showlegend=c == 1, legendgroup=m, row=1, col=c)
fig.update_yaxes(title_text='占觸發／前兆項的百分比', col=1); fig.update_xaxes(tickangle=-35)
apply_layout(fig, title='同一窗，三個模型各自聽誰的話', height=440, legend=dict(orientation='h', y=-.32)); fig
```

%! (lambda s: eq(s['bymag']['EEPAS'][2]+s['bymag']['EEPAS'][3],.82,2) and eq(s['byage']['EEPAS'][4]+s['byage']['EEPAS'][5],.84,2) and eq(sum(s['byage']['ETAS'][:3]),.74,2) and eq(s['bymag']['ETAS'][0],.45,2) and eq(s['byage']['PPE'][5]+s['byage']['PPE'][6],.56,2) and s['n_src']['PPE']==92 and s['half_n']['PPE']==18 and s['half_n']['ETAS']==460 and s['half_n']['EEPAS']==636)(D['share'])

三個模型用的是**同一份目錄的不同部分**。

- EEPAS 前兆項的 82% 來自 M3.5–4.4，84% 來自 10 到 40 年前的地震。
- ETAS 觸發項的 74% 來自最近一年；M2.5–2.9 供應 45%，靠的是數量。若把背景也算進去，最近一年約占這一窗全部期望數的一半。
- PPE 只用 92 顆權重大於零的大震，過半（56%）來自 20 年以前。

這張圖也說明各模型需要什麼資料。要用 EEPAS，得有長而穩定的 M3.5 以上目錄，四十年前的紀錄和今天一樣重要。要用 ETAS，最近幾個月的小地震必須完整，舊目錄差一點影響不大。要用 PPE，不需要完整的小震目錄，但大地震的位置、規模與時間要可靠。**目錄的哪一段品質最好，常常就決定了哪個模型可用。**

再看貢獻的集中程度。把來源依貢獻排序，累積到一半需要的顆數是 PPE 18、ETAS 460、EEPAS 636。PPE 的地圖取決於少數幾顆大震，換掉一顆的規模就看得出差別；EEPAS 靠數百顆地震分攤，單一紀錄的錯誤影響很小。

### 推導：為什麼是這些規模

圖上的規模分布可以用一行式子解釋。規模 $m$ 附近的來源供應多少率，等於「這個規模有幾顆」乘上「每顆貢獻多少」。

ETAS 的顆數依 GR 正比於 $e^{-\beta m}$，每顆的產能正比於 $e^{\alpha m}$，所以

$$
\text{supply}_{\rm ETAS}(m)\propto e^{-\beta m}\,e^{\alpha m}=e^{-(\beta-\alpha)m} .
$$

$\beta-\alpha=2.496-1.12=1.376$，規模每增加 0.5，供應量變成 $e^{-0.688}=0.50$ 倍。小地震靠數量取勝，這就是 M2.5–2.9 占 45% 的原因，也是 ETAS 離不開完整小震目錄的原因。實際的長條不會剛好減半，因為這一窗才剛經歷 Amatrice，大來源的占比暫時偏高。
%! eq(1.084*np.log(10)-1.12,1.376,3) and eq(np.exp(-.5*(1.084*np.log(10)-1.12)),.50,2)

由此也能看出 $\alpha$ 的意義。若 $\alpha=\beta$，指數為 0，每個規模級距供應一樣多；若 $\alpha>\beta$，最大的幾顆會主宰一切。

EEPAS 的顆數一樣依 GR 遞減，但每顆的產能 $\eta$ 相同，差別在能不能產生目標規模。來源 $m$ 期待的規模以 $m+a_M$ 為中心，要落在 $m_T=5$ 以上，大約需要

$$
m\gtrsim m_T-a_M=5-1.22=3.78 .
$$

比 3.78 小很多的來源，前兆地震到不了 M5；比它大很多的來源，數量太少。兩個因素相乘，在 3.8 附近形成一個峰，寬度主要由 $\sigma_M=0.25$ 決定；GR 的斜率把理想的峰定在約 3.85，實際目錄還會受來源的年齡與位置影響。所以**目標規模一改，EEPAS 聽的對象就跟著改**：預報 M≥6 時要看 M4.8 左右的地震，中位等待也拉長到 $10^{2.55+0.35\times4.78}$ 天，約 46 年。
%! eq(5-1.22,3.78,2) and eq(6-1.22,4.78,2) and eq(10**(2.55+.35*4.78)/365.25,46,0)

這個推導也能幫忙檢查程式：餵一份人工產生、時間夠長的 GR 目錄，EEPAS 的峰應該落在 $m_T-a_M$ 附近。差得很遠時，先查門檻補償與參考規模。實際目錄太短或集中在少數序列時，峰本來就可能移動。

## 9.7 空間：影響傳多遠

```{pycell}
r = D['radius']; fig = make_subplots(1, 2, subplot_titles=('來源 M4', '來源 M6'), shared_yaxes=True, horizontal_spacing=.05)
for c, m in enumerate(('4.0', '6.0'), 1):
    for k in ('ETAS', 'EEPAS'): fig.add_scatter(x=r['r'], y=r[k][m], name=k, line=dict(color=COL[k]), showlegend=c == 1, row=1, col=c)
    if c == 2: fig.add_scatter(x=r['r'], y=r['PPE'], name='PPE（除以 300 公里內的總量）', line=dict(color=COL['PPE'], dash='dash'), row=1, col=c)
fig.update_xaxes(type='log', title_text='半徑（公里）'); fig.update_yaxes(title_text='半徑內的貢獻比例', col=1)
apply_layout(fig, title='貢獻集中在多近', height=400, legend=dict(orientation='h', y=-.25)); fig
```

一半的貢獻落在多近？M4 來源，ETAS 是 2.5 公里，EEPAS 是 12.9 公里。M6 來源，ETAS 是 4.0 公里，EEPAS 是 42.7 公里。
%! 'M4 一半的貢獻落在：ETAS 2.5 km，EEPAS 12.9 km' in out('p09_response_scipy') and 'M6 一半的貢獻落在：ETAS 4.0 km，EEPAS 42.7 km' in out('p09_response_scipy') and all(eq(D['half'][m][i],v,1) for m,i,v in [('4.0',0,2.5),('4.0',1,12.9),('6.0',0,4.0),('6.0',1,42.7)])

ETAS 的核很尖，尾巴卻很長。它的 $r^2$ 是 Lomax 分布，指數只有 $q-1=0.5$，所以 100 公里以外仍有少量質量。EEPAS 是 Gaussian，核心寬但幾乎沒有尾巴。PPE 的 Cauchy 核尾巴更重：在全平面積分會發散，只能談某個區域內的量。

PPE 的這個性質有實際後果。它的核積分到測試區是 3.75，大於 1；所以 $a$ 不能讀成「每顆大震帶來幾顆」，換一個研究區，同一個 $a$ 的意義就變了。ETAS 與 EEPAS 的空間核在全平面積分為 1，產能才能用「顆」解讀（ETAS 還要乘上時間積分，見 9.1 節）。
%! eq(D['space_in_R']['PPE'][3],3.75,2)

M6 的 4 公里也提醒 ETAS 的一個弱點。M6 地震的破裂長度約 10 到 20 公里，餘震沿整個斷層面分布，把來源當成一個點，會把率過度集中在震央。大震後要做精細地圖時，應改用有限震源的核（把來源當成一段斷層，不當成一個點）。

## 9.8 同一段歷史，四張地圖

Amatrice 主震發生在 2016 年 8 月 24 日，也就是第 19 窗之內。比較主震前（7 月 1 日發報）與主震後（9 月 30 日發報）的兩張地圖。
%! D['map']['k']==[18,19] and D['window']['start'][18]=='2016-07-01' and D['window']['start'][19]=='2016-09-30'

```{pycell}
Mp = D['map']; fig = make_subplots(2, 4, subplot_titles=[f'{m}{s}' for s in ('，主震前', '，主震後') for m in MODELS], horizontal_spacing=.02, vertical_spacing=.08)
lo, hi = -5, -1
for j, m in enumerate(MODELS):
    for i in range(2):
        fig.add_scatter(x=Mp['x'], y=Mp['y'], mode='markers', marker=dict(symbol='square', size=6.5, color=np.log10(Mp[m][i]), cmin=lo, cmax=hi, colorscale='YlOrRd', showscale=i == 0 and j == 3, colorbar=dict(title='每格期望數', tickvals=[-5, -4, -3, -2, -1], ticktext=['10⁻⁵', '10⁻⁴', '0.001', '0.01', '0.1'], len=.9)), text=[f'{v:.2g}' for v in Mp[m][i]], hoverinfo='text', showlegend=False, row=i+1, col=j+1)
        fig.add_scatter(x=[Mp['src'][0]], y=[Mp['src'][1]], mode='markers', marker=dict(symbol='star', size=9, color=ACCENT), hoverinfo='skip', showlegend=False, row=i+1, col=j+1)
fig.update_xaxes(visible=False); fig.update_yaxes(visible=False)
for i in range(1, 9): fig.update_yaxes(scaleanchor=f"x{i if i > 1 else ''}", selector=dict(anchor=f"x{i if i > 1 else ''}"))
apply_layout(fig, title='三個月內 M≥5 的期望數（星號：Amatrice）', height=640); fig
```

震央所在格的期望數，SUP 兩張都是 0.0017，PPE 兩張都是 0.0058，EEPAS 是 0.0081，也幾乎不變。ETAS 從 0.0029 跳到 0.070，成為原來的 25 倍。接下來三個月，義大利中部發生了 Visso 與 Norcia 地震。
%! (lambda a: eq(a['SUP'][0],.0017,4) and all(eq(x,.0058,4) for x in a['PPE']) and all(eq(x,.0081,4) for x in a['EEPAS']) and eq(a['ETAS'][0],.0029,4) and eq(a['ETAS'][1],.070,3) and abs(a['ETAS'][1]/a['ETAS'][0]-25)<.7)(D['map']['at'])

兩件事同時成立。主震**後**，ETAS 是唯一看得見危險升高的模型。主震**前**，EEPAS 在這一格的率是 SUP 的 4.7 倍，也高於 PPE 與 ETAS，因為過去幾十年的中小地震已經把這裡標記出來。一個擅長「剛發生之後」，一個擅長「還沒發生之前」。
%! (lambda a: eq(a['EEPAS'][0]/a['SUP'][0],4.7,1) and a['EEPAS'][0]>a['PPE'][0]>a['ETAS'][0])(D['map']['at'])

單一格子的例子只能說明機制，不能證明模型比較好。全部格子與全部窗的評分在第 10 頁。

### 同一格的十年

把 Amatrice 所在的那一格單獨拿出來，看四個模型十年間怎麼改口。

```{pycell}
c = D['cellts']; fig = go.Figure()
for m in MODELS: fig.add_scatter(x=c['t'], y=c[m], name=m, line=dict(color=COL[m], shape='hv'))
fig.add_scatter(x=c['events'], y=[.2]*len(c['events']), mode='markers', name='M≥5 目標', marker=dict(symbol='star', size=10, color=QUAKE_COLOR), text=[f'M{v}' for v in c['mags']], hoverinfo='text')
fig.update_xaxes(title_text='發報時刻'); fig.update_yaxes(type='log', title_text='該格三個月期望數', range=[-3, -.5], tickvals=[.001, .003, .01, .03, .1, .3])
apply_layout(fig, title='同一格、同一批地震，四種記憶', height=420, legend=dict(orientation='h', y=-.22)); fig
```

這一格在十年間有 6 顆目標：Amatrice 主震與一小時內的 M5.5，以及 2017 年 1 月的 4 顆。四條線的個性一目了然。

- **SUP** 不為所動，每窗 0.0017。
- **PPE** 等 50 天期滿，在 2017 年初分兩步升到 0.0126，之後幾乎持平。它記得很久，但反應慢。
- **ETAS** 在 Amatrice 後的第一次發報跳到 0.070，2017 年初達到 0.092，接著依 Omori 下降，2021 年底回到 0.010。它反應快，也忘得快。
- **EEPAS** 從 0.0084 緩慢升到 0.0115。上升主要經由背景：2016 年的大震滿 50 天後進入 PPE，再乘上 $\mu_E=0.18$ 傳進來。同一批地震的前兆貢獻才剛開始，M4 的中位等待是 24 年，M6 超過一百年。
%! (lambda c: len(c['events'])==6 and eq(c['PPE'][21],.0126,4) and eq(c['ETAS'][19],.070,3) and eq(c['ETAS'][20],.092,3) and eq(c['ETAS'][39],.010,3) and eq(c['EEPAS'][0],.0084,4) and eq(c['EEPAS'][39],.0115,4))(D['cellts'])

2017 年 1 月的 4 顆目標，ETAS 在發報時給這一格的率是 SUP 的 53 倍、EEPAS 的 10 倍，短期模型在這裡贏得最多。而主震本身的兩顆，發生前率最高的是 EEPAS。
%! (lambda c: abs(c['ETAS'][20]/c['SUP'][20]-53)<.6 and abs(c['ETAS'][20]/c['EEPAS'][20]-10)<.5 and max(('SUP','PPE','ETAS','EEPAS'),key=lambda m:c[m][18])=='EEPAS')(D['cellts'])

### 地圖有多像

不看總數，只問「哪裡高、哪裡低」。十年合計的逐格率，兩兩算 Spearman 等級相關：EEPAS 與 ETAS 是 0.85，EEPAS 與 PPE 是 0.63，ETAS 與 PPE 是 0.45。最危險的 18 格（約一成）占全部期望數的比例，SUP 是 10%，PPE 29%，ETAS 42%，EEPAS 43%。
%! eq(D['rank']['ETAS']['EEPAS'],.85,2) and eq(D['rank']['PPE']['EEPAS'],.63,2) and eq(D['rank']['PPE']['ETAS'],.45,2) and [round(100*D['top18'][m]) for m in ('SUP','PPE','ETAS','EEPAS')]==[10,29,42,43]

EEPAS 與 ETAS 的長期地圖很像，因為兩者都用 M≥2.5 的地震畫圖。它們的差別主要在時間，這也預告了混合模型的處境：要能互補，成分必須在某個維度上真的不同。

## 9.9 預報窗長決定誰有發揮空間

把 9.4 節的率對時間積分，一顆 M6 剛發生，不同窗長內它貢獻多少顆 M≥5？

全部世代同樣沿用第一代的區內比例。

| 窗長 | ETAS 第一代 | ETAS 全部世代 | 全部／第一代 | PPE |
|---|---|---|---|---|
| 1 天 | 0.017 | 0.025 | 1.4 | 0 |
| 7 天 | 0.023 | 0.038 | 1.7 | 0 |
| 3 個月 | 0.029 | 0.062 | 2.1 | 0.005 |
| 1 年 | 0.032 | 0.078 | 2.4 | 0.035 |
| 10 年 | 0.037 | 0.116 | 3.1 | 0.371 |

%! (lambda h: all(eq(h['ETAS1'][3][i],a,3) and eq(h['ETAS'][3][i],b,3) and eq(h['ETAS'][3][i]/h['ETAS1'][3][i],c,1) and eq(h['PPE'][3][i],d,3) for i,a,b,c,d in [(0,.017,.025,1.4,0),(1,.023,.038,1.7,0),(3,.029,.062,2.1,.005),(4,.032,.078,2.4,.035),(6,.037,.116,3.1,.371)]))(D['horizon'])

讀這張表有三個重點。

第一，**短窗的 ETAS 幾乎用不到時間**：十年內的直接後代，47% 在第一天就出現。每三個月才發報一次的實驗，等於讓 ETAS 錯過它最強的時段。第 10 頁 10.21 節改成每日更新，它的優勢立刻變得明確。
%! eq(D['horizon']['ETAS1'][3][0]/D['horizon']['ETAS1'][3][6],.47,2)

更新間隔的代價可以直接算。假設每隔 $\delta$ 天發報一次，地震均勻落在兩次發報之間，它要等到下一次發報才會進入模型，之前產生的後代全部錯過。錯過的比例是

$$
\text{missed}(\delta)=\frac{1}{\delta}\int_0^\delta
\frac{\int_0^u(\tau+c)^{-p}\mathrm d\tau}{\int_0^{T}(\tau+c)^{-p}\mathrm d\tau}\,\mathrm du .
$$

取 $T$ 為十年，每小時更新錯過 15%，每天 40%，每週 54%，每月 65%，每三個月 72%。**從每季改成每天，發報時已經把來源納入計算的直接後代，由 28% 增加到 60%。** 這是資訊的上限，不等於分數，實際的增益在 7.16 節與第 10 頁量。提高更新頻率便宜又有效，不必改動模型的任何一條公式。
%! (lambda H: all(round(100*np.mean(H((np.arange(20000)+.5)/20000*d))/H(3652.5))==v for d,v in [(1/24,15),(1,40),(7,54),(91.3125,72)]) and abs(np.mean(H((np.arange(20000)+.5)/20000*30))/H(3652.5)-.65)<.006)(lambda u: .004**-.042-(u+.004)**-.042)

第二，**窗越長，後代越不能省略**。三個月內全部世代是第一代的 2.1 倍，十年是 3.1 倍。9.6 與 9.8 節的 ETAS 只算第一代，十年期望 7.50 顆；用模擬補上窗內後代是 14.65 顆（{doc}`第 7 頁 <p07_short_term>`），和 PPE、EEPAS 相當。看到「ETAS 期望數偏低」時，要先問這是模型還是近似。

第三，**長窗是 PPE 與 EEPAS 的地盤**。PPE 的長期貢獻幾乎不隨時間衰減，十年時已經超過 ETAS。

這裡有一個實用的計算。參數 $p=1.042$ 很接近 1，Omori 積分到十年只完成了 44%。所以平均一顆地震的直接後代數取決於看多久：十年內是 0.69，無限時間是 1.58。後者才是分支過程理論中的**分支比**；它大於 1，表示這組參數不能無限期外推，只適合在有限的窗內使用。拿兩篇論文的數字相比，先確認積分上限。
%! eq(D['n10'],.69,2) and '十年內只出現 0.438' in out('p09_response_scipy')

## 9.10 計數分布：平均相同，風險不同

期望數只是平均。兩個模型都說「十年 14 顆」，仍可能對「出現 25 顆以上」給出差很多的機率。

| | 給定歷史後，窗內計數的分布 | 變異數對平均的比 |
|---|---|---|
| SUP、SVP | Poisson | 1 |
| PPE、EEPAS，發報時固定來源（本站做法） | 假設為 Poisson | 1 |
| PPE、EEPAS，允許窗內新地震回饋 | 50 天後開始偏離 Poisson | 大於 1，程度要靠模擬 |
| ETAS | 叢集分布，要靠模擬 | 大於 1，通常隨窗長增加 |

SUP、SVP 的率不受窗內事件影響，計數就是 Poisson。PPE 與 EEPAS 有 50 天延遲，窗內新發生的地震在 50 天內不會改變率。本站在發報時就把率固定下來，所以計數分布是一個選擇，選了 Poisson。若讓模型在窗內持續接收新地震，一顆窗內的 M6 滿 50 天就會抬高 PPE，也經由背景抬高 EEPAS；窗長數年時，這個影響需要模擬才知道多大。

ETAS 不同。窗內的地震會立刻觸發更多地震，好運與厄運都會放大。用 Poisson 描述 ETAS 的總數，範圍會窄得不合理。第 10 頁 10.17 節用相同平均、不同叢集的例子示範：出現 25 顆以上的機率可以差好幾倍。

所以在需要「最壞情況」的應用中，例如估計三個月內出現十顆以上 M≥4 的機率，ETAS 模擬能回答格箱期望數回答不了的問題。這是它另一個不顯眼的長處。

## 9.11 參數、估計與計算量

| | 自由參數 | 估計方法 | 主要困難 |
|---|---|---|---|
| SUP | 1 | 顆數除以面積與時間 | 無 |
| SVP | 1＋帶寬 | 兩半目錄交叉概似 | 餘震區主導帶寬 |
| PPE | 3（$a,d,s$） | 點過程概似，$a$ 有解析解 | $d$ 很不確定，$s$ 在邊界 |
| R–J | 2 到 4 | 序列的 Omori 概似 | 早期漏記 |
| ETAS | 8 左右 | 概似或 EM（期望最大化） | 參數互相代替、背景與觸發分不清 |
| EEPAS | 8，另加背景 PPE | 分階段最大概似 | 目標太少、停在邊界 |

都不含 GR 的 $b$。各模型的 $b$ 事先估好再固定。

**參數多不代表自由度大。** ETAS 的 $K$ 與 $\alpha$、$c$ 與 $p$ 高度相關，八個參數不會給出八個獨立的方向（{doc}`第 6 頁 <p06_etas>` 6.12 節）。EEPAS 只用 27 顆目標估參數，所以 Biondini 等人固定 $b_M=1$，先把其餘參數分成兩組輪流估計，第三輪再以前兩輪的結果為起點，八個一起最佳化。反過來，SVP 只有一個帶寬，但那張圖本身用掉一萬多顆地震的位置，有效自由度遠大於 1。所以比較模型時，用獨立的測試期評分，比數參數可靠。

**估計的樣本不是同一群。** ETAS 的概似由上萬顆 M≥2.5 事件組成，參數的隨機誤差小，主要風險是模型結構錯誤。EEPAS 與 PPE 的概似由 27 顆 M≥5 組成，參數誤差大，但它直接針對要預報的目標最佳化。兩種做法各有道理：前者資料多，後者對準目標。

### 總數由誰決定

每個模型都要說出「長期平均幾顆」。它們用不同的機制把總數釘住，這決定了哪些誤差會直接變成總數的錯。

**SUP、PPE** 由最大概似釘住：在最佳參數上，學習期的期望數等於實際的 27 顆（第 4 頁）。

**ETAS** 由背景與分支比決定。平穩（長期平均率不變）時，總率 $\bar\lambda$ 等於背景加上所有地震的直接後代：

$$
\bar\lambda=\nu_{\rm bg}+n\bar\lambda\quad\Longrightarrow\quad
\bar\lambda=\frac{\nu_{\rm bg}}{1-n}.
$$

這條式子要求完整的分支比 $n<1$，所以不能把前面十年的 0.69 代進去。換一個次臨界（分支比小於 1）的假想模型來看它的性質：$n$ 接近 1 時，分母很小，$n$ 的小誤差會放大成總數的大誤差。$n$ 由 0.80 變成 0.83，總率增加 $0.20/0.17-1=18\%$。M≥5 的率再用 GR 由 M≥2.5 外推。
%! round(100*(.20/.17-1))==18

**EEPAS** 的設計最巧妙。假設來源依 GR 分布，率是 $r\beta e^{-\beta(m'-m_0)}$，把所有來源對目標規模 $m$ 的貢獻加起來：

$$
\int_{m_0}^{\infty} r\beta e^{-\beta(m'-m_0)}\;\eta(m')\,
\frac{g(m\mid m')}{\Delta(m)}\,\mathrm dm'
=(1-\mu_E)\,r\beta e^{-\beta(m-m_0)} .
$$

右邊正好是 GR 律乘上 $1-\mu_E$，與 $a_M$、$\sigma_M$ 都無關。$\eta$ 與 $\Delta$ 就是為了讓這個等式成立而選的（推導在第 8 頁 8.8 節）。加上 $\mu_E$ 份的 PPE，長期總數就回到 GR 的水準。**在這個理想情形，EEPAS 的尺度參數只決定地震何時、何地、多大，不決定總共幾顆。**

理想情形有三個條件：來源的規模依指定的 GR 分布、時間與空間都看得完整、PPE 的長期總數與 GR 一致。實際的一份目錄、一個有限的窗，總數仍會隨參數改變。例如只看 9.5 節那顆 M4，把 $a_M$ 由 1.22 改成 1.32，第 10 到 50 年的期望數會由 0.0254 降到 0.0220，少了 13%；要對所有規模的來源加總，增減才會互相抵銷。
%! (lambda f: eq(f(1.22),.0254,4) and eq(f(1.32),.0220,4))(lambda aM: (lambda b,s,m: .82*np.exp(-b*aM-b*b*s*s/2)*quad(lambda x: norm.pdf(x,4+aM,s)/norm.cdf((x-aM-m-b*s*s)/s),5,7.5)[0]*(norm.cdf((np.log10(50*365.25)-3.95)/.15)-norm.cdf((np.log10(10*365.25)-3.95)/.15)))(1.084*np.log(10),.25,2.45))

### 敏感度：哪個錯誤最要命

把 $b$ 值、規模、參數各動一點，看 M≥5 期望數變成幾倍。來源目錄依 GR 分布，其他都固定。

@tabs 敏感度=p09_sensitivity

| 改動 | ETAS | EEPAS |
|---|---|---|
| $b$ 高 0.05 | 0.75 | 0.85 |
| 目錄規模整體高 0.1 | 1.12 | 1.28 |
| $\alpha$ 高 0.1 | 1.07 | — |
| $a_M$ 高 0.1 | — | 1.00 |
| $\sigma_M$ 由 0.25 變 0.30 | — | 1.00 |

%! all(s in out('p09_sensitivity') for s in ('ETAS  b     → 1.134  預報變為 0.75','ETAS  shift → 0.1    預報變為 1.12','ETAS  alpha → 1.22   預報變為 1.07','EEPAS b     → 1.134  預報變為 0.85','EEPAS shift → 0.1    預報變為 1.28','EEPAS aM    → 1.32   預報變為 1.00','EEPAS sM    → 0.3    預報變為 1.00'))

這些數字都能用一行算出來。ETAS 要由 M2.5 外推到 M5，跨 2.5 個規模單位，$b$ 高 0.05 就少 $1-10^{-0.125}=25\%$。EEPAS 只由來源規模外推 $a_M=1.22$，所以比較不怕 $b$ 估錯。SUP 與 PPE 直接由 M≥5 起算，對 $b$ 幾乎不敏感。
%! round(100*(1-10**-.125))==25

規模整體偏移的結果相反。目錄若系統性高估 0.1，ETAS 的產能只增加 $e^{1.12\times0.1}-1=12\%$；EEPAS 等於讓整條 GR 曲線右移，增加 $10^{1.084\times0.1}-1=28\%$。**使用 EEPAS 前，先確認數十年間的規模尺度一致**，比調整任何一個參數都重要。換用不同年代、不同規模定義的目錄時，這是第一個要檢查的地方。
%! round(100*(np.exp(.112)-1))==12 and round(100*(10**.1084-1))==28

$a_M$ 與 $\sigma_M$ 對總數沒有影響，正是上一小節推導的結論，也可以當成程式的單元測試：**用人工產生的完整 GR 來源**，改 $a_M$ 而總數改變，才表示 $\eta$ 或 $\Delta$ 寫錯了。拿真實目錄的有限窗來測，總數改變是正常的。

### 計算量

令 $N_s$ 為來源數，$C$ 為格數，$W$ 為窗數。給定參數後發報一次：

| | 主要運算 | 本站 40 窗實測 |
|---|---|---|
| SUP | 一次乘法 | 不到 1 秒 |
| PPE | $N_{s,\geq5}\times C\times$ 取樣點 | 不到 1 秒 |
| EEPAS | $N_s\times C$ 個 erf，加上 $W\times N_s$ 個時間質量 | 約 2 秒 |
| ETAS 第一代 | $N_s\times C$ 個空間質量，加上 $W\times N_s$ | 約 10 秒 |
| ETAS 完整模擬 | 份數 $\times$ 每份的事件數 | 依份數，分鐘到小時 |

時間包含讀取格子等固定成本，換一台電腦會不同，看量級即可。EEPAS 的時間與空間積分都是誤差函數的差，只有除過 $\Delta$ 的規模積分要用數值求積，算得又快又準。ETAS 的冪次空間核對方格沒有簡單的公式，本站用抽樣配置，成本就花在這裡。
%! D['sec']['SUP']<1 and D['sec']['PPE']<1 and 1<D['sec']['EEPAS']<5 and 5<D['sec']['ETAS']<20 and D['sec']['ETAS']>2*D['sec']['EEPAS']

## 9.12 每個模型最漂亮的成績

說完機制，看證據。下表列出各模型在自己主場的成績，也註明證據的強度。

| 模型 | 主場 | 代表性的成績 |
|---|---|---|
| ETAS | 每日更新，M≥4.0 | 對平滑地震圖每顆 1.70（2004–2011）、2.22（2012–2021） |
| ETAS | 三個月窗，M≥5 | Biondini 2023 的最佳模型 |
| EEPAS | 五年、十年窗，M≥5 | Biondini 2023 排名第一，且優勢達顯著 |
| EEPAS | 日本本土，M5 以上 | 對 PPE 的機率增益 2.77 |
| PPE | 長期地圖 | 對 SUP 每顆 0.40，只用 92 顆大震 |
| R–J | 主震後第一天，總數 | 不需要目錄，立即可用 |

%! eq(D['home']['holdout']['A']['4.0']['I'],1.70,2) and eq(D['home']['final']['A']['4.0']['I'],2.22,2)

**ETAS 的證據最強。** 每日更新的優勢在兩段獨立的時期都成立，最終期的機率增益（每顆地震的概似比）約 9 倍，去掉最大的序列後仍有 5 倍。{doc}`第 7 頁 <p07_short_term>` 7.16 節還顯示，改用隨地點變化的背景，可以再增加每顆 0.13 到 0.25；背景正是 SVP 的貢獻。
%! eq(np.exp(D['home']['final']['A']['4.0']['I']),9.2,1) and eq(np.exp(D['home']['final']['A']['4.0']['drop_big']),5.3,1)

### 同一批目標上的階梯

上表的成績來自不同考試。把主場實驗的 M≥4.0 目標固定住（第 10 頁 10.21 節，ETAS 每日更新，EEPAS 與 PPE 每 30 天更新），就能看到每一步各值多少。

| 比較 | 2004–2011（122 顆） | 2012–2021（276 顆） |
|---|---|---|
| PPE 對平滑地震圖 | 0.07 [−0.17, 0.23] | −0.17 [−0.39, 0.10] |
| EEPAS 對平滑地震圖 | 0.25 [−0.02, 0.74] | 0.02 [−0.27, 0.49] |
| ETAS 對 PPE | 1.63 [0.40, 2.85] | 2.39 [0.65, 3.42] |
| ETAS 對 EEPAS | 1.45 [−0.08, 2.94] | 2.20 [0.30, 3.35] |

%! all(eq(D['home'][p]['other'][k]['4.0']['I'],v,2) and all(eq(a,b,2) for a,b in zip(D['home'][p]['other'][k]['4.0']['quarter'],ci)) for p,k,v,ci in [('holdout','PPE_SVP',.07,(-.17,.23)),('final','PPE_SVP',-.17,(-.39,.10)),('holdout','EEPAS_SVP',.25,(-.02,.74)),('final','EEPAS_SVP',.02,(-.27,.49)),('holdout','ETAS_PPE',1.63,(.40,2.85)),('final','ETAS_PPE',2.39,(.65,3.42)),('holdout','ETAS_EEPAS',1.45,(-.08,2.94)),('final','ETAS_EEPAS',2.20,(.30,3.35))])

對 M≥4 的短期預報，真正的大躍進發生在「加入觸發」這一步，其他改變都小一個量級。長期模型之間的差別，在這個規模與這段時間裡看不出來。這和動機鏈的邏輯一致：M≥4 的目標多半是餘震，只有觸發模型是為它們設計的。

**EEPAS 的證據來自更大的目標與更長的窗。** 日本的研究把三個規模級距分開，增益從 M4 級的 1.27 倍升到 M5 以上的 2.77 倍，方向正是模型預期的。加州的前兆核參數由紐西蘭搬來，仍然勝過 PPE。本站把 EEPAS 拉到 M≥4.0 的義大利目標。由上表相減，每 30 天更新時，它的點估計在兩段時期都比 PPE 高約 0.18；10.21 節的主要比較是每年發報一次，差距是 0.06 與 −0.02，兩種設定的結果不同，所以資料還不足以確認這個優勢。合起來指出目前證據最強的使用方式：**給 EEPAS 大一點的目標與長一點的窗。**

**PPE 的長處是穩定。** 它的成分最少、解釋最直接、不受小地震漏記影響，是檢驗 EEPAS 時最合適的對手。實際上 EEPAS 的背景就是它。

這些成績的檢驗條件不同，不能互相比大小。1.70 與 2.77 一個是對數、一個是倍數；參考模型一個是平滑地震圖、一個是 PPE。跨欄比較只有在同一批目標、同一組窗、同一個參考之下才有意義。

## 9.13 每個模型怎麼失敗

知道會怎麼壞，才知道什麼時候可以放心用。

**目錄在大震後漏記小地震。** ETAS 首當其衝，因為它的觸發項主要來自最近的地震（9.6 節那一窗是 74%）。漏掉的小震會讓率偏低，產能與 $p$ 的估計也會偏。PPE 不受影響，EEPAS 要等 50 天，影響很小。

**目錄只有二十年。** EEPAS 受傷最重。M4 的前兆中位等待是 24 年，目錄不夠長就看不到，率會系統性偏低，需要用時間完整度補償（第 8 頁 8.12 節）。ETAS 幾乎沒差，前提是背景率用同一段時間估計。

**沒有前例的地方發生大震。** 四個模型都會給低率。SVP 完全仰賴過去的位置，率可能接近零；PPE 的寬核與 $s$、SUP 的均勻率可以保底。所以混合時保留一小部分均勻率，是便宜的保險。Emilia 2012 就是例子：主震之前，每個模型在那一格都不高。

**外力驅動的群震。** 流體或慢滑移改變的是背景。ETAS 會把它誤認為很強的觸發，EEPAS 則會把這些中小地震當成前兆，把率留在那裡數十年。兩者都沒有內建的防護，要靠隨時間變化的背景或人工檢查。

**把 M≥5 的參數拿去預報 M≥4。** 依 GR 外推，PPE 與 ETAS 的總數大致合理；EEPAS 的規模、時間與面積三個尺度都應重新檢查，日本與加州的研究就是分級距另行擬合。而且目標中的餘震比例上升，參數會去遷就餘震。

| 情境 | 受影響最大 | 影響最小 |
|---|---|---|
| 大震後漏記 | ETAS、R–J | PPE |
| 目錄太短 | EEPAS | R–J |
| 沒有前例的地點 | SVP | SUP |
| 流體群震 | ETAS、EEPAS | SUP |
| 換目標規模 | EEPAS | SUP |

## 9.14 怎麼選

依預報窗長選，是最可靠的起點。

| 窗長與用途 | 建議 | 原因 |
|---|---|---|
| 主震後第一個小時 | 在地 R–J 通式（本地過去序列的平均參數） | 還沒有可用的餘震目錄 |
| 一天到一個月 | ETAS 模擬，頻繁更新 | 觸發主導，需要範圍與機率 |
| 三個月到一年 | ETAS 全部世代，並比較與 EEPAS 的混合 | 交接區：義大利的研究（Biondini 2023）由半年起 EEPAS 排名領先 |
| 數年到數十年，M≥5 | EEPAS 與 PPE，加上均勻保底 | 短期起伏退去，累積的活動有訊息 |
| 五十年危害評估 | 平滑地震圖，配合斷層與地殼變形資料 | 目錄長度不足以單獨決定 |

再用手上的資料檢查一次。

下面的顆數與年數是經驗上的提醒，不是定理。

**目標少於 20 顆**：不要估 EEPAS 或 PPE 的全部參數。用文獻參數，只重估總率，並報告它在你的區域是否偏高或偏低。

**目錄長度小於 $10^{a_T+b_Tm_0}$ 天的兩倍**：EEPAS 需要時間完整度修正，否則先用 PPE。以 $m_0=2.45$ 計算，中位等待是 7 年，兩倍是 14 年，這只是最小來源的下限；M4 來源要 49 年。在 $\sigma_T=0.15$ 下，兩倍中位等待涵蓋單一來源 98% 的時間質量。
%! eq(norm.cdf(np.log10(2)/.15),.98,2)
%! eq(10**(2.55+.35*2.45)/365.25,7,0) and eq(2*10**3.95/365.25,49,0)

**目錄完整規模高於 3.5**：EEPAS 會失去主要的來源；ETAS 可以用，但看不到小震級的觸發，分支比會變低。

**一定要附上參考模型**：短期預報至少和平滑地震圖比，長期預報至少和 PPE 比。只贏 SUP，可能只是因為知道地震在哪裡，這一點 SVP 也做得到。

```{admonition} 選模的一句話
:class: keypoint
先問「多久以內」，再問「多大」，最後問「我的目錄哪一段可靠」。三個答案通常只剩一兩個模型合適。
```

### 三個情境走一遍

**情境一：某縣市消防局問「昨晚 M5.8，下週還會不會有 M5？」** 窗長一週，觸發主導。用 R–J 通式先給機率，隔天改用 ETAS 模擬，附上計數範圍與平時的機率。EEPAS 在這裡派不上用場：昨晚的地震要 50 天後才進入模型。

**情境二：電力公司要排未來五年的巡檢順序。** 需要的是相對排序，目標是 M≥5。用 EEPAS 與 PPE 各做一張圖，加上平滑地震圖，比較三張圖的前一成格子有哪些重疊。重疊的先排，不重疊的列出理由。ETAS 若用全部世代模擬五年，也能給一張圖，但它的觸發部分取決於窗內還沒發生的大震；它的背景圖可以當第四張。

**情境三：研究生想發表「我的新前兆模型」。** 目標少，參考模型要強。先以 PPE 與平滑地震圖為對手，窗長依前兆的時間尺度決定。訊號若是幾天的，還必須勝過 ETAS，否則看到的可能只是餘震。

## 9.15 三種常見的誤讀

```{admonition} 誤讀一：模型越後面越好
:class: pitfall
動機鏈有先後，品質沒有。在 Biondini 等（2023）的義大利實驗，ETAS 在三個月窗排名較高，十年窗則是 EEPAS。複雜的模型只在它新增的假設派得上用場時才會贏。
```

```{admonition} 誤讀二：EEPAS 與 ETAS 互相矛盾
:class: pitfall
兩者對同一顆 M4 的說法是「前幾天會觸發餘震」與「數十年後附近可能有更大的地震」，可以同時為真。它們也都沒有證明因果：率的升高可以來自共同的背景。
```

```{admonition} 誤讀三：期望數最接近實際的模型最好
:class: pitfall
期望數只檢查總量。測試期四個模型都少報，因為那十年恰好有兩個大序列。哪裡、何時、多大配得好不好，要看對數分數。
```

還有一種比較容易不公平：給不同的模型不同的資訊。ETAS 能用到發報前一刻的地震，EEPAS 有 50 天延遲；一個每天更新、一個每季更新。這樣比的是「整套作業方式」，結論不能寫成「核函數比較好」。如果要比核函數，更新頻率、延遲、目錄與目標都要相同。

## 9.16 提出新模型前要回答的問題

讀到這裡，你已經有能力設計自己的模型。動手前，先用本頁的架構寫下這幾題的答案。

1. **缺口。** 現有模型在哪些窗、哪些格的分數最差？先用第 10 頁的逐事件對數率比把它們找出來。
2. **零件。** 你要改的是背景、產能、時間、空間、規模中的哪一格？一次改一格，才知道進步來自哪裡。
3. **極限情況。** 哪個參數設為 0 時，新模型會退化成舊模型？有巢狀關係，概似比與除錯都容易。
4. **正規化。** 核積分是不是 1？產能的單位是不是「顆」？
5. **反應函數。** 畫出 9.4 到 9.7 節的三張圖。和直覺不合的地方，常常是程式錯誤。
6. **主場。** 哪一種窗長、規模與區域，它理應贏得最多？先把這個預測寫下來，再計算。
7. **對手。** 比較對象要夠強，而且使用相同的資訊。

第六題最容易被跳過，也最有價值。事前說出「它應該在哪裡贏」，贏了才是證據；沒贏也能學到機制哪裡不對。

## 9.17 公開套件

| 模型 | 套件 | 用途 |
|---|---|---|
| ETAS | [lmizrahi/etas](https://github.com/lmizrahi/etas)（Python） | EM 反演、模擬、隨時間變化的完整度 |
| ETAS | [CRAN ETAS](https://www.jstatsoft.org/article/view/v088c01)（R） | 概似與隨機除叢、變動背景 |
| simplETAS | [smancini2/simplETAS](https://github.com/smancini2/simplETAS) | 只估兩個參數的基準 |
| PPE、EEPAS | [phonchi/EEPAS](https://github.com/phonchi/EEPAS)（Python） | 分階段擬合、降權、預報 |
| 所有模型的檢驗 | [pyCSEP](https://docs.cseptesting.org/) | 格網與目錄式預報的一致性與比較 |

SUP、SVP、PPE 與 R–J 都短到可以自己寫，前面各頁附有程式。更完整的清單，包括深度學習點過程、目錄建立與危害計算，見 [Awesome earthquake predictions](https://github.com/phonchi/Awesome-earthquake-predictions)。

選套件時先看三件事：規模的參考點是 $m_c$ 還是 $m_c$ 減半個分箱；Omori 核有沒有正規化；空間核的寬度指的是 $\sigma$ 還是 $\sigma^2$。這三處最常讓同一組參數算出不同的率。最快的檢查方法就是本頁的手算：餵一顆地震進去，看輸出是不是 0.0230 與 0.0254。

## 9.18 速查表

| | SUP | PPE | ETAS | EEPAS |
|---|---|---|---|---|
| 一句話 | 處處相同 | 大震附近較危險 | 每顆都會觸發 | 每顆都是前兆 |
| 時間尺度 | 無 | 數十年 | 秒到年 | 年到百年 |
| 主要來源（9.6 節那一窗） | — | M≥5 | 近一年的各種規模 | M3.5–4.4，10–40 年前 |
| M6 的半數距離 | — | 不定義 | 4 公里 | 43 公里 |
| 目錄最重要的部分 | 目標顆數 | 大震的位置與規模 | 近期的小震 | 長期的 M≥3.5 |
| 計數分布（發報時固定來源） | Poisson | Poisson | 叢集 | Poisson |
| 十年期望數 | 12.2 | 14.0 | 7.5（第一代）／14.6 | 14.4 |
| 主場 | 零點 | 穩定的長期圖 | 震後與短窗 | M≥5、數年以上 |

%! eq(D['totals']['SUP'],12.2,1) and eq(D['totals']['PPE'],14.0,1) and eq(D['totals']['ETAS'],7.5,1) and eq(D['totals']['EEPAS'],14.4,1)

下一頁用同一批地震替它們評分，也會說明多少證據才夠下結論。

## 參考資料與延伸閱讀

想快速建立全貌，先讀 Mizrahi 等（2024）的回顧，再讀 Biondini 等（2023）看四個模型在同一場考試的表現。

- Biondini、Rhoades 與 Gasperini（2023），[Application of the EEPAS earthquake forecasting model to Italy](https://doi.org/10.1093/gji/ggad123)。[免費機構典藏](https://www.earth-prints.org/handle/2122/17084)。本頁的參數出自表 3；不同窗長的比較在結果一節。
- Mizrahi 等（2024），[Developing, Testing, and Communicating Earthquake Forecasts: Current Practices and Future Directions](https://doi.org/10.1029/2023RG000823)。各國作業系統用哪些模型、怎麼組合。
- Rhoades、Rastin 與 Christophersen（2022），[A 20-Year Journey of Forecasting with the “Every Earthquake a Precursor According to Scale” Model](https://doi.org/10.3390/geosciences12090349)。免費全文。EEPAS 在各地的成績與未解問題。
- Rhoades（2011），[Application of a long-range forecasting model to earthquakes in the Japan mainland testing region](https://doi.org/10.5047/eps.2010.08.002)。三個規模級距的比較，9.12 節的 2.77 出自這裡。
- Rhoades 與 Gerstenberger（2009），[Mixture Models for Improved Short-Term Earthquake Forecasting](https://doi.org/10.1785/0120080063)。短期與長期模型混合的先例。
- Mancini 與 Marzocchi（2023），[SimplETAS: A Benchmark Earthquake Forecasting Model Suitable for Operational Purposes and Seismic Hazard Analysis](https://doi.org/10.1785/0220230199)。[公開程式](https://github.com/smancini2/simplETAS)。少估參數也能有好的預報。
- Gerstenberger 等（2005），[Real-time forecasts of tomorrow's earthquakes in California](https://doi.org/10.1038/nature03622)。STEP 的原始論文。
- Jalilian（2019），[ETAS: An R Package for Fitting the Space-Time ETAS Model to Earthquake Data](https://doi.org/10.18637/jss.v088.c01)。[免費全文](https://www.jstatsoft.org/article/view/v088c01)。
