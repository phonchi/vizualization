# 3. 大小地震的比例：Gutenberg–Richter 律、b 值與完整規模

同一份義大利目錄、同一個研究區、同一條公式，只改變年代，算出來的 b 值可以是 0.52，也可以是 0.98。b 值描述大小地震的比例：前者表示規模每加 1，地震剩下三成；後者表示剩下一成。如果兩個數字都對，義大利在 1980 年代前後就換了一種地殼。

這一頁會說明，把門檻提高之後，這個差別大部分就不見了，和「早年的測站記不到小地震」的解釋一致：小地震少了，比例就歪了。要看出這件事，得先知道 b 值怎麼估、誤差多大，再知道怎麼判斷目錄從哪個規模開始可以相信。這兩件事分不開：不知道完整規模，b 值估不準；不假設規模分布的形狀，也很難判斷哪裡開始漏記。
%! eq(D['b_at']['1960–1980|2.5'][0],.52,2) and eq(D['b_at']['1990–2011|2.5'][0],.98,2) and eq(10**-.52,.30,2) and eq(10**-.98,.10,2)

3.1 到 3.6 節處理 b 值：定義、推導、取整、誤差。3.7 到 3.9 節處理完整度。3.10 與 3.11 節介紹兩種「不完整也能估」的方法。3.12 節以後談比較、誤判，以及這些數字怎麼影響後面的預報模型。最大概似、概似比與 bootstrap 的一般原理在{doc}`第 2 頁 <p02_counts_likelihood>`，這裡直接使用。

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
from gdms_toolkit import italy
from gdms_toolkit.viz import ACCENT, PALETTE, SEQUENTIAL, apply_layout, show_diagram
import gdms_toolkit
D = json.loads((Path(gdms_toolkit.__file__).resolve().parents[1]/'book/_data/p03.json').read_text())
ERA_STYLE = {'1960–1980': (PALETTE[1], 'square'), '1981–1989': (PALETTE[2], 'diamond'), '1990–2002': (PALETTE[6], 'triangle-up'), '2005–2011': (ACCENT, 'circle'), '2012–2021': ('#555555', 'x')}
```

## 3.1 動機：一份目錄，很多個 b 值

資料是 HORUS（Homogenized Instrumental Seismic Catalogue，Lolli 等 2020），它把不同規模尺度換算到共同的矩規模 Mw。以下除非另外說明，都只取{doc}`第 1 頁 <p01_forecast_experiment>`定義的測試區 R、深度 40 公里以內，規模取整到 0.1。「規模 2.5 以上」指取整後的 2.5，對應原始規模 2.45 以上。

| 期間 | M≥2.5 | M≥3.0 | M≥4.0 |
|---|---|---|---|
| 1960–1980 | 0.519（4,504 顆） | 0.736（3,137 顆） | 1.061（611 顆） |
| 1981–1989 | 0.796（3,002 顆） | 0.970（1,341 顆） | 1.109（156 顆） |
| 1990–2002 | 0.950（9,627 顆） | 1.005（3,255 顆） | 1.145（324 顆） |
| 2005–2011 | 1.022（3,532 顆） | 1.038（1,097 顆） | 1.135（118 顆） |
| 2012–2021 | 1.049（10,541 顆） | 1.057（3,174 顆） | 1.060（276 顆） |
%! all(eq(D['b_at'][k][0],v,3) and D['b_at'][k][2]==n for k,v,n in [('1960–1980|2.5',.519,4504),('1960–1980|3.0',.736,3137),('1960–1980|4.0',1.061,611),('1981–1989|2.5',.796,3002),('1981–1989|3.0',.970,1341),('1981–1989|4.0',1.109,156),('1990–2002|2.5',.950,9627),('1990–2002|3.0',1.005,3255)])
%! all(eq(D['b_at'][k][0],v,3) and D['b_at'][k][2]==n for k,v,n in [('1990–2002|4.0',1.145,324),('2005–2011|2.5',1.022,3532),('2005–2011|3.0',1.038,1097),('2005–2011|4.0',1.135,118),('2012–2021|2.5',1.049,10541),('2012–2021|3.0',1.057,3174),('2012–2021|4.0',1.060,276)])

先直著看 M≥2.5 那一欄：年代越新，b 越大，從 0.52 一路升到 1.05。再看 M≥4.0：五個年代都在 1.06 到 1.15 之間。門檻提高之後，差異就大致消失，這正是早期漏記小地震時預期會看到的樣子。橫著看，1960–1980 年由 0.52 升到 1.06，2012–2021 年幾乎不動。

```{pycell}
fig = make_subplots(1, 2, horizontal_spacing=.12, subplot_titles=('每年累積次數', 'b 值隨門檻的變化（±1 標準誤）'))
for name, (color, sym) in ERA_STYLE.items():
    e = D['eras'][name]; h = np.array(e['hist']); cum = h[::-1].cumsum()[::-1]/e['years']; x = np.arange(len(h))*.1; ok = (cum > 0) & (x >= .95)
    fig.add_scatter(x=x[ok], y=cum[ok], mode='lines+markers', name=name, legendgroup=name, marker=dict(color=color, symbol=sym, size=5), line=dict(color=color, width=1.5), row=1, col=1)
    fig.add_scatter(x=e['mcs'], y=e['b'], error_y=dict(type='data', array=e['se'], thickness=1, width=0), mode='lines+markers', name=name, legendgroup=name, showlegend=False,
                    marker=dict(color=color, symbol=sym, size=5), line=dict(color=color, width=1.5), customdata=e['n'], hovertemplate='門檻 %{x:.1f}<br>b=%{y:.3f}<br>N=%{customdata}<extra></extra>', row=1, col=2)
fig.update_xaxes(title_text='規模門檻 Mw', row=1, col=1); fig.update_xaxes(title_text='規模門檻 Mw', row=1, col=2)
fig.update_yaxes(type='log', title_text='每年顆數', tickvals=[.01, .1, 1, 10, 100, 1000, 10000], ticktext=['0.01', '0.1', '1', '10', '100', '1,000', '10,000'], row=1, col=1); fig.update_yaxes(title_text='b 值', range=[0, 1.5], row=1, col=2)
apply_layout(fig, title='HORUS 測試區 R：五個年代的規模分布', height=460, legend=dict(orientation='h', y=-.22), hovermode='closest'); fig
```

左圖在規模 4 以上，五條線大致平行；往小規模走，早期的線先彎平。右圖是同一件事的另一種畫法：每條曲線都由低處爬升，爬到某個門檻之後才大致停住。停住的位置就是這一頁要找的完整規模。

### 手算：b 差 0.1，M≥5 差多少？

學習期（1990–2011 年）的 M≥2.5 有 13,877 顆，估得 $b=0.977$。若規模分布在整個範圍都遵守同一條直線，預期的 M≥5 顆數是

$$
N(\ge5)=13877\times10^{-0.977\times(5.0-2.5)}=13877\times10^{-2.4425}\approx50 .
$$

實際只有 27 顆。把 $b$ 換成 1.077，期望數變成 28。b 只差 0.1，外推 2.5 個規模單位就差 $10^{0.1\times2.5}=1.78$ 倍。
%! D['open']['n25']==13877 and D['open']['n5']==27 and eq(13877*10**-2.4425,50,0) and eq(13877*10**(-1.077*2.5),28,0) and eq(10**.25,1.78,2)

這個倍數只和外推距離有關。距離記為 $h$，b 的誤差記為 $\varepsilon_b$，則期望數乘上 $10^{-\varepsilon_bh}$。從 M2.5 推到 M6，同樣的 0.1 誤差變成 $10^{0.35}=2.2$ 倍。小地震給了幾萬顆資料，b 的統計誤差可以小到 0.01，但只要系統性地偏 0.1，大地震的率就會偏將近一倍。
%! eq(10**.35,2.2,1)

### 三個要分開的問題

看到兩個不同的 b 值，至少有三種可能。第一是**抽樣波動**：真值相同，手上的樣本剛好偏大或偏小。第二是**觀測改變**：測站、規模尺度或收錄規則不同。第三才是**地震活動真的改變**。3.5 節給出第一種的大小，3.7 到 3.9 節處理第二種，3.12 節把它們放進檢定。前兩種沒有排除之前，不能談第三種。

## 3.2 Gutenberg–Richter 律

### 一條直線與兩個參數

Gutenberg 與 Richter（1944）發現，規模不小於 $m$ 的累積次數在對數座標上接近直線：

$$
\log_{10}N(\ge m)=a-b\,m .
$$

這就是 **Gutenberg–Richter 律**（GR 律）。$a$ 反映活動總量，觀測時間加倍，$a$ 就增加 $\log_{10}2=0.30$。直線的斜率是 $-b$，與觀測時間無關。$b=1$ 時，門檻每降 1，次數變成 10 倍；全球長期的 $b$ 約為 1。$b$ 較大表示小地震占的比例較高。

### 從直線到指數分布

把 $N(\ge m)$ 除以門檻以上的總數 $N(\ge m_0)$，$a$ 就消掉了，剩下的是一顆門檻以上的地震，規模不小於 $m$ 的機率：

$$
P(M\ge m\mid M\ge m_0)=\frac{10^{a-bm}}{10^{a-bm_0}}=10^{-b(m-m_0)}=e^{-\beta(m-m_0)},\qquad \beta=b\ln10 .
$$

這正是**指數分布**的存活函數。取負的導數得到密度

$$
s(m)=\beta e^{-\beta(m-m_0)},\qquad m\ge m_0 .
$$

所以「累積曲線是直線」與「規模超額 $m-m_0$ 服從指數分布」是同一句話。$b=1$ 時 $\beta=2.303$，平均超額是 $1/\beta=0.434$ 個規模單位。後面所有模型描述「平常的規模分布」時都用這個密度；第 4、8、9 頁沿用 EEPAS 文獻，把它記為 $g_0(m)$。
%! eq(np.log(10),2.303,3) and eq(1/np.log(10),.434,3)

這個換算還有一個用處：估 $b$ 只需要規模的**相對**分布，不需要知道地震何時發生。即使餘震讓發生率忽高忽低，只要規模彼此獨立、分布不變，下面的估計都成立。

### 為什麼會是指數？

GR 律是經驗規律，沒有公認的單一物理推導，但有兩個角度說明指數形狀為什麼自然。

第一個角度是**沒有特別的尺度**。假設「比 $m$ 大 $x$ 以上的比例」不論 $m$ 在哪裡都一樣，寫成 $S(m+x)=S(m)\,S(x)$，其中 $S$ 是超額的存活函數。滿足這個等式的單調函數只有 $S(x)=e^{-\beta x}$。換句話說，在指數分布裡，任何一個門檻以上看到的形狀都相同，這叫做**無記憶性**。它帶來一個很實用的檢查：完整且遵守 GR 律的目錄，把門檻往上提，b 不應該有系統性的改變。

地震矩是斷層面積、錯動量與岩石剛性的乘積，代表地震釋放的總量。第二個角度是**地震矩的冪律**（「超過 $x$ 的比例」和 $x$ 的某個次方成正比）。矩規模與地震矩的關係是 $\log_{10}M_{\rm mom}=1.5M+{\rm const}$，代入 GR 律得

$$
P(M_{\rm mom}\ge x)\propto x^{-b/1.5}=x^{-2b/3}.
$$

$b=1$ 對應指數 $2/3$ 的冪律。指數小於 1 的冪律沒有有限的平均值，所以 GR 律不可能無限延伸：不設上限時，平均每顆地震釋放的地震矩會是無限大。真實的分布在大規模端一定會彎下來。

### b 值的物理解讀與爭議

b 值受到重視，因為它可能帶有應力的訊息。實驗室的岩石破裂試驗中，差應力（岩石在不同方向受力的差）越高 b 越低（Scholz 1968）；天然地震的 b 也被發現隨斷層型態與深度系統性改變（Schorlemmer 等 2005；Spada 等 2013）。據此有人提出用 b 的下降當成大地震的徵兆。

另一些研究者認為，許多報告中的 b 變化在統計上並不顯著，或來自估計方法本身（Kagan 1999、2002；Bird 與 Kagan 2004）。這場爭論還沒有結束。這一頁不替任何一方下結論，只提供判斷一個 b 變化是否可信所需的工具。讀這類論文時，先看 $M_c$ 怎麼定、樣本數多少、視窗是不是事後挑的，再看物理解釋。

### 有上限的 GR 律

最簡單的做法是在 $m_{\max}$ 截斷，再重新正規化：

$$
s_{\rm trunc}(m)=\frac{\beta e^{-\beta(m-m_0)}}{1-e^{-\beta(m_{\max}-m_0)}},\qquad m_0\le m\le m_{\max}.
$$

上限夠遠時，分母幾乎是 1。本站實驗的目標規模由 5.0 到 7.5，$b=1.084$ 時分母是 $1-10^{-2.71}=0.998$，27 顆只差 0.05 顆。估 $b$ 時影響大一些：用下面的平均超額公式可以算出，範圍 2.5 級、真值 $b=1.084$ 時，忽略上限會得到 1.097；真值 0.52 時會得到 0.618，高估近兩成。能不能忽略，要拿這個偏差和你需要的精度比較。

窄範圍的錯誤可以算出來。截斷的指數分布平均超額是

$$
\mathbb E[M-m_0]=\frac1\beta-\frac{h}{e^{\beta h}-1},\qquad h=m_{\max}-m_0 .
$$
%! (lambda f: eq(f(1.084),1.097,3) and eq(f(.52),.618,3))(lambda b: b/(1-b*np.log(10)*2.5/(np.exp(b*np.log(10)*2.5)-1)))

只取 M3 到 M4（$h=1$）、真值 $b=1$ 時，平均超額是 $0.434-1/9=0.323$。直接代入下一節的 Aki 公式 $b=0.4343/(\bar m-m_0)$ 會得到 $0.4343/0.323=1.34$，高估三成。正確做法是把觀測平均代入上式左邊，數值解出 $\beta$。
%! eq(1/np.log(10)-1/9,.323,3) and eq(.4343/.32318,1.34,2)

%! eq(1-10**(-1.084*2.5),.998,3) and eq(27*10**(-1.084*2.5),.05,2)

## 3.3 最大概似估計：平均規模就夠了

### 推導

令 $X_i=m_i-m_0$，$i=1,\dots,N$。需要三個假設：門檻 $m_0$ 以上的地震全部記到；規模彼此獨立；規模是連續值，服從同一個指數分布。對數概似是每顆的 $\ln s(m_i)$ 相加：

$$
\ell(\beta)=\sum_{i=1}^N\left[\ln\beta-\beta X_i\right]=N\ln\beta-\beta\sum_iX_i .
$$

對 $\beta$ 微分並令為零，$N/\beta-\sum_iX_i=0$，所以

$$
\widehat\beta=\frac{1}{\bar m-m_0},\qquad \widehat b=\frac{\log_{10}e}{\bar m-m_0}=\frac{0.4343}{\bar m-m_0}.
$$

這是 **Aki（1965）估計式**。二階導數 $-N/\beta^2$ 恆為負，所以極大值只有一個，不需要數值搜尋。資料只透過平均數進入，平均數是充分統計量。

公式的方向很好記：平均規模離門檻越近，小地震越多，b 越大。它也預告了後面兩節的麻煩。門檻 $m_0$ 只要偏 0.05，在分母 0.43 裡就是超過一成；漏記小地震會抬高 $\bar m$，把 b 壓低。

### 小樣本的偏差

$\sum X_i$ 是 $N$ 個指數變數的和，服從 Gamma 分布，由此可得 $\mathbb E[1/\sum X_i]=\beta/(N-1)$，因此

$$
\mathbb E[\widehat b]=\frac{N}{N-1}\,b .
$$

50 顆時高估 2%，也就是 0.02，遠小於當時約 0.14 的標準誤。這個偏差平常可以不管，但是把目錄切成很多小格、每格只有十幾顆，再拿各格平均時，它就不會因為格數多而消失。
%! eq(50/49-1,.02,2) and eq(1/np.sqrt(50),.14,2)

## 3.4 規模只記到 0.1：取整的修正

### 錯在哪裡

目錄中的 2.5 代表 $[2.45,2.55)$ 裡的任何值。「取整後 ≥2.5」的樣本，真正的下緣是 2.45。如果直接把 2.5 代進 Aki 公式，分母就少了 0.05，b 被高估。學習期的例子是 1.095 對 0.977，差了 0.12，是統計標準誤 0.008 的十幾倍。
%! 'Mc=2.5：未修正 1.0951，Utsu 0.9725，精確 0.9766' in out('p03_bvalue')

最直接的修正是把門檻換回箱子的左界。記箱寬為 $\delta_m$、最低規模箱的箱心為 $M_c$（這裡只是「選用的估計門檻」，是否真的完整要到 3.7 節才檢查），**Utsu 修正**（1965）就是

$$
\widehat b_{\rm Utsu}=\frac{\log_{10}e}{\bar m-(M_c-\delta_m/2)} .
$$

它仍然把規模當成連續值，只是把起點擺對。

### 取整後的指數分布是幾何分布

要完全處理取整，就直接寫出每一格的機率。令 $J=(m-M_c)/\delta_m=0,1,2,\dots$ 是規模落在第幾格。第 $j$ 格的機率是兩個存活機率之差：

$$
P(J=j)=e^{-\beta\delta_mj}-e^{-\beta\delta_m(j+1)}=(1-r)\,r^j,\qquad r=e^{-\beta\delta_m}=10^{-b\delta_m}.
$$

這是**幾何分布**，$r$ 是相鄰兩格的顆數比。$b=1$、$\delta_m=0.1$ 時 $r=0.794$，每升一格少兩成。對數概似與導數為

$$
\ell(r)=N\ln(1-r)+N\bar J\ln r,\qquad
\frac{d\ell}{dr}=-\frac{N}{1-r}+\frac{N\bar J}{r}=0
\;\Rightarrow\;\widehat r=\frac{\bar J}{1+\bar J}.
$$

換回 $b=-\log_{10}r/\delta_m$，並以 $u=\bar m-M_c=\delta_m\bar J$ 表示平均超額，

$$
\widehat b=\frac{1}{\delta_m\ln10}\,\ln\!\left(1+\frac{\delta_m}{\bar m-M_c}\right).
$$

這就是取整資料的精確最大概似解（Guttorp 與 Hopkins 1986；Tinti 與 Mulargia 1987）。「精確」是指它是離散模型的最大值，沒有用近似，抽樣誤差仍在。全部地震都落在最低一格時 $\bar J=0$，公式給出 $b\to\infty$；這是邊界解，只表示樣本太少或範圍太窄，沒有資訊能估出斜率，正式使用的程式要先擋下這種情況；本頁的示範函式為了簡短省略了這個檢查。式中用的是箱心 $M_c$，不再減半箱；把箱心和箱界混用是最常見的程式錯誤。
%! eq(10**-.1,.794,3)

### 三個公式的關係

令 $\epsilon=\delta_m/u$，把三個公式都展開：

$$
\begin{aligned}
\widehat b_{\rm naive}\,u\ln10&=1,\\
\widehat b_{\rm Utsu}\,u\ln10&=\frac{1}{1+\epsilon/2}=1-\frac{\epsilon}{2}+\frac{\epsilon^2}{4}-\cdots,\\
\widehat b\,u\ln10&=\frac{\ln(1+\epsilon)}{\epsilon}=1-\frac{\epsilon}{2}+\frac{\epsilon^2}{3}-\cdots .
\end{aligned}
$$

沒有修正的式子錯在第一階，Utsu 修正在第一階是對的，差別從 $\epsilon^2/12$ 開始，而且總是略低。所以箱寬 0.1 時 Utsu 幾乎夠用，箱寬變大就會露出破綻。

### 手算：十顆地震

十顆地震的規模是 2.5、2.5、2.5、2.6、2.6、2.7、2.8、3.0、3.2、3.6，$M_c=2.5$。總和 28.0，平均 2.80，$u=0.30$。

- 沒有修正：$0.4343/0.30=1.448$。
- Utsu：$0.4343/0.35=1.241$。
- 精確式：$\bar J=3$，$r=3/4$，$b=-\log_{10}(0.75)/0.1=1.249$。
%! eq(.4343/.3,1.448,3) and eq(.4343/.35,1.241,3) and eq(-np.log10(.75)/.1,1.249,3) and '未修正 1.448   Utsu 1.241   精確 1.249' in out('p03_hand')

@tabs 十顆地震=p03_hand; 取整偏誤模擬=p03_binning

### 箱寬多大會出事？

第二個分頁模擬 1000 顆、真值 $b=1$ 的目錄。箱寬 0.1 時，沒有修正的 Aki 式平均給 1.126，Utsu 0.996，精確式 1.001。箱寬 0.5（例如由震度換算的歷史規模）時，三者分別是 1.88、0.90 與 1.00。Tinti 與 Gasperini（2024）表 1、表 5 的對應值是 1.126 與 1.884、0.903、1.001，兩份獨立的模擬一致。
%! '0.10  1.126±0.039  0.996±0.031  1.001±0.031' in out('p03_binning') and '0.50  1.884±0.104  0.903±0.024  1.001±0.033' in out('p03_binning')

論文還提醒一個陷阱：取整讓沒有修正的 b 偏高，漏記讓 b 偏低，兩個錯誤有時剛好抵消。用了錯的公式卻得到「合理」的 1.0，不能當成公式正確的證據。同樣地，HORUS 學習期的未修正值 1.095 很接近論文採用的 1.084，也不能說明未修正的公式是對的；3.14 節會看到 1.084 來自完全不同的算法。

```{admonition} 取整規則也要一致
:class: pitfall
本站依 Biondini 等（2023）取整：$\lfloor10m+0.5\rfloor/10$，恰好在中點時進位。NumPy 的 `round` 採「取最近偶數」，再加上浮點數無法精確表示 2.45，兩種寫法會讓少數事件差一格。門檻比較也不要寫 `m >= 2.5`，規模已經取整到 0.1 時，用 `m >= 2.5 - 0.05` 可以避免 2.4999999 被漏掉。
```

### HORUS：自己寫與 SeismoStats 並列

SeismoStats 是公開的 Python 地震統計套件（Mirwald 等 2025）。

@tabs NumPy=p03_bvalue; SeismoStats=p03_bvalue_seismostats

兩邊的 b、標準誤與筆數完全相同。使用 SeismoStats 時有兩個細節：`mc` 要傳箱心 2.5，套件自己處理半箱；`ClassicBValueEstimator` 名稱雖然叫 classic，實作的是離散精確式，只有把 `delta_m` 設為 0 才會退回連續公式，這時得到的正是有偏誤的 1.095。

## 3.5 誤差有多大，需要多少顆

### 三種標準誤

**Aki 標準誤**來自 Fisher 資訊。$\ell''=-N/\beta^2$，所以 $\widehat\beta$ 的漸近變異是 $\beta^2/N$，換成 b：

$$
{\rm SE}(\widehat b)\approx\frac{\widehat b}{\sqrt N}.
$$

它假設規模真的服從指數分布。**Shi–Bolt 標準誤**（Shi 與 Bolt 1982）改用資料自己的散布。由 $\widehat b=1/(\ln10\,u)$，誤差傳播給出 $|d\widehat b/du|=\ln10\,\widehat b^2$，再乘上平均數的標準誤：

$$
{\rm SE}_{\rm SB}(\widehat b)=\ln10\;\widehat b^2\sqrt{\frac{\sum_i(m_i-\bar m)^2}{N(N-1)}} .
$$

指數分布的標準差等於平均數，所以大樣本下兩式接近。兩者明顯不同，就是規模分布不像指數的訊號。取整後的離散版本多一個修正，$b=1$、箱寬 0.1 時只有 0.2%，可以忽略。
%! eq((1-10**-.1)/(.1*np.log(10)*np.sqrt(10**-.1)),1.002,3)

### 區間不對稱

$b$ 是 $u$ 的倒數，$u$ 上下對稱的誤差換到 $b$ 就不對稱。幾何分布的平均超額標準誤是 $\delta_m\sqrt r/[(1-r)\sqrt N]$，令 $C=1/r=1+\delta_m/u$，把 $u\,(1\pm\sqrt{C/N})$ 代回精確式：

$$
b_{1,2}=\frac{1}{\delta_m\ln10}\ln\frac{C\pm\sqrt{C/N}}{1\pm\sqrt{C/N}},
$$

取正號得下端 $b_1$，取負號得上端 $b_2$。拿 Tinti 與 Gasperini（2024）表 11 的一組數字驗算（那是 3.10 節「正差」法的結果，這裡只借它的 $b$ 與 $N$）：$b=1.0263$、$N=460$，得到往下 0.0458、往上 0.0503，與印出的 0.04581、0.05032 相同。這是 Tinti 與 Gasperini（2024）式 18、19 的內容，平均數近似常態時適用（取負號那一端至少要 $N>C$，否則對數裡會出現零或負數），論文建議 $N$ 至少 30 到 40。

%! (lambda C,h: eq(1.026253-10*np.log10((C+h)/(1+h)),.04581,4) and eq(10*np.log10((C-h)/(1-h))-1.026253,.05032,4))(10**.1026253,(10**.1026253/460)**.5)

**手算。** 十顆的例子有 $C=4/3$，$\sqrt{C/N}=0.365$，得 $b_1=0.95$、$b_2=1.83$。估計值 1.249 往下 0.30、往上 0.58。這個例子只有十顆，數字用來看不對稱，不能當成可靠的區間。$N=1000$ 時兩側只差百分之幾，寫成 $\pm$ 就可以。
%! '1σ 區間 [0.95, 1.83]：向下 0.30，向上 0.58' in out('p03_hand') and eq(np.sqrt(4/30),.365,3)

### 需要多少顆？

相對誤差大約是 $1/\sqrt N$。$b\approx1$ 時：

| 想做到的事 | 需要的顆數 | 算法 |
|---|---|---|
| 標準誤 0.1 | 100 | $1/0.1^2$ |
| 標準誤 0.05 | 400 | $1/0.05^2$ |
| 95% 區間寬 ±0.05 | 1,537 | $(1.96/0.05)^2$ |
| 分辨 1.0 與 1.1（功效 80%） | 每組 1,727 | $2(1.96+0.84)^2/(\ln1.1)^2$ |
%! eq((1.96/.05)**2,1537,0) and eq(2*2.8**2/np.log(1.1)**2,1726,0) and np.ceil(2*2.8**2/np.log(1.1)**2)==1727

最後一列用到 $\ln\widehat b$ 的標準誤約為 $1/\sqrt N$，不隨 $b$ 改變。它說明為什麼小區域的 b 值圖很難讀：每格 100 顆，單格標準誤就有 0.1，兩格之間差 0.28 才剛到 95% 的界線。
%! eq(1.96*np.sqrt(2)*.1,.28,2)

### 外推時的總誤差

由小地震推算大地震，誤差有兩個來源：門檻以上的顆數 $N$，以及 b。對 $\ln N(\ge m)=\ln N-\beta h$ 做誤差傳播，假設計數是 Poisson、且與 b 的估計互相獨立，

$$
\operatorname{Var}[\ln\widehat N(\ge m)]\approx\frac1N+\frac{(\beta h)^2}{N}.
$$

以 $N=13877$、$b=0.977$、$h=2.5$ 代入，$\beta h=5.62$，相對誤差是 $\sqrt{(1+31.6)/13877}=4.8\%$，也就是 $50.2\pm2.4$ 顆。b 的部分占了 97%。
%! eq(.9766*np.log(10)*2.5,5.62,2) and eq(5.622**2,31.6,1) and eq(np.sqrt(32.6/13877)*100,4.8,1) and eq(31.6/32.6*100,97,0)

@tabs 外推與實際比較=p03_extrapolate

上式適合預測**另一段**時間的顆數，那時還要再加上未來計數的波動。拿同一段資料的 27 顆來對照是另一個問題：這 27 顆已經參與了 $N$ 和 $\widehat b$ 的估計，會把擬合往自己拉近，殘差的變異因此比較小。令 $k=h/\delta_m$、$p=r^k$，給定 $N$，

$$
\operatorname{Var}\bigl[N_{\rm obs}-N\widehat p\,\bigr]\approx N\left[p(1-p)-\frac{k^2p^2(1-r)^2}{r}\right].
$$

第一項是二項分布的變異，第二項是估 b 所用掉的部分。第二項用 delta 法得到：幾何分布的 $\operatorname{Var}(\widehat r)=r(1-r)^2/N$，而 $dp/dr=kp/r$，所以 $\operatorname{Var}(N\widehat p)=N^2(kp/r)^2\,r(1-r)^2/N$，化簡就是它。相減而不是相加，是因為 $\widehat r$ 是有效估計，殘差 $N_{\rm obs}-N\widehat p$ 與 $\widehat p$ 近似不相關，於是 $\operatorname{Var}(N_{\rm obs})=\operatorname{Var}(\text{residual})+\operatorname{Var}(N\widehat p)$。照這個算，27 顆與 50 顆差了 3.5 個標準差；把門檻提高到 4.0，差距縮小到 1.7 個標準差。餘震成群會讓真正的波動更大，所以倍數只能當參考。它傳達的訊息仍然清楚：從 M2.5 到 M5 用同一條直線外推，在這份目錄行不通，而且誤差棒完全沒有提醒我們，因為它假設直線成立。
%! '2.5   13877  0.977   50.2    2.4       3.5' in out('p03_extrapolate') and '4.0     458  1.135   33.6    4.4       1.7' in out('p03_extrapolate')

### 事件不獨立時

餘震群裡的地震，規模若仍是各自從同一個 GR 律抽出，$\widehat b$ 的標準誤不受影響，因為推導只用到規模的獨立，沒有用到時間。外推總數則不同：上一段的 $1/N$ 來自 Poisson 計數，地震成群時要乘上 Fano 比（第 2 頁）。真正會出問題的是完整度或規模尺度隨時間一起漂移：相鄰的地震一起偏大或偏小，有效樣本數比 $N$ 少。這時可以把一段時間或一個序列當成一塊來重抽（block bootstrap），見{doc}`第 2 頁 <p02_counts_likelihood>`。逐筆重抽的 bootstrap 和 Shi–Bolt 用的是同樣的獨立假設，只能確認公式沒算錯，補不了相依性。

系統誤差更不會因為顆數多而變小。1960–1980 年 M≥2.5 的 b 是 $0.519\pm0.005$，統計上非常精確，數值卻差了一半。
%! eq(D['b_at']['1960–1980|2.5'][1],.005,3)

## 3.6 為什麼不要對累積曲線畫迴歸線

GR 律畫出來是直線，很自然會想用最小平方法配一條線。這樣做有三個問題，都可以算出來。

**相鄰的點共用資料。** 規模 6 的地震同時出現在 M≥5、M≥4、M≥3 的累積數裡。給定總數 $N$、兩個門檻的超越機率 $P_i>P_j$，多項分布給出累積數的相關係數 $\sqrt{P_j(1-P_i)/[P_i(1-P_j)]}$。在大規模端約為 $\sqrt{P_j/P_i}$，$b=1$ 時相鄰兩點（差 0.1）的相關是 $\sqrt{0.794}=0.89$。迴歸公式卻把它們當成獨立的點。
%! eq(np.sqrt(10**-.1),.89,2)

**每個點的精確度差很多。** $\log_{10}N(\ge m)$ 的標準差約為 $0.434/\sqrt{N(\ge m)}$，1000 顆的點只有 0.014；到了只剩幾顆的地方，這個近似已經不可靠，但誤差顯然大了一個數量級以上。等權迴歸讓最右邊那顆地震和左邊一千顆有同樣的發言權，而且它離中心最遠，槓桿最大。
%! eq(.434/np.sqrt(1000),.014,3)

**殘差看起來很小。** 因為點與點相關，曲線一定平滑，$R^2$ 幾乎總是很高（1000 顆的完整合成目錄，中位數 0.99），迴歸報出的標準誤也小得不合理。

@tabs 合成目錄比較=p03_lsq

模擬的結果很清楚。1000 顆時，最大概似的散布是 0.032，直線法是 0.125，差了將近四倍，等於丟掉九成以上的資料。直線法報出的標準誤卻只有 0.021，所以它的「95% 區間」實際只包住真值 24%。資料增加到 10,000 顆，直線法的散布只降到 0.082，因為最右端永遠只有幾顆。
%! '1000  1.001±0.032  0.032  | 0.971±0.125  0.021   MLE 95%、直線 24%' in out('p03_lsq') and '10000  1.000±0.010  0.010  | 0.980±0.082  0.013' in out('p03_lsq') and (1-(.032/.125)**2)>.9

累積圖仍然值得畫。它最適合用眼睛找彎折的位置、看大規模端是否偏離。估計的工作交給平均數，診斷的工作交給圖。

## 3.7 完整規模：從哪裡開始相信目錄

### 定義

**完整規模**（magnitude of completeness，$M_c$）是指定的時間與區域內，幾乎所有地震都被記錄的最低規模。「幾乎」需要一個標準，例如偵測率 95% 或 99%，文獻很少明講，這也是各方法結果不同的原因之一。

$M_c$ 描述觀測能力。它和模型的輸入門檻 $m_0$、預報的目標門檻 $m_T$ 是三個不同的量。規模比較時還要先統一是箱心還是箱界。

```{pycell}
show_diagram("d03_thresholds", caption="取整與三個門檻。輸入門檻 m₀ 用箱左界 2.45，名目值 2.5；目標門檻名目 5.0。完整規模 Mc 是目錄的性質，要由資料估計。")
```

### 漏記怎麼把 b 拉低：手算

假設某區的 $b$ 永遠是 1，每年活動也一樣。前段時間只記得到 M≥3，後段時間 M≥2 都記得到。後段有 1000 顆 M≥2，平均超額（箱寬 0.1）是 $0.1\times0.794/0.206=0.386$。前段時間長度相同，只留下 100 顆，都在 M≥3，相對於 2.0 的平均超額是 $1+0.386=1.386$。全部合在一起、門檻設 2.0：

$$
u=\frac{1000\times0.386+100\times1.386}{1100}=0.477,\qquad
\widehat b=\frac{1}{0.2303}\ln\left(1+\frac{0.1}{0.477}\right)=0.83 .
$$

多了 100 顆完全正確的大地震，b 就從 1 掉到 0.83。b 值偏低常被解讀成應力升高，這裡只是兩段觀測能力不同的資料被放在一起。
%! eq(.1*10**-.1/(1-10**-.1),.386,3) and eq((1000*.3862+100*1.3862)/1100,.477,3) and eq(np.log(1+.1/.477)/.23026,.83,2)

### 偵測率模型：把「漏記」寫成公式

Ogata 與 Katsura（1993）把記錄到的規模分布寫成 GR 律乘上**偵測機率**。偵測機率用常態累積分布：$q(m)=\Phi((m-\mu_d)/\lambda_d)$，$\mu_d$ 是一半測得到的規模，$\lambda_d$ 是由測不到到測得到的過渡寬度。要成為密度，還需要正規化。以 $\mu_d$ 為起點，分部積分加上配方：

$$
\int_{-\infty}^{\infty}\beta e^{-\beta(m-\mu_d)}\,\Phi\!\left(\frac{m-\mu_d}{\lambda_d}\right)dm
=\int_{-\infty}^{\infty}e^{-\beta v}\,\phi_{\lambda_d}(v)\,dv=e^{\beta^2\lambda_d^2/2},
$$

其中 $\phi_{\lambda_d}$ 是標準差 $\lambda_d$ 的常態密度，最後一步是常態分布的動差生成函數。於是

$$
f(m)=\beta\,e^{-\beta(m-\mu_d)-\beta^2\lambda_d^2/2}\;\Phi\!\left(\frac{m-\mu_d}{\lambda_d}\right).
$$

這個模型有兩個用途。一是直接拿來估計（下面的方法五），二是當作試驗場，看其他方法在真相已知時會答什麼。
%! abs(quad(lambda v: 2.3026*np.exp(-2.3026*v)*norm.cdf(v/.2),-3,15,points=[0])[0]-np.exp((2.3026*.2)**2/2))<1e-4

### 方法一：最大曲率（MaxC）

**最大曲率法**（maximum curvature，Wiemer 與 Wyss 2000）取非累積直方圖的最高一格當作 $M_c$。理由是：完整時越小的地震越多，柱子一開始變矮，就是開始漏記。

用上面的偵測率模型可以算出這個峰到底在哪裡。令 $f'(m)=0$，峰的位置 $z=(m-\mu_d)/\lambda_d$ 滿足 $\phi(z)/\Phi(z)=\beta\lambda_d$，$\phi$ 是標準常態密度。

| 過渡寬度 $\lambda_d$ | $\beta\lambda_d$ | 峰的位置 | 峰的偵測率 | 峰加 0.2 的偵測率 |
|---|---|---|---|---|
| 0.1 | 0.230 | $\mu_d+0.12$ | 88% | 99.9% |
| 0.2 | 0.461 | $\mu_d+0.12$ | 72% | 94% |
| 0.4 | 0.921 | $\mu_d-0.08$ | 43% | 62% |
%! eq(norm.pdf(1.156)/norm.cdf(1.156),.230,2) and eq(norm.cdf(1.156),.88,2) and norm.cdf(3.156)>.999
%! abs(norm.pdf(.597)/norm.cdf(.597)-.4605)<.002 and eq(norm.cdf(.5972)*100,72,0) and eq(norm.cdf(1.597)*100,94,0)
%! abs(norm.pdf(-.189)/norm.cdf(-.189)-.921)<.002 and eq(norm.cdf(-.189)*100,43,0) and eq(norm.cdf(.311)*100,62,0)

```{pycell}
from scipy.stats import norm
g = np.linspace(-1.2, 2.2, 400); B = np.log(10); fig = make_subplots(1, 2, horizontal_spacing=.12, subplot_titles=('偵測機率 q(m)', '記錄到的規模密度（對數軸）'))
for lam, color, dash in ((.1, PALETTE[2], 'dot'), (.2, ACCENT, 'solid'), (.4, PALETTE[1], 'dash')):
    q = norm.cdf(g/lam); f = B*np.exp(-B*g)*q; k = f.argmax(); show = f > 2e-3
    fig.add_scatter(x=g, y=q, mode='lines', name=f'過渡寬度 {lam}', legendgroup=str(lam), line=dict(color=color, dash=dash, width=2), row=1, col=1)
    fig.add_scatter(x=[g[k]], y=[q[k]], mode='markers', marker=dict(color=color, size=10, line=dict(color='white', width=1)), showlegend=False, hovertemplate='峰的位置 %{x:.2f}<br>偵測率 %{y:.0%}<extra></extra>', row=1, col=1)
    fig.add_scatter(x=g[show], y=f[show], mode='lines', showlegend=False, legendgroup=str(lam), line=dict(color=color, dash=dash, width=2), row=1, col=2)
    fig.add_scatter(x=[g[k]], y=[f[k]], mode='markers', marker=dict(color=color, size=10, line=dict(color='white', width=1)), showlegend=False, hoverinfo='skip', row=1, col=2)
fig.update_xaxes(title_text='規模減去 μ_d'); fig.update_yaxes(tickformat='.0%', row=1, col=1); fig.update_yaxes(type='log', tickvals=[.01, .1, 1], ticktext=['0.01', '0.1', '1'], title_text='相對密度', row=1, col=2)
apply_layout(fig, title='b = 1 時，直方圖的峰（圓點）落在偵測率多少的地方？', height=400, legend=dict(orientation='h', y=-.22), hovermode='closest'); fig
```

所以在這個偵測模型下，過渡越寬，峰值離完整規模越遠；過渡極窄時，兩者才會接近。實務上會加 0.2（Woessner 與 Wiemer 2005），過渡窄的時候夠用，過渡寬的時候仍然不夠。把不同年代或不同地區混在一起，過渡就會變寬。

### 方法二：適合度檢定（GFT）

**適合度法**（goodness-of-fit test，Wiemer 與 Wyss 2000）對每個候選門檻估 $b$，產生對應的 GR 累積曲線 $S_k=N\widehat r^{\,k}$，與觀測的累積數 $B_k$ 比較：

$$
G=100\left(1-\frac{\sum_k|B_k-S_k|}{\sum_kB_k}\right).
$$

取第一個 $G$ 達到 90 或 95 的門檻。名稱裡雖然有 test，$G$ 是相符的百分比，不是信賴水準，95 也不對應 5% 的誤報率。它的好處是不隨樣本數變嚴格，壞處也一樣：樣本再大，仍會容忍 5% 的系統偏離。

### 方法三：b 值穩定

**b 值穩定法**（Cao 與 Gao 2002）利用無記憶性：完整之後，門檻往上提，b 不應該再變。Woessner 與 Wiemer（2005）的判準是，把目前門檻的 b 與往上五個門檻的平均比較，差距小於一個標準誤就停：

$$
\left|\frac15\sum_{k=0}^{4}\widehat b(m+k\delta_m)-\widehat b(m)\right|\le {\rm SE}[\widehat b(m)] .
$$

這裡有一個隱藏的樣本效應。樣本小，標準誤就大，很容易「穩定」；樣本大，一點點漂移都過不了。同一個地區，把資料加倍，$M_c$ 的答案可能會往上移。還要留意各家寫法不同：SeismoStats 的論文由 $k=1$ 加起，程式則包含 $k=0$。本頁的表與圖都包含 $k=0$；改成由 $k=1$ 加起，答案可能上移 0.1 到 0.3。標準誤用 Aki 或 Shi–Bolt 公式、最少要幾筆資料，也會讓結果移動一格。

### 方法四：KS 距離

**Kolmogorov–Smirnov 距離**是兩條累積分布的最大差距，$D_{\rm KS}=\max_m|\widehat F(m)-F_{\widehat b}(m)|$。做法是對每個候選門檻模擬很多份同樣大小的 GR 樣本，看觀測的距離在模擬中排第幾；p 值第一次達到 0.1 的門檻就是 $M_c$。

關鍵的一步是**每次模擬都要重新估一次 b**。觀測資料的 $\widehat b$ 是用同一批資料配出來的，距離天生偏小；模擬時若沿用固定的 $\widehat b$，模擬的距離就會偏大，p 值也跟著偏大，不完整的門檻因此容易過關。本站用 1000 份 $b=1$、每份 300 顆的完整目錄測試，名目 10% 的檢定，重估 b 的版本拒絕了 10%，不重估的只拒絕 3%。這是 Lilliefors（1969）早就指出的問題。SeismoStats 1.0.1 的 `ks_test_gr` 屬於後者；同一套件的 `p_lilliefors` 則用 Lilliefors 檢定處理。
%! eq(D['ks_size']['refit']*100,10,0) and eq(D['ks_size']['fixed']*100,3,0)

KS 對大樣本很嚴格，換算、取整留下的小痕跡都會被抓出來。學習期的直方圖在 2.0 有 6,377 顆，左右兩格是 4,945 與 5,207，這種突起很像是規模堆在整數上（heaping），而不是漏記造成的，KS 照樣會拒絕。
%! D['open']['heap']['2.0']==6377 and D['open']['heap']['1.9']==4945 and D['open']['heap']['2.1']==5207

### 方法五：全規模範圍

前面四種都丟掉門檻以下的資料。**全規模範圍法**用偵測率模型同時擬合整條分布，一次得到 $b$、$\mu_d$、$\lambda_d$，再依想要的偵測率換算 $M_c$，例如 $\mu_d+2\lambda_d$ 對應 98%。Woessner 與 Wiemer（2005）的 EMR（entire magnitude range）是同類的做法，在 $M_c$ 以下用常態累積分布描述偵測率，以上視為完整。

目標函數沒有封閉解，要用數值最大化。三個參數、一百多個規模箱，每次計算只要一次向量運算。需要小心的是溢位（用 log-sum-exp）與多個起點。

@tabs 全規模範圍法=p03_wholerange

參數回復能找回真值，支持程式的實作正確，但那份資料是由同一個模型產生的，不能證明模型適合真實目錄。用在 HORUS 上，1990–2002 年的過渡寬度是 0.39，寬得不像單一時期的測站，比較像十三年間網路逐漸改變後疊起來的結果。這個方法最怕偵測率的形狀假設錯誤，因為 $b$ 會去遷就它：1981–1989 年的 $b=0.86$ 就低於其他方法。
%! '1990–2002  1.07  2.19  0.39   3.0' in out('p03_wholerange') and '1981–1989  0.86' in out('p03_wholerange')

### 五種方法用在同一份目錄

@tabs NumPy 自己寫=p03_mc; SeismoStats=p03_mc_seismostats

把輸出整理成一張表，MaxC 已加 0.2，KS 用重估 b 的版本，最後一欄是 Lolli 等（2020）對義大利本土的判斷（由 Biondini 等 2023 引述）。

| 期間 | MaxC+0.2 | b 穩定 | KS | 文獻 |
|---|---|---|---|---|
| 1960–1980 | 2.9 | 4.2 | 4.3 | 4.0 |
| 1981–1989 | 2.4 | 3.0 | 3.0 | 3.0 |
| 1990–2002 | 2.2 | 2.7 | 2.8 | 2.5 |
| 2003–2004 | 2.1 | 1.9 | 3.6 | 2.1 |
| 2005–2011 | 1.4 | 2.0 | 2.3 | 1.8 |
%! all(s in out('p03_mc') for s in ('1960–1980    5144   2.7    3.0    4.1    4.2    4.3','1981–1989   11188   2.2    2.0    2.8    3.0    3.0','1990–2002   34205   2.0    2.0    2.1    2.7    2.8','2003–2004    3469   1.9    1.9    nan    1.9    3.6','2005–2011   75113   1.2    1.2    1.5    2.0    2.3'))

**b 穩定法大致重現了文獻的年代階梯**，KS 略高一些，兩者都用到規模分布的形狀。MaxC 加 0.2 在前三個年代比文獻低 0.3 到 1.1，和前面「過渡寬時偏低」的算式方向一致。2003–2004 年只有三千多顆，KS 跳到 3.6，GFT 的 95% 甚至沒有任何門檻達標，那兩年的分布形狀不規則，單一方法的答案不能用。

1990–2002 年，b 穩定與 KS 都比文獻的 2.5 高 0.2 到 0.3。原因可能是殘留的漏記，也可能是小規模換算成 Mw 時的誤差，或者分布本來就不是完美的指數，單看規模分布分不出來。這會影響本站的輸入門檻，3.17 節會再處理。

```{admonition} SeismoStats 1.0.1 的兩個細節
:class: pitfall
兩個分頁的 MaxC 與 b 穩定完全一致，KS 有三個年代不同（例如 2005–2011 年是 2.3 對 1.9），主要原因就是模擬時有沒有重估 b；結果貼近 0.1 時，模擬的隨機性也會讓答案移動一格。

另一個細節比較隱蔽。`estimate_mc_b_stability` 用 `np.arange(mc, mc + 0.5, 0.1)` 產生五個門檻，浮點誤差讓 $M_c$ 為 1.7 與 3.9 時多出第六個，加總後卻仍除以 5，平均 b 因此虛增約兩成。這兩個門檻的判準值會突然飆高，幾乎不可能被選上。使用時應把每個門檻的判準值印出來看。
```
%! 'Mc=1.7：np.arange 取到 6 個門檻' in out('p03_mc_seismostats') and '2005–2011      1.2          2.0    1.9' in out('p03_mc_seismostats')

### 計算量與檢查

這幾種方法看似要反覆掃過幾十萬筆規模，其實只需要一次直方圖。取整後的規模頂多七十幾格，門檻以上的顆數與平均都可以由直方圖從右往左累加得到，因此全部候選門檻的 b 合起來只要幾十次加法。真正花時間的是 KS：每個門檻要模擬幾百到幾千份同樣大小的目錄。直接模擬各格的顆數，或像程式中那樣把模擬值立刻壓成直方圖，就不必保留每顆地震。

判斷估壞的徵兆有四個：不同方法差超過 0.5；$M_c$ 落在搜尋範圍的邊緣；門檻往上提 b 仍持續上升；或直方圖有兩個峰。出現任何一個，都應該回頭切開年代或地區，不要取平均。

### 指數分布這個前提成立嗎？

以上五種方法都把 GR 律當成前提，所以最後要直接檢查它。**Lilliefors 檢定**是「參數由資料估計」版本的 KS 檢定，適用連續值。取整的規模要先依指數分布隨機攤回各自的箱內，重複多次取平均 p 值（Herrmann 與 Marzocchi 2021 的做法）。平均之後的 p 值不再精確對應誤報率，適合拿來比較門檻，不適合當成嚴格的 5% 檢定。

@tabs SeismoStats 的 Lilliefors 檢定=p03_exponential_seismostats

輸出的 0.001 是查表的下限，表示證據至少這麼強。2005 年以後，M≥2.5 沒有偏離指數的證據（p 值 0.83 與 0.59）。1990–2002 年在測試的四個門檻中，要到 M≥3.0 才沒有被拒絕，和前面兩種方法的 2.7、2.8 方向一致。1960–1980 年連 M≥4.0 都被拒絕，這和 b 穩定、KS 給出的 4.2、4.3 相容：4.0 可能仍略低於當時真正完整的規模。
%! '3.0: 0.172 (N=3255)' in out('p03_exponential_seismostats') and '2.5: 0.830 (N=3532)' in out('p03_exponential_seismostats') and '2.5: 0.590 (N=10541)' in out('p03_exponential_seismostats') and '4.0: 0.001 (N=611)' in out('p03_exponential_seismostats')

沒有被拒絕，也不能證明分布就是指數。樣本少的時候，檢定本來就看不出偏離；118 顆的 0.41 能說的很有限。

### 事先切過的目錄

直方圖的峰也可能是收錄規則造成的。從資料中心下載時設定 M≥2.5，或拿別人已經篩過的檔案，如果真正的峰在 2.5 以下，最高的一格就會落在 2.5，MaxC 回答 2.7，看起來像量出了完整規模，其實只是讀回自己的篩選條件。（真正的峰若在門檻之上則不受影響：1960–1980 年切在 2.5，峰仍在 2.7。）這是一種**選擇效應**。估 $M_c$ 要用未經規模篩選的原始目錄，也要先看目錄論文說明的收錄門檻。b 穩定與 KS 在這種情形下只會回答「門檻以上沒有偏離」，同樣無法得知門檻以下曾經記到多少。

### 規模為 0 的紀錄

還有一個資料問題要先處理。學習期的 R 內有 24,951 筆規模恰為 0 的紀錄，99% 在 2003 年以前，規模不確定度也幾乎都是 0，看起來是沒有可用規模時填入的代碼。直接把整欄丟進 MaxC，最高的一格就是 0.0，答案會變成 0.2。本頁一律先排除這些紀錄。
%! D['open']['zero']==24951

## 3.8 完整規模隨時間與地點改變

### 一個總數會被新資料主導

把 1990–2011 年整段一起算，MaxC 加 0.2 得到 1.5。這個數字對 1990 年代完全不適用。2005 年以後的小地震數量遠多於以前，直方圖的峰由新資料決定。b 穩定法與 KS 在同一段資料給 2.8，因為混合之後的分布要到更高的門檻才像指數。**先切年代，再估 $M_c$**，順序不能反。
%! '1990–2011  112787   1.3    1.9    2.0    2.8    2.8' in out('p03_mc')

```{pycell}
y = D['yearly']; fig = go.Figure()
fig.add_scatter(x=y['year'], y=y['maxc'], mode='markers', name='逐年 MaxC＋0.2', marker=dict(color=PALETTE[1], size=6, symbol='square'))
fig.add_scatter(x=y['year'], y=y['stab'], mode='lines+markers', name='三年窗 b 穩定', line=dict(color=ACCENT, width=2), marker=dict(size=4))
fig.add_scatter(x=[1960, 1981, 1990, 2003, 2005, 2021], y=[4.0, 3.0, 2.5, 2.1, 1.8, 1.8], mode='lines', name='文獻（Lolli 等 2020）', line=dict(color='#555555', dash='dash', shape='hv'))
fig.update_xaxes(title_text='年（三年窗標在最後一年）'); fig.update_yaxes(title_text='名目完整規模 Mw', range=[0, 4.5])
apply_layout(fig, title='測試區 R 的完整規模：1960–2021', height=420, legend=dict(orientation='h', y=-.2)); fig
```

逐年的點至少要有 100 筆正規模才估計；三年窗則要求門檻以上至少 100 筆。1960 年代的點大多落在 3 附近，低於文獻的 4.0：三年只有兩三百顆，b 穩定法的標準誤很大，一點樣本就「通過」了，這正是前面說的樣本效應。把 1960–1980 年合起來算，答案才回到 4.2。1982 與 1983 年還有很低的點，同樣不可信。逐年的估計適合找轉折的年份，不適合直接當門檻。

2005 年之後，三年窗在 1.6 到 2.3 之間起伏。相鄰的三年窗共用三分之二的資料，曲線看起來平滑，不代表每一點都是獨立的證據。大序列會讓完整度暫時變差，這是下一節的主題；但 2011 年的窗含有 2009 年的 L’Aquila 序列，估計值仍是 1.9，所以不能把每一次起伏都歸給大地震。另外，發報時只能使用截止在發報之前的窗，用前後各一年的置中窗會偷看到未來的資料。

### 同一年代，不同地點

```{pycell}
cells = italy.testing_cells(); mc = np.array([np.nan if v is None else v for v in D['cells']['mc']], float); n = np.array(D['cells']['n']); ok = np.isfinite(mc)
geo = dict(type='FeatureCollection', features=[dict(type='Feature', id=int(r.cell), geometry=dict(type='Polygon', coordinates=[[[float(a), float(b)] for a, b in zip(r.corner_lon[::-1], r.corner_lat[::-1])]])) for r in cells.itertuples()])
fig = go.Figure(go.Choropleth(geojson=geo, locations=cells.cell, z=np.zeros(len(cells)), colorscale=[[0, '#dddddd'], [1, '#dddddd']], showscale=False, marker_line_width=.5, hoverinfo='skip'))
fig.add_trace(go.Choropleth(geojson=geo, locations=cells.cell[ok], z=mc[ok], colorscale=SEQUENTIAL, colorbar_title='名目 Mc', marker_line_width=.5, customdata=n[ok], hovertemplate='格 %{location}<br>Mc=%{z:.1f}<br>N=%{customdata}<extra></extra>'))
fig.update_geos(fitbounds='locations', visible=False, showcoastlines=True, coastlinecolor='rgba(120,130,150,0.6)', projection_type='mercator')
apply_layout(fig, title=f'學習期各格的 MaxC＋0.2（{ok.sum()} 格可估，灰色 {(~ok).sum()} 格不足 100 顆）', height=520); fig
```

177 格中只有 105 格有足夠的正規模事件。可估的格子由 0.8 到 2.9，其中 6 格高於 2.5。MaxC 容易偏低，真正不完整的格數可能更多，但沒有測站的偵測紀錄就無法確認。測站的分布、離岸的距離與區域噪音都會造成這種差異，義大利外海尤其明顯；Biondini 等（2023）選測試格時排除了外海，理由就是當地目錄完整度差。
%! sum(v is not None for v in D['cells']['mc'])==105 and sum(v is not None and v>2.55 for v in D['cells']['mc'])==6 and min(v for v in D['cells']['mc'] if v)==.8 and max(v for v in D['cells']['mc'] if v)==2.9

灰色格子的 $M_c$ 是未知，不能填成 0，也不能填成鄰格的值就當作已經驗證。需要連續的地圖時，可以把鄰格合併到固定顆數，並把合併半徑一起畫出來。

## 3.9 大地震之後的幾小時

大地震剛發生時，主震還沒停的震波（尾波）蓋過小地震最早的訊號（初動），餘震又密集重疊，偵測程式與人工判讀都分不開。這叫做**短期餘震不完整**（short-term aftershock incompleteness，STAI）。Helmstetter 等（2006）給了一條經驗式，主震規模 $M$、經過 $t$ 天：

$$
M_c(t)=M-4.5-0.75\log_{10}t .
$$


**手算。** 以 2016 年 10 月 30 日 Norcia 主震（HORUS 的 Mw 6.6）為例。一小時後 $t=1/24$，$M_c=2.1+0.75\times1.38=3.1$；一天後是 2.1。要降到 2.5，需要 $\log_{10}t=-0.4/0.75$，$t=0.29$ 天，約 7 小時。這是經驗式的時間尺度，不能保證 7 小時後就完整。若把這條線當成偵測率 50% 的位置（Tinti 與 Gasperini 2024 模擬時的用法），過渡寬度取 0.2，偵測率 95% 的規模還要高 $1.645\times0.2=0.33$，降到 2.5 就需要約 19 小時。
%! eq(24*10**((2.1+1.645*.2-2.5)/.75),19,0)
%! eq(6.6-4.5+.75*np.log10(24),3.1,1) and eq(10**(-.4/.75)*24,7,0)

```{pycell}
fig = make_subplots(1, 2, shared_yaxes=True, horizontal_spacing=.05, subplot_titles=[f"{t}（Mw {D[k]['main']}）" for t, k in (('L’Aquila 2009-04-06', 'laquila'), ('Norcia 2016-10-30', 'norcia'))])
for col, k in enumerate(('laquila', 'norcia'), 1):
    s = D[k]; t, mm = np.array(s['t']), np.array(s['m']); q = t <= 7; g = np.logspace(-3, np.log10(7), 80)
    fig.add_scattergl(x=t[q], y=mm[q], mode='markers', marker=dict(color=ACCENT, size=3, opacity=.4), name='目錄事件', showlegend=col == 1, row=1, col=col)
    fig.add_scatter(x=g, y=s['main']-4.5-.75*np.log10(g), mode='lines', line=dict(color=PALETTE[1], width=2), name='Helmstetter 等（2006）', showlegend=col == 1, row=1, col=col)
    fig.add_hline(y=2.45, line_dash='dot', line_color='#555555', row=1, col=col)
fig.update_xaxes(type='log', title_text='主震後天數', tickvals=[.001, .01, .1, 1, 7], ticktext=['0.001', '0.01', '0.1', '1', '7'], range=[-3, .9]); fig.update_yaxes(title_text='取整規模 Mw', range=[0, 6.8], col=1)
apply_layout(fig, title='主震後七天、50 公里內的記錄（虛線為輸入門檻 2.45）', height=440, legend=dict(orientation='h', y=-.2), hovermode='closest'); fig
```

左下角的空白就是漏記。數一數 Norcia 序列，M1.5–2.4 與 M≥2.5 的顆數比如下。若目錄完整且 $b=1$，比值應該是 $10-1=9$。

| 主震後 | M1.5–2.4 | M≥2.5 | 比值 |
|---|---|---|---|
| 0–1 小時 | 0 | 72 | 0 |
| 1–6 小時 | 24 | 285 | 0.08 |
| 6–24 小時 | 599 | 399 | 1.5 |
| 1–7 天 | 4,114 | 602 | 6.8 |
| 7–30 天 | 6,109 | 528 | 11.6 |
%! D['norcia']['frac_small']=={'0–1 h':[0,72],'1–6 h':[24,285],'6–24 h':[599,399],'1–7 d':[4114,602],'7–30 d':[6109,528]} and eq(4114/602,6.8,1) and eq(6109/528,11.6,1) and eq(24/285,.08,2)

第一個小時連一顆 M2.4 以下的都沒有記到。這對短期預報影響很大：最需要資料的時候，資料最不完整。怎麼在預報裡處理它，留到{doc}`第 7 頁 <p07_short_term>`。對 b 值來說，結論是餘震序列不能用平時的 $M_c$。

## 3.10 規模差：不知道 Mc 也能估 b

固定門檻要高過整段時間最差的 $M_c$，才能避開 STAI，代價是丟掉大部分資料。van der Elst（2021）提出 **b-positive**：不用規模本身，改用時間上相鄰兩顆的規模差，而且只留正的差。

### 先看完整目錄：兩個指數變數的差

令 $X,Y$ 為獨立的指數超額，率都是 $\beta$，$D=Y-X$。對 $z\ge0$，先固定 $X=x$，$Y$ 超過 $x+z$ 的機率是 $e^{-\beta(x+z)}$，再對 $x$ 平均：

$$
P(D>z)=\int_0^\infty\beta e^{-\beta x}\,e^{-\beta(x+z)}\,dx=\tfrac12e^{-\beta z}.
$$

另一側對稱，所以 $D$ 的密度是 $\frac\beta2e^{-\beta|z|}$，稱為 Laplace 分布。只看正的那一半，條件分布 $P(D>z\mid D>0)=e^{-\beta z}$ 又回到同一個 $\beta$ 的指數分布。因此，把正差當成「規模超額」代進 3.4 節的公式，就能估 b，而且式子裡完全沒有出現 $M_c$。

### 為什麼漏記時仍然成立

重點在條件機率。令前一顆記錄到的規模為 $a$，下一顆發生在時刻 $t_i$，當時的偵測機率是 $q_i(m)$。給定規模差超過 $D_c$，也就是 $m_i>a+D_c$，

$$
P(m_i>a+D_c+z\mid m_i>a+D_c)=
\frac{\int_{a+D_c+z}^{\infty}\beta e^{-\beta m}q_i(m)\,dm}{\int_{a+D_c}^{\infty}\beta e^{-\beta m}q_i(m)\,dm}.
$$

只要 $q_i(m)=1$ 對所有 $m\ge a+D_c$ 成立，分子分母的 $q_i$ 就都消失，比值等於 $e^{-\beta z}$，不論 $a$ 是多少。對 $a$ 平均之後仍是 $e^{-\beta z}$。

所以 b-positive 需要的條件是：**剛剛才記到一顆規模 $a$ 的地震，此刻比它大 $D_c$ 以上的地震就一定記得到**。這比「整段時間 M≥$M_c$ 都完整」弱得多，每一顆前面的地震自動提供了當下的門檻。$D_c$ 是安全餘裕，因為剛好記到一顆 $a$，並不代表規模 $a$ 的偵測率是 100%。

### 那負的差呢？

負差可以把時間倒過來看：給定後一顆的規模 $a'$，前一顆超過 $a'+D_c$。需要的條件變成「前一顆發生的時刻，$a'+D_c$ 以上都完整」。大震之後 $M_c$ 隨時間下降，前一刻的完整度比後一刻略差，負差因此稍微吃虧。相鄰兩顆只隔幾分鐘時，$M_c$ 通常變化不大，兩者的差別也就很小；但主震後最初一兩分鐘變化很快，較大的餘震也會暫時蓋住後面的小地震，這時正差與負差不一定對等。

這解釋了 Tinti 與 Gasperini（2024）的結果。他們用合成餘震與真實的 Norcia 序列比較正差、負差與絕對差，找不到正差較佳的證據；真正有用的是把 $D_c$ 加大，論文稱為修剪（trimming）。

### 取整與樣本數

取整後的規模差也是格點值。兩個獨立幾何變數之差等於 $j$ 的機率是 $\frac{1-r}{1+r}r^{|j|}$，所以正差是由 $\delta_m$ 起跳的幾何分布，直接套用精確式，最低格填 $D_c$（至少 $\delta_m$）：

$$
\widehat b^{+}=\frac{1}{\delta_m\ln10}\ln\left(1+\frac{\delta_m}{\overline D-D_c}\right),\qquad D\ge D_c .
$$

標準的 b-positive 只用嚴格大於零的差，所以零差要丟掉。這不是因為零差不合模型：完整時，非負差 $D\ge0$ 也剛好是幾何分布。原因在條件：保留零差等於 $D_c=0$，要求規模 $a$ 本身就完整記錄，沒有任何安全餘裕。注意不等號：連續推導寫 $D>D_c$，取整後的公式用 $D\ge D_c$，差一整格。$b=1$ 時，正差占 $r/(1+r)=44\%$，零差占 11%。在完整的目錄上使用 b-positive，樣本少了一半以上，標準誤變成 1.5 倍；$D_c$ 提高到 0.5，只剩 18%。
%! eq(10**-.1/(1+10**-.1)*100,44,0) and eq((1-10**-.1)/(1+10**-.1)*100,11,0) and eq(1/np.sqrt(.4427),1.5,1) and eq(10**-.5/(1+10**-.1)*100,18,0)

**手算。** 依時間排列的七顆地震，規模是 3.0、2.8、3.4、3.1、3.2、2.9、3.3。相鄰差為 $-0.2$、$+0.6$、$-0.3$、$+0.1$、$-0.3$、$+0.4$。正差有 0.6、0.1、0.4，平均 0.367。取 $D_c=0.1$，$\widehat b^+=4.343\ln(1+0.1/0.267)=1.38$。取 $D_c=0.3$ 只剩 0.6 與 0.4，平均 0.5，得 $4.343\ln1.5=1.76$。只有兩三筆差值，兩個數字的誤差都接近一，差異沒有意義；重點是每一步都沒有用到 $M_c$，而且把七顆的順序調換，答案就會改變。b-positive 需要正確的時間順序。
%! eq((.6+.1+.4)/3,.367,3) and eq(4.3429*np.log(1+.1/.26667),1.38,2) and eq(4.3429*np.log(1.5),1.76,2)

### 差值彼此相關

相鄰的差共用一顆地震。連續、完整的情形下，$\operatorname{Cov}(D_i,D_{i+1})=-\operatorname{Var}(X)$，相關係數是 $-1/2$。取絕對值之後變成 $+1/3$（推導見{doc}`附錄 B <appendix_b_catalog>`）。正相關讓平均值的變異放大為 $1+2/3=1.67$ 倍，標準誤若照獨立樣本計算，會低估 $1-1/\sqrt{1.67}=23\%$，和 Tinti 與 Gasperini 模擬到的 22% 到 23% 吻合。他們因此建議：絕對差要用不重疊的配對（第 1、2 顆，第 3、4 顆……）；只取正差或只取負差時，模擬看不出相關的影響，可以用全部相鄰差。
%! eq((1-1/np.sqrt(5/3))*100,23,0)

### 模擬：真值已知時誰比較準

下面產生 400 份合成餘震，真值 $b=1$，時間依 Omori 律（餘震約以 $1/t$ 減少，第 5 頁），偵測率 50% 的位置依 Helmstetter 式隨時間下降，過渡寬度 0.2；沒有模擬大餘震再度遮蔽小地震。

@tabs 時變完整度模擬=p03_stai

| 估計法 | 平均 b | 散布 | 平均筆數 |
|---|---|---|---|
| 規模，MaxC+0.2 | 0.793 | 0.065 | 256 |
| 規模，MaxC+0.8 | 0.933 | 0.100 | 92 |
| 正差 ≥0.1 | 0.891 | 0.056 | 225 |
| 負差 ≥0.1 | 0.886 | 0.054 | 227 |
| 正差 ≥0.5 | 0.991 | 0.094 | 104 |
%! all(s in out('p03_stai') for s in ('0.793   0.065     256','0.933   0.100      92','0.891   0.056     225','0.886   0.054     227','0.991   0.094     104'))

用規模估計，MaxC 加 0.2 仍低估兩成，再多加 0.6 也沒有完全修好。規模差的偏誤小了一半，$D_c$ 提高到 0.5 之後只剩 1%。正差與負差的差別在 0.01 以內，遠小於各自的散布。代價是筆數剩下不到一半，散布變大。

### 用在 Norcia

Tinti 與 Gasperini 也分析了同一個序列：主震起算、50 公里內的前 1000 顆。本站用 2024 年版的 HORUS 重做。

@tabs NumPy=p03_bpositive; SeismoStats=p03_bpositive_seismostats

直接用規模時，b 隨門檻由 0.53 升到 1.18，沒有停下來。正差取 $D_c=0.1$ 得 $1.063\pm0.050$（461 筆），負差與不重疊的絕對差幾乎相同。論文表 11 的對應值是 $1.026\pm0.048$（460 筆），相差不到一個標準誤；兩邊的目錄版本不同。兩個分頁的 b 完全一致，標準誤 0.050 與 0.040 的差別來自 Aki 與 Shi–Bolt 公式。
%! '0.1   1.063±0.050 (N=461)  1.067±0.049 (N=471)  1.060±0.049 (N=467)' in out('p03_bpositive') and 'b-positive 1.063±0.040 (N=461)' in out('p03_bpositive_seismostats') and '0.534±0.017' in out('p03_bpositive') and '1.183±0.113' in out('p03_bpositive')

不過，$D_c$ 提高到 0.3 與 0.5 時，正差的 b 繼續上升到 1.26 與 1.36，沒有像模擬那樣停在一個值。可能是餘裕 0.1 不夠，也可能是這段序列的規模差本來就不是指數分布；只剩 190 筆時誤差也有 0.1。Shi–Bolt 比 Aki 小了兩成，同樣提示分布的形狀不太對。這種情況下，誠實的報告方式是把整條「b 對 $D_c$」的曲線列出來，不要只挑最像 1 的那個數字。
%! '1.261±0.070' in out('p03_bpositive') and '1.364±0.099 (N=190)' in out('p03_bpositive')

```{pycell}
b = D['bpos']; x = np.array(b['dc']); fig = go.Figure(); m_, s_ = np.array(b['sim_mean']), np.array(b['sim_sd'])
fig.add_scatter(x=np.r_[x, x[::-1]], y=np.r_[m_+s_, (m_-s_)[::-1]], mode='lines', fill='toself', fillcolor='rgba(120,120,120,.18)', line=dict(width=0), name='合成餘震，正差（平均 ±1 散布）', hoverinfo='skip')
fig.add_scatter(x=x, y=m_, mode='lines', line=dict(color='#777777', dash='dash'), name='合成餘震平均（真值 1）')
for key, label, color, sym, off in (('pos', 'Norcia 正差', ACCENT, 'circle', -.008), ('neg', 'Norcia 負差', PALETTE[1], 'square', .008)):
    v = np.array(b[key]); fig.add_scatter(x=x+off, y=v[:, 0], error_y=dict(type='data', array=v[:, 1], thickness=1, width=0), mode='markers+lines', marker=dict(color=color, symbol=sym, size=8), line=dict(color=color, width=1), name=label, customdata=v[:, 2], hovertemplate='b=%{y:.2f}<br>N=%{customdata}<extra></extra>')
fig.update_xaxes(title_text='差值門檻 D_c'); fig.update_yaxes(title_text='b 值')
apply_layout(fig, title='規模差估計對門檻的敏感度', height=420, legend=dict(orientation='h', y=-.22), hovermode='closest'); fig
```

### 怎麼選差值門檻

$D_c$ 的取捨和 $M_c$ 一樣，太小有偏誤，太大樣本不夠。每提高 0.1，$b=1$ 時筆數剩 79%，標準誤增加 12%。實務上可以從 $\delta_m$ 起逐步加到 0.5，畫出 b 與標準誤，找曲線變平的地方。因為每個 $D_c$ 的樣本是前一個的子集，曲線會自然平滑，相鄰兩點接近不算獨立的證據。若事前就知道規模誤差約 0.2，$D_c$ 至少應取同樣的大小，因為 0.1 的「正差」有很多只是測量誤差。
%! eq(10**-.1*100,79,0) and eq((10**.05-1)*100,12,0)

### 限制

b-positive 能處理的是**隨前一顆地震快速變動**的完整度。測站本來就收不到的小地震是另一回事：平靜時期記到一顆 M1.2，下一顆 M1.4 仍可能漏掉，條件就不成立（Lippiello 與 Petrillo 2024）。補救方式是先截到平時的 $M_c$ 以上再取差，或加大 $D_c$。

另外，它假設相鄰兩顆來自同一個 b。把相距幾百公里、性質不同的兩個區域混在一份目錄裡取差，前一顆的規模對後一顆的偵測能力沒有任何保證。它也只給 b，不給 $M_c$，不能拿來證明輸入門檻是完整的。

SeismoStats 還提供 **b-more-positive**（Lippiello 與 Petrillo 2024）：對每一顆，往後找第一顆大它 $D_c$ 以上的地震來配對，筆數多很多（$D_c=0.1$ 時有 991 筆）。這些差彼此重疊得更嚴重，套件因此改用 bootstrap 估誤差，得到的 0.054 並沒有比 461 筆的 b-positive 小。
%! 'b-more-positive 1.207±0.054 (N=991)' in out('p03_bpositive_seismostats')

## 3.11 完整規模不同的年代，怎麼合起來用

依文獻，1960 年起 M≥4 完整，丟掉可惜（3.7 節的診斷建議更保守的 4.2 左右，這裡先照文獻示範）；用 M≥2.5 又會出錯。有兩種做法可以把各年代「當時完整的那一段」合起來。

### 做法一：每顆減掉自己的 Mc

給定一顆地震發生在 $t_i$、且規模不小於當時的 $M_c(t_i)$，它的超額 $m_i-M_c(t_i)$ 服從同一個分布（連續時是指數，取整後是幾何）。因此只要 b 不隨時間改變，全部超額可以直接放在一起：

$$
\bar J=\frac1N\sum_i\frac{m_i-M_c(t_i)}{\delta_m},\qquad
\widehat b=\frac{1}{\delta_m\ln10}\ln\left(1+\frac1{\bar J}\right).
$$

這裡沒有對發生率做任何假設，活動可以忽高忽低。

### 做法二：每個規模箱有自己的觀測年數

**Weichert 法**（Weichert 1980）反過來看每個規模箱：第 $i$ 箱完整觀測了 $T_i$ 年，假設發生率在整段時間固定，則一顆地震落在第 $i$ 箱的機率正比於 $T_ir^i$，

$$
\ell(\beta)=\sum_in_i\ln\frac{T_i\,e^{-\beta m_i}}{\sum_kT_k\,e^{-\beta m_k}} .
$$

它是危害分析常用的方法，因為同時給出年發生率。代價是多了一個假設：率不變。早期活動若剛好較高，大規模箱會多出事件，b 就被壓低。

@tabs NumPy=p03_unequal; SeismoStats 的 Weichert=p03_unequal_seismostats

合併超額得 $0.979\pm0.008$，Weichert 得 0.976。1960–1980 年 M≥4 每年 29.1 顆，後來是 17 到 21 顆，率確實不固定，只是 1990 年以後的 M≥2.5 占了 88%，結果差異很小。換成一份以歷史大地震為主的目錄，兩種做法可能差很多。
%! '合併超額：b = 0.979 ± 0.008（N = 15829）' in out('p03_unequal') and 'Weichert：b = 0.976' in out('p03_unequal') and '1960–1980   4.0  1.061   29.1' in out('p03_unequal') and eq(13877/15829*100,88,0)

套件的數字是 0.974，和自己寫的差 0.002。原因是 SeismoStats 把沒有事件的規模箱從分母中省略，在 HORUS 有 10 個空箱；「這一格觀測了 52 年卻一顆都沒有」也是資料，應該保留。把自己的程式改成省略空箱，就得到 0.974。另外，`last_year` 要填觀測結束的**隔年**（2012），填 2011 會讓每段觀測都少一年。
%! 'last_year=2012: b = 0.974' in out('p03_unequal_seismostats') and eq(D['weichert']['nonempty'],.974,3) and eq(D['weichert']['all_bins'],.976,3) and D['weichert']['n_empty']==10

## 3.12 兩個 b 值真的不同嗎？

### 概似比檢定

兩組資料各有 $N_1,N_2$ 顆，估得 $\widehat b_1,\widehat b_2$。虛無假設是共用一個 b。把最大概似估計代回 $\ell=N\ln\beta-\beta\sum X$，因為 $\widehat\beta\sum X=N$，每組的最大值是 $N_i\ln\widehat\beta_i-N_i$。共用時，

$$
\widehat b_0=\frac{N_1+N_2}{N_1/\widehat b_1+N_2/\widehat b_2},\qquad
{\rm LR}=2\left[N_1\ln\frac{\widehat b_1}{\widehat b_0}+N_2\ln\frac{\widehat b_2}{\widehat b_0}\right].
$$

虛無假設成立時，LR 近似自由度 1 的卡方分布，超過 3.84 就在 5% 水準拒絕。這是連續規模的公式，取整資料用它是很好的近似；要精確，就把每組的概似換成幾何分布 $N\ln(1-r)+S\ln r$，$S$ 是超額格數的總和，共用的 $\widehat r_0=(S_1+S_2)/(N_1+N_2+S_1+S_2)$。若改用 AIC 比較，分開估多一個參數，兩者的 AIC 差是 $\mathrm{LR}-2$。這個檢定只需要四個數字，讀論文時可以直接用表中的 b 與 N 驗算。早期的處理見 Utsu（1966）。

**手算。** $b_1=1.0$（200 顆）、$b_2=1.2$（150 顆）。$\widehat b_0=350/(200+125)=1.077$，${\rm LR}=2[200\ln(1/1.077)+150\ln(1.2/1.077)]=2(-14.82+16.23)=2.82$，p 值 0.093。差了兩成，仍不足以排除抽樣波動。
%! eq(350/325,1.077,3) and eq(200*np.log(325/350),-14.82,2) and eq(150*np.log(1.2*325/350),16.23,2) and '2.82  0.093' in out('p03_btest')

@tabs 三種檢定=p03_btest

F 檢定用到「指數變數之和乘上 $2\beta$ 服從卡方分布」，在連續規模下對任何樣本數都精確，結果與概似比幾乎相同。取整後的規模在 30 顆時，誤報率仍是 5.1%。
%! '誤報率 0.050' in out('p03_btest') and 'n = 30, 30：誤報率 0.051' in out('p03_btest')

### 回到開頭：1980 年前後的義大利

現在可以回答最初的問題，比較 1960–1980 與 1990–2011，用離散版的 LR。

| 取法 | 1960–1980 | 1990–2011 | LR | p 值 |
|---|---|---|---|---|
| 都用 M≥2.5 | 0.519 | 0.977 | 1,496 | 極小 |
| 各用自己的 $M_c$（4.0、2.5） | 1.061 | 0.977 | 3.9 | 0.049 |
| 都用 M≥4.0 | 1.061 | 1.135 | 1.2 | 0.28 |
%! eq(D['lr_60_90_at25']['lr'],1496,0) and eq(D['lr_60_90_at_mc']['p_exact'],.052,3) and eq(D['lr_60_90_at_mc']['lr'],3.9,1) and eq(D['lr_60_90_at_mc']['p'],.049,3) and eq(D['lr_60_90_at4']['lr'],1.2,1) and eq(D['lr_60_90_at4']['p'],.28,2) and eq(D['b_at']['1990–2011|4.0'][0],1.135,3)

第一列的 LR 是 1,496，檢定告訴我們兩組不同，但沒有說為什麼不同。第二列剛好在 5% 邊緣：改用給定 $S_1+S_2$ 的精確條件檢定，p 值是 0.052，落到另一側。這種結果不該寫成「顯著」或「不顯著」。第三列連方向都反了。同一個檢定，換三種門檻得到三種結論，可見門檻的選擇比檢定公式重要。用較完整的門檻來看，資料沒有提供 b 值在 1980 年前後改變的明確證據。

### 找很多次，一定會找到

b 值時間序列通常用移動視窗畫：每 100 顆算一次，往前移幾顆再算一次。看圖的人會注意最高與最低的點。這等於做了很多次檢定，只報告最極端的一次。

@tabs 固定 b 的移動視窗=p03_windows; b-significance 檢定=p03_windows_seismostats

模擬的 b 從頭到尾都是 1，5000 顆切成 50 個不重疊的視窗，逐窗用 95% 檢定，平均有 2.5 窗「異常」，整張圖至少一窗異常的機率是 93%（若各窗完全獨立，是 $1-0.95^{50}=92\%$；這裡每一窗都和同一個整體 b 比較，只是近似獨立）。重疊視窗的圖上，最低點通常是 0.77、最高點 1.34，看起來像很有意義的起伏。要把整張圖的誤報率控制在 5%，單點的門檻得由 1.96 個標準誤提高到 3.8。
%! eq((1-.95**50)*100,92,0) and '最小 b：中位數 0.77；最大 b：中位數 1.34' in out('p03_windows') and '93%' in out('p03_windows') and '3.82' in out('p03_windows')

**b-significance 檢定**（Mirwald 等 2024）換一個問法：若 b 真的隨時間緩慢變化，相鄰視窗的 b 應該相近；若只是抽樣波動，相鄰的不重疊視窗應該無關。它計算相鄰視窗 b 值的自相關，並對所有切法取平均。整條序列只做一次檢定，沒有多重比較的問題。

合成目錄的 p 值是 0.65，沒有誤報。HORUS 學習期 M≥2.5 的 p 值小於 0.001，拒絕了「相鄰視窗無關」的假設，但這可能來自 b，也可能來自完整度或規模換算的變化；門檻提高到 3.0，p 值變成 0.052。變化減弱的方向和「完整度隨時間改變」一致，但顆數也由 13,877 降到 4,538，檢定力跟著下降，兩個原因分不開。
%! 'p=0.645' in out('p03_windows_seismostats') and 'N=13877' in out('p03_windows_seismostats') and 'p=0.000' in out('p03_windows_seismostats') and 'p=0.052' in out('p03_windows_seismostats')

這個主題有一篇標題很直接的論文：〈How to be fooled searching for significant variations of the b-value〉（Marzocchi 等 2020）。事先決定視窗、門檻與檢定，並用固定 b 的合成目錄跑一次完整流程，是最便宜的保險。

## 3.13 其他會製造假 b 變化的原因

### 規模尺度轉換

若兩個尺度的關係是 $M_2=a_sM_1+d_s$，把 $M_1=(M_2-d_s)/a_s$ 代進 GR 律，$b_1M_1=(b_1/a_s)M_2+{\rm const}$，所以 $b_2=b_1/a_s$。斜率 $a_s=2/3$ 時，$b_1=1$ 會變成 1.5。目錄中途更換規模種類，或只有部分事件重新換算，b 就會出現台階。平移 $d_s$ 不改變 b，但會改變門檻以上的顆數，$a$ 值跟著跳。

HORUS 已經把尺度統一，代價是大多數小地震的 Mw 是由其他規模換算來的代用值。換算式若在小規模端彎曲，同一份目錄的低門檻與高門檻就會給出不同的 b。

### 規模誤差

設觀測值 $m'=m+\varepsilon$，$\varepsilon\sim N(0,\sigma^2)$，與 $m$ 無關，而且 GR 律一直延伸到遠低於門檻的規模。觀測到的發生率是真實發生率與常態的卷積，

$$
\int_{-\infty}^{\infty}\beta e^{-\beta(m'-\varepsilon)}\phi_\sigma(\varepsilon)\,d\varepsilon=\beta e^{-\beta m'}\cdot e^{\beta^2\sigma^2/2}.
$$

形狀不變，b 不受影響；顆數卻多了 $e^{\beta^2\sigma^2/2}$ 倍，因為小地震多，被誤差推過門檻的小地震比被拉下去的大地震多。HORUS 學習期 M≥2.5 的規模不確定度中位數是 0.21，以 $b=1.084$ 計算，顆數膨脹 $e^{0.137}=1.15$ 倍。如果誤差隨規模或年代改變，倍數跟著改變，b 就會被牽動。

前提裡的「延伸到遠低於門檻」很重要。若真實規模在 $m_0$ 處突然截止，例如目錄先依真值篩選過，卷積要從 $m_0$ 開始積，結果多一個因子 $\Phi\bigl((m'-m_0)/\sigma-\beta\sigma\bigr)$，$\Phi$ 是標準常態的累積分布。在 $m'=m_0$ 處，倍率由 1.15 變成 0.34，截止點附近的分布會彎曲，b 也會被低估。離截止點兩三個 $\sigma$ 以上，因子才回到 1。
%! eq(np.exp((1.084*np.log(10)*.21)**2/2)*norm.cdf(-1.084*np.log(10)*.21),.34,2)
%! eq(D['open']['sig_median'],.21,2) and eq((1.084*np.log(10)*.21)**2/2,.137,3) and eq(np.exp(.1374),1.15,2)

### 除叢與人工事件

**除叢**（declustering）把餘震移走，只留主震。多數演算法把叢集中最大的一顆當成主震，小地震比較不容易是最大的，被移除的比例較高，b 因此下降。Mizrahi 等（2021）用加州目錄比較多種方法：全目錄 $b=1.01$，除叢後落在 0.73 到 1.00；用已知 b 的 ETAS 合成目錄也出現同樣的下降。這表示下降主要是演算法造成的。把「沒有被觸發的事件」定義為主震時，b 就沒有顯著改變。

除叢後的 b 不能隨意外推，用兩條直線就能看出來。全目錄是 $a-bm$，主震目錄是 $a_d-b_dm$，後者較平時，兩線必在

$$
m_x=\frac{a-a_d}{b-b_d}
$$

相交。舉例來說，除叢後 M≥3 剩下一半，$b$ 由 1.0 降為 0.9，則兩線在 M3 相差 $\log_{10}2=0.301$，再往上 $0.301/0.1=3.0$ 級就相交，也就是 M6.0。超過這個規模，擬合線會預測「主震比全部地震還多」，這不可能發生。Mizrahi 等以加州目錄算出的交點在 6.9 到 8.8，正是危害評估最在意的範圍。
%! eq(np.log10(2)/.1,3.0,1)

採石場爆破會混進小規模的事件，改變 b（Gulia 與 Gasperini 2021）；小事件變多時，預期的方向是偏高。HORUS 自 2012 年 5 月起標記非地震事件，本站已排除，更早的資料沒有這個旗標。

| 現象 | b 的方向 | 怎麼檢查 |
|---|---|---|
| 門檻低於 $M_c$ | 偏低 | b 對門檻的曲線 |
| 混合不同年代的 $M_c$ | 偏低 | 分年代的直方圖 |
| 取整沒有修正 | 偏高 | 換精確式再算 |
| 除叢 | 偏低 | 與全目錄比較 |
| 爆破混入 | 預期偏高 | 日夜與地點分布 |

## 3.14 為什麼預報實驗用 b = 1.084

本站的預報沿用 Biondini 等（2023）的 $b=1.084$。本頁由 M≥2.5 估得 $0.977\pm0.008$，差距是後者標準誤的 13 倍（兩者用同一批資料，這不是正式的差異檢定）。兩者並不矛盾，它們回答不同的問題。

論文說明，這個 b 是選來讓均勻 Poisson 模型（SUP）在學習期的預期目標數，剛好等於實際的 27 顆。也就是要求由 M≥2.5 的總數外推到 M≥5.0 時命中 27：

$$
13877\times10^{-2.5b}=27\;\Rightarrow\;b=\frac{\log_{10}(13877/27)}{2.5}=\frac{2.711}{2.5}=1.084 .
$$

論文沒有列出這個算式，這是本站用 2024 年版目錄重算的結果，三位小數完全吻合，應該就是它的來源。
%! eq(np.log10(13877/27),2.711,3) and eq(D['open']['secant'],1.084,3) and eq((1.084-.977)/.008,13,0)

幾何上，1.084 是累積曲線上兩點之間的**割線斜率**（取絕對值），只用到兩端的顆數；0.977 由全部規模的平均決定，而 M≥2.5 的平均主要由規模 3 以下的地震決定。如果分布是完美的直線，兩者應該一致。實際上 b 隨門檻一路緩升，0.977、1.014、1.049、1.135（門檻 2.5、3.0、3.5、4.0），割線就落在中間。
%! all(s in out('p03_bvalue') for s in ('b=0.977 ± 0.008','b=1.014 ± 0.015','b=1.049 ± 0.026','b=1.135 ± 0.050'))

割線的誤差有多大？分子分母中 27 的相對誤差是 $1/\sqrt{27}=19\%$，換成 b 是 $0.4343\times0.19/2.5=0.033$，比 0.008 大四倍。它犧牲精確度，換到「目標規模的總數正確」。
%! eq(.4343/np.sqrt(27)/2.5,.033,3)

對預報來說這個選擇合理。EEPAS 用小地震推算大地震，需要的是 M2.5 到 M5 之間的平均換算率；用 0.977 會多報將近一倍。但是引用時不能說「義大利的 b 值是 1.084」，也不能拿它和別處的最大概似 b 比較。同一篇論文的主震目錄用 1.176，論文說是以同樣的原則、由 12 顆目標決定，因此也不能直接解讀成主震的規模分布比較陡。本站沒有重算這個數字。

## 3.15 b 與 Mc 怎麼影響後面的模型

### 規模箱的分配：SUP、PPE

SUP 與 PPE 的總率由 M≥5 的目標估出，b 主要負責把它分到各規模箱。M≥5 的地震中，規模 6 以上占 $10^{-b}$：$b=0.977$ 時 10.5%，1.084 時 8.2%。實際的規模箱到 7.5 為止，扣掉上限後是 10.2% 與 8.0%，大規模端的期望數差 27%。這會進入{doc}`第 10 頁 <p10_testing>`的規模檢驗。
%! eq(D['impact']['0.977']['p6']*100,10.5,1) and eq(D['impact']['1.084']['p6']*100,8.2,1) and eq(D['impact']['0.977']['m6_share']*100,10.2,1) and eq(D['impact']['1.084']['m6_share']*100,8.0,1) and eq((D['impact']['0.977']['m6_share']/D['impact']['1.084']['m6_share']-1)*100,27,0)

### EEPAS 的 η

EEPAS 由 M2.5 以上的來源推算 M≥5，b 直接進入產能 $\eta=(1-\mu_E)\exp[-\beta(a_M+\beta\sigma_M^2/2)]$（$b_M=1$ 時），推導見{doc}`第 8 頁 <p08_psi_eepas>`。其他參數固定在 EEPAS-NW 的值，$b$ 由 1.084 改成 0.977，$\eta$ 由 0.0321 變成 0.0450，增加 40%。補償函數 $\Delta(m)$ 也含有 $\beta$，所以前兆率的實際變化要整條公式重算。重新擬合時 $a_M$ 等參數會吸收一部分，所以換 b 就要重估其他參數。
%! eq(D['impact']['1.084']['eta'],.0321,4) and eq(D['impact']['0.977']['eta'],.0450,4) and eq((D['impact']['0.977']['eta']/D['impact']['1.084']['eta']-1)*100,40,0)

### ETAS 的分支比

ETAS 假設規模 $m$ 的地震平均觸發 $\kappa(m)=Ke^{\alpha(m-m_0)}$ 顆直接後代。每顆地震平均的直接後代數（分支比）要對規模取平均：

$$
\int_{m_0}^\infty Ke^{\alpha(m-m_0)}\,\beta e^{-\beta(m-m_0)}\,dm=K\,\frac{\beta}{\beta-\alpha},\qquad\beta>\alpha .
$$

以 $\alpha=1.12$ 為例，$b=1.084$ 時後面的因子是 1.81，$b=0.977$ 時是 1.99。若誤用早期不完整資料得到 $b=0.6$，因子變成 5.3；$\beta\le\alpha$ 時積分發散，模型不再有穩定的長期平均。分支比還取決於 $K$ 與時間、空間窗，完整定義見{doc}`第 6 頁 <p06_etas>`。
%! eq(2.496/(2.496-1.12),1.81,2) and eq(.977*np.log(10)/(.977*np.log(10)-1.12),1.99,2) and eq(.6*np.log(10)/(.6*np.log(10)-1.12),5.3,1)

漏記對 ETAS 還有另一種影響：沒記到的地震也會觸發後代，它們的後代就被算成背景，或算到別的母震頭上。大震後的 STAI 則會讓模型以為餘震來得比較晚。

### EEPAS 的門檻補償

{doc}`第 8 頁 <p08_psi_eepas>`的 $\Delta(m)$ 補償輸入門檻以下沒有用到的小地震，前提是**門檻以上全部收到**。本站由 1960 年起一律使用 $m_0=2.45$，而 1960–1989 年的完整規模是 4.0 到 3.0，前提並不成立。那一頁的 8.9 節把貢獻依來源年代拆開，說明影響有多大。

## 3.16 方法對照表

### b 值估計

| 方法 | 主要假設 | 適用時機 | 主要弱點 |
|---|---|---|---|
| 累積曲線最小平方 | 各點獨立、等精度（不成立） | 只用來畫圖 | 散布大，區間嚴重過窄 |
| Aki | 連續、$M_c$ 以上完整 | 規模未取整 | 取整資料高估 12%（箱寬 0.1） |
| Utsu 半箱 | 同上，箱很小 | 箱寬 ≤0.1 | 箱寬 0.5 時低估一成 |
| 離散精確式 | 幾何分布、完整 | **一般情形的預設** | 仍受漏記影響 |
| 合併超額 | b 固定，$M_c(t)$ 已知 | 多年代目錄 | $M_c(t)$ 要事先給定 |
| Weichert | b 與率都固定 | 危害分析、歷史目錄 | 率改變時有偏誤 |
| b-positive | 前一顆加 $D_c$ 以上可測 | 餘震序列 | 樣本少一半，處理不了平時的漏記 |
| 全規模範圍 | 偵測率形狀已知 | 同時要 b 與偵測率 | 形狀錯時 b 跟著偏 |
%! eq((out('p03_binning').count('1.124')>0)*12.4,12.4,1)

### Mc 估計

| 方法 | 依據 | 適用時機 | 偏誤傾向 |
|---|---|---|---|
| MaxC+0.2 | 直方圖的峰 | 快速初查、小樣本 | 過渡寬或混合年代時偏低 |
| GFT 90／95 | 累積數相符比例 | 需要固定標準時 | 90% 常偏低，95% 可能無解 |
| b 穩定 | 無記憶性 | 數千顆以上 | 樣本小時偏低 |
| KS（重估 b） | 整條分布 | 中等樣本 | 大樣本或規模堆積時偏高 |
| 全規模範圍 | GR 乘偵測率 | 同質的一段時間 | 依賴偵測率的形狀 |

這些方法都假設完整的目錄服從指數分布。若真實分布不是指數，它們會把「形狀不合」誤報成「不完整」。Herrmann 與 Marzocchi（2021）分析高解析度目錄後，對這個前提提出疑問。獨立的證據來自測站：依各站的偵測紀錄計算偵測機率，或拿波形重新偵測的目錄對照。

## 3.17 換成自己的目錄：建議流程

1. **先看原始欄位。** 找出代表缺值的規模（HORUS 的 0）、規模種類、非地震旗標與取整方式。
2. **依測站或處理方式的改變切年代**，每段各畫累積圖、直方圖與「b 對門檻」曲線。
3. **至少用兩種原理不同的方法估 $M_c$**，例如 MaxC+0.2 與 b 穩定，再和目錄論文比較。不一致時，找出是哪些年份或格子造成的。
4. **排除或另外處理大震後的時段。** 用 Helmstetter 式估計需要排除多久，並保留餘裕（3.9 節：7 小時對 19 小時）。
5. **用離散精確式估 b**，同時報告 $M_c$、箱寬、顆數、標準誤與期間。少一項，別人就無法重做。
6. **做敏感度分析。** 門檻上移 0.2 與 0.5，b 變化若超過兩個標準誤，就要寫進結果。提高門檻的樣本是原樣本的子集，這只能當成粗略的警訊。
7. **比較 b 之前先寫下視窗與檢定**，並用固定 b 的合成目錄跑過一遍。

本站實驗的紀錄如下。輸入門檻沿用文獻，診斷值一併保留，讓後面的頁面知道風險在哪裡。

```{pycell}
o = D['open']
display(HTML(italy.spec_card([
    ('規模與取整', 'HORUS Mw，取整到 0.1；規模為 0 的紀錄排除'),
    ('完整規模（文獻）', '1960 年起 4.0、1981 年起 3.0、1990 年起 2.5、2003 年起 2.1、2005 年起 1.8（名目值）'),
    ('完整規模（本頁診斷）', '1990–2002 年：MaxC+0.2 為 2.2，b 穩定 2.7，KS 2.8'),
    ('輸入門檻 m₀', '2.45（名目 2.5）。1990 年起與文獻一致；暖機期 1960–1989 不完整'),
    ('學習期最大概似 b', f"{o['b']:.3f} ± {o['se']:.3f}（M≥2.5，{o['n25']:,} 顆）"),
    ('預報使用的 b', f"{italy.SPEC.b_value:.3f}（割線，使 M≥5 的期望數等於 {o['n5']} 顆）"),
])))
```

這張卡留下一個可以動手的研究問題：若把 1990–2002 年的輸入門檻提高到 2.8，EEPAS 的擬合參數與測試期表現會怎麼變？{doc}`第 8 頁 <p08_psi_eepas>`指出，前兆項的主要貢獻來自 M3.5 到 4.4 的來源，因此可以事先猜測影響不大，但這需要實際重算才能確認。

## 3.18 速查表

| 量 | 公式 | 備註 |
|---|---|---|
| 換算 | $\beta=b\ln10$ | $b=1$ 時 2.303 |
| 精確 MLE | $\frac{1}{\delta_m\ln10}\ln\left(1+\frac{\delta_m}{\bar m-M_c}\right)$ | $M_c$ 為箱心 |
| 半箱修正 | $\frac{0.4343}{\bar m-M_c+\delta_m/2}$ | 箱寬 ≤0.1 |
| 標準誤 | $b/\sqrt N$ | 100 顆約 0.1 |
| 正差 | 以 $\overline D,\ D_c$ 取代 $\bar m,\ M_c$ | $D_c\ge\delta_m$ |
| 外推倍率 | $10^{-\varepsilon_bh}$ | b 低估 0.1、外推 2.5 級，多 1.78 倍 |
| 概似比 | $2[N_1\ln(b_1/b_0)+N_2\ln(b_2/b_0)]$ | 連續規模；與 3.84 比較 |
| 大震後 | $M_c(t)=M-4.5-0.75\log_{10}t$ | $t$ 以天計 |
| 規模誤差 | 顆數乘 $e^{\beta^2\sigma^2/2}$ | b 不變；GR 須延伸到門檻以下 |

有了可信的門檻與規模比例，下一步是把過去的地震位置變成一張預報圖，見{doc}`第 4 頁 <p04_spatial_baselines>`。

## 參考資料與延伸閱讀

建議先讀 SeismoStats 論文的第 3 節建立全貌，再讀 Tinti 與 Gasperini 的模擬，最後看 Marzocchi 等人的警告。

- Tinti 與 Gasperini（2024），[The estimation of b-value of the frequency–magnitude distribution and of its 1σ intervals from binned magnitude data](https://doi.org/10.1093/gji/ggae159)。免費全文，附[程式](https://github.com/pgaspy/b-value-testing)。取整、區間、規模差與時變完整度的系統比較；附錄 I 說明怎麼產生不完整的合成目錄。
- Mirwald 等（2025），SeismoStats: A Python Package for Statistical Seismology，[arXiv:2511.04521](https://arxiv.org/abs/2511.04521)。免費。各種估計法的簡短說明與出處，搭配[線上文件](https://seismostats.readthedocs.io/)。
- Mignan 與 Woessner（2012），[Estimating the magnitude of completeness for earthquake catalogs](https://episodesplatform.eu/eprints/1587/)。CORSSA 教材，免費。完整度方法最完整的入門。
- Marzocchi 等（2020），[How to be fooled searching for significant variations of the b-value](https://doi.org/10.1093/gji/ggz541)。做 b 值時空變化之前先讀。
- Mirwald、Mizrahi 與 Wiemer（2024），[How to b-Significant When Analyzing b-Value Variations](https://doi.org/10.1785/0220240190)。3.12 節的自相關檢定。
- van der Elst（2021），[B-Positive: A Robust Estimator of Aftershock Magnitude Distribution in Transiently Incomplete Catalogs](https://doi.org/10.1029/2020JB021027)；Lippiello 與 Petrillo（2024），[b-More-Incomplete and b-More-Positive: Insights on a Robust Estimator of Magnitude Distribution](https://doi.org/10.1029/2023JB027849)。讀的時候對照 Tinti 與 Gasperini 對「只能用正差」的反駁。
- Woessner 與 Wiemer（2005），[Assessing the Quality of Earthquake Catalogues: Estimating the Magnitude of Completeness and Its Uncertainty](https://doi.org/10.1785/0120040007)；Wiemer 與 Wyss（2000），[Minimum Magnitude of Completeness in Earthquake Catalogs: Examples from Alaska, the Western United States, and Japan](https://doi.org/10.1785/0119990114)。MaxC、GFT、b 穩定與 EMR 的原始說明。
- Ogata 與 Katsura（1993），[Analysis of temporal and spatial heterogeneity of magnitude frequency distribution inferred from earthquake catalogues](https://doi.org/10.1111/j.1365-246X.1993.tb04663.x)。GR 乘偵測率的模型。
- Mizrahi、Nandan 與 Wiemer（2021），[The Effect of Declustering on the Size Distribution of Mainshocks](https://doi.org/10.1785/0220200231)。除叢讓 b 下降的對照實驗。
- Herrmann 與 Marzocchi（2021），[Inconsistencies and Lurking Pitfalls in the Magnitude–Frequency Distribution of High-Resolution Earthquake Catalogs](https://doi.org/10.1785/0220200337)。指數假設本身的檢查。
- Helmstetter、Kagan 與 Jackson（2006），[Comparison of Short-Term and Time-Independent Earthquake Forecast Models for Southern California](https://doi.org/10.1785/0120050067)。大震後完整規模的經驗式。
- Lolli 等（2020），[The Homogenized Instrumental Seismic Catalog (HORUS) of Italy from 1960 to Present](https://doi.org/10.1785/0220200148)。資料來源與各年代完整度。
- Biondini、Rhoades 與 Gasperini（2023），[Application of the EEPAS earthquake forecasting model to Italy](https://doi.org/10.1093/gji/ggad123)。[免費機構典藏](https://www.earth-prints.org/handle/2122/17084)。$b=1.084$ 的說明在參數估計那一節（第 1682 頁）。
- 其他原始方法：Aki（1965），*Bull. Earthq. Res. Inst.* 43, 237–239；[Utsu（1965）](https://doi.org/10.14943/gbhu.13.99)；Utsu（1966），*J. Phys. Earth* 14, 34–37；Weichert（1980），*BSSA* 70(4), 1337–1346；Shi 與 Bolt（1982），*BSSA* 72, 1677–1687；Guttorp 與 Hopkins（1986），*BSSA* 76, 889–895；Tinti 與 Mulargia（1987），*BSSA* 77, 2125–2134。
