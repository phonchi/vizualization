# 2. 計數、概似與模擬推論：27 顆地震能說多少話

{doc}`第 1 頁 <p01_forecast_experiment>`訂好了實驗規格：測試區 R 是 177 個方格，目標是取整規模 5.0 以上、未達 7.5 的地震（以下簡寫成 M≥5）。照這個規格去數，學習期 1990–2011 共 22 年，有 27 顆；測試期 2012–2021 只有 10 年，卻有 25 顆。時間不到一半，顆數幾乎一樣。這算意外嗎？
%! D['N']==27 and D['n_obs']==25 and len(D['learn'])==22 and len(D['test'])==10

這個問題聽起來只需要一次除法和一張機率表。真的動手算，答案卻會隨假設移動。把學習期的平均率當成已知，十年內碰到 25 顆以上的機率約為千分之一；承認平均率本身也是由 27 顆估出來的，機率變成千分之七；再承認地震會成群發生，機率升到百分之五左右，甚至更高。這些答案都沒有算錯，它們回答的是不同假設下的問題。這一頁的工作，就是把每一層假設寫清楚、把每一個數字算出來。

算完之後會留下一套通用工具。後面的 b 值（大小地震的比例）、Omori 律（餘震隨時間減少的規律）、ETAS、EEPAS，參數從 1 個到 9 個，估計與檢驗的步驟都和這裡相同：寫出概似、找最高點、從曲率或剖面讀出不確定性、用模擬檢查。讀完這一頁，應該能替任何一個或兩個參數的模型自己走完這些步驟。

2.1 到 2.4 節建立 Poisson 模型。2.5 到 2.9 節以單一參數說明概似、標準誤與區間。2.10 到 2.13 節進到兩個參數、最佳化與過度離散。2.14 到 2.17 節處理模型選擇、重抽與 p 值，並回到開場問題。最後兩節談對數分數，以及一次從頭到尾的練習。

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
from scipy.stats import poisson, nbinom
import gdms_toolkit
from gdms_toolkit import italy
from gdms_toolkit.viz import ACCENT, PALETTE, QUAKE_COLOR, SEQUENTIAL, apply_layout, show_diagram
D = json.loads((Path(gdms_toolkit.__file__).resolve().parents[1]/'book/_data/p02.json').read_text())
y = np.array(D['learn'])
```

## 2.1 先把每一年都數出來

```{pycell}
yr = np.arange(1960, 2022); a = np.array(D['all'])
fig = go.Figure()
for lo, hi, name, color in ((1960, 1989, '暖機期', '#a9b7bd'), (1990, 2011, '學習期', ACCENT), (2012, 2021, '測試期', PALETTE[1])):
    k = (yr >= lo) & (yr <= hi)
    fig.add_bar(x=yr[k], y=a[k], name=f'{name}：{a[k].sum()} 顆／{k.sum()} 年', marker_color=color)
    fig.add_scatter(x=[lo-.5, hi+.5], y=[a[k].mean()]*2, mode='lines', line=dict(color=color, dash='dash'), showlegend=False, hoverinfo='skip')
fig.update_xaxes(title_text='年份'); fig.update_yaxes(title_text='規模 ≥ 5.0 的顆數')
apply_layout(fig, title='測試區每年的目標地震數（虛線為各期平均）', height=400, legend=dict(orientation='h', y=-.22)); fig
```

學習期的 22 個年計數依序是 1、1、0、0、0、1、1、6、4、0、0、0、2、1、1、0、0、0、1、8、0、0。11 年掛零，2009 年一年就有 8 顆（L’Aquila 序列），1997 年有 6 顆（Umbria–Marche 序列）。這兩年合計 14 顆，占了 27 顆的一半。
%! D['learn']==[1,1,0,0,0,1,1,6,4,0,0,0,2,1,1,0,0,0,1,8,0,0] and D['learn'].count(0)==11 and D['learn'][7]+D['learn'][19]==14

掛零的年份必須留在資料裡。從地震目錄按年分組時，沒有地震的年份不會自動出現，若只對有紀錄的 11 年取平均，會得到每年 2.45 顆，正確值是 $27/22=1.23$ 顆。這個錯誤在程式裡很容易發生，在結果裡很難看出來。
%! eq(27/11,2.45,2) and eq(27/22,1.23,2)

年平均 1.23 顆，樣本變異數是 4.47。先記住這兩個數字差了 3.6 倍，2.12 節會用到。
%! eq(D['moments']['var'],4.47,2) and eq(D['moments']['fano'],3.6,1)

## 2.2 從二項分布走到 Poisson

### 把一年切成很多小段

要替計數寫機率，先從最簡單的情況開始。把一年切成 $n$ 個等長小段，假設三件事：

1. 每一小段最多發生一顆；
2. 每一小段發生的機率相同，都是 $p_n=\Lambda/n$，$\Lambda$ 是全年的期望顆數；
3. 各小段是否發生互相獨立。

這樣一年的總數 $N$ 服從二項分布（binomial distribution）：

$$
P(N=k)=\binom{n}{k}\left(\frac{\Lambda}{n}\right)^k\left(1-\frac{\Lambda}{n}\right)^{n-k}.
$$

讓 $n\to\infty$，第一個假設就不再是限制。固定 $k$，把式子拆成三塊分別取極限：

$$
P(N=k)=\frac{\Lambda^k}{k!}\cdot
\underbrace{\frac{n(n-1)\cdots(n-k+1)}{n^k}}_{\to 1}\cdot
\underbrace{\left(1-\frac{\Lambda}{n}\right)^{n}}_{\to e^{-\Lambda}}\cdot
\underbrace{\left(1-\frac{\Lambda}{n}\right)^{-k}}_{\to 1}.
$$

第一塊有 $k$ 個因子，每個都趨近 1；第二塊是指數函數的定義；第三塊的底趨近 1、次方固定。得到

```{admonition} 定義：Poisson 分布（Poisson distribution）
:class: definition
$$P(N=k)=e^{-\Lambda}\frac{\Lambda^k}{k!},\qquad k=0,1,2,\ldots$$

$\Lambda>0$ 是這段時間、這塊區域、這個規模範圍的**期望數**（expected count），單位是顆。$\Lambda=0$ 也可以納入，表示計數必定為零；2.10 節討論邊界時會用到。
```

### 手算：一年掛零的機率

學習期 $\Lambda=1.227$。$P(N=0)=e^{-1.227}=0.293$，$P(N=1)=1.227\times0.293=0.360$，$P(N=2)=1.227^2/2\times0.293=0.221$。乘以 22 年，掛零的年份期望有 6.4 年，實際有 11 年。
%! eq(np.exp(-27/22),.293,3) and eq(27/22*np.exp(-27/22),.360,3) and eq((27/22)**2/2*np.exp(-27/22),.221,3) and eq(22*np.exp(-27/22),6.4,1)

另一端更明顯。Poisson 模型下，一年出現 8 顆以上的機率只有 $4.3\times10^{-5}$，平均兩萬多年才一次；22 年裡卻看到了。中間太少、兩端太多，這就是變異數偏大的樣子。
%! eq(D['misc']['pois8']*1e5,4.3,1) and 20000<1/D['misc']['pois8']<30000

下面的程式檢查切多細才夠。切成 12 個月，與 Poisson 的總變異距離（兩個分布對任何事件給出的機率最多差多少）還有 0.029；切成 365 天只剩 0.0009。
%! '0.0288' in out('p02_limit') and '0.0009' in out('p02_limit')

@tabs 二項極限與稀疏化=p02_limit

### 平均等於變異

期望值直接加總。$k=0$ 的項沒有貢獻，約掉一個 $k$ 再令 $j=k-1$：

$$
\mathbb E[N]=\sum_{k\ge1}k\,e^{-\Lambda}\frac{\Lambda^k}{k!}
=\Lambda\sum_{j\ge0}e^{-\Lambda}\frac{\Lambda^{j}}{j!}=\Lambda .
$$

對 $N(N-1)$ 做同樣的事，約掉兩個因子得到 $\mathbb E[N(N-1)]=\Lambda^2$，所以

$$
\operatorname{Var}(N)=\mathbb E[N(N-1)]+\mathbb E[N]-\mathbb E[N]^2=\Lambda^2+\Lambda-\Lambda^2=\Lambda .
$$

**變異數等於平均**，標準差是 $\sqrt\Lambda$。這是 Poisson 最方便也最脆弱的性質：只要給出期望數，波動的大小就跟著確定，沒有另外調整的餘地。變異數除以平均稱為 **Fano 比**（Fano factor），Poisson 的值是 1，學習期的年計數是 3.64。

```{admonition} 常見誤讀：變異比平均大，就證明地震互相觸發？
:class: pitfall
先問是不是運氣。樣本的 Fano 比本身會跳動，真正的 Poisson 資料也可能算出大於 1 的值，例如兩年計數 0 與 3 的 Fano 比就是 3；是否超出抽樣波動，要做 2.12 節的檢定。確認不是運氣之後，也只知道三個假設至少有一個不成立。地震互相觸發會造成這個結果，每年的平均率本來就高低不同也會，早期目錄漏記同樣會。要分辨原因，得看地震在時間與空間上的排列，這是{doc}`第 5 頁 <p05_clustering_intensity>`的工作。
```

## 2.3 兩個好用的性質：可加與稀疏化

### 可加性

**可加性**（additivity）說：兩個獨立的 Poisson 計數相加，仍是 Poisson，期望數相加。令 $N=N_1+N_2$，把所有湊成 $k$ 的組合加起來：

$$
P(N=k)=\sum_{j=0}^{k}e^{-\Lambda_1}\frac{\Lambda_1^{j}}{j!}\,e^{-\Lambda_2}\frac{\Lambda_2^{k-j}}{(k-j)!}
=\frac{e^{-(\Lambda_1+\Lambda_2)}}{k!}\sum_{j=0}^{k}\binom{k}{j}\Lambda_1^{j}\Lambda_2^{k-j}
=e^{-(\Lambda_1+\Lambda_2)}\frac{(\Lambda_1+\Lambda_2)^k}{k!}.
$$

最後一步是二項式定理。一格一箱的預報能夠任意合併，靠的就是這件事。SUP（全區均勻的基準模型，{doc}`第 4 頁 <p04_spatial_baselines>`）對每一格每一窗給 0.0017 顆，40 窗乘 177 格加起來是 12.25 顆。在 Poisson 與獨立的假設下，十年總數的整個分布就跟著確定。

「至少一顆」的機率沒有這種可加性。兩格各有 0.3 的機率，合起來不是 0.6，因為兩格同時發生的情況被算了兩次。正確做法是先把期望數相加，再換成機率。
%! eq(D['layers']['sup']/40/177,.0017,4) and eq(D['layers']['sup'],12.25,2)

### 稀疏化

反過來拆也成立。每顆地震以機率 $q$ 貼上標籤 A，否則貼 B，標籤彼此獨立，也不受總數影響。這叫**稀疏化**（thinning）。求 A 有 $i$ 顆、B 有 $j$ 顆的機率，先有 $i+j$ 顆，再決定哪些是 A：

$$
P(N_A=i,N_B=j)=e^{-\Lambda}\frac{\Lambda^{i+j}}{(i+j)!}\binom{i+j}{i}q^i(1-q)^j
=\left[e^{-q\Lambda}\frac{(q\Lambda)^i}{i!}\right]\left[e^{-(1-q)\Lambda}\frac{((1-q)\Lambda)^j}{j!}\right].
$$

聯合機率剛好分成兩個因子，所以 $N_A$、$N_B$ 各自是 Poisson，而且**互相獨立**。這個結果違反直覺：知道 M5 級來了很多顆，對 M6 級的數量居然毫無幫助。原因是總數沒有固定；若總數固定為 $N$，A 多 B 就少，兩者立刻變成負相關。

**手算。** Gutenberg–Richter 律（GR 律，{doc}`第 3 頁 <p03_catalog_statistics>`）說規模每加 1，數量變成 $10^{-b}$ 倍。取 $b=1.084$，暫時不管規模上限，一顆 M≥5 的地震同時達到 M≥6 的機率是 $q=10^{-1.084}=0.0824$。十年期望 12.27 顆 M≥5，就有 $12.27\times0.0824=1.01$ 顆 M≥6，至少一顆的機率是 $1-e^{-1.01}=0.64$。測試期實際有 4 顆 M≥6（2012 年 1 顆、2016 年 3 顆），在這個模型下看到 4 顆以上的機率是 0.020。實驗規格的規模到 7.5 為止，把這個上限算進去，$q=0.0806$，機率變成 0.018，差別不大。
%! (lambda q: eq(q,.0806,4) and eq(1-sum(np.exp(-270/22*q)*(270/22*q)**k/[1,1,2,6][k] for k in range(4)),.018,3))((10**-1.084-10**(-2.5*1.084))/(1-10**(-2.5*1.084)))
%! eq(10**-1.084,.0824,4) and eq(270/22*10**-1.084,1.01,2) and eq(1-np.exp(-270/22*10**-1.084),.64,2) and D['misc']['n6']==4 and eq(D['misc']['p6'],.020,3)

「標籤獨立」在這裡的意思是每顆地震的規模都從同一條 GR 律獨立抽出。若大震之後的餘震規模受主震限制，這個假設就要檢查。模擬 Hawkes 過程（每次事件都把之後的率推高，第 5 頁）或 ETAS 目錄時用的 thinning 演算法是同一個想法的延伸，保留機率會隨歷史改變，見{doc}`第 5 頁 <p05_clustering_intensity>`。

## 2.4 期望數、至少一次，以及等多久

### 期望數從哪裡來

**Poisson 過程**（Poisson process）描述事件怎麼散布在時間上：任何一段時間的計數都是 Poisson，互不重疊的時段彼此獨立。率固定叫**齊次**（homogeneous），長度 $T$ 的期望數是 $\Lambda=\lambda T$。率隨時間改變、但改變的方式事先給定，叫**非齊次**（nonhomogeneous），期望數是率曲線下的面積。加上位置與規模，就是三重積分：

$$
\Lambda_{jk}=\int_{t_1}^{t_2}\!\!\iint_{A_j}\!\int_{B_k}\lambda(t,x,y,m)\;dm\,dA\,dt .
$$

$\lambda$ 的單位是顆／天／平方公里／規模單位，積分之後才是顆數。率密度可以大於 1，也可以小到 $10^{-9}$，單看它的大小沒有意義，一定要乘上體積。非齊次仍然是獨立的計數；如果新發生的地震會回頭改變之後的率，獨立性就消失了，這種跟著過去事件改變的率叫條件強度，第 5 頁處理。

```{pycell}
show_diagram("d04_density_to_counts", caption="把率密度逐格累積成期望數，再由 Poisson 假設換成 0、1、2、3 顆的機率。")
```

圖中的 36 個小格合計 $\Lambda=0.578$，所以零顆的機率是 $e^{-0.578}=0.561$。左半邊的積分與計數分布無關；右半邊用了 Poisson 假設，換一種分布，同樣的 0.578 會給出不同的機率。
%! eq(np.exp(-.578),.561,3)

### 至少一次的機率

$$
P(N\ge1)=1-P(N=0)=1-e^{-\Lambda}.
$$

展開成 $\Lambda-\Lambda^2/2+\cdots$，期望數很小時兩者幾乎相等，變大之後分道揚鑣。

| 期望數 $\Lambda$ | $1-e^{-\Lambda}$ | 相差 | 義大利的例子 |
|---|---|---|---|
| 0.0017 | 0.0017 | 0.1% | SUP：一格一窗 |
| 0.306 | 0.264 | 14% | SUP：全區一窗 |
| 1.227 | 0.707 | 42% | 學習期：全區一年 |
| 12.27 | 0.999995 | — | 全區十年 |
%! eq(1-np.exp(-.306),.264,3) and eq((1-(1-np.exp(-.3062))/.3062)*100,14,0) and eq(1-np.exp(-27/22),.707,3) and eq((1-(1-np.exp(-27/22))/(27/22))*100,42,0) and eq(1-np.exp(-270/22),.999995,6) and eq(D['windows']['rate'],.306,3)

期望數可以超過 1，機率不行。論文或新聞裡的「機率」有時其實是期望數，先看數字有沒有超過 1，再看它能不能跨區相加，就能判斷。

### 等待時間與無記憶性

以下限定率固定的齊次 Poisson 過程。從某一刻開始等，$w$ 天後還沒有地震，等於這 $w$ 天的計數為零。所以等待時間 $W$ 滿足

$$
P(W>w)=e^{-\lambda w},\qquad f(w)=\lambda e^{-\lambda w},\qquad \mathbb E[W]=\frac1\lambda .
$$

這是**指數分布**（exponential distribution）。它有一個特別的性質：已經等了 $s$ 天，再等 $w$ 天的條件機率

$$
P(W>s+w\mid W>s)=\frac{e^{-\lambda(s+w)}}{e^{-\lambda s}}=e^{-\lambda w}
$$

和 $s$ 無關。這叫**無記憶性**（memorylessness）：多久沒有地震，對接下來會不會有地震沒有影響。「這裡很久沒大震，差不多該來了」需要另一種模型（{doc}`附錄 C <appendix_f_hazard>`的更新過程），齊次 Poisson 過程不支持這句話。率隨時間變動時，把 $\lambda w$ 換成 $\int_t^{t+w}\lambda(u)\,du$ 即可，此時接下來的機率會隨日曆時間改變，但仍與過去有沒有地震無關。

拿真實資料來對照。學習期 22 年共 8,035 天、27 顆，平均 298 天一顆。若間隔服從指數分布，中位數應是 $298\ln2=206$ 天。實際的 26 個間隔，中位數是 **8 天**，其中 14 個短於 10 天；最長的 4 個則各超過 430 天。
%! D['days_learn']==8035 and eq(8035/27,298,0) and eq(8035/27*np.log(2),206,0) and eq(D['gaps']['median'],8,0) and D['gaps']['under10']==14 and sum(g>430 for g in D['gaps']['gap'])==4

```{pycell}
g = np.sort(D['gaps']['gap']); s = 1 - np.arange(1, len(g)+1)/(len(g)+1); x = np.geomspace(.03, 4000, 300)
fig = go.Figure()
fig.add_scatter(x=g, y=s, mode='markers', name='26 個實際間隔', marker=dict(color=QUAKE_COLOR, size=8))
fig.add_scatter(x=x, y=np.exp(-x*27/8035), mode='lines', name='指數分布（Poisson 過程）', line=dict(color=ACCENT, width=3))
fig.add_scatter(x=x, y=np.exp(-(x/D['gaps']['scale'])**D['gaps']['k']), mode='lines', name='Weibull（多一個形狀參數，2.19 節）', line=dict(color=PALETTE[1], dash='dash', width=3))
fig.update_xaxes(type='log', title_text='間隔 w（天）', tickvals=[.1, 1, 10, 100, 1000], ticktext=['0.1', '1', '10', '100', '1,000']); fig.update_yaxes(title_text='間隔比 w 更長的比例')
apply_layout(fig, title='學習期目標地震的間隔：短的太短，長的太長', height=410, legend=dict(orientation='h', y=-.24)); fig
```

### 已知總數，時間怎麼分布

齊次 Poisson 過程還有一個性質，檢驗時很常用：已知某段時間有 $N$ 顆，這 $N$ 個發生時刻就像在該時段內獨立均勻抽出的 $N$ 個點。證明只看一顆的情況：$[0,T]$ 內恰有一顆且落在 $[0,u]$ 的機率，是「前段一顆、後段零顆」：

$$
P(t_1\le u\mid N=1)=\frac{\lambda u e^{-\lambda u}\cdot e^{-\lambda(T-u)}}{\lambda T e^{-\lambda T}}=\frac uT .
$$

由它可以得到一個推論：兩段長度為 $T_1$、$T_2$ 的時期，若率相同，則給定總數後，落在第二段的顆數服從二項分布，成功機率 $T_2/(T_1+T_2)$。未知的率完全消失了。2.17 節會靠這一步處理開場問題。

## 2.5 第一次回答開場問題

用學習期的率外推十年，$\Lambda=27\times10/22=12.27$ 顆。假設率已知、計數為 Poisson，25 顆以上的機率是

$$
P(N\ge25)=1-\sum_{k=0}^{24}e^{-12.27}\frac{12.27^k}{k!}=0.00093 .
$$

用常態近似可以先估個大概：標準差 $\sqrt{12.27}=3.50$，$25$ 高出平均 $(25-12.27)/3.50=3.63$ 個標準差，常態分布的上尾是 0.00014，約七千次一次。上面的精確值是 0.00093，約一千次一次。兩者差 6.7 倍，因為 Poisson 在期望數不大時右偏，常態近似會低估右尾。估尾端機率要用精確公式。無論用哪一個，看起來都非常意外。
%! eq(D['layers']['L10'],12.27,2) and eq(D['layers']['known'],.00093,5) and eq(12.2727**.5,3.50,2) and eq((25-12.2727)/12.2727**.5,3.63,2) and eq(norm.sf(3.6331),.00014,5) and eq(D['layers']['known']/norm.sf(3.6331),6.7,1)

（本站 SUP 預報的總數是 12.25 顆，略少一些。它按實際天數換算，40 窗共 3,652.4 天，再扣掉 GR 律中規模 7.5 以上的 0.2%：$27\times3652.4/8035\times0.998=12.25$。後面的手算用 12.27，換成 12.25 不影響任何結論。）
%! eq(27*3652.4/8035*(1-10**(-1.084*2.5)),12.25,2) and eq(100*10**(-1.084*2.5),.2,1)

這個答案藏了兩個假設：12.27 是真的期望數，而且計數真的遵守變異等於平均。接下來先處理第一個。12.27 來自 27 顆地震，換一個 22 年，數字就不同。要說清楚它有多不準，需要概似。

## 2.6 概似：固定資料，移動參數

### 定義與最高點

前面固定 $\lambda$ 算各種 $N$ 的機率。現在反過來，$N=27$ 已經看到了，未知的是 $\lambda$（這裡以顆／年為單位）。

```{admonition} 定義：概似（likelihood）
:class: definition
把觀測資料代入模型的機率（或機率密度），並視為參數的函數，就是概似 $L(\theta)$。它的自然對數稱為**對數概似**（log-likelihood），記為 $\ell(\theta)=\ln L(\theta)$。使它最大的參數值稱為**最大概似估計**（maximum likelihood estimate，MLE），記為 $\hat\theta$。
```

對 $T$ 年、$N$ 顆的 Poisson 計數，

$$
\ell(\lambda)=N\ln(\lambda T)-\lambda T-\ln N!.
$$

兩項的作用相反：$N\ln\lambda$ 獎勵較高的率，$-\lambda T$ 懲罰預期太多。微分設為零，

$$
\ell'(\lambda)=\frac N\lambda-T=0\quad\Rightarrow\quad\hat\lambda=\frac NT=\frac{27}{22}=1.227\ \ (\mathrm{yr}^{-1}).
$$

二階導數 $\ell''=-N/\lambda^2<0$，確認是最高點。平均率恰好是 MLE，這是 Poisson 的特性，別的模型通常要用數值方法找。

概似只提供相對的支持程度，它在參數軸上的面積不等於 1，也不能直接讀成「參數等於某值的機率」。想談參數的機率，要先指定看資料之前的機率分布（先驗分布），2.17 節有一個例子。

```{pycell}
N = 27; L = np.linspace(12, 48, 400); ll = N*np.log(L/N)-(L-N); quad_ = -(L-N)**2/(2*N); iv = D['intervals']
fig = go.Figure()
fig.add_scatter(x=L, y=ll, mode='lines', name='對數概似', line=dict(color=ACCENT, width=3))
fig.add_scatter(x=L, y=quad_, mode='lines', name='二次近似（對稱的拋物線）', line=dict(color=PALETTE[1], dash='dash', width=2))
fig.add_hline(y=-1.92, line_color=QUAKE_COLOR, line_dash='dot', annotation_text='下降 1.92', annotation_position='bottom right')
fig.add_scatter(x=iv['profile'], y=[-1.9207]*2, mode='markers', marker=dict(color=ACCENT, size=10), name='概似比區間端點')
fig.add_scatter(x=iv['wald'], y=[-1.9207]*2, mode='markers', marker=dict(color=PALETTE[1], size=10, symbol='diamond'), name='Wald 區間端點')
fig.update_xaxes(title_text='學習期 22 年的期望數 Λ＝λT（顆）'); fig.update_yaxes(title_text='相對最高點的對數概似', range=[-6, .4])
apply_layout(fig, title='N＝27：真正的概似曲線向右拖尾，二次近似是對稱的', height=430, legend=dict(orientation='h', y=-.24)); fig
```

### 資料切細，估計會不會變？

也可以把 22 個年計數分開寫。各年獨立、率相同時，

$$
\ell(\lambda)=\sum_{t=1}^{22}\left[y_t\ln\lambda-\lambda-\ln y_t!\right]
=27\ln\lambda-22\lambda-\sum_t\ln y_t! .
$$

和只用總數的寫法相比，差別只在不含 $\lambda$ 的常數。所以對齊次 Poisson 而言，總數 $N$ 已經包含關於率的全部資訊，稱為**充分統計量**（sufficient statistic）。27 顆怎麼分到各年，影響不了 $\hat\lambda$，卻能用來檢查「率固定、各年獨立」這個模型本身。另外要小心：估 $\hat\lambda$ 時丟掉的常數項，在比較**不同模型**時不一定能丟，要先確認它在兩個模型裡完全相同。

繼續切到無限細，每個小段 $dt$ 不是 0 顆就是 1 顆。有地震的小段貢獻 $\ln[\lambda(t_i)\,dt]$，沒有的貢獻 $-\lambda(t)\,dt$，丟掉與參數無關的 $\ln dt$，就得到

$$
\ell=\sum_{i=1}^{N}\ln\lambda(t_i)-\int_0^T\lambda(t)\,dt .
$$

這是非齊次 Poisson 過程的概似，也是後面每一個地震模型的目標函數。第 5 頁會證明，率依賴歷史時，式子的樣子不變。

### 只關心形狀，不關心總數

有時想估的是事件**何時**發生，例如餘震衰減得多快，而不在乎總數。把率寫成 $\lambda(t)=\Lambda f(t;\theta)$，其中 $f$ 在觀測窗內積分為 1，代入上式得到

$$
\ell=\underbrace{N\ln\Lambda-\Lambda}_{\text{count}}+\underbrace{\sum_i\ln f(t_i;\theta)}_{\text{shape}} .
$$

總數與形狀分成兩項，可以分開估。形狀的概似有一個常見的錯誤：若原始的衰減函數是 $h(t;\theta)$，$f=h/\int_a^bh\,du$ 的分母也含有 $\theta$，不可以省略。省略之後，最佳化只會一直把 $h$ 放大。

## 2.7 Score、資訊與標準誤

### Score：斜率的期望值為零

對數概似的一階導數稱為 **score**，記為 $U(\theta)=\ell'(\theta)$。在真值 $\theta_0$ 處，score 的期望值是零。理由是機率總和恆為 1，對參數微分得零：

$$
0=\frac{d}{d\theta}\sum_yP(y;\theta)=\sum_yP(y;\theta)\,\frac{d\ln P(y;\theta)}{d\theta}=\mathbb E[U(\theta)].
$$

再微分一次，第一項是二階導數，第二項是 score 的平方，兩者期望值相加為零：

$$
\mathbb E[\ell''(\theta)]+\mathbb E[U(\theta)^2]=0
\quad\Rightarrow\quad
I(\theta)\equiv\operatorname{Var}(U)=-\mathbb E[\ell''(\theta)] .
$$

$I(\theta)$ 稱為 **Fisher 資訊**（Fisher information）。這個推導用到兩個條件：可能的資料範圍不隨 $\theta$ 改變，而且微分與加總可以交換。它也假設模型就是產生資料的機制，否則 $U$ 的變異與曲率就不相等，2.12 節會看到後果。

Poisson 可以直接驗算。$U=N/\lambda-T$，變異是 $\operatorname{Var}(N)/\lambda^2=\lambda T/\lambda^2=T/\lambda$；二階導數 $-N/\lambda^2$ 取負號再取期望，也是 $T/\lambda$。

### 從曲率到標準誤

把 score 在真值附近展開，利用 $U(\hat\theta)=0$：

$$
0=U(\hat\theta)\approx U(\theta_0)+\ell''(\theta_0)(\hat\theta-\theta_0)
\quad\Rightarrow\quad
\hat\theta-\theta_0\approx\frac{U(\theta_0)}{-\ell''(\theta_0)}\approx\frac{U(\theta_0)}{I(\theta_0)} .
$$

$U$ 是許多獨立貢獻的和，中央極限定理讓它近似常態，平均為零、變異為 $I$。除以 $I$ 之後，

$$
\hat\theta\ \dot\sim\ N\!\left(\theta_0,\ \frac1{I(\theta_0)}\right),\qquad
\widehat{\operatorname{SE}}(\hat\theta)=\frac{1}{\sqrt{J(\hat\theta)}},\quad J(\hat\theta)=-\ell''(\hat\theta).
$$

右式的帽子表示它是標準誤的**估計值**：真正的標準誤含有未知的 $\theta_0$，這裡用 $\hat\theta$ 代入。以下省略帽子。

$J$ 是**觀測資訊**（observed information），直接用手上資料的曲率，不必取期望值，數值計算時最方便。**標準誤**（standard error）就是估計值抽樣分布的標準差。直觀上，曲線越尖，偏離最高點的代價越大，估計就越準。多個參數時，$J$ 換成負的 Hessian 矩陣（二階偏導數排成的矩陣），標準誤是其**反矩陣**對角線的平方根。先取對角線再取倒數是常見的錯誤，它等於假裝其他參數已知。

### 手算：27 顆的標準誤

$$
J(\hat\lambda)=\frac{N}{\hat\lambda^2}=\frac{T^2}{N}=\frac{22^2}{27}=17.93,\qquad
\operatorname{SE}(\hat\lambda)=\frac{\sqrt{27}}{22}=0.236\ \ (\mathrm{yr}^{-1}) .
$$
%! eq(22**2/27,17.93,2) and eq(27**.5/22,.236,3)

相對誤差是 $1/\sqrt N=19\%$。這個數字只看顆數，與觀測多久無關。要把相對誤差壓到 10%，需要 100 顆，以目前的率得等 81 年。地震學裡很多參數爭議，起點就是這個 $1/\sqrt N$。
%! eq(100/27**.5,19,0) and eq(100/(27/22),81,0)

### 換一個參數，標準誤跟著換

想知道 $\ln\lambda$ 的標準誤，用一次泰勒展開：$g(\hat\theta)\approx g(\theta_0)+g'(\theta_0)(\hat\theta-\theta_0)$，所以

$$
\operatorname{SE}[g(\hat\theta)]\approx|g'(\hat\theta)|\operatorname{SE}(\hat\theta) .
$$

這叫 **delta 法**（delta method）。取 $g=\ln$，$\operatorname{SE}(\ln\hat\lambda)\approx0.236/1.227=0.192=1/\sqrt{27}$。MLE 本身不受參數化影響（$\ln\lambda$ 的 MLE 就是 $\ln\hat\lambda$），標準誤與由它做出的區間則會受影響。
%! eq(27**-.5,.192,3)

### 三種不確定要分開

| 範圍 | 回答什麼 | 27 顆的數值 |
|---|---|---|
| 率的標準誤 | 重做一次 22 年，$\hat\lambda$ 會散多開 | 0.24 顆／年 |
| 年計數的標準差 | 率已知時，單一年份會波動多少 | $\sqrt{1.227}=1.11$ 顆 |
| 未來計數的預測分布 | 兩者合併 | 2.17 節 |

觀察時間加長，第一種會縮小，第二種不會。把第一種當成預測區間，是讀論文時常見的誤解。
%! eq((27/22)**.5,1.11,2)

## 2.8 五種 95% 區間，手算一遍

以下都先對期望數 $\Lambda=\lambda T$ 做區間，再除以 22 換成年率。$z=1.96$。**信賴區間**（confidence interval）的承諾是針對方法：重複很多次實驗，約 95% 的區間會包住真值；算完的這一個區間有沒有包住，沒有人知道。

### Wald 區間

直接用 $\hat\Lambda\pm z\,\operatorname{SE}$，標準誤代入估計值：

$$
27\pm1.96\sqrt{27}=27\pm10.18\ \Rightarrow\ (16.82,\ 37.18).
$$

它用最高點的曲率畫一條拋物線，優點是快，缺點是強迫對稱，$N$ 很小時下界會變成負值。在 $\ln\Lambda$ 上做同一件事，得到 $27\,e^{\pm1.96/\sqrt{27}}=(18.52,\ 39.37)$。同一份資料、同樣叫 Wald，換個尺度答案就不同，這是它的根本弱點。
%! eq(D['intervals']['wald'][0],16.82,2) and eq(D['intervals']['wald'][1],37.18,2) and eq(D['intervals']['logwald'][0],18.52,2) and eq(D['intervals']['logwald'][1],39.37,2) and eq(1.96*27**.5,10.18,2)

### Score 區間

改用**假設值**的標準差，收進所有滿足 $|27-\Lambda|/\sqrt\Lambda\le z$ 的 $\Lambda$。平方後是二次不等式 $\Lambda^2-(2N+z^2)\Lambda+N^2\le0$，解為

$$
\Lambda=N+\frac{z^2}{2}\pm z\sqrt{N+\frac{z^2}{4}}=27+1.92\pm1.96\sqrt{27.96}\ \Rightarrow\ (18.56,\ 39.28).
$$

中心往右移了 1.92，自然帶出不對稱。
%! eq(D['intervals']['score'][0],18.56,2) and eq(D['intervals']['score'][1],39.28,2) and eq(27+3.8415/4,27.96,2)

### 概似比區間（單參數的剖面概似）

直接看概似曲線：收進所有比最高點低不到 1.92 的 $\Lambda$，

$$
\ell(\Lambda)-\ell(27)=27\ln\frac{\Lambda}{27}-(\Lambda-27)\ge-1.92 .
$$

這要用數值求根，結果是 $(18.05,\ 38.50)$。驗算下端：$27\ln(18.05/27)=-10.87$，$-(18.05-27)=8.95$，相加為 $-1.92$。這個區間不受參數化影響，換成 $\ln\Lambda$ 或年率再換回來，端點完全相同，因為它只比較曲線的高度。
%! eq(D['intervals']['profile'][0],18.05,2) and eq(D['intervals']['profile'][1],38.50,2) and eq(27*np.log(18.054/27),-10.87,2) and eq(27*np.log(18.054/27)+27-18.054,-1.92,2)

### 精確區間（Garwood）

前三種都靠近似。Garwood（1936）改成直接累加 Poisson 機率：下端是讓「27 顆以上」的機率剛好等於 2.5% 的 $\Lambda$，上端是讓「27 顆以下」的機率剛好等於 2.5% 的 $\Lambda$。

它有一個不必試誤的算法。考慮率為 1 的 Poisson 過程，「到時間 $\Lambda$ 為止至少 $n$ 顆」等於「第 $n$ 顆在 $\Lambda$ 之前到」。第 $n$ 顆的到達時間是 $n$ 個指數變數的和，服從 $\operatorname{Gamma}(n,1)$，乘以 2 就是自由度 $2n$ 的卡方分布。所以

$$
\Lambda_{\rm lo}=\tfrac12\chi^2_{2N,\,0.025}=\tfrac12\times35.59=17.79,\qquad
\Lambda_{\rm hi}=\tfrac12\chi^2_{2N+2,\,0.975}=\tfrac12\times78.57=39.28 .
$$
%! eq(2*D['intervals']['garwood'][0],35.59,2) and eq(2*D['intervals']['garwood'][1],78.57,2) and eq(D['intervals']['garwood'][0],17.79,2) and eq(D['intervals']['garwood'][1],39.28,2)

「精確」指機率沒有用近似，不代表涵蓋率剛好 95%。計數是整數，涵蓋率只能跳著變，Garwood 保證不低於 95%，代價是常常偏寬。它的上端 39.284 和 score 的 39.285 幾乎相同，那是 $N=27$ 時的巧合。
%! eq(D['intervals']['garwood'][1],39.284,3) and eq(D['intervals']['score'][1],39.285,3)

### 並排

| 方法 | 期望數 | 年率（顆／年） | 依據 |
|---|---|---|---|
| Wald | 16.82–37.18 | 0.76–1.69 | 最高點的曲率 |
| Wald（$\ln$ 率） | 18.52–39.37 | 0.84–1.79 | 對數尺度的曲率 |
| Score | 18.56–39.28 | 0.84–1.79 | 假設值下的變異 |
| 概似比 | 18.05–38.50 | 0.82–1.75 | 曲線下降 1.92 |
| Garwood | 17.79–39.28 | 0.81–1.79 | 精確尾端機率 |
%! eq(D['intervals']['wald'][0]/22,.76,2) and eq(D['intervals']['wald'][1]/22,1.69,2) and eq(D['intervals']['profile'][0]/22,.82,2) and eq(D['intervals']['profile'][1]/22,1.75,2) and eq(D['intervals']['garwood'][0]/22,.81,2) and eq(D['intervals']['garwood'][1]/22,1.79,2) and eq(D['intervals']['score'][1]/22,1.79,2) and eq(D['intervals']['logwald'][0]/22,.84,2)

@tabs SciPy：自己寫=p02_intervals; statsmodels=p02_intervals_statsmodels

兩支程式有一處值得對照。statsmodels 的 `Poisson` 模型估的是 $\ln\lambda$，所以 `conf_int()` 取指數後得到 0.842–1.790，和我們的「Wald（ln 率）」一致，與直接對率做的 0.764–1.690 不同。套件沒有錯，只是預設的尺度不同；看到區間對不上，先查它在哪個尺度上對稱。測試期的 25 顆換算成年率是 2.5，五個區間都不包含它。不過「率的區間」和「未來計數的範圍」是兩回事，不能就此下結論。
%! '0.842 – 1.790' in out('p02_intervals_statsmodels') and '0.764 – 1.690' in out('p02_intervals_statsmodels') and max(v[1] for v in D['intervals'].values())/22<2.5

## 2.9 1.92 與 3.00 從哪裡來：Wilks 定理

### 推導

把對數概似在最高點展開到二階。一階導數為零，所以

$$
\ell(\theta_0)\approx\ell(\hat\theta)-\tfrac12J(\hat\theta)(\hat\theta-\theta_0)^2
\quad\Rightarrow\quad
2[\ell(\hat\theta)-\ell(\theta_0)]\approx\left(\frac{\hat\theta-\theta_0}{\operatorname{SE}}\right)^2 .
$$

右邊括號裡近似是標準常態變數，平方後就是自由度 1 的卡方分布 $\chi^2_1$。它的 95% 分位數是 $1.96^2=3.84$，除以 2 得 **1.92**。

有 $k$ 個參數時，二次式變成 $(\hat\theta-\theta_0)^{\mathsf T}J(\hat\theta-\theta_0)$。把座標旋轉、縮放到各方向獨立（對 $J$ 做特徵分解），它是 $k$ 個標準常態的平方和，也就是 $\chi^2_k$。兩個參數時有個漂亮的捷徑：兩個標準常態的平方和服從平均為 2 的指數分布，$P(\chi^2_2>x)=e^{-x/2}$。令它等於 0.05，$x/2=-\ln0.05=$ **3.00**，連查表都不必。
%! eq(norm.ppf(.975)**2/2,1.92,2) and eq(norm.ppf(.975)**2,3.84,2) and eq(-np.log(.05),3.00,2)

```{admonition} 定義：概似比檢定與剖面概似
:class: definition
**Wilks 定理**：若較簡單的模型是較複雜模型的特例（固定了 $r$ 個參數），且它就是真模型，則樣本夠大時 $\mathrm{LR}=2[\ell(\hat\theta_{\rm full})-\ell(\hat\theta_{\rm null})]$ 近似服從 $\chi^2_r$。

**剖面概似**（profile likelihood）：關心的參數 $\psi$ 固定在一個值，其餘參數 $\eta$ 全部重新最佳化，$\ell_p(\psi)=\max_\eta\ell(\psi,\eta)$。對 $\psi$ 做區間時，門檻是下降 1.92，因為只固定了一個參數。
```

兩個門檻用在不同場合。想知道**一個**參數的區間，畫剖面概似，切 1.92；想畫**兩個**參數的聯合區域，在曲面上切 3.00。把 3.00 的區域投影到一個軸上，會得到比 95% 更寬的單參數區間。{doc}`第 8 頁 <p08_psi_eepas>`的 $a_T$–$\sigma_A$ 曲面與 $\sigma_T$ 曲線，分別用的就是這兩條線。

若其他參數被**固定**在某個值而沒有重新最佳化，得到的只是切片，通常比剖面窄。參數之間越相關，差得越多。2.11 節有現成的例子。

### 近似有多好：把涵蓋率算出來

Poisson 只有一個參數，涵蓋率可以精確計算，不必模擬。對每個真實的 $\Lambda$，把所有「區間包住 $\Lambda$」的 $N$ 的機率加起來即可。

```{pycell}
c = D['coverage']; fig = go.Figure()
for key, name, color in (('wald', 'Wald', PALETTE[1]), ('profile', '概似比', ACCENT), ('garwood', 'Garwood', PALETTE[2])):
    fig.add_scatter(x=c['grid'], y=100*np.array(c[key]), mode='lines', name=name, line=dict(color=color, width=2))
fig.add_hline(y=95, line_dash='dash', line_color='#7b8a91')
fig.update_xaxes(type='log', title_text='真實期望數 Λ', tickvals=[1, 2, 3, 5, 10, 20, 40]); fig.update_yaxes(title_text='實際涵蓋率（%）', range=[60, 101])
apply_layout(fig, title='名義 95% 的區間，實際包住真值的比例', height=400, legend=dict(orientation='h', y=-.24)); fig
```

| 真實期望數 | Wald | 概似比 | Score | Garwood |
|---|---|---|---|---|
| 3 | 79.7% | 91.7% | 96.6% | 98.8% |
| 27 | 94.4% | 94.6% | 95.8% | 96.7% |
%! eq(100*D['cover3']['wald'],79.7,1) and eq(100*D['cover3']['profile'],91.7,1) and eq(100*D['cover3']['score'],96.6,1) and eq(100*D['cover3']['garwood'],98.8,1) and eq(100*D['cover27']['wald'],94.4,1) and eq(100*D['cover27']['profile'],94.6,1) and eq(100*D['cover27']['score'],95.8,1) and eq(100*D['cover27']['garwood'],96.7,1)

真值在 27 附近時，各方法都接近 95%。真值只有 3 時，Wald 每五次就漏掉一次。原因在於 $N$ 偶然偏小時，它把標準誤也一起低估了。實務上的選擇是：單一計數用 Garwood 或 score；沒有精確方法的模型用剖面概似；Wald 只當快速檢查。

## 2.10 近似失效的三種情況

Wilks 定理的推導用了三件事：最高點在參數空間**內部**，那裡一階導數為零；概似在各方向都有曲率；虛無值也在內部。地震模型經常違反其中一項，而程式照樣會印出標準誤。

### 情況一：估計值落在自然邊界

測試期的最後三年一顆都沒有。$N=0$ 時 $\ell(\Lambda)=-\Lambda$，最高點在 $\Lambda=0$，斜率是 $-1$，不是零。Wald 給出 $0\pm0$，等於宣稱完全確定未來也不會有地震。

直接回到機率：$P(N=0)=e^{-\Lambda}$。若要排除 5%，$\Lambda$ 的單尾 95% 上界是 $-\ln0.05=3.00$，除以三年就是每年 1.0 顆。零顆的三年，仍然容許接近學習期水準的率。雙尾的 Garwood 上界是 $-\ln0.025=3.69$。（這裡的 3.00 與雙參數門檻同值，因為兩者碰巧都在解 $e^{-x}=0.05$。）
%! D['test'][-3:]==[0,0,0] and eq(D['zero']['garwood'][1],3.69,2) and eq(-np.log(.025),3.69,2)

### 情況二：停在人為設定的搜尋界線

程式要求每個參數給搜尋範圍。最高點若在範圍外，最佳化會停在邊上，那一點的斜率不是零，展開式少了一次項，曲率算出的標準誤沒有意義。第 8 頁有真實例子：義大利 EEPAS 的 $\sigma_T$ 估計值是 0.150，正好等於搜尋下界，論文表列的誤差是 ±0.004（Biondini 等 2023 的表 2 與表 3）。本站放寬範圍重算剖面概似，0.08 到約 0.36 都在 1.92 之內（8.11 節）。判斷方法很簡單：估計值等於整數、或等於設定檔裡的上下限，就去查範圍，並印出該點的梯度。

### 情況三：不可辨識

假設總率是兩個來源之和 $\lambda_1+\lambda_2$，手上只有總數。$\ell=N\ln(\lambda_1+\lambda_2)-(\lambda_1+\lambda_2)T$ 沿著 $\lambda_1+\lambda_2=1.227$ 整條線都一樣高，觀測資訊矩陣是

$$
J=\frac{N}{(\lambda_1+\lambda_2)^2}\begin{pmatrix}1&1\\1&1\end{pmatrix},\qquad \det J=0 .
$$

行列式為零，反矩陣不存在，個別參數的標準誤無法定義。資料決定得了「和」（它的標準誤仍是 0.236），決定不了「怎麼分」。這叫**不可辨識**（non-identifiability）。實際情況多半是「幾乎」不可辨識：行列式很小但不為零，程式會給出很大的標準誤。Jalilian（2019）用 R 套件擬合伊朗目錄時，空間參數 $\gamma$ 的估計值是 0.024，標準誤是 5.76。論文把過大的標準誤歸因於資料不足或模型不合適；空間參數之間互相補償是另一個值得檢查的可能，要看參數相關或剖面概似才能判斷（{doc}`第 6 頁 <p06_etas>`）。

| 症狀 | 檢查 | 處理 |
|---|---|---|
| 估計值等於 0 或上下限 | 該點梯度、搜尋範圍 | 剖面概似或精確機率，報單邊界線 |
| 標準誤遠大於估計值 | $J$ 的特徵值是否接近零、參數相關 | 固定其一，或改估可辨識的組合 |
| $J=-\nabla^2\ell$ 有負特徵值 | 換起始值、改差分步長 | 多半尚未到最高點，重跑 |
| 虛無值在邊界（2.12 節） | 該參數能否往兩側動 | 混合卡方或模擬 |

## 2.11 第一個雙參數模型：率會隨時間改變嗎？

### 模型與概似

2.5 節的外推假設率在 32 年間不變。最簡單的替代假設是率隨時間指數變化：

$$
\Lambda_t=e^{a+bx_t},\qquad \ell(a,b)=\sum_t\left[y_t(a+bx_t)-e^{a+bx_t}-\ln y_t!\right],
$$

$x_t$ 是年份，$b$ 是每年的對數變化，和 GR 律的 b 值無關。取指數保證率為正，這叫**對數連結**（log link），整個模型稱為 Poisson 迴歸。對兩個參數微分：

$$
\frac{\partial\ell}{\partial a}=\sum_t(y_t-\Lambda_t),\qquad
\frac{\partial\ell}{\partial b}=\sum_tx_t(y_t-\Lambda_t),\qquad
J=\begin{pmatrix}\sum\Lambda_t&\sum x_t\Lambda_t\\[2pt]\sum x_t\Lambda_t&\sum x_t^2\Lambda_t\end{pmatrix}.
$$

第一個方程說：擬合的總數必須等於觀測總數。第二個方程說：殘差不能再和時間有關。$J$ 裡沒有 $y_t$，所以觀測資訊等於 Fisher 資訊。

### Newton 法

單參數的展開式反過來用，就是求最高點的演算法。在目前的位置 $\theta$ 用二次函數近似概似，跳到二次函數的頂點，重複到不再移動：

$$
\theta_{\rm new}=\theta+J(\theta)^{-1}U(\theta).
$$

接近頂點時每一步的誤差大約是前一步的平方，通常五、六步就到機器精度。每步要算一次 $U$ 與 $J$，成本是資料筆數乘上參數個數的平方。它需要一個不太離譜的起點，並要求 $J$ 可逆。

@tabs 自己寫 Newton 法=p02_trend; statsmodels GLM=p02_trend_statsmodels

結果是 $\hat b=0.022\pm0.031$，每年約增加 2%，標準誤比估計值還大。概似比是 $2\times(42.526-42.271)=0.51$，遠低於 3.84，p 值 0.48。學習期內沒有率在上升的證據。以 Wald 計算 $z=0.0217/0.0305=0.71$，平方是 0.51，兩種方法在這裡一致。
%! 'b=0.0217(0.0305)' in out('p02_trend') and eq(2*(42.5256-42.2710),.51,2) and 'p 值 0.476' in out('p02_trend_statsmodels') and eq((.0217/.0305)**2,.51,2)

### 脊線：相關從時間原點來

程式用三種方式表示時間：西元年、從 1990 年起算、以中點 2000.5 為原點。三者是**同一個模型**，$\hat b$、標準誤、概似都相同，但 $a$ 與 $b$ 的相關係數差很多。可以手算原因。取 $b=0$ 時 $\Lambda_t$ 為常數，反矩陣給出

$$
\operatorname{corr}(\hat a,\hat b)=-\frac{\sum x_t}{\sqrt{22\sum x_t^2}}=-\frac{\bar x}{\sqrt{\bar x^2+s_x^2}},
$$

其中 $s_x^2$ 是 $x$ 的變異數（分母 22）。從 1990 起算，$x=0,\ldots,21$，$\bar x=10.5$，$s_x^2=40.25$，相關是 $-10.5/\sqrt{110.25+40.25}=-0.856$；用西元年，$\bar x=2000.5$，相關是 $-0.999995$；以中點為原點則是 0。實際擬合的 $\hat b$ 略大於 0，程式輸出 $-0.874$、$-0.999995$、$-0.137$，與手算相近。
%! eq(np.var(np.arange(22)),40.25,2) and eq(-10.5/(10.5**2+40.25)**.5,-.856,3) and eq(-2000.5/(2000.5**2+40.25)**.5,-.999995,6) and '-0.874438' in out('p02_trend') and '-0.999995' in out('p02_trend') and '-0.136678' in out('p02_trend')

```{pycell}
yy = np.arange(1990, 2012); fig = make_subplots(rows=1, cols=2, subplot_titles=('時間從 1990 年起算', '時間以 2000.5 年為原點'), horizontal_spacing=.12)
for j, x0 in enumerate((1990, 2000.5), 1):
    x = yy - x0; A, Bb = np.linspace(-1.6, 1.2, 90), np.linspace(-.08, .13, 90); AA, BB = np.meshgrid(A, Bb)
    Z = (y*(AA[..., None] + BB[..., None]*x) - np.exp(AA[..., None] + BB[..., None]*x)).sum(-1); Z -= Z.max()
    fig.add_contour(x=A, y=Bb, z=Z, colorscale=SEQUENTIAL, zmin=-10, zmax=0, contours=dict(start=-10, end=0, size=1), showscale=(j == 2), colorbar=dict(title='Δℓ'), row=1, col=j, hovertemplate='a %{x:.2f}<br>b %{y:.3f}<br>Δℓ %{z:.1f}<extra></extra>')
    fig.add_contour(x=A, y=Bb, z=Z, contours=dict(start=-3, end=-3, size=1, coloring='lines'), line=dict(width=3), colorscale=[[0, QUAKE_COLOR], [1, QUAKE_COLOR]], showscale=False, hoverinfo='skip', row=1, col=j)
    fig.update_xaxes(title_text='截距 a', row=1, col=j)
fig.update_yaxes(title_text='斜率 b', row=1, col=1)
apply_layout(fig, title='同一個模型，兩種時間原點（紅線：下降 3.00）', height=440, margin=dict(t=95)); fig
```

左圖的長條就是**脊線**（ridge）：$a$ 降低一點、$b$ 升高一點，概似幾乎不變。固定 $a$ 去看 $b$，得到的是脊線的橫切面，比剖面窄得多。以左圖來說，固定 $a$ 時 $b$ 的標準誤要乘上 $\sqrt{1-0.874^2}=0.49$，看起來準了一倍，其實只是把另一個參數的不確定性藏起來。
%! eq((1-.874438**2)**.5,.49,2)

把原點移到資料中央，這條脊線就幾乎消失。這招叫**中心化**（centering），通常能降低「截距加斜率」模型中由原點位置造成的參數相關；資料本身分不出的參數，中心化救不了。EEPAS 的 $a_T+b_Tm$ 與 $a_M+b_Mm$、ETAS 產能的 $Ke^{\alpha(m-m_0)}$ 都是同樣的結構：截距定義在規模 0 或門檻 $m_0$，資料卻集中在別的規模。第 8 頁兩組看起來差很多的 EEPAS 參數，在規模 4 附近給出幾乎相同的時間尺度，道理就在這裡。

## 2.12 過度離散：讓變異大於平均

### 一個變異數，兩個來源

年計數的平均是 1.23，變異是 4.47。計數變異大於模型所允許，稱為**過度離散**（overdispersion）。先問這會不會只是運氣。若 Poisson 成立，$\sum_t(y_t-\bar y)^2/\bar y$ 近似服從自由度 21 的卡方分布；實際值是 $21\times4.47/1.227=76.5$，p 值約 $3\times10^{-8}$。
%! eq(D['moments']['disp_stat'],76.5,1) and eq(D['moments']['disp_p']*1e8,3,0)

卡方近似在每年只期望 1.2 顆時並不可靠，尤其是這麼遠的尾端。這裡剛好有精確的做法：若各年同率，給定總數 27，這 27 顆落在哪一年就像擲一顆 22 面的公正骰子，率已經消掉。把所有分法的機率算完，統計量至少這麼大的機率是 $4.0\times10^{-6}$，比近似值大一百多倍。結論不變，過度離散的證據仍然很強；但要報極小的 p 值時，請用精確計算或模擬。
%! eq(D['moments']['disp_exact']*1e6,4.0,1) and 100<D['moments']['disp_exact']/D['moments']['disp_p']<200

目前的模型有兩個限制：每年的期望數相同，而且變異等於平均。2.11 節的迴歸可以放寬第一個，但得先知道期望數隨什麼改變。不知道的時候，放寬的方法是讓期望數自己也會變：某一年的期望數 $G$ 是隨機的，給定 $G$ 之後計數才是 Poisson。由全變異數公式，

$$
\operatorname{Var}(N)=\mathbb E[\operatorname{Var}(N\mid G)]+\operatorname{Var}(\mathbb E[N\mid G])=\mathbb E[G]+\operatorname{Var}(G).
$$

第一項是 Poisson 自己的波動，第二項是率的波動。多出來的變異 $4.47-1.23=3.24$ 就是 $\operatorname{Var}(G)$ 的估計。
%! eq(D['moments']['var']-27/22,3.24,2)

### 負二項的推導：Gamma 混合 Poisson

$G$ 必須是正的，最方便的選擇是 Gamma 分布，形狀參數 $\tau$、率參數 $r$，密度為 $r^\tau g^{\tau-1}e^{-rg}/\Gamma(\tau)$，平均 $\Lambda=\tau/r$，變異 $\tau/r^2=\Lambda^2/\tau$。把 $G$ 積分掉：

$$
\begin{aligned}
P(N=k)&=\int_0^\infty e^{-g}\frac{g^k}{k!}\cdot\frac{r^\tau g^{\tau-1}e^{-rg}}{\Gamma(\tau)}\,dg
=\frac{r^\tau}{k!\,\Gamma(\tau)}\int_0^\infty g^{\tau+k-1}e^{-(1+r)g}\,dg\\
&=\frac{\Gamma(\tau+k)}{k!\,\Gamma(\tau)}\left(\frac{r}{1+r}\right)^{\tau}\left(\frac{1}{1+r}\right)^{k}.
\end{aligned}
$$

第二行用了 Gamma 函數的定義 $\int_0^\infty g^{s-1}e^{-cg}dg=\Gamma(s)/c^s$（$s,c>0$）。令 $\nu=r/(1+r)=\tau/(\tau+\Lambda)$，就是**負二項分布**（negative binomial distribution）：

$$
P(N=k)=\frac{\Gamma(\tau+k)}{\Gamma(\tau)\,k!}\,\nu^\tau(1-\nu)^k,\qquad
\mathbb E[N]=\Lambda,\qquad \operatorname{Var}(N)=\Lambda+\frac{\Lambda^2}{\tau}.
$$

記號沿用 Biondini 等（2023）的 $(\tau,\nu)$。$\tau$ 越小越離散；$\tau\to\infty$ 時多出的項消失，回到 Poisson。套件的寫法各不相同：SciPy 的 `nbinom(n, p)` 是 $n=\tau$、$p=\nu$；statsmodels 的 `alpha` 是 $1/\tau$。

### 手算：動差法與最大概似

令 $\Lambda+\Lambda^2/\tau$ 等於樣本變異數，解出

$$
\tilde\tau=\frac{\bar y^2}{s^2-\bar y}=\frac{1.227^2}{4.470-1.227}=0.465 .
$$

這叫**動差法**（method of moments），適合當最佳化的起點。最大概似給出 $\hat\tau=0.540$，模型變異是 $1.227+1.227^2/0.540=4.02$。平均的 MLE 仍然是 $\bar y$，因為對 $\Lambda$ 的 score 是 $\sum_t\dfrac{\tau(y_t-\Lambda)}{\Lambda(\Lambda+\tau)}$，令其為零就得到 $\bar y$。
%! eq(D['nb']['tau_mom'],.465,3) and eq(D['nb']['tau'],.540,3) and eq(D['nb']['var'],4.02,2)

@tabs SciPy：自己寫=p02_nb; statsmodels：Poisson 與 NegativeBinomial=p02_nb_statsmodels

兩支程式的估計值與 lnL 相同。statsmodels 報 `alpha` 的標準誤 0.989，我們報 $\ln\tau$ 的標準誤 0.534；用 delta 法換算，$1.852\times0.534=0.989$，兩者一致。
%! eq(1.8519*.5340,.989,3) and '0.9890' in out('p02_nb_statsmodels') and 'ln tau 0.5340' in out('p02_nb')

```{pycell}
k = np.arange(0, 11); t, nu = D['nb']['tau'], D['nb']['nu']
fig = go.Figure(go.Bar(x=k, y=np.bincount(y, minlength=11), name='實際年數', marker_color='#a9b7bd'))
fig.add_scatter(x=k, y=22*poisson.pmf(k, y.mean()), mode='lines+markers', name='Poisson 期望年數', line=dict(color=ACCENT, width=2))
fig.add_scatter(x=k, y=22*nbinom.pmf(k, t, nu), mode='lines+markers', name='負二項期望年數', line=dict(color=PALETTE[1], width=2))
fig.update_xaxes(title_text='一年內的顆數', dtick=1); fig.update_yaxes(title_text='年數（共 22 年）')
apply_layout(fig, title='學習期年計數：相同平均，不同離散', height=390, legend=dict(orientation='h', y=-.24)); fig
```

負二項預期 11.6 個掛零的年份，實際是 11 年；一年 8 顆以上的機率由 $4.3\times10^{-5}$ 變成 0.020，22 年出現一次就不奇怪了。
%! eq(22*D['misc']['nb0'],11.6,1) and eq(D['misc']['nb8'],.020,3)

### 平均沒變，標準誤變了

兩個模型估出的平均都是 1.227，標準誤卻不同。Poisson 是 0.236；負二項是 $\sqrt{4.02/22}=0.427$，大了 1.8 倍。{doc}`第 10 頁 <p10_testing>`的檢驗會一再看到同樣的現象：平均的模型對、變異的假設錯，中心還是對的，誤差棒卻太短。
%! eq((D['nb']['var']/22)**.5,.427,3) and eq(D['nb']['se_mean'],.427,3) and eq(.427/.236,1.8,1)

若不想指定離散的來源，可以保留 Poisson 的估計值，只把標準誤換成**穩健標準誤**（robust standard error），又稱三明治估計。2.7 節說過，模型不對時 score 的變異 $V$ 與曲率 $J$ 不相等，這時標準誤的平方應為 $J^{-1}VJ^{-1}$。statsmodels 加上 `cov_type="HC0"`，$\ln\lambda$ 的標準誤由 0.192 變成 0.359，和負二項的 0.348 相近。它修正了標準誤，但沒有給出新的計數分布，不能拿來算尾端機率。它也仍然假設各年獨立，年與年之間若相關，要改用能處理相依的版本。
%! 'SE(ln mu) = 0.3588' in out('p02_nb_statsmodels') and 'SE 0.3482' in out('p02_nb_statsmodels')

### Poisson 在負二項的邊界上

負二項比 Poisson 多一個參數，概似比是 $2\times(42.526-33.100)=18.85$。但 Poisson 對應 $1/\tau=0$，正好是參數空間的邊界，因為 $1/\tau$ 不能是負的，2.10 節說的條件不成立。若資料碰巧比 Poisson 更整齊，估計值會被擋在 0，概似比就等於 0；大樣本下這會發生一半的時間。參考分布因此是一半在 0、一半是 $\chi^2_1$ 的混合，95% 臨界值是 2.71，比 3.84 小。

```{pycell}
b = D['boundary']; e = np.arange(0, 10, .25); h = np.array(b['hist'])/b['n']
from scipy.stats import chi2
fig = go.Figure(go.Bar(x=e+.125, y=h, width=.24, name='模擬：Poisson 為真', marker_color='#a9b7bd'))
mix = .5*(chi2.cdf(e+.25, 1)-chi2.cdf(e, 1)); mix[0] += .5
fig.add_scatter(x=e+.125, y=mix, mode='lines+markers', name='理論：½·0 ＋ ½·χ²₁', line=dict(color=ACCENT, width=2))
fig.add_vline(x=2.706, line_dash='dash', line_color=QUAKE_COLOR, annotation_text='2.71')
fig.update_xaxes(title_text='概似比 LR'); fig.update_yaxes(type='log', title_text='比例（對數軸）', tickvals=[.001, .01, .1, 1], ticktext=['0.001', '0.01', '0.1', '1'])
apply_layout(fig, title=f"虛無值在邊界時的概似比（{b['n']:,} 次模擬，每次 22 年）", height=380, legend=dict(orientation='h', y=-.24)); fig
```

用 5,000 份 Poisson 假資料重做，65% 的概似比是 0，超過理論的一半，因為 22 個計數還稱不上大樣本；最大值是 11.8。真實資料的 18.85 在任何一種參考分布下都很極端。這裡的結論穩固，但如果 LR 是 3.0，用 $\chi^2_1$ 會說不顯著，用混合分布會說顯著。
%! eq(D['boundary']['zero']*100,65,0) and eq(D['boundary']['mx'],11.8,1) and eq(D['nb']['lr'],18.85,2) and eq(norm.ppf(.95)**2,2.71,2)

### 十年的變異數怎麼來

預報的測試期是十年，需要的是十年總數的變異數。Biondini 等（2023）的檢驗用 **67.76**，論文正文說它由義大利歷史目錄 CPTI15 在 1882–2011 年的不重疊十年窗計數直接算出，包含主震與餘震（同篇圖 3 的圖說則寫 1960 年以後取自 HORUS，兩處略有出入）。我們手上是年計數，兩者怎麼銜接？

若各年獨立，變異數可以相加，十年是 $10\times4.47=44.7$；用負二項的估計則是 40.2。若離散有一部分來自更長的時間尺度，例如某些十年整體活躍，年與年之間就會正相關，十年變異會大於十倍的年變異。極端情況是同一個 $G$ 乘在整段時間上，以 $\Lambda_1$ 表示一年的期望數，此時長度 $h$ 年的 Fano 比是 $1+h\Lambda_1/\tau$，隨時間線性增加；各年獨立時它固定為 $1+\Lambda_1/\tau$。
%! eq(10*D['moments']['var'],44.7,1) and eq(D['decade']['var_nb_mle'],40.2,1)

直接數十年窗又如何？同一份 HORUS 目錄從 1962 到 2011 年切成五段，得到 16、23、10、12、13 顆，變異數 25.7。44.7、25.7、67.76 看似矛盾，其實樣本都太小。假設真值就是 67.76（平均取 12.27、負二項），模擬 13 個十年窗，算出來的變異數有九成落在 23 到 142 之間；CPTI15 與 HORUS 的年代、範圍、規模換算也不同。
%! D['decade']['counts']==[16,23,10,12,13] and eq(D['decade']['var'],25.7,1) and eq(D['decade']['s13'][0],23,0) and eq(D['decade']['s13'][2],142,0)

所以十年變異數本身就是一個很不確定的輸入。給定 67.76 與 SUP 的平均 12.25，反解 $\tau=\Lambda^2/(v-\Lambda)=12.25^2/55.51=2.70$。第 10 頁會用這個分布做檢驗，並說明變異數必須在看到測試結果之前選定。
%! eq(D['decade']['tau_6776'],2.70,2) and eq(67.76-12.25,55.51,2)

## 2.13 多參數最佳化的實務

### 目標函數與轉換

慣例是最小化 $-\ell$。參數有範圍限制時，先轉換到整條實數線，最佳化就不會撞牆：

| 限制 | 轉換 | 地震學的例子 |
|---|---|---|
| $\theta>0$ | $\ln\theta$ | 率 $\mu$、Omori 律的時間常數 $c$（第 5 頁）、EEPAS 的寬度 $\sigma_M$（第 8 頁） |
| $0<\theta<1$ | $\ln\dfrac{\theta}{1-\theta}$ | 混合權重 $\mu_E$ |
| $\theta>1$ | $\ln(\theta-1)$ | Omori 律的衰減指數 $p$（第 5 頁） |
| 截距加斜率 | 中心化 | $a_T+b_T(m-\bar m)$ |

轉換也讓曲面更接近二次函數，Wald 區間在對數尺度上比較可信。還有一個好處是單位：$c$ 可能是 0.004 天，$K$ 可能是 0.03，取對數後大小相近，有限差分的步長才不會對某個參數太粗、對另一個太細。

### 兩種主要演算法

**Nelder–Mead** 用 $k+1$ 個點圍成單純形，反覆把最差的點翻到對面。它只需要函數值，對小毛刺不敏感；參數多於五、六個時很慢，也可能提早縮成一團。**L-BFGS** 用最近幾步的梯度變化近似 Hessian，再走 Newton 方向，參數多時快得多，但需要平滑的函數與可靠的梯度。沒有提供梯度時，它用有限差分，每次梯度多花 $k$ 次函數呼叫。名稱後面加 -B 的版本允許上下限。

### 同一座山，四個起點

負二項有兩種自然的參數化：$(\tau,\nu)$ 與 $(\ln\Lambda,\ln\tau)$。它們描述同一族分布，曲面的樣子卻不同。

```{pycell}
fig = make_subplots(rows=1, cols=2, subplot_titles=('參數化一：τ 與 ν', '參數化二：平均 Λ 與 τ'), horizontal_spacing=.14)
for j, (key, xt, yt, logy) in enumerate((('surf_tn', 'τ', 'ν', False), ('surf_mt', '平均 Λ（顆／年）', 'τ', True)), 1):
    q = D['nb'][key]; yv = np.log10(q['y']) if logy else np.array(q['y']); Z = np.maximum(np.array(q['z']), -10)
    fig.add_contour(x=np.log10(q['x']), y=yv, z=Z, colorscale=SEQUENTIAL, zmin=-10, zmax=0, contours=dict(start=-10, end=0, size=1), showscale=(j == 2), colorbar=dict(title='Δℓ'), row=1, col=j, hoverinfo='skip')
    fig.add_contour(x=np.log10(q['x']), y=yv, z=Z, contours=dict(start=-3, end=-3, size=1, coloring='lines'), line=dict(width=3), colorscale=[[0, QUAKE_COLOR], [1, QUAKE_COLOR]], showscale=False, hoverinfo='skip', row=1, col=j)
    fig.update_xaxes(title_text=xt, tickvals=np.log10([.2, .5, 1, 2, 4]), ticktext=['0.2', '0.5', '1', '2', '4'], row=1, col=j); fig.update_yaxes(title_text=yt, row=1, col=j)
fig.update_yaxes(tickvals=np.log10([.2, .5, 1, 2, 5]), ticktext=['0.2', '0.5', '1', '2', '5'], row=1, col=2)
apply_layout(fig, title='負二項的概似曲面（紅線：下降 3.00）', height=440, margin=dict(t=95)); fig
```

左圖是一條彎曲的脊線，在最高點算出的相關係數是 0.84；右圖的等高線端正，相關係數是 0。後者可以證明：$\partial^2\ell/\partial\Lambda\,\partial\tau=\sum_t(y_t-\Lambda)/(\Lambda+\tau)^2$，在 $\hat\Lambda=\bar y$ 處剛好為零。脊線的意思也看得懂：資料對平均 $\Lambda=\tau(1-\nu)/\nu$ 有把握，沿著平均不變的曲線移動，概似就降得慢。
%! eq(D['nb']['corr_tn'],.84,2) and abs(D['nb']['corr_mt'])<1e-4

@tabs 參數化 × 演算法 × 起點=p02_optim

16 次裡有 15 次找到 $-\ell=33.0997$。唯一失敗的是 $(\tau,\nu)$ 配 L-BFGS-B、從 $(50,0.5)$ 出發：它停在 41.89，而且回報成功。檢查那一點，$\tau$ 只移動了千分之一不到，停在 50.0，$\nu$ 走到 0.976。先走的 $\nu$ 把平均調對了，之後 $\tau$ 方向的斜率只剩 0.012，函數值幾乎不再下降，程式就判定收斂。這個位置其實是「幾乎等於 Poisson」的平原，離山頂還差 8.8 個對數單位。換成對數參數後，同一個起點順利抵達。
%! out('p02_optim').count('33.0997/')==15 and '41.8937/ 84 ' in out('p02_optim') and '!' not in out('p02_optim').split('每格')[0] and eq(41.89-33.10,8.8,1)

### 怎麼知道真的到了

「程式說成功」只表示停止條件滿足。交出參數前至少做五件事：

1. 換幾個相距很遠的起點，比較最後的 $\ell$，差距應小於 0.01。
2. 印出終點的梯度，並確認沒有參數貼在界線上。
3. 算觀測資訊矩陣 $J=-\nabla^2\ell$ 的特徵值，應全部為正；接近零表示有參數組合幾乎分不出來。最大與最小之比（條件數）超過 $10^8$ 左右時，反矩陣很可能已受捨入誤差影響，先檢查參數的尺度。2.11 節用西元年的條件數是 $4\times10^{11}$。
4. 對每個重要參數畫剖面概似，這比標準誤更能看出脊線與邊界。
5. 用估計值模擬資料再重新估計，也就是參數回復。估不回來，問題在程式或在資料量，兩者都得先處理。
%! '4.0e+11' in out('p02_trend')

數值細節也會咬人。計算 $\ln(k!)$ 或 $\ln\Gamma$ 要用 `gammaln`，先算階乘再取對數，超過 170 就溢位。二階差分的步長取參數尺度的 $10^{-4}$ 左右，太小會被捨入誤差淹沒。概似是許多項相加，成本與資料筆數成正比；ETAS 每顆事件都要看全部歷史，成本變成筆數的平方，這時減少函數呼叫次數就很要緊。

## 2.14 AIC、AICc 與 BIC：不巢狀的模型怎麼比

### 為什麼不能直接比概似

在巢狀模型裡多一個參數，最大概似只會更高或持平。這個進步有一部分是在遷就手上的資料，換一份新資料就不見了。我們真正想比的是模型對**新資料**的期望對數概似。

設 $\theta_0$ 是真值，$\hat\theta$ 由資料 $y$ 估得，$y'$ 是同一機制產生的另一份資料。令 $Q=(\hat\theta-\theta_0)^{\mathsf T}I(\hat\theta-\theta_0)$，由 2.9 節，$Q$ 近似 $\chi^2_k$，平均是 $k$。在 $y$ 上，$\hat\theta$ 是最高點，比真值高半個 $Q$；在 $y'$ 上，最高點平均而言在 $\theta_0$，$\hat\theta$ 反而低了半個 $Q$：

$$
\ell(\hat\theta;y)\approx\ell(\theta_0;y)+\tfrac12Q,\qquad
\mathbb E_{y'}[\ell(\hat\theta;y')]\approx\mathbb E_{y'}[\ell(\theta_0;y')]-\tfrac12Q .
$$

兩式相減再取期望，$\ell(\theta_0;y)$ 與 $\ell(\theta_0;y')$ 的期望相同，剩下 $\mathbb E[Q]=k$。所以訓練資料上的 $\ell$ 平均高估了 $k$。扣掉它，再乘以 $-2$（歷史慣例，讓它和概似比同尺度），就是**赤池資訊準則**（Akaike information criterion）：

$$
\mathrm{AIC}=2k-2\ell(\hat\theta),
$$

越小越好。模擬四十萬對 22 年的 Poisson 資料，樣本內外的平均差距是 $1.009\pm0.007$，與 $k=1$ 相符。
%! eq(D['optimism1']['mean'],1.009,3) and eq(D['optimism1']['se'],.007,3)

等價的說法用到 **KL 散度**（Kullback–Leibler divergence）：$D_{\rm KL}(P\Vert F)=\sum_yP(y)\ln\frac{P(y)}{F(y)}\ge0$，衡量用候選模型 $F$ 代替真實分布 $P$ 損失多少對數分數。真實分布的部分對所有候選模型相同，比較期望對數概似就是比較 KL 散度，AIC 估的是它的相對大小。推導假設模型族夠接近真實、樣本夠大、參數在內部。

### AICc 與 BIC

樣本小時，懲罰 $2k$ 不夠。常用的修正是 $\mathrm{AICc}=\mathrm{AIC}+\dfrac{2k(k+1)}{n-k-1}$（Hurvich 與 Tsai 1989），它在常態線性迴歸下推導得到，用於其他模型時是經驗修正。$n=22$、$k=2$ 時多 $12/19=0.63$。
%! eq(12/19,.63,2)

**BIC**（Bayesian information criterion）問的是另一個問題：哪個模型的邊際概似較高？邊際概似把參數積分掉。用常態近似做積分，每個參數貢獻一個與 $\sqrt n$ 成反比的寬度，得到 $\ln\int L\,\pi\,d\theta\approx\ell(\hat\theta)-\tfrac k2\ln n$，所以

$$
\mathrm{BIC}=k\ln n-2\ell(\hat\theta).
$$

$n>7$ 時它的懲罰比 AIC 重。粗略地說，AIC 偏向選預測較好的模型，BIC 偏向在候選名單裡找出真模型。$n$ 該代多少，在地震資料裡常有爭議：這裡是 22 個年計數；點過程模型沒有明確的 $n$，實務上常用目標地震數。報告時要寫明。
%! np.log(8)>2>np.log(7)

### 四個模型放在一起

第三個候選是**零膨脹 Poisson**（zero-inflated Poisson，ZIP）：以機率 $\pi_0$ 整年必定為零，否則是 Poisson。它和負二項都有兩個參數，互相不是對方的特例，因此不能用 Wilks 定理，但可以比 AIC。

@tabs statsmodels：四個模型=p02_aic

| 模型 | $k$ | $\ell$ | AIC | 相對最佳 |
|---|---|---|---|---|
| Poisson | 1 | $-42.53$ | 87.05 | 16.85 |
| Poisson＋趨勢 | 2 | $-42.27$ | 88.54 | 18.34 |
| 零膨脹 Poisson | 2 | $-37.92$ | 79.85 | 9.65 |
| 負二項 | 2 | $-33.10$ | 70.20 | 0 |
%! 'AIC= 87.05' in out('p02_aic') and 'AIC= 88.54' in out('p02_aic') and 'AIC= 79.85' in out('p02_aic') and 'AIC= 70.20' in out('p02_aic') and eq(87.05-70.20,16.85,2) and eq(79.85-70.20,9.65,2)

趨勢模型的 $\ell$ 只多 0.25，不值一個參數。零膨脹處理了太多的零，卻解釋不了一年 8 顆。負二項同時照顧兩端。

AIC 差多少才算數？兩個巢狀模型差一個參數，而且虛無值在參數空間內部時可以換算：AIC 選較大模型的條件是 LR 超過 2，對應的 p 值是 0.157，比 5% 寬鬆；較大模型的 AIC 低 2，相當於 LR 為 4，p 值 0.046。虛無值在邊界上時（例如 Poisson 對負二項），p 值要再減半，成為 0.079 與 0.023。對非巢狀模型，看逐筆的差更有用。負二項在 22 年中總共贏零膨脹 4.82，平均每年 $0.219\pm0.102$；其中 2.11 來自 2009 年一年。不計那一年（參數不重估），領先剩下不到六成。總分贏多少，和贏在幾筆資料上，要一起看。
%! eq(D['misc']['p_aic'],.157,3) and eq(2*norm.sf(2),.046,3) and eq(norm.sf(2**.5),.079,3) and eq(norm.sf(2),.023,3) and '總和 4.823，每年平均 0.219，標準誤 0.102' in out('p02_aic') and '(2009, 2.11)' in out('p02_aic') and (4.823-2.11)/4.823<.6

```{admonition} AIC 比較的三個前提
:class: pitfall
資料必須完全相同：同一批年份、同一個門檻、同樣的分箱。一個用年計數、一個用總數，兩個 $\ell$ 差的是資料的表示方式。常數項必須一致：自己寫的程式若省略 $\ln y!$，就不能和套件輸出相減。參數個數要算對：試過又放棄的參數、從同一份資料挑出來的門檻，都花掉了自由度，$k$ 卻沒有記錄它們。
```

## 2.15 Bootstrap：用重抽代替公式

### 想法與兩種做法

標準誤的定義是「重做很多次實驗，估計值的標準差」。沒辦法真的重做，就造出近似的重做。這就是**拔靴法**（bootstrap）：產生 $B$ 份新資料，每份做一次完整的估計，看 $B$ 個估計值散得多開。

**非參數式**（nonparametric）從原資料有放回地抽，抽出同樣大小的樣本。它不指定分布，代價是假設每筆資料獨立、可以交換。**參數式**（parametric）從擬合好的模型產生資料，繼承模型的全部假設。

抽樣單位是第一個要做的決定。若把 27 顆地震當成單位重抽，每次都抽出 27 顆，率的標準誤會是零，因為總數從來沒有變過。率的不確定性來自「一段時間會有幾顆」，抽樣單位必須是時間。

@tabs 四種重抽方式=p02_bootstrap; scipy.stats.bootstrap=p02_bootstrap_scipy

```{pycell}
x = (2*np.arange(40) + .5)/22; fig = go.Figure()   # 每箱剛好含兩個可能值（年率只能是 1/22 的倍數）
for key, name, color, dash in (('year', '逐年重抽', ACCENT, 'solid'), ('block3', '三年區塊', PALETTE[2], 'dot'), ('nb', '負二項模型', PALETTE[1], 'dash'), ('pois', 'Poisson 模型', '#7b8a91', 'solid')):
    v = D['boot'][key]; fig.add_scatter(x=x, y=v['hist'], mode='lines', name=f"{name}（SE {v['se']:.2f}）", line=dict(color=color, dash=dash, width=3))
fig.add_vline(x=27/22, line_dash='dash', line_color=QUAKE_COLOR)
fig.update_xaxes(title_text='重抽得到的年率（顆／年）'); fig.update_yaxes(title_text='比例')
apply_layout(fig, title='200,000 次重抽的率估計', height=400, legend=dict(orientation='h', y=-.24)); fig
```

逐年重抽給出標準誤 0.44，區間 0.45–2.18；Poisson 模型只有 0.24，區間 0.77–1.73。負二項模型的 0.43 與逐年重抽相近，因為兩者都保留了年計數的離散。差別完全來自假設。2.8 節五種區間的上界都在 1.8 以下，放寬 Poisson 之後，上界到了 2.2。
%! 'SE=0.438  95% 百分位區間 0.45 – 2.18' in out('p02_bootstrap') and 'SE=0.238  95% 百分位區間 0.77 – 1.73' in out('p02_bootstrap') and '負二項模型      SE=0.426' in out('p02_bootstrap')

### 區塊重抽

資料若前後正相關，逐筆重抽會打散相關，低估不確定性。**區塊重抽**（block bootstrap）把連續 $L$ 筆當成一塊抽。$L$ 要大於相關的長度，又要讓塊數夠多。這份年計數的相鄰相關是 0.10，1 年與 3 年區塊得到的標準誤相近，所以逐年重抽在這裡沒有明顯問題。22 年的資料太短，還不足以排除跨年的相依。若改用月計數，Umbria–Marche 序列的目標地震從 1997 年 9 月延續到 1998 年 4 月，就非用區塊不可。
%! eq(D['acf1'],.10,2)

### 從重抽值到區間

把 2.5% 與 97.5% 分位數直接當端點，叫百分位區間。SciPy 還提供兩種：basic 法把重抽的偏差反向扣回，得到 0.27–1.95；BCa 法另外修正偏差與偏斜，得到 0.59–2.50。三個區間的上界從 1.95 到 2.50，22 筆右偏的資料本來就撐不起更精確的說法。
%! '0.27 – 1.95' in out('p02_bootstrap_scipy') and '0.59 – 2.50' in out('p02_bootstrap_scipy')

用模擬檢查涵蓋率：假設負二項是真相，產生 10,000 份 22 年的資料，逐年重抽的百分位區間包住真值 90%，Garwood 區間只有 76%。換成 Poisson 是真相，兩者是 94% 與 97%。Garwood 稱為「精確」，前提是 Poisson 成立；前提錯了，它比粗糙的 bootstrap 還差。
%! eq(100*D['boot_cover']['nb'][0],90,0) and eq(100*D['boot_cover']['nb'][1],76,0) and eq(100*D['boot_cover']['pois'][0],94,0) and eq(100*D['boot_cover']['pois'][1],97,0)

### 什麼時候會失效

**資料太少或由少數幾筆主宰。** 一次重抽完全沒抽到 2009 年的機率是 $(21/22)^{22}=0.36$，整個重抽分布其實是「2009 年出現幾次」的分布。沒發生過的更大序列，重抽永遠抽不到。
%! eq((21/22)**22,.36,2)

**估計最大值或邊界。** 用重抽估最大規模，重抽的最大值不可能超過原資料的最大值，分布會堆在同一點。$N=0$ 時怎麼抽都是 0。

**模型本身錯了。** 參數式 bootstrap 只反映抽樣誤差。Reinhart（2018）整理的研究指出，時空觸發模型在觀測期不長時，由 Hessian 算的標準誤可能有嚴重偏差，參數式 bootstrap 在小樣本也沒有保證，建議先用模擬測試它的表現，做法就是上一段的涵蓋率檢查。

**資料品質的問題。** 漏記的地震不會因為重抽而出現。完整度要在估計之前處理（{doc}`第 3 頁 <p03_catalog_statistics>`）。

## 2.16 模擬推論：分位數、p 值與它們的誤差

### 定義

選一個**統計量**（test statistic）把資料縮成一個數，例如總數 $N$。**虛無假設**（null hypothesis）$H_0$ 說明資料怎麼產生，由它得到統計量的分布。**p 值**（p-value）是在 $H_0$ 之下，得到至少和觀測一樣極端的結果的機率。

「極端」要事先定義。問「是否太多」看上尾，問「是否太少」看下尾，兩邊都在意就看雙尾。計數是整數，兩個尾端都要**包含**觀測值：

$$
p_{\rm up}=P(N\ge N_{\rm obs}),\qquad p_{\rm lo}=P(N\le N_{\rm obs}),\qquad
p_{\rm two}=\min\{1,\ 2\min(p_{\rm up},p_{\rm lo})\}.
$$

**分位數分數** $q=P(N\le N_{\rm obs})$ 描述觀測值在模型分布中的位置，後面的檢驗都會報它。對連續分布，上尾就是 $1-q$；對離散分布，$1-q$ 漏掉了觀測值自己那一格，正確的上尾是 $1-q+P(N=N_{\rm obs})$。因此兩個尾端相加會大於 1。雙尾的定義不只一種，這裡取「較小的一尾乘 2」。

```{pycell}
show_diagram("d06_quantile_pvalue", caption="拖動觀測值，比較下尾、上尾與雙尾。離散分布的兩個尾端都包含觀測值那一格。")
```

在開場問題上，$p_{\rm up}=0.00093$，雙尾是 0.0019。寫成 SciPy 是 `poisson.sf(24, 12.27)`，因為 `sf(k)` 算的是嚴格大於 $k$。誤寫成 `sf(25)` 會得到 0.00043，少了一半以上。
%! eq(D['misc']['p_two'],.0019,4) and '誤用 sf(25) = 0.000427' in out('p02_pvalue')

### 用模擬算 p 值，要跑幾次？

統計量沒有現成分布時，從 $H_0$ 產生 $B$ 份資料，數有幾份至少一樣極端。設命中 $C$ 次，建議報

$$
\hat p=\frac{C+1}{B+1},\qquad \operatorname{SE}(\hat p)\approx\sqrt{\frac{p(1-p)}{B}} .
$$

分子分母各加 1，是把觀測資料也算成 $H_0$ 下的一份樣本，這樣 p 值不會等於零。若 $H_0$ 完全指定，觀測資料與模擬資料地位相同（可以互換），這個寫法保證誤判率不超過名義水準。若 $H_0$ 含有從資料估出的參數，也就是參數式 bootstrap，加一法只能給出近似的校正，要靠模擬檢查。$p=0.05$ 時，$B=1{,}000$ 的標準誤是 0.007，夠用。$p=0.0009$ 時，1,000 次平均只命中 0.9 次；要把相對誤差壓到 10%，需要 $B\approx(1-p)/(0.01p)\approx107{,}000$ 次。
%! eq((.05*.95/1000)**.5,.007,3) and eq((1-.000932)/(.01*.000932),107000,-3)

@tabs SciPy：解析與模擬=p02_pvalue; statsmodels：兩期比較=p02_pvalue_statsmodels

蒙地卡羅誤差（Monte Carlo error）只反映模擬次數不夠，加跑就能縮小。模型錯誤、參數估計的不確定、目錄品質，都不會因為跑更多次而改善。

### 多重比較

每次檢定容許 5% 的誤判，做很多次就會累積。$n_{\rm test}$ 個獨立檢定中至少一次誤判的機率是 $1-0.95^{n_{\rm test}}$，4 次就到 19%。

用真實的預報窗感受一下。SUP 對每個三個月的窗期望 0.306 顆。單看一窗出現 2 顆以上，機率是 0.038，似乎顯著。但測試期有 40 窗，即使 SUP 完全正確，至少有一窗出現 2 顆以上的機率高達 79%，平均會有 1.5 窗。先看完 40 窗再挑最高的一窗報 p 值，幾乎一定「顯著」。
%! eq(1-.95**4,.19,2) and eq(D['windows']['p2'],.038,3) and eq(100*D['windows']['any2'],79,0) and eq(D['windows']['exp2'],1.5,1)

**Bonferroni 校正**把水準除以檢定數，每次用 $\alpha/n_{\rm test}$。它來自 $P(A_1\cup\cdots\cup A_n)\le\sum P(A_i)$，不需要獨立，代價是保守。以 40 窗來說門檻是 0.00125，在 SUP 下要 4 顆才會達到，實際有 3 窗超過（2012 年第 2 窗 7 顆，2016 年下半年到 2017 年初連續兩窗各 4 顆）。校正之後仍然顯著，所以觀測和「率固定的 Poisson」不相容，這不能用檢定次數太多來解釋。至於是率變了、還是地震成群，這個檢定分不出來。
%! .05/40==.00125 and sum(c>=4 for c in D['windows']['counts'])==3 and D['windows']['counts'][1]==7 and D['windows']['counts'][19]==4 and D['windows']['counts'][20]==4 and 1-np.exp(-.30623)*(1+.30623+.30623**2/2)>.00125>1-np.exp(-.30623)*(1+.30623+.30623**2/2+.30623**3/6)

### p 值不能說什麼

p 值小，表示資料與整套假設（期望數、分布、獨立性）不合，它不會指出是哪一項錯。p 值大，只表示這份資料沒有能力否定假設。資料少的時候，很差的模型也會有很大的 p 值；檢定偵測得出差異的機率稱為**功效**（power），第 10 頁會專門計算。p 值也不是「$H_0$ 為真的機率」，計算時 $H_0$ 從頭到尾都被當成真的。

## 2.17 回到開場：四層答案

現在可以逐層放寬 2.5 節的假設。

**第一層：率已知，計數 Poisson。** $P(N\ge25\mid12.27)=0.0009$。

**第二層：率未知。** 要預測，就得把率的不確定性平均進去。給 $\lambda$ 一個先驗（看資料之前對 $\lambda$ 的機率分布） $\operatorname{Gamma}(a_0,r_0)$，乘上概似 $\lambda^Ne^{-\lambda T}$，後驗仍是 Gamma，參數為 $(a_0+N,\ r_0+T)$，這叫**共軛**（conjugate）。取 Jeffreys 先驗（$a_0=\tfrac12,r_0=0$），後驗是 $\operatorname{Gamma}(27.5,22)$，95% 可信區間換成 22 年期望數是 18.2–38.7，和 2.8 節的區間相近。把 Poisson 對這個 Gamma 平均，2.12 節的積分原封不動再用一次，得到 $\tau=27.5$、平均 $10\times27.5/22=12.5$ 的負二項分布，25 顆以上的機率是 0.0071。**負二項在這裡出現，來源是我們對率的無知；在 2.12 節出現，來源是率真的在變。** 公式一樣，意義不同。
%! eq(D['misc']['bayes_ci'][0],18.2,1) and eq(D['misc']['bayes_ci'][1],38.7,1) and eq(D['layers']['bayes'],.0071,4)

另一個常見的做法是**檢定**兩期的率是否相同，它回答的是不同的問題。由 2.4 節的條件性質，若兩期的率相同，52 顆中落在測試期的顆數服從二項分布，成功機率 $10/32=0.3125$，期望 16.25 顆。25 顆以上的機率是 0.0082。未知的率已經消掉，不需要代入 1.227。這個機率以「總共 52 顆」為條件，已經用到測試期的結果，所以它是 p 值，不能當成事前的預測機率；數值和 0.0071 相近，是因為兩者都把率的不確定性算了進去。statsmodels 的 `test_poisson_2indep` 用 `exact-cond` 給出雙尾 0.011，它把所有「機率不高於觀測值」的結果加總，和本頁「較小尾乘 2」（0.016）的定義不同。兩期率的比值是 2.04，score 法的 95% 區間是 1.19–3.49。
%! eq(D['layers']['binom_one'],.0082,4) and eq(D['layers']['binom_two'],.011,3) and eq(2*D['layers']['binom_one'],.016,3) and eq(52*10/32,16.25,2) and '2.04，95% 區間 1.19 – 3.49' in out('p02_pvalue_statsmodels')

**第三層：計數過度離散。** 假設各年獨立、服從學習期估得的負二項，十年總數仍是負二項（$\nu$ 相同時 $\tau$ 相加，$10\times0.540=5.40$），平均 12.27、變異 40.2。25 顆以上的機率變成 0.045。
%! eq(D['layers']['nb'],.045,3) and eq(10*D['nb']['tau'],5.40,2) and eq(D['layers']['nb_var'],40.2,1)

**第四層：離散度與率都由 22 年估得。** 從擬合的負二項模擬 22 年資料，重新估計兩個參數，再用新參數抽一個十年總數，重複 4,000 次。25 顆以上占 8.0%，模擬誤差約 ±0.4 個百分點。這是敏感度分析：它顯示離散度估不準時尾端還會再變胖，但這種混合預測有沒有校準（說 8% 的事是否真的發生 8%），這裡沒有驗證，不宜當成精確的預測機率。
%! eq(100*(.0795*.9205/4000)**.5,.4,1)
%! eq(100*D['layers']['nb_boot'],8.0,1)

```{pycell}
p = D['pred']; fig = go.Figure()
for key, name, color, dash in (('pois', f"一：Poisson，率已知（{D['layers']['known']:.4f}）", ACCENT, 'solid'), ('bayes', f"二：率未知（{D['layers']['bayes']:.4f}）", PALETTE[2], 'dot'), ('nb', f"三：逐年負二項（{D['layers']['nb']:.3f}）", PALETTE[1], 'dash')):
    fig.add_scatter(x=p['k'], y=p[key], mode='lines', name=name, line=dict(color=color, dash=dash, width=3))
fig.add_vline(x=25, line_color=QUAKE_COLOR, line_dash='dash', annotation_text='實際 25 顆', annotation_position='top left')
fig.update_xaxes(title_text='十年目標顆數'); fig.update_yaxes(title_text='機率')
apply_layout(fig, title='三種假設下的十年計數預測（括號：25 顆以上的機率）', height=420, legend=dict(orientation='h', y=-.24)); fig
```

| 層 | 放寬的假設 | $P(N\ge25)$ | 中央 95% 範圍 |
|---|---|---|---|
| 一 | 無 | 0.0009 | 6–20 顆 |
| 二 | 率由 27 顆估得（後驗預測） | 0.0071 | 5–22 顆 |
| 三 | 各年率不同 | 0.045 | 3–27 顆 |
| 四 | 離散度也不確定（敏感度分析） | 約 0.08 | — |
%! D['layers']['pois95']==[6,20] and D['layers']['bayes95']==[5,22] and D['layers']['nb95']==[3,27]

若要正式檢定「兩期率相同」，用負二項、共用離散度，概似比是 1.38，用 $\chi^2_1$ 得到 p 值 0.24，用參數式 bootstrap（2,000 次）得到 0.28。Poisson 的版本則是 6.38 與 0.012。結論隨計數假設翻轉。
%! eq(D['two_period']['lr_nb'],1.38,2) and eq(D['two_period']['p_nb'],.24,2) and eq(D['two_period']['p_nb_boot'],.28,2) and eq(D['two_period']['lr_pois'],6.38,2) and eq(D['two_period']['p_pois'],.012,3)

所以開場問題的答案是：在 Poisson 假設下很意外；把地震成群發生算進去之後，只是偏多，沒有充分證據說義大利的長期地震率在 2012 年前後改變。沒有充分證據，不等於證明率沒有變；這 32 年的計數分不出「長期率上升」與「剛好多了幾個序列」。測試期的 25 顆裡，有 7 顆集中在 2012 年 5 月的 Emilia 序列，10 顆來自 2016 到 2017 年初的義大利中部序列，合計超過三分之二。負二項只描述了成群的**結果**，沒有解釋一顆地震為什麼會帶來更多地震，這要等到{doc}`第 5 頁 <p05_clustering_intensity>`與{doc}`第 6 頁 <p06_etas>`。

```{admonition} 這裡的離散度是從學習期估的
:class: keypoint
第三、四層只用 1990–2011 年的資料決定變異，測試期只提供 25 這個觀測值。若看到 25 顆之後才把變異調大，幾乎任何模型都能通過，檢驗也就沒有意義。
```

## 2.18 對數分數與每事件資訊增益

### 用機率替預報打分

p 值檢查一個模型和資料合不合。要比較兩個模型，需要分數。**對數分數**（logarithmic score）是模型給實際結果的機率取自然對數，越大越好。對 Poisson 總數，

$$
S(\Lambda,N)=N\ln\Lambda-\Lambda-\ln N! .
$$

它和對數概似是同一條式子，差別在時間順序：$\Lambda$ 在看到 $N$ 之前就定好，這時叫分數；用 $N$ 回頭調 $\Lambda$，就是概似估計。

為什麼取對數？假設真實期望數是 $\Lambda_0$，平均分數是 $\Lambda_0\ln\Lambda-\Lambda$（加常數），對 $\Lambda$ 微分得 $\Lambda_0/\Lambda-1$，最大值在 $\Lambda=\Lambda_0$。誠實報出自己相信的期望數，長期平均分數最高。對完整分布具有這種性質的分數稱為**適當評分規則**（proper scoring rule），對期望數這類摘要則稱為**一致評分函數**（consistent scoring function）。少報 $-\Lambda$ 這一項就會破壞它：只看 $N\ln\Lambda$，把所有率乘以一百永遠會贏。

分布的形狀也計分。對同一個 25 顆，Poisson（12.27）給 $\ln P=-7.59$，逐年負二項給 $-4.71$，相差 2.89。期望數完全相同，差別只在有沒有替大波動預留機率。
%! eq(D['misc']['ls_pois'],-7.59,2) and eq(D['misc']['ls_nb'],-4.71,2) and eq(D['misc']['ls_nb']-D['misc']['ls_pois'],2.89,2)

### 兩個模型的差

$$
S_A-S_B=N\ln\frac{\Lambda_A}{\Lambda_B}-(\Lambda_A-\Lambda_B).
$$

$\ln N!$ 消掉了。取 SUP 的 12.25 與它的兩倍 24.50，觀測 25 顆：$25\ln2-12.25=17.33-12.25=5.08$。除以 25 顆，每顆 0.20。這個「兩倍模型」是看了答案才造出來的，只能用來熟悉公式。
%! eq(25*np.log(2)-12.249,5.08,2) and eq((25*np.log(2)-12.249)/25,.20,2)

分到格箱之後，把每格的差相加。令 $\Lambda_B(i)$、$\Lambda_A(i)$ 是第 $i$ 顆地震所在格箱的期望數，

$$
\frac{S_A-S_B}{N}=\frac1N\sum_{i=1}^{N}\ln\frac{\Lambda_A(i)}{\Lambda_B(i)}-\frac{\sum\Lambda_A-\sum\Lambda_B}{N}.
$$

這就是**每事件資訊增益**（information gain per earthquake，IGPE）。第一項獎勵在地震發生的地方給較高的率，第二項扣掉總量的差異。兩個模型總數相同時，IGPE 是率之比的平均對數，取指數就是幾何平均：IGPE 為 0.7，表示平均而言在發生地震的格箱裡，A 的率是 B 的 $e^{0.7}=2.0$ 倍。
%! eq(np.exp(.7),2.0,1)

### 手算：兩格的預報

B 對兩格各給 0.5 顆，A 給 0.8 與 0.2 顆，總數都是 1。若一顆地震落在第一格，A 贏 $\ln(0.8/0.5)=0.47$；落在第二格，A 輸 $\ln(0.2/0.5)=-0.92$。輸的時候輸得比較多，過度自信會被重罰。如果 A 是對的，長期平均是 $0.8\times0.47-0.2\times0.92=0.19$，恰好是兩個分布的 KL 散度，一定是正的。
%! eq(np.log(1.6),.47,2) and eq(np.log(.4),-.92,2) and eq(.8*np.log(1.6)+.2*np.log(.4),.19,2)

單獨一顆地震可以讓較差的模型贏。若實際上 B 才對，A 仍有一半機會在這一顆勝出，平均則是 $0.5\times(0.47-0.92)=-0.22$。要累積多少顆才能分出勝負、誤差棒怎麼算、同一序列的地震能不能當成獨立樣本，是第 10 頁的主題。只要有一顆地震落在期望數為零的格子，分數就是負無限大，所以每個模型都應該保留一點底率。
%! eq(.5*(np.log(1.6)+np.log(.4)),-.22,2)

## 2.19 從頭做一次：地震間隔的雙參數模型

最後把整套步驟用在一個新模型上。2.4 節看到指數分布描述不了地震間隔，**Weibull 分布**多一個形狀參數 $k_{\rm W}$（下標用來和參數個數 $k$ 區別），尺度記為 $s$：

$$
P(W>w)=e^{-(w/s)^{k_{\rm W}}},\qquad
f(w)=\frac{k_{\rm W}}{s}\left(\frac ws\right)^{k_{\rm W}-1}e^{-(w/s)^{k_{\rm W}}}.
$$

$k_{\rm W}=1$ 就是指數分布。瞬時發生率是 $f(w)/P(W>w)=\frac{k_{\rm W}}{s}(w/s)^{k_{\rm W}-1}$，$k_{\rm W}<1$ 時隨等待時間下降，表示剛發生完最容易再發生。

**步驟一，寫概似。** 以學習期的第一顆地震為起點，之前的 124 天沒有前一顆可以對照，不進入這個概似（所以下面的平均間隔和 2.4 節的 298 天略有不同）。26 個完整間隔各貢獻 $\ln f(w_i)$。2009 年 4 月之後到 2011 年底有 992 天沒有目標地震，這段沒有等到下一顆，稱為**截尾**（censoring），但它是資料：至少等了 $c=992$ 天，貢獻 $\ln P(W>c)$。

$$
\ell(k_{\rm W},s)=\sum_{i=1}^{26}\left[\ln\frac{k_{\rm W}}{s}+(k_{\rm W}-1)\ln\frac{w_i}{s}-\left(\frac{w_i}{s}\right)^{k_{\rm W}}\right]-\left(\frac cs\right)^{k_{\rm W}} .
$$
%! eq(D['days_learn']-sum(D['gaps']['gap'])-D['gaps']['censored'],124,0) and eq(D['gaps']['censored'],992,0) and len(D['gaps']['gap'])==26

**步驟二，能解析就解析。** 對 $s$ 微分為零，得到 $\hat s^{\,k_{\rm W}}=\frac1{26}\left(\sum w_i^{k_{\rm W}}+c^{k_{\rm W}}\right)$，代回去就只剩一個參數，也就是現成的剖面概似。指數的情形可以手算：$\hat s=(6918.6+992.1)/26=304.3$ 天，$\ell=-26(\ln304.3+1)=-174.7$。
%! eq(sum(D['gaps']['gap']),6918.6,1) and eq((sum(D['gaps']['gap'])+D['gaps']['censored'])/26,304.3,1) and eq(-26*(np.log(304.257)+1),-174.7,1) and eq(D['gaps']['lnL_exp'],-174.7,1)

**步驟三，數值最佳化與標準誤。** 參數取對數，用 Nelder–Mead，再以差分算 Hessian。

@tabs 自己寫=p02_weibull; scipy.stats 的截尾介面=p02_weibull_scipy

**步驟四，區間與比較。** $\hat k_{\rm W}=0.356$，剖面 95% 區間 0.256–0.475，Wald（對數尺度）是 0.262–0.483，兩者相近，且都遠離 1。概似比是 $2\times(174.66-141.27)=66.8$，$k_{\rm W}=1$ 在參數空間內部，可以直接和 3.84 比。
%! eq(D['gaps']['k'],.356,3) and eq(D['gaps']['k_ci'][0],.256,3) and eq(D['gaps']['k_ci'][1],.475,3) and '0.262 – 0.483' in out('p02_weibull') and eq(D['gaps']['lr'],66.8,1)

**步驟五，翻譯成物理量並找反例。** 代入估計值，發生後第 1 天的瞬時率是 0.071 顆／天，一年後降為 0.0016 顆／天，相差 45 倍；Poisson 則固定為 0.0033。忽略截尾那一段，$\hat s$ 會從 92.6 天縮成 73.7 天，因為丟掉了「至少 992 天沒有地震」這個資訊，尺度偏小，率被高估。
%! eq(D['gaps']['k']/D['gaps']['scale']*(1/D['gaps']['scale'])**(D['gaps']['k']-1),.071,3) and eq(D['gaps']['k']/D['gaps']['scale']*(365.25/D['gaps']['scale'])**(D['gaps']['k']-1),.0016,4) and eq(365.25**(1-D['gaps']['k']),45,0) and eq(1/304.3,.0033,4) and '丟掉截尾：k=0.3662，尺度 73.66' in out('p02_weibull_scipy')

這個模型仍然有缺點。它假設間隔互相獨立，每次地震後時鐘歸零，不管前一顆多大、之前有幾顆；它也混合了序列內的分鐘級間隔與序列之間的年級間隔。要讓每顆地震各自留下影響，需要條件強度，正是第 5 頁的起點。

下面的函式把步驟三、四寫成通用版本。給它一個把參數轉到實數線上的對數概似，就會回傳估計值、標準誤與剖面區間。它適用於最高點在內部、資訊矩陣可逆、剖面兩側都有端點的情形；2.10 節的三種狀況都會讓它失敗，所以用之前先檢查最佳化是否回報成功，並畫出剖面。

@tabs 通用模板=p02_template

它印出的單參數區間 18.054–38.503 與 2.8 節相同，雙參數的結果與 2.11 節相同。寫自己的模型時，也應該先拿有解析解的例子校對一次。
%! '18.054 – 38.503' in out('p02_template') and 'b=0.0217（SE 0.0305）' in out('p02_template')

## 2.20 對照表：計數與等待時間的模型

| 模型 | 新增的假設 | 參數 | 補上什麼 | 仍做不到 |
|---|---|---|---|---|
| 齊次 Poisson | 率固定、各段獨立 | 1 | 基準 | 變異被鎖定等於平均 |
| 對數線性 Poisson | 率隨時間指數變化 | 2 | 長期趨勢 | 各段仍獨立，學習期無此證據 |
| 零膨脹 Poisson | 部分時段必定為零 | 2 | 過多的零 | 一年 8 顆 |
| 負二項 | 率本身隨機（Gamma） | 2 | 兩端都變厚 | 不說明何時、為何成群 |
| Weibull 間隔 | 發生率隨等待時間變 | 2 | 短間隔與長間隔並存 | 忽略規模與多顆來源 |

| 問題 | 工具 | 前提 |
|---|---|---|
| 參數等於多少 | MLE | 模型族合理 |
| 多不確定 | 剖面概似、Hessian、bootstrap | 內部、可辨識／抽樣單位正確 |
| 多一個參數值不值得 | 概似比 | 巢狀、虛無值在內部 |
| 不巢狀的模型選誰 | AIC、AICc、BIC | 同一份資料、同樣常數 |
| 資料與模型合不合 | p 值 | 尾端與統計量事先選定 |
| 兩個預報誰好 | 對數分數、IGPE | 預報在觀測之前定好 |

```{pycell}
display(HTML(italy.spec_card([
    ("估計資料", "學習期 1990–2011；測試區 R 內取整規模 ≥ 5.0，共 27 顆"),
    ("期望數", "λ̂＝27/22＝1.23 顆／年；SUP 測試期總數 12.25 顆"),
    ("計數假設", "Poisson 為基準；負二項的離散度須在看測試期之前決定"),
    ("不確定性", "單一計數用 Garwood；多參數用剖面概似；相依資料用區塊重抽"),
    ("尾端規則", "上下尾都含觀測值；雙尾取較小一尾的 2 倍（套件若用別種定義須註明）"),
    ("正式評分", "第 10 頁"),
], title="本頁填入的規格欄位")))
```

## 2.21 速查表

| 量 | 公式 | 義大利的數值 |
|---|---|---|
| Poisson 機率 | $e^{-\Lambda}\Lambda^k/k!$ | $\Lambda=1.227$／年 |
| 至少一次 | $1-e^{-\Lambda}$ | 一年 0.707 |
| 率的 MLE 與標準誤 | $N/T,\ \sqrt N/T$ | $1.227\pm0.236$ 顆／年 |
| 相對誤差 | $1/\sqrt N$ | 19% |
| Score 區間 | $N+\frac{z^2}2\pm z\sqrt{N+\frac{z^2}4}$ | 18.56–39.28 顆 |
| 精確區間（$N=0$ 時下界為 0） | $\frac12\chi^2_{2N,.025},\ \frac12\chi^2_{2N+2,.975}$ | 17.79–39.28 顆 |
| 剖面門檻 | 單參數 1.92；雙參數 3.00 | 概似比 18.05–38.50 顆 |
| 零顆的單尾 95% 上界 | $-\ln0.05=3.00$ 顆 | 三年：1.0 顆／年 |
| 負二項變異 | $\Lambda+\Lambda^2/\tau$ | $\hat\tau=0.540$，變異 4.02 |
| 動差法 | $\tilde\tau=\bar y^2/(s^2-\bar y)$ | 0.465 |
| AIC／AICc | $2k-2\ell$；再加 $\frac{2k(k+1)}{n-k-1}$ | 負二項 70.20／70.83 |
| 模擬 p 值 | $(C+1)/(B+1)$ | 標準誤 $\sqrt{p(1-p)/B}$ |
| 資訊增益 | $\frac1N\sum\ln\frac{\Lambda_A(i)}{\Lambda_B(i)}-\frac{\Lambda_A-\Lambda_B}{N}$ | 第 10 頁 |
%! 'AICc= 70.83' in out('p02_aic')

下一頁{doc}`3. 目錄統計 <p03_catalog_statistics>`把同一套概似用在規模上：b 值的估計式、它的標準誤，以及目錄漏記怎麼讓最高點跑到錯的地方。

## 參考資料與延伸閱讀

建議先讀 Gallager 的講義補上 Poisson 過程，再用 Reinhart 的第 3 節看同一套估計怎麼搬到地震模型，最後讀 Biondini 等說明一致性檢驗的段落（式 5–8），對照本頁的負二項。

- Gallager（2011），[Discrete Stochastic Processes，第 2 章](https://ocw.mit.edu/courses/6-262-discrete-stochastic-processes-spring-2011/resources/mit6_262s11_chap02/)。MIT 開放課程的免費講義。可加、稀疏化、等待時間與條件均勻都有完整證明。
- Reinhart（2018），[A Review of Self-Exciting Spatio-Temporal Point Processes and Their Applications](https://doi.org/10.1214/17-STS629)。[免費作者稿](https://arxiv.org/abs/1708.02647)。第 3.4 節討論 Hessian 標準誤與參數式 bootstrap 在小樣本的限制，是 2.15 節的依據。
- Zechar（2010），[Evaluating Earthquake Predictions and Earthquake Forecasts](https://www.corssa.org/export/sites/corssa/.galleries/articles-pdf/zechar.pdf_2063069264.pdf)。CORSSA 免費教材，從計數檢驗開始，適合銜接第 10 頁。
- Biondini、Rhoades 與 Gasperini（2023），[Application of the EEPAS earthquake forecasting model to Italy](https://doi.org/10.1093/gji/ggad123)。[免費機構典藏](https://www.earth-prints.org/handle/2122/17084)。式 4 是 AIC，式 5、6 是負二項，67.76 的來源也在同一節。
- Bayona 等（2022），[Prospective evaluation of multiplicative hybrid earthquake forecasting models in California](https://doi.org/10.1093/gji/ggac018)。免費全文。負二項檢驗的變異數怎麼由歷史估計，以及為何回溯比較要用 AICc 扣參數。
- Kagan（2010），[Statistical distributions of earthquake numbers: consequence of branching process](https://doi.org/10.1111/j.1365-246X.2009.04487.x)。負二項與分支過程的關係，把 2.12 節的描述性模型連到觸發機制。
- Harte 與 Vere-Jones（2005），[The entropy score and its uses in earthquake forecasting](https://doi.org/10.1007/s00024-004-2667-2)。對數分數與資訊增益的理論基礎，可接第 10 頁。
- Brehmer 等（2025），[Enhancing the Statistical Evaluation of Earthquake Forecasts—An Application to Italy](https://doi.org/10.1785/0220240209)。[免費作者稿](https://arxiv.org/abs/2405.10712)（2024 年版，篇名為 Comparative evaluation of earthquake forecasting models: An application to Italy）。第 2 節區分完整分布的適當評分與期望數的一致評分。
- Jalilian（2019），[ETAS: An R Package for Fitting the Space-Time ETAS Model to Earthquake Data](https://doi.org/10.18637/jss.v088.c01)。免費全文。2.10 節 $\gamma=0.024\pm5.76$ 的出處，表中其他參數可用來練習讀標準誤。
- Daley 與 Vere-Jones（2003），[An Introduction to the Theory of Point Processes, Volume I](https://doi.org/10.1007/b97277)。需館藏。第 2 章是 Poisson 過程，第 7 章是點過程概似。
- 經典原文（書目供查詢）：Garwood（1936），Fiducial limits for the Poisson distribution，*Biometrika* 28；Wilks（1938），The large-sample distribution of the likelihood ratio for testing composite hypotheses，*Annals of Mathematical Statistics* 9；Akaike（1974），A new look at the statistical model identification，*IEEE Transactions on Automatic Control* 19；Hurvich 與 Tsai（1989），Regression and time series model selection in small samples，*Biometrika* 76, 297–307。
