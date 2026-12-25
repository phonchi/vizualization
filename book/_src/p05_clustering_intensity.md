# 5. 大地震之後：Omori 律、Båth 定律與條件強度

2016 年 8 月 24 日凌晨，義大利中部 Amatrice 發生規模 6.2 的地震。在這之前的一整年，震央 30 公里內只有 3 顆規模 3 以上的地震；主震之後的第一個小時就有 34 顆。換成每天的率，是 0.008 顆對 816 顆，相差約 10 萬倍，而且這個率在一天之內又掉了一大截。
%! D['motive']['pre365']==3 and D['motive']['first_hour']==34 and eq(3/365,.008,3) and eq(34*24/(3/365)/1e4,10,0)

{doc}`第 4 頁 <p04_spatial_baselines>`的三個模型都沒有辦法描述這件事。這一頁要回答三個問題：這種暴增與衰減有什麼規律？怎麼從事件的時間直接估出規律的參數與不確定性？以及，怎麼把「剛才發生了什麼」寫進率裡，讓模型自己隨歷史更新？第三個問題的答案叫做**條件強度**（conditional intensity），它是{doc}`第 6 頁 <p06_etas>`的 ETAS、{doc}`第 8 頁 <p08_psi_eepas>`的 EEPAS 共用的語言。

全頁分成四段。5.1 到 5.6 節談經驗律：餘震怎麼衰減、大地震多生多少餘震、最大餘震有多大、前震有沒有規律。5.7 到 5.10 節建立條件強度、推導概似、比較模型。5.11 到 5.13 節談怎麼檢查與模擬。5.14 節以後處理一個容易被跳過的問題：看到叢集，能不能說是一顆地震引發了另一顆（觸發）？

地震在時間與空間上擠在一起發生，叫做**叢集**。本頁的主角是三條描述叢集的經驗規律：**Omori 律**（餘震先暴增，再逐漸減少）、**產能律**（地震越大，帶來的餘震越多）、**Båth 定律**（最大的餘震平均比主震小約 1.2）。合起來簡稱叢集律。

```{pycell}
from gdms_toolkit.viz import setup_plotly
setup_plotly()
```

```{pycell}
import json
from pathlib import Path
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from IPython.display import HTML, display
from gdms_toolkit import italy
from gdms_toolkit.viz import ACCENT, PALETTE, QUAKE_COLOR, SEQUENTIAL, apply_layout, show_diagram
import gdms_toolkit
D = json.loads((Path(gdms_toolkit.__file__).resolve().parents[1]/'book/_data/p05.json').read_text())
F = D['omori']; GRAY = '#64748b'
def integ(a, b, c, p): return np.log((b+c)/(a+c)) if abs(p-1) < 1e-9 else ((b+c)**(1-p)-(a+c)**(1-p))/(1-p)
```

## 5.1 動機：率在幾小時內差幾個數量級

### 前一個模型解釋不了什麼

第 4 頁的 SUP 與 SVP 假設率不隨時間改變。PPE 的率會變，但變得非常慢：它的時間項是目錄開始至今天數的倒數。Amatrice 主震當天距 1960 年初 20,690 天，一天之內這個倒數只減少 $1/20690$，也就是 0.005%。新發生的大地震要等 50 天的輸入延遲過了才會進入 PPE，之後的貢獻同樣以 $1/t$ 緩慢下降。這三個模型回答的是「哪裡長期比較容易有地震」，對「昨天剛有大地震，今天會怎樣」沒有意見。
%! eq(D['motive']['T_days'],20690,0) and eq(100/20690,.005,3)

```{pycell}
q = D['motive']; tau, mag = np.array(q['long_tau']), np.array(q['long_mag']); k = (tau > -60) & (tau <= 200) & (tau != 0)
fig = make_subplots(rows=2, cols=1, shared_xaxes=True, vertical_spacing=.08, row_heights=[.45, .55])
fig.add_scatter(x=tau[k], y=mag[k], mode='markers', marker=dict(size=4+3*(mag[k]-3), color=ACCENT, opacity=.55), name='M≥3 地震', row=1, col=1, hovertemplate='第 %{x:.2f} 天<br>M %{y}<extra></extra>')
big = [(0, 6.2, 'Amatrice')] + [(63.737, 6.1, 'Visso'), (67.211, 6.6, 'Norcia'), (147.36, 5.7, 'Campotosto')]
fig.add_scatter(x=[b[0] for b in big], y=[b[1] for b in big], text=[b[2] for b in big], mode='markers+text', textposition=['top right', 'top left', 'top right', 'top right'], marker=dict(symbol='star', size=13, color=QUAKE_COLOR), name='主要大事件', row=1, col=1)
h = np.histogram(tau[k], np.arange(-60, 201))[0]
fig.add_bar(x=np.arange(-59.5, 200), y=np.where(h > 0, h, np.nan), marker_color=ACCENT, name='每日顆數', showlegend=False, row=2, col=1)
fig.update_yaxes(title_text='規模', range=[2.8, 7.4], row=1, col=1); fig.update_yaxes(title_text='顆／天', type='log', row=2, col=1); fig.update_xaxes(title_text='距 Amatrice 主震（天）', row=2, col=1)
apply_layout(fig, title='主震前 60 天到後 200 天：HORUS，30 公里內，M≥3', height=520, legend=dict(orientation='h', y=-.16)); fig
```

圖上沒有長條的日子，表示當天沒有 M≥3 的地震（對數軸畫不出零）。10 月 26 日的 Visso 與 10 月 30 日的 Norcia 又各自把率拉高一次，後面會用到這一段。

### 手算：分散指數

{doc}`第 2 頁 <p02_counts_likelihood>`說過，Poisson 計數的變異數等於平均數，所以**分散指數**（dispersion index，樣本變異數除以樣本平均數）應該在 1 附近。取主震後的前 10 天，每天的顆數是

134、13、13、11、11、6、3、9、7、7。

總和 214，平均 21.4。每個數減去平均、平方、相加，得 14,180.4；除以 $10-1$，樣本變異數是 1575.6。分散指數

$$
D=\frac{1575.6}{21.4}=73.6 .
$$

若率固定，$(10-1)D$ 近似服從自由度 9 的卡方分布，平均是 9，觀測值是 663。Poisson 配固定率的假設完全失敗。
%! D['motive']['daily']==[134,13,13,11,11,6,3,9,7,7] and eq(D['motive']['var'],1575.6,1) and eq(1575.6/21.4,73.6,1) and eq(9*1575.6/21.4,663,0) and eq(9*1575.6,14180.4,1)

有意思的是，去掉第一天再算一次。剩下 9 天平均 8.89，變異數 11.6，分散指數只有 1.31。所以上面的 73.6 主要是第一天的高計數造成的，和「率在下降」的看法一致。這給了我們第一個模型的方向：先保留 Poisson，但讓率隨時間下降。等到這樣還不夠時（5.7 節），再讓事件影響彼此。
%! (lambda v: eq(np.mean(v),8.89,2) and eq(np.var(v,ddof=1),11.6,1) and eq(np.var(v,ddof=1)/np.mean(v),1.31,2))([13,13,11,11,6,3,9,7,7])

### 幾個名詞，以及它們的限制

**主震**（mainshock）是一段序列裡作為參考的最大事件，**餘震**（aftershock）是其後鄰近地區的相關活動，**前震**（foreshock）是主震之前的相關活動。**群震**（swarm）是一段密集活動，沒有一顆明顯最大的事件。這些名稱都是**事後**給的：8 月 24 日到 10 月 29 日之間，Amatrice 是主震；10 月 30 日規模 6.6 的 Norcia 發生後，同一顆地震也可以叫做前震。資料裡沒有任何欄位寫著誰是誰的餘震，這一頁的「餘震」一律指「參考事件之後、固定半徑與門檻以內的地震」。

## 5.2 Omori–Utsu 律：餘震率怎麼下降

### 定義

1891 年濃尾地震後，大森房吉統計有感餘震，發現單位時間的次數與 $K/(t+c)$ 很接近，指數衰減反而不合。宇津德治在 1957 年指出許多序列下降得更快，於是加入一個指數。這就是**Omori–Utsu 律**（文獻也稱修正大森公式）：

$$
r(\tau)=\frac{K_O}{(\tau+c)^p},\qquad K_O>0,\ c>0 .
$$

$\tau$ 是主震後的天數，$r$ 的單位是顆／天。$K_O$ 控制活動量，下標 $O$ 用來和 5.4 節的產能 $K$ 區分；它的單位是「顆・天$^{p-1}$」，$p$ 不同的兩條序列不能直接比 $K_O$。$p$ 控制衰減的快慢：$\tau\gg c$ 時，時間加倍，率變成 $2^{-p}$ 倍。$c$ 是早期轉折的時間，$\tau\ll c$ 時率幾乎是常數 $K_Oc^{-p}$。

Utsu、Ogata 與 Matsu’ura（1995）整理了三十多年來兩百多個 $p$ 的估計值，範圍從 0.6 到 2.5，中位數約 1.1。其中 Utsu（1961、1969）以日本為主的 51 條序列裡，$p$ 和主震規模看不出相關。

冪次衰減和指數衰減的差別在尾巴。指數衰減有固定的半衰期，過了幾個半衰期就結束。冪次衰減的尾巴沒有固定的半衰期：$\tau\gg c$ 之後，時間每增加十倍，率乘上 $10^{-p}$，$p$ 接近 1 時約為十分之一。濃尾地震的餘震以百年資料畫圖，仍大致沿著同一條曲線。

### 累積數：積分的兩種情形

從 $a$ 到 $b$ 的期望顆數，是把率積分。令 $s=\tau+c$：

$$
N(a,b)=K_O\int_{a+c}^{b+c}s^{-p}\,ds=K_O\,I(a,b;c,p),\qquad
I=\begin{cases}
\dfrac{(b+c)^{1-p}-(a+c)^{1-p}}{1-p}, & p\ne1,\\[2mm]
\ln\dfrac{b+c}{a+c}, & p=1 .
\end{cases}
$$

兩式在 $p\to1$ 時相接。令 $L=\ln\frac{b+c}{a+c}$、$z=(1-p)L$，提出 $(a+c)^{1-p}$：

$$
I=(a+c)^{1-p}\,L\,\frac{e^{z}-1}{z}.
$$

$z\to0$ 時 $(e^z-1)/z\to1$、$(a+c)^{1-p}\to1$，得到 $I\to L$。這個寫法同時解決數值問題。直接套第一個公式，$p$ 接近 1 時分子是兩個幾乎相等的數相減，再除以很小的數；恰好等於 1 時則是 0 除以 0。用 `expm1(z)/z` 就沒有這個問題。

@tabs 兩種寫法的誤差=p05_omori_integral
%! '3.2e-10' in out('p05_omori_integral') and '5.3e-04' in out('p05_omori_integral')

輸出要老實讀：$1-p=10^{-8}$ 時，直接套公式的相對誤差只有 $3\times10^{-10}$，對估計值沒有影響。真正會出事的是兩種情況，一是 $p$ 恰好設成 1（除以零），二是最佳化程式用極小的步長做數值微分，誤差被步長放大。

### $p=1$ 是一條分界線

讓 $b\to\infty$。$p>1$ 時累積數收斂到 $K_Oc^{1-p}/(p-1)$；$p\le1$ 時發散，也就是「永遠有餘震，總數無限」。因此只有 $p>1$ 才能把 Omori–Utsu 律寫成機率密度：

$$
g(\tau)=\frac{p-1}{c}\left(1+\frac{\tau}{c}\right)^{-p},\qquad
K_O=\kappa\,(p-1)\,c^{p-1},
$$ (eq:omori-density)

其中 $\kappa$ 是無限時間內的餘震總數。第 6 頁的 ETAS 用的是 $\kappa\,g(\tau)$ 這種「總數乘以密度」的寫法。有限時間窗則不受限制，$p\le1$ 照樣可以積分與估計。

密度 $g$ 的累積分布是 $G(\tau)=1-(1+\tau/c)^{1-p}$。令它等於 $1/2$，一半的餘震出現在 $\tau_{1/2}=c\,(2^{1/(p-1)}-1)$ 以前。取 $c=0.02$ 天：$p=1.2$ 時 $\tau_{1/2}=31c=0.62$ 天；$p=1.1$ 時是 $1023c=20.5$ 天；$p=1.05$ 時是約 $10^6c$，也就是 57 年。$p$ 只差 0.05，「餘震多久結束一半」就從三週變成半個世紀。引用 $p$ 時一定要連同標準誤一起看，而由有限時間窗外推到無限時間時要特別小心。
%! eq(.02*(2**5-1),.62,2) and eq(.02*(2**10-1),20.5,1) and eq(.02*(2**20-1)/365.25,57,0)

### 手算：Amatrice 的期望顆數

5.3 節會估出 Amatrice 序列（30 公里內、M≥3）的 $K_O=36.8$、$c=0.0205$ 天、$p=0.943$。先用它算第一天的期望數。$1-p=0.0573$，

$$
I(0,1)=\frac{1.0205^{0.0573}-0.0205^{0.0573}}{0.0573}\approx\frac{1.00116-0.80026}{0.0573}\approx3.505,
$$

期望數是 $36.79\times3.505=129$ 顆，實際 134 顆。同樣的方法得到第 2 天 25.7 顆（實際 13 顆），第 10 天 4.4 顆（實際 7 顆）。瞬時率在主震後 1 小時是每天 505 顆，1 天後 36 顆，10 天後 4.2 顆。
%! (lambda K,c,p: eq(((1+c)**(1-p)-c**(1-p))/(1-p),3.505,3) and eq(K*((1+c)**(1-p)-c**(1-p))/(1-p),129,0) and eq(K*((2+c)**(1-p)-(1+c)**(1-p))/(1-p),25.7,1) and eq(K*((10+c)**(1-p)-(9+c)**(1-p))/(1-p),4.4,1) and eq(K*(1/24+c)**-p,505,0) and eq(K*(1+c)**-p,36,0) and eq(K*(10+c)**-p,4.2,1) and eq((1+c)**(1-p),1.00116,4) and eq(c**(1-p),.80026,4))(D['omori']['K'],D['omori']['c'],D['omori']['p'])

餘震什麼時候算結束？一種定義是率降到主震前的背景水準（Utsu 等 1995 第 10 節）。解 $36.8\,\tau^{-0.943}=0.0082$，得 $\tau\approx7500$ 天，約 20 年。這是把 60 天的擬合外推一百多倍的結果，只能當成數量級：它說明「餘震期」用週計算會嚴重低估。
%! eq((D['omori']['K']/(3/365))**(1/D['omori']['p'])/100,75,0) and eq((D['omori']['K']/(3/365))**(1/D['omori']['p'])/365.25,20,0)

### 它是平均後的規律

Omori–Utsu 律描述的是率，實際的顆數會在它附近跳動：第 2 天的期望是 25.7，實際只有 13，差了 2.5 個 Poisson 標準差。另一層平均更有趣，以下需要 $p>1$，所以不能直接套在剛才 $p=0.943$ 的例子上。假設每一小塊斷層各自以**指數**衰減，衰減率 $u$ 因地而異，服從形狀 $p-1$、率 $c$ 的 Gamma 分布，全部加起來會是

$$
\int_0^\infty u\,e^{-u\tau}\,\frac{c^{\,p-1}u^{p-2}e^{-cu}}{\Gamma(p-1)}\,du
=\frac{c^{\,p-1}}{\Gamma(p-1)}\cdot\frac{\Gamma(p)}{(\tau+c)^{p}}
=\frac{p-1}{c}\left(1+\frac{\tau}{c}\right)^{-p}.
$$

中間用的是 $\int_0^\infty u^{p-1}e^{-(\tau+c)u}du=\Gamma(p)/(\tau+c)^p$。結果恰好是 $g(\tau)$。也就是說，整體看到漂亮的冪次律，不代表任何一個組成部分是冪次律；很多條不同快慢的指數曲線疊起來就夠了。反過來，把許多 $c,p$ 不同的序列疊加後得到的 $p$，一般不等於其中任何一條的 $p$。同一類的混合恆等式在 5.9 節還會變成加速計算的工具。
%! eq((25.7-13)/25.7**.5,2.5,1)

## 5.3 用事件時間估 $K_O$、$c$、$p$

### 概似：非齊次 Poisson

假設餘震是**非齊次 Poisson 過程**（inhomogeneous Poisson process）：率 $r(\tau)$ 是事先給定的時間函數，不重疊的時段互相獨立。觀測窗 $(S,T]$ 內有 $N$ 顆，時間 $\tau_1,\dots,\tau_N$。對數概似是

$$
\ell(K_O,c,p)=\sum_{i=1}^N\ln r(\tau_i)-\int_S^Tr(\tau)\,d\tau
=N\ln K_O-p\sum_i\ln(\tau_i+c)-K_O\,I(S,T;c,p).
$$

第一個等號的推導留到 5.8 節，那裡會得到率依賴歷史時也成立的形式。

### 把 $K_O$ 解析消去

固定 $c,p$，對 $K_O$ 微分並令為零：$N/K_O-I=0$，所以 $\hat K_O=N/I(S,T;c,p)$。代回去得到**剖面概似**（profile likelihood）：

$$
\ell_{\rm prof}(c,p)=N\ln\frac{N}{I(S,T;c,p)}-p\sum_i\ln(\tau_i+c)-N .
$$

三維搜尋變成二維。代價是 $\hat K_OI=N$ 永遠成立：期望總數一定等於觀測總數。拿這個相等來說模型很準，是在誇獎一個必然成立的恆等式。

### 另外兩條方程式在說什麼

對 $p$ 與 $c$ 微分，令為零：

$$
\sum_i\ln(\tau_i+c)=\int_S^T\ln(\tau+c)\,r(\tau)\,d\tau,\qquad
\sum_i\frac{1}{\tau_i+c}=\int_S^T\frac{r(\tau)}{\tau+c}\,d\tau .
$$

左邊是觀測值的總和，右邊是模型的期望。MLE 就是讓三個統計量（個數、對數時間的總和、倒數時間的總和）的觀測值等於期望值。第二個統計量說明 $p$ 由所有事件在**對數時間**上的平均位置決定。第三個統計量被最早的幾顆主導：0.01 天的一顆事件貢獻是 33，10 天的只有 0.1。298 顆裡最早的 17 顆（前 29 分鐘），就占了這個總和的 38%。所以 $c$ 對最早期的資料特別敏感，而那正是目錄最不可靠的時段。
%! (lambda t,c: sum(t<.02)==17 and eq(100*sum(1/(t[t<.02]+c))/sum(1/(t+c)),38,0))(np.array(D['omori']['times']),D['omori']['c'])
%! eq(1/(.01+.0205),33,0) and eq(1/(10.0205),.1,1)

### 標準誤

{doc}`第 2 頁 <p02_counts_likelihood>`推導過 Fisher 資訊。對非齊次 Poisson 過程，它是

$$
J_{jk}=\int_S^T\frac{1}{r(\tau)}\frac{\partial r}{\partial\theta_j}\frac{\partial r}{\partial\theta_k}\,d\tau,\qquad
\frac{1}{r}\nabla r=\Bigl(\frac1{K_O},\ -\frac{p}{\tau+c},\ -\ln(\tau+c)\Bigr),
$$

反矩陣 $J^{-1}$ 就是參數的近似共變異矩陣（Ogata 1999 式 11）。實作時令 $u=\ln(\tau+c)$ 再做梯形積分，讓格點集中在早期；在線性時間上等距取點，會漏掉前幾小時的大部分資訊。

@tabs SciPy：事件時間的 MLE=p05_omori_scipy; statsmodels：細箱 Poisson 迴歸=p05_omori_glm
%! '36.7906 ± 3.0031' in out('p05_omori_scipy') and '0.0205 ± 0.0094' in out('p05_omori_scipy') and '0.9427 ± 0.0376' in out('p05_omori_scipy') and '40.55' in out('p05_omori_glm')

第二種作法利用一個事實：令 $e_j$ 是第 $j$ 箱的期望數，$w_j$ 是箱寬，$\tau_j$ 是箱中點。用中點的率代表整箱，$\ln e_j\approx\ln K_O-p\ln(\tau_j+c)+\ln w_j$，固定 $c$ 時對參數是線性的，所以可以交給任何套件的 Poisson 迴歸，再對 $c$ 掃描。箱子切細時兩者一致，1000 箱得到 $p=0.9426$。只切 10 箱時，$K_O$ 偏成 40.6，因為寬箱裡率變化很大，用箱中點的率代表整箱並不準。

兩者的標準誤卻不同：迴歸給 $p$ 的誤差是 0.025，Fisher 矩陣給 0.038。迴歸把 $c$ 當成已知數，漏掉了 $c$ 與 $p$ 的相關（這裡是 0.74）帶來的那一份。「先固定一個、再估另一個」的流程，只要兩個參數相關、又沒有把第一步的不確定性帶進來，就會低估誤差。
%! eq(D['omori']['cor'][1][2],.74,2) and '0.0253' in out('p05_omori_glm')

```{pycell}
t = np.array(F['times']); e = np.geomspace(.0005, 60, 22); h = np.histogram(t, e)[0]; x = np.geomspace(.002, 60, 300)
fig = make_subplots(rows=1, cols=2, column_widths=[.5, .5], horizontal_spacing=.14, subplot_titles=('率：資料與擬合', 'ΔlnL：c 與 p'))
fig.add_scatter(x=np.sqrt(e[1:]*e[:-1]), y=np.where(h > 0, h/np.diff(e), np.nan), mode='markers', name='對數箱的觀測率', marker=dict(color=GRAY, size=8), error_y=dict(type='data', array=np.sqrt(h)/np.diff(e), color=GRAY, thickness=1), row=1, col=1)
fig.add_scatter(x=x, y=F['K']*(x+F['c'])**-F['p'], name='Omori–Utsu MLE', line=dict(color=ACCENT, width=3), row=1, col=1)
s = F['surface']; X, Y, Z = np.array(s['log10c']), np.array(s['p']), np.array(s['Z'])
fig.add_contour(x=X, y=Y, z=Z, colorscale=SEQUENTIAL, zmin=-10, zmax=0, contours=dict(start=-10, end=0, size=1), colorbar=dict(title='ΔlnL', len=.9), row=1, col=2, hovertemplate='log₁₀c %{x:.2f}<br>p %{y:.2f}<br>%{z:.1f}<extra></extra>')
for lev, w in ((-1.15, 2), (-3.0, 3)):
    fig.add_contour(x=X, y=Y, z=Z, contours=dict(start=lev, end=lev, size=1, coloring='lines'), line=dict(width=w), colorscale=[[0, QUAKE_COLOR], [1, QUAKE_COLOR]], showscale=False, showlegend=False, hoverinfo='skip', row=1, col=2)
fig.add_scatter(x=[np.log10(F['c'])], y=[F['p']], mode='markers', marker=dict(symbol='x', size=11, color=QUAKE_COLOR), showlegend=False, row=1, col=2, name='MLE')
fig.update_xaxes(type='log', title_text='距主震（天）', tickvals=[.01, .1, 1, 10], ticktext=['0.01', '0.1', '1', '10'], row=1, col=1); fig.update_yaxes(type='log', title_text='顆／天', row=1, col=1)
fig.update_xaxes(title_text='c（天）', tickvals=np.log10([.002, .005, .01, .02, .05, .1, .2]), ticktext=['0.002', '0.005', '0.01', '0.02', '0.05', '0.1', '0.2'], row=1, col=2); fig.update_yaxes(title_text='p', row=1, col=2)
apply_layout(fig, height=430, legend=dict(orientation='h', y=-.24)); fig
```

左圖的分箱只用來看，估計用的是每一顆事件的時間，所以改變箱寬不會改變參數。右圖兩條紅線是下降 1.15 與 3.0 的等高線，對應兩個參數的 68% 與 95% 聯合範圍。等高線是斜的：$c$ 大一點，$p$ 就得大一點，兩者互相補償。

$p=0.943\pm0.038$，95% 範圍約 0.87 到 1.02，包含 1。$c$ 的分布明顯不對稱，用「估計值加減兩倍標準誤」會得到幾乎是零的下界；改看單一參數的剖面概似（下降 1.92），範圍是 0.009 到 0.042 天，也就是 13 到 61 分鐘。用擬合出的參數模擬 400 份序列、每份重新估計，$c$ 與 $p$ 的散布是 0.0099 與 0.036，和 Fisher 矩陣的 0.0094 與 0.038 接近，表示這裡的大樣本近似可以用。
%! eq(D['omori']['p']-1.96*D['omori']['sep'],.87,2) and eq(D['omori']['p']+1.96*D['omori']['sep'],1.02,2) and eq(D['omori']['c95'][0]*1440,13,0) and eq(D['omori']['c95'][1]*1440,61,0) and eq(D['residual']['boot_sd'][0],.0099,4) and eq(D['residual']['boot_sd'][1],.036,3)

### $c$ 是物理，還是漏測？

大地震之後的幾分鐘到幾小時，波形互相重疊，小地震記不下來。這叫做**短期不完整**（short-term aftershock incompleteness，見{doc}`第 3 頁 <p03_catalog_statistics>`）。早期少了一批事件，率看起來比較平，擬合就會把 $c$ 推大。

一個有用的敏感度檢查是換門檻。若規模和餘震時間無關、目錄又完整，M≥3 與 M≥4 應該給出差不多的 $c$；若早期有漏測，門檻越高漏得越少，$c$ 就會越小。左圖是四條義大利序列的結果，右圖是真值已知的模擬：真正的 $c$ 是 0.002 天，按「主震規模 $-4.5-0.75\log_{10}\tau$」這個門檻刪掉早期小地震，再重新估計（Helmstetter 等 2006 的經驗式，{doc}`第 3 頁 <p03_catalog_statistics>` 3.9 節）。

```{pycell}
fig = make_subplots(rows=1, cols=2, shared_yaxes=True, horizontal_spacing=.06, subplot_titles=('四條真實序列（主震後 60 天）', '模擬：真值 c = 0.002 天'))
nm = dict(Amatrice='Amatrice 2016', LAquila='L’Aquila 2009', Norcia='Norcia 2016', Emilia='Emilia 2012')
for (n, lab), col, sym, dx in zip(nm.items(), (ACCENT, PALETTE[1], PALETTE[2], PALETTE[3]), ('circle', 'square', 'diamond', 'triangle-up'), (-.045, -.015, .015, .045)):
    r = [v for v in D['table'] if v['name'] == n and v['S'] == 0]; c = np.array([v['c'] for v in r]); s = np.array([v['sec'] for v in r])/c
    fig.add_scatter(x=[v['mc']+dx for v in r], y=c, mode='lines+markers', name=lab, line_color=col, marker=dict(symbol=sym, size=9), error_y=dict(type='data', array=c*np.exp(s)-c, arrayminus=c-c*np.exp(-s), thickness=1), row=1, col=1)
R = D['incomplete']['result']
for tag, lab, col, dash in (('full', '沒有漏測', GRAY, 'solid'), ('cut', '早期漏測', PALETTE[1], 'dash')):
    q = np.array([R[f'{tag}{m}']['c'] for m in ('3.0', '3.5', '4.0')])
    fig.add_scatter(x=[3, 3.5, 4], y=q[:, 1], mode='lines+markers', name=lab, line=dict(color=col, dash=dash), error_y=dict(type='data', array=q[:, 2]-q[:, 1], arrayminus=q[:, 1]-q[:, 0], thickness=1), row=1, col=2)
fig.add_hline(y=.002, line_dash='dot', line_color=GRAY, row=1, col=2)
fig.update_yaxes(type='log', tickvals=[.0005, .001, .002, .005, .01, .02, .05, .1], ticktext=['0.0005', '0.001', '0.002', '0.005', '0.01', '0.02', '0.05', '0.1']); fig.update_yaxes(title_text='估得的 c（天）', row=1, col=1); fig.update_xaxes(title_text='規模門檻', tickvals=[3, 3.5, 4])
apply_layout(fig, height=430, legend=dict(orientation='h', y=-.22)); fig
```

四條序列都呈現同一個方向：門檻從 3 提高到 4，$c$ 縮小約 5 到 15 倍。模擬中，漏測讓 M≥3 的 $c$ 從 0.002 變成 0.017，$p$ 也從 1.05 被推高到 1.10；門檻提高到 4，$c$ 回到 0.0035。沒有漏測的對照組在三個門檻下都在 0.002 附近。Utsu 等（1995）表 1 對 1993 年北海道南西外海地震的分析也是如此：$c$ 隨門檻提高而減小，門檻 4.8 以上變成零。
%! (lambda r: all(5<=round([v['c'] for v in r if v['name']==n and v['mc']==3 and v['S']==0][0]/[v['c'] for v in r if v['name']==n and v['mc']==4 and v['S']==0][0]) <=15 for n in ('Amatrice','LAquila','Norcia','Emilia')))(D['table'])
%! eq(D['incomplete']['result']['cut3.0']['c'][1],.017,3) and eq(D['incomplete']['result']['cut3.0']['p'][1],1.10,2) and eq(D['incomplete']['result']['cut4.0']['c'][1],.0035,4)

這些結果和早期漏測的影響一致，所以本頁的 $\hat c=0.02$ 天不宜整個解讀成物理時間。只靠換門檻，還分不出物理與觀測各占多少，也不代表真正的 $c$ 是零：Utsu 等（1995）也列出仔細檢查過完整性之後、$c$ 仍大於零的例子。每條序列在高門檻下的誤差很大（Amatrice 在 M≥4 是 $0.004\pm0.006$），能確定的是趨勢，個別數值還不能。
%! eq([v for v in D['table'] if v['name']=='Amatrice' and v['mc']==4][0]['c'],.004,3) and eq([v for v in D['table'] if v['name']=='Amatrice' and v['mc']==4][0]['sec'],.006,3)

### 起算時間 $S$ 與估壞的徵兆

避開漏測的另一個作法是晚一點開始算。同一份 Amatrice 資料，改變 $S$：

| 起算 $S$（天） | $N$ | $\hat c$（天） | $c$ 的 95% 範圍 | $\hat p$ |
|---|---|---|---|---|
| 0 | 298 | 0.0205 | 0.009–0.042 | 0.943 |
| 0.02 | 281 | 停在下界 | 0.025 以下 | 0.911 |
| 0.1 | 238 | 停在下界 | 0.054 以下 | 0.907 |
| 1 | 164 | 3.74 | 21 以下 | 1.202 |
%! (lambda r: [v['N'] for v in r]==[281,238,180,164] and eq(r[0]['p'],.911,3) and eq(r[1]['p'],.907,3) and eq(r[3]['p'],1.202,3) and eq(r[3]['c'],3.74,2) and r[0]['edge'] and r[1]['edge'] and eq(r[0]['c95'][1],.025,3) and eq(r[1]['c95'][1],.054,3) and r[0]['c95'][0] is None and r[3]['c95'][0] is None and eq(r[3]['c95'][1],21,0))([v for v in D['table'] if v['name']=='Amatrice' and v['mc']==3 and v['S']>0])

丟掉前 29 分鐘的 17 顆事件，$c$ 就失去下界。$S=1$ 天時，$c$ 從零到 21 天都可以接受（估計值貼近零時，1.92 這條界線只是近似），$p$ 卻被帶到 1.20。$S$ 取多大，就只能看到比 $S$ 更晚的轉折；這時報告 $\hat c=3.74$ 天毫無意義，比較好的做法是固定 $c$，或者只報告 $p$ 對 $c$ 的條件結果。Ogata（1999）建議用 AIC 比較「整段一個模型」與「前後兩段各一個模型」來挑 $S$。

另一個典型的失敗是 Emilia 2012。以 $S=0.1$ 天起算，最佳化會讓 $c$ 變成 35 天、$p$ 撞上搜尋上界 5、$K_O$ 變成 $10^9$ 等級。原因可以從極限看出來：讓 $c$ 與 $p$ 一起變大、$p/c$ 保持不變，

$$
\left(1+\frac\tau c\right)^{-p}=\exp\Bigl[-p\ln\bigl(1+\tfrac{\tau}{c}\bigr)\Bigr]\longrightarrow e^{-(p/c)\,\tau},
$$

冪次律退化成指數律。Emilia 主震 9 天後又發生規模 5.9 的地震，率在中途回升，單一條下降曲線只好把前段壓得很平。看到 $c$ 和 $p$ 一起往大值跑，意思是這份資料分不出冪次與指數衰減，或單一條下降曲線不適合。Emilia 是後者：目錄裡看得到第二個大事件。
%! (lambda v: v['S']==.1 and eq(v['c'],35,0) and v['p']>4.99 and v['K']>1e9)([v for v in D['table'] if v['name']=='Emilia'][-1])

診斷順序可以固定成：多組起點的概似是否相同；估計值有沒有停在邊界；Fisher 矩陣能不能求逆；剖面概似在搜尋範圍內有沒有往兩側降超過 2。四項都過，才去解讀數值。

### 對數圖上畫直線，為什麼不行

最直覺的估法是畫每日次數，在雙對數圖上用最小平方拉一條直線，斜率就是 $-p$。拿真值 $p=1.1$、平均 300 顆的合成序列試 400 次，結果如下。

```{pycell}
q = D['lsq']; lab = dict(mle='MLE（事件時間）', logbin='對數箱、丟掉零', daily='每日次數、丟掉零', daily_plus='每日次數加 1', cum='累積數的斜率')
fig = go.Figure()
for k, name in reversed(list(lab.items())):
    lo, a, med, b, hi = q['q'][k]; col = ACCENT if k == 'mle' else GRAY
    fig.add_scatter(x=[lo, hi], y=[name]*2, mode='lines', line=dict(color=col, width=2), showlegend=False, hoverinfo='skip')
    fig.add_scatter(x=[a, b], y=[name]*2, mode='lines', line=dict(color=col, width=9), showlegend=False, hoverinfo='skip')
    fig.add_scatter(x=[med], y=[name], mode='markers', marker=dict(color='white', size=8, line=dict(color=col, width=2)), showlegend=False, hovertemplate='中位數 %{x:.2f}<extra></extra>')
fig.add_vline(x=1.1, line_dash='dash', line_color=QUAKE_COLOR); fig.update_xaxes(range=[.74, 1.21], title_text='估得的 p（紅色虛線是真值 1.1；粗線 68%，細線 95%）')
apply_layout(fig, title='同一批合成序列，五種估法', height=360); fig
```

每日次數的作法平均得到 0.91，95% 範圍的上緣才剛碰到 1.00，幾乎不會包含真值。問題有三個。第一，零不能取對數，丟掉沒有地震的日子，等於把後期的率墊高（真實的 Amatrice 序列，60 天裡有 13 天是零；同樣作法得到 0.82）。第二，補救的「加 1」讓偏差更大。第三，最小平方把每個點看成一樣準，但 134 顆的對數誤差約 0.09，1 顆的誤差約 1。改用對數寬度的箱，偏差縮小到 1.08，因為後期的箱夠寬、很少是零。
%! eq(D['lsq']['mean']['daily'],.91,2) and eq(D['lsq']['q']['daily'][4],1.0,2) and D['lsq']['amatrice']['zero_days']==13 and eq(D['lsq']['amatrice']['daily'],.82,2) and eq(D['lsq']['mean']['logbin'],1.08,2) and eq(1/134**.5,.09,2)

累積數的作法最危險。它的散布只有 0.013，看起來精準，中位數卻是 0.87。$N(\tau)\propto\tau^{1-p}$ 只在 $p<1$ 時成立；$p>1$ 時累積數趨近常數，斜率仍然是正的，換算出來的 $p$ 永遠小於 1。
%! eq(D['lsq']['sd']['cum'],.013,3) and eq(D['lsq']['q']['cum'][2],.87,2)

## 5.4 產能律：大地震多生多少餘震

### 定義

**產能**（productivity）是一顆地震平均帶來的餘震數。它隨規模指數增加：

$$
\kappa(m)=K\,e^{\alpha(m-m_0)} .
$$

$m_0$ 是計數的規模門檻，$K$ 是門檻規模事件的產能，$\alpha$ 是增加的速度。規模加 1，產能乘上 $e^\alpha$。把 $\kappa(m)$ 乘上{eq}`eq:omori-density` 的密度，就是一顆規模 $m$ 的地震對未來率的完整貢獻；$K_O=\kappa(m)(p-1)c^{p-1}$ 是兩種寫法之間的換算。

「餘震數」有兩種意思，混用會出錯。ETAS 裡的 $\kappa$ 只算**直接**後代；從目錄直接數出來的，包含後代的後代，也包含碰巧落在範圍內的背景地震（和這顆主震無關、平常就會發生的地震）。本節數的是後者。

### 從義大利目錄估 $\alpha$

取 1990 到 2021 年 M≥4 的地震，若它之前 365 天、100 公里內沒有同樣大或更大的地震，就當成候選主震，共 343 顆。其中 12 顆在 30 天、30 公里內出現更大的地震（5.6 節會談它們），剩下 331 顆，各數 30 天、30 公里內 M≥2.5 的地震。

```{pycell}
P = D['productivity']; M, n = np.array(P['M']), np.array(P['count']); rng = np.random.default_rng(1); x = np.linspace(4, 6.7, 60); fig = go.Figure()
fig.add_scatter(x=M+rng.uniform(-.03, .03, len(M)), y=np.where(n > 0, n, .5), mode='markers', marker=dict(color=GRAY, size=6, opacity=.5), name='一個主震（0 顆畫在 0.5）', customdata=np.c_[P['day'], n], hovertemplate='%{customdata[0]}<br>M %{x:.1f}，%{customdata[1]} 顆<extra></extra>')
fig.add_scatter(x=[g['mm'] for g in P['group']], y=[g['mean'] for g in P['group']], mode='markers', marker=dict(symbol='diamond', size=12, color=PALETTE[1]), name='分組平均')
fig.add_scatter(x=x, y=np.exp(P['nb']['b0']+P['nb']['alpha']*(x-4)), name=f"負二項迴歸，α = {P['nb']['alpha']:.2f}", line=dict(color=ACCENT, width=3))
fig.update_yaxes(type='log', title_text='30 天內 M≥2.5 的顆數', tickvals=[.5, 1, 10, 100, 1000], ticktext=['0', '1', '10', '100', '1,000']); fig.update_xaxes(title_text='主震規模')
apply_layout(fig, title='產能律：平均很規律，個別差很多', height=430, legend=dict(orientation='h', y=-.22), hovermode='closest'); fig
```

@tabs 三種迴歸=p05_productivity
%! '2.90 ± 0.02' in out('p05_productivity') and '2.71 ± 0.19' in out('p05_productivity') and '2.28 ± 0.16' in out('p05_productivity') and '殘差離散 22.1' in out('p05_productivity')

三種迴歸給出三個答案。Poisson 迴歸得到 $2.90\pm0.02$，殘差的離散程度卻是假設的 22 倍，標準誤完全不可信，而且結果被少數幾顆大主震主導。丟掉零再取對數，得到偏低的 2.28，因為小主震有一大半沒有餘震，丟掉它們等於只留下「產能高的小主震」。負二項迴歸容許額外變異，得到 $\alpha=2.71\pm0.19$，也就是規模加 1，餘震變成 15 倍。它和{doc}`第 1 頁 <p01_forecast_experiment>`規格卡中 $b=1.084$ 換算的 $\beta=2.50$ 相差約一個標準誤，資料不足以說兩者不同。這個比較在下一節會變得很重要。
%! eq(np.exp(D['productivity']['nb']['alpha']),15,0) and eq(1.084*np.log(10),2.50,2) and D['productivity']['n']==331 and D['productivity']['n_main']==343

### 它也是平均後的規律

2003 年 3 月 29 日的 M5.4 地震，30 天內有 175 顆 M≥2.5 的後續地震；2001 年 5 月 19 日的 M5.4，一顆都沒有。目錄規模大於 4.95、不超過 5.45 的這一組的平均是 35 顆，變異數 1787，分散指數 51。產能律說的是平均，單一主震的餘震數可以上下差十倍以上。做預報時只代入平均產能，會嚴重低估不確定性；{doc}`第 7 頁 <p07_short_term>`會用序列自己的早期資料來修正。
%! (lambda P: [n for d,n in zip(P['day'],P['count']) if d in('2001-05-19','2003-03-29')]==[0,175] and eq(P['group'][3]['mean'],35,0) and eq(P['group'][3]['var'],1787,0) and eq(P['group'][3]['var']/P['group'][3]['mean'],51,0))(D['productivity'])

這組數字也依賴選法。半徑固定 30 公里，對 M4 太大、對 M6.6 可能太小；沒有扣掉背景；2016 年 10 月的 Norcia 被當成主震，它的 1862 顆裡有一部分仍屬於 Amatrice 序列。換一套時空窗，$\alpha$ 會移動。

## 5.5 Båth 定律：最大餘震為什麼大約小 1.2

### 現象與一個常見的錯誤推導

**Båth 定律**（Båth’s law）說，主震與最大餘震的規模差 $\Delta M$ 平均約 1.2，而且與主震規模無關（Båth 1965）。它聽起來像一條獨立的物理定律，但在一組簡單的假設下，前面兩條律就足以產生它。從統計角度解釋它的研究很早就有（Vere-Jones 1969；Lombardi 2002）；以下的推導與手算由本站寫出，義大利的數字也是本站計算。

先排除一個似是而非的想法：把主震與餘震當成同一個 GR 分布的樣本，最大與次大的差就是 $\Delta M$。GR 是指數分布，由無記憶性，最大值超過次大值的部分仍是率 $\beta$ 的指數分布，平均 $1/\beta=0.40$（$b=1.084$）。這比觀測到的小得多，而且最可能的值是零。主震在這裡是**先被選出來**的，它的規模不是和餘震一起抽的。
%! eq(1/(1.084*np.log(10)),.40,2)

### 推導

假設規模 $M$ 的主震帶來 Poisson 個餘震，期望數是 $\kappa(M)=Ke^{\alpha(M-m_0)}$，每顆的規模獨立服從{doc}`第 3 頁 <p03_catalog_statistics>`的 GR 分布，$P(m'>m)=e^{-\beta(m-m_0)}$。Poisson 計數經過獨立篩選仍是 Poisson，所以規模超過 $m$ 的餘震數是期望 $\kappa(M)e^{-\beta(m-m_0)}$ 的 Poisson。最大餘震 $M_1$ 不超過 $m$，等於這種餘震一顆都沒有，$m\ge m_0$ 時

$$
P(M_1\le m)=\exp\bigl[-\kappa(M)\,e^{-\beta(m-m_0)}\bigr].
$$

這是 Gumbel 分布（描述「一群數裡最大的那個」）的形狀，但在 $m_0$ 處截斷：機率 $e^{-\kappa(M)}$ 對應「一顆餘震都沒有」，此時最大餘震不存在。換成規模差 $\Delta M=M-M_1$，

$$
P(\Delta M>\delta)=\exp\bigl[-K\,e^{(\alpha-\beta)(M-m_0)}\,e^{\beta\delta}\bigr].
$$

$\kappa(M)$ 夠大時，截掉的部分可以忽略。Gumbel 分布的平均是眾數加上 $\gamma_E/\beta$，$\gamma_E=0.5772$ 是 Euler 常數，標準差是 $\pi/(\sqrt6\,\beta)$，因此

$$
\mathbb E[\Delta M]\approx\Bigl(1-\frac{\alpha}{\beta}\Bigr)(M-m_0)-\frac{\ln K+\gamma_E}{\beta},\qquad
\operatorname{SD}[\Delta M]\approx\frac{\pi}{\sqrt6\,\beta}.
$$

**在這個模型裡，只有 $\alpha=\beta$ 時第一項才消失，$\Delta M$ 才與主震規模無關**：主震大 1 級，餘震多 $10^b$ 倍，最大的那顆也跟著大 1 級。這是一個方向的推論：$\alpha=\beta$ 加上 Poisson 計數，足以產生 Båth 定律；反過來，看到平均差約 1.2，不能證明自然界一定是 $\alpha=\beta$，選樣方式與計數分布也會影響這個平均。

### 手算：要多少產能才會剛好是 1.2

取 $\alpha=\beta=2.496$。由 $1.2=-(\ln K+0.5772)/2.496$，得 $\ln K=-(2.995+0.577)=-3.572$，$K=0.0281$。標準差是 $1.2825/2.496=0.51$。取 $P(\Delta M>\delta)=0.84$ 與 $0.16$ 反解，68% 的主震落在 0.73 到 1.67 之間。所以「平均 1.2」底下，差 0.7 或 1.7 都很普通。Amatrice 主震 6.2、最大餘震 5.5，差 0.7，在這個模型裡有 15% 的主震比它更小。
%! (lambda B: eq(1.2*B,2.995,3) and eq(np.exp(-1.2*B-.5772),.0281,4) and eq(np.pi/6**.5/B,.51,2) and eq(np.log(-np.log(.84)/.028088)/B,.73,2) and eq(np.log(-np.log(.16)/.028088)/B,1.67,2) and eq(1-np.exp(-.028088*np.exp(B*.7)),.15,2))(1.084*np.log(10))

同一個 $K$ 還給出另一個機率：$\delta=0$ 時 $P(\Delta M<0)=1-e^{-K}=2.8\%$（$\alpha=\beta$ 時與主震規模無關），也就是「主震」之後跟著更大地震的機率。5.4 節的義大利資料裡，343 顆候選主震有 12 顆在 30 天、30 公里內出現更大的地震，是 3.5%。兩個數字來自不同的資訊，數量級相同；12 個事件的抽樣誤差很大，不宜當成驗證。
%! eq(100*D['bath']['p_larger'],2.8,1) and eq(1200/343,3.5,1)

```{pycell}
v = np.array(D['productivity']['dm']['values']); B, K = D['bath']['beta'], D['bath']['K']; x = np.linspace(-.6, 3.2, 300)
fig = go.Figure(go.Histogram(x=v, xbins=dict(start=-.05, end=3.15, size=.2), histnorm='probability density', marker_color=ACCENT, opacity=.55, name=f"義大利 M≥5 主震（{len(v)} 個）"))
fig.add_scatter(x=x, y=B*K*np.exp(B*x)*np.exp(-K*np.exp(B*x)), name='α = β、平均 1.2 的 Gumbel 理論', line=dict(color=QUAKE_COLOR, width=3)); fig.add_scatter(x=x[x >= 0], y=B*np.exp(-B*x[x >= 0]), name='錯誤推導：最大減次大', line=dict(color=GRAY, dash='dash'))
fig.update_xaxes(title_text='主震規模減最大餘震規模'); fig.update_yaxes(title_text='機率密度')
apply_layout(fig, title=f"ΔM：觀測平均 {v.mean():.2f}，標準差 {v.std(ddof=1):.2f}", height=400, legend=dict(orientation='h', y=-.24)); fig
```

34 個 M≥5 的主震中有 31 個找得到 M≥2.5 的餘震，$\Delta M$ 平均 $1.11\pm0.11$，和 1.2 相容（出現更大地震的 12 個候選已排除，所以全部不小於零）。也可以把 5.4 節的平均產能代進來：M5.5 主震的期望餘震數約 $e^{0.313+2.708\times1.5}\approx79.5$，有效門檻 2.45，因此 $\mathbb E[M_1]\approx2.45+(\ln79.5+0.577)/2.496=4.43$，$\Delta M=1.07$。

這個漂亮的吻合要打折扣。它只用了平均產能，並假設計數是 Poisson；5.4 節才剛看到，實際計數的變異大得多。改用同一個平均、離散度 2.31 的負二項，令 $\phi$ 是離散度、$\mu$ 是平均，$P(M_1\le m)=[1+\phi\mu e^{-\beta(m-m_0)}]^{-1/\phi}$（把 Poisson 版 $\exp[-\theta\mu e^{-\beta(m-m_0)}]$ 裡的倍率 $\theta$，對平均 1、變異 $\phi$ 的 Gamma 分布取平均），至少有一顆餘震時的平均差變成 1.40。原因是有些主震的產能很低，最大餘震也就很小。所以「產能律加 GR」說明了 1.2 這個數量級從哪裡來，確切的平均則取決於計數怎麼分布、主震怎麼挑。觀測的標準差 0.61 大於 Poisson 理論的 0.51，也和產能因主震而異的方向一致。
%! (lambda mu,ph,B: eq(5.5-2.45-quad(lambda x: 1-(1+ph*mu*np.exp(-B*x))**(-1/ph),0,40)[0]/(1-(1+ph*mu)**(-1/ph)),1.40,2))(np.exp(D['productivity']['nb']['b0']+1.5*D['productivity']['nb']['alpha']),D['productivity']['nb']['phi'],1.084*np.log(10)) and eq(D['productivity']['nb']['phi'],2.31,2)
%! D['productivity']['dm']['n']==31 and D['productivity']['dm']['none']==3 and eq(D['productivity']['dm']['mean'],1.11,2) and eq(D['productivity']['dm']['sd']/31**.5,.11,2) and eq(np.exp(D['productivity']['nb']['b0']+1.5*D['productivity']['nb']['alpha']),79.5,1) and eq(2.45+(np.log(79.5)+.577)/2.496,4.43,2) and eq(D['productivity']['dm']['sd'],.61,2)

### 什麼時候不是 1.2

| 情形 | $\Delta M$ 會怎樣 | 從公式看 |
|---|---|---|
| $\alpha<\beta$ | 主震越大，差越大 | 第一項 $(1-\alpha/\beta)(M-m_0)$ |
| 這一帶產能高、或計數時間拉長 | 變小 | $K$ 變大 |
| 門檻太靠近主震 | 找得到餘震的主震，差偏小 | 沒有餘震的主震被丟掉 |
| 限定餘震不得大於主震 | 略為變大 | 截掉 $\Delta M<0$ 那一塊 |
| 大餘震也算進下一代 | 變小、尾巴變長 | 餘震數不再是 Poisson |

第三列最容易在自己的資料裡碰到。M4 主震配上 2.45 的門檻，$\kappa=0.0281\times e^{2.496\times1.55}=1.35$，有 $e^{-1.35}=26\%$ 的主震連一顆餘震都沒有，其餘的 $\Delta M$ 也不可能超過 1.55。把這些主震混進來平均，得到的是門檻的性質。
%! eq(.028088*np.exp(2.496*1.55),1.35,1) and eq(np.exp(-.028088*np.exp(2.496*1.55)),.26,2)

最後，1.2 是許多序列的平均，沒有對單一序列作保證。Amatrice 之後兩個月，Norcia 的 6.6 就超過了 6.2。拿 Båth 定律當成「不會再有更大地震」的理由，正好用在它不適用的地方。

## 5.6 前震與反 Omori

### 前震是被定義出來的

2009 年 3 月 30 日，L’Aquila 附近發生 M4.4 地震，7 天後是 M6.3 的主震。事後我們叫它前震。用上一節的模型，事前能說什麼？只計算這顆 M4.4 自己帶來的地震（沿用 30 天、30 公里的產能，不含背景與其他來源），M≥6.3 的期望數是

$$
K\,e^{\beta(4.4-m_0)}\times e^{-\beta(6.3-m_0)}=K\,e^{-\beta\times1.9}=0.0281\times0.0087=0.00024,
$$

期望數這麼小時，至少一顆的機率 $1-e^{-\nu}$ 和期望數 $\nu$ 幾乎相同，大約四千分之一。要說它比平常高多少，得和同一範圍、同一時段的背景率比較；要不要採取行動，還得考慮成本與損失。更重要的是，算式裡沒有任何「前震」的特殊性質：任何一顆 M4.4 都有同樣的機率。在這個觀點下，前震就是剛好觸發了比自己更大的地震的那些事件。有沒有額外的前兆訊息，是可以檢驗的假說，{doc}`第 8 頁 <p08_psi_eepas>`的 Ψ 現象（大地震之前，附近的中小地震先變多）就是其中一種。
%! eq(np.exp(-1.9*2.496),.0087,4) and eq(.028088*np.exp(-1.9*2.496),.00024,5) and ['2009-03-30',4.4,6.3] in [[a,round(b,1),round(c,1)] for a,b,c in D['productivity']['larger']]

### 反 Omori 律從哪裡來

把許多主震對齊、疊加，主震之前的平均率會升高，形狀近似 $(\tau+c)^{-p'}$，$\tau$ 是距主震的天數。這叫做**反 Omori 律**（inverse Omori law）。看起來像是地殼在倒數，但觸發模型（讓每顆地震都提高之後發生率，5.7 節）自己就會產生它。

以下論證與模擬由本站寫出，觀測事實則引自 Utsu 等（1995）。推導只需要換個方向數配對。每一對「先發生的來源、後發生的直接後代」，時間差的密度都是 $g(\tau)$。站在來源看，後代的率隨 $\tau$ 下降，這是 Omori 律。站在後代看，它的來源位於 $\tau$ 天之前的機率密度也是 $g(\tau)$。所以只要主震當中有一部分是別人的後代，往回看，來源就會集中在主震前不久。這是直觀的核心；實際疊加時，主震前的事件還包括間接的祖先、同一家族的旁支與背景事件。

下面的模擬有 157 萬顆事件，率在事件發生時跳高、之後下降，沒有任何「主震前加速」的機制。主震的挑法是：規模比門檻大 2 級以上，而且是前後 30 天內最大的一顆；計數則包含窗內所有事件，不管是不是同一家族。

```{pycell}
q = D['fore']; fig = go.Figure()
fig.add_scatter(x=q['x'], y=q['after'], mode='lines+markers', name='主震後（Omori）', line_color=ACCENT); fig.add_scatter(x=q['x'], y=q['before'], mode='lines+markers', name='主震前（反 Omori）', line=dict(color=PALETTE[1], dash='dash'), marker_symbol='diamond')
fig.add_hline(y=q['rate'], line_dash='dot', line_color=GRAY, ); fig.add_annotation(x=1.0, y=np.log10(q['rate']), text='長期平均率', showarrow=False, yshift=-11); fig.update_xaxes(type='log', title_text='與主震相隔的天數（往前或往後）', tickvals=[.01, .1, 1, 10], ticktext=['0.01', '0.1', '1', '10']); fig.update_yaxes(type='log', title_text='每個主震的平均率（顆／天）')
apply_layout(fig, title=f"合成目錄：{q['n_main']:,} 個主震疊加", height=420, legend=dict(orientation='h', y=-.22)); fig
```

扣掉長期率後，主震前的雙對數斜率是 $-0.95$，主震後是 $-1.06$。兩者都比輸入的 $p=1.2$ 平緩。可能的原因有幾個：間接後代的時間差比較長；$c$ 不是零，單看原始核在這段範圍的斜率也只有 $-1.17$；挑選主震的規則也有影響。
%! (lambda x: eq(np.polyfit(np.log10(x),-1.2*np.log10(x+.01),1)[0],-1.17,2))(np.array([v for v in D['fore']['x'] if .05<v<10]))
%! eq(D['fore']['slope'][0],-.95,2) and eq(D['fore']['slope'][1],-1.06,2) and eq(D['fore']['n']/1e4,157,0)

### 平均有規律，個別沒有

同一份模擬裡，12,872 個主震只有 27% 在前一天內有任何事件。前 30 天有 5 顆以上的主震有 1,495 個，其中只有 28% 的率是一段比一段高的。模型裡沒有加速機制，仍有近三成的序列碰巧呈現逐段升高，七成則沒有；疊加起來卻是平滑的加速曲線。真實資料也是這樣：Utsu 等（1995）回顧前震時指出，逐漸加速的類型相當少見，發展完整的前震序列大多不規則，疊加之後卻以 $p=0.7$ 到 1.3 相當接近反向的 Omori 律。
%! D['fore']['n_main']==12872 and eq(100*D['fore']['frac1'],27,0) and D['fore']['many']==1495 and eq(100*D['fore']['mono']/1495,28,0)

看到疊加圖就宣稱「大地震前活動會加速、可以監測」，犯了兩個錯：把平均當成個別，也忘了曲線是以「主震已經發生」為條件畫出來的。

## 5.7 從一條衰減曲線到條件強度

### 單一主震的模型什麼時候失效

用前 60 天擬合的 Omori–Utsu 曲線，外推到第 63.6 天（Visso 之前）是 301 顆，實際 298 顆，非常好。再外推到第 200 天，模型預期第 60 到 200 天有 58 顆，實際是 784 顆。
%! eq(D['residual']['at_visso'][0],301,0) and D['residual']['at_visso'][1]==298 and eq(D['residual']['expect_60_200'],58,0) and D['residual']['obs_60_200']==784

```{pycell}
t = np.array(D['models']['times']); x = np.linspace(.001, 200, 500); fig = go.Figure()
fig.add_scatter(x=np.r_[0, t], y=np.arange(len(t)+1), line=dict(shape='hv', color=GRAY, width=3), name='HORUS 累積數')
fig.add_scatter(x=x, y=[F['K']*integ(0, v, F['c'], F['p']) for v in x], line=dict(color=ACCENT, width=3, dash='dash'), name='前 60 天擬合的 Omori–Utsu')
fig.add_vline(x=60, line_dash='dot', line_color=GRAY, annotation_text='擬合到這裡')
for a, n, dy in ((63.74, 'Visso 6.1', 60), (67.21, 'Norcia 6.6', 160), (147.36, '1 月 18 日 5.7', 160)): fig.add_vline(x=a, line_color=QUAKE_COLOR, line_width=1, ); fig.add_annotation(x=a, y=dy, text=n, showarrow=False, xanchor='left', xshift=5)
fig.update_xaxes(title_text='距 Amatrice 主震（天）'); fig.update_yaxes(title_text='累積顆數（M≥3）'); apply_layout(fig, title='一條下降曲線，遇上新的大地震', height=420, legend=dict(orientation='h', y=-.2)); fig
```

單一主震的公式只會下降。新的大地震帶來新的餘震，它完全沒有準備。一種補救是把每顆大事件各給一條 Omori 曲線相加（Utsu 1970；Ogata 1983），但要由人指定哪些事件有資格當來源，而且只能事後指定。更徹底的想法是：**每一顆地震都可以是來源**，率由到目前為止的全部事件決定。

### 歷史與條件強度

**歷史**（history）$H_t$ 是時刻 $t$ **之前**已經發生的全部事件，包含時間、位置與規模，不包含恰好發生在 $t$ 的事件。需要把 $t$ 當下那一顆也算進去時，寫成 $H_{t^+}$：計算事件處的率用 $H_t$，預測下一顆或在事件剛發生後發報，用 $H_{t^+}$。**條件強度**是已知歷史時，下一瞬間的率：

$$
\lambda^*(t)=\lim_{\Delta\to0}\frac{P\{N(t,t+\Delta]\ge1\mid H_t\}}{\Delta}.
$$

$N(t,t+\Delta]$ 是這一小段內的顆數。寫成展開式是 $P\{N(t,t+\Delta]=1\mid H_t\}=\lambda^*(t)\Delta+o(\Delta)$，$o(\Delta)$ 是比 $\Delta$ 更快趨近零的項。這裡另外假設同時發生兩顆以上的機率也是 $o(\Delta)$，這個性質叫做**有序**（orderly）。本頁只討論這一類過程：沒有同時發生的事件，也沒有「某個固定時刻必定發生」的事件，而且有限時間內只有有限顆。星號提醒讀者這個率依賴歷史。對非齊次 Poisson，$\lambda^*(t)=r(t)$，歷史沒有作用；兩者的差別全在這個條件上。

率可以大於 1，機率不行。以 Amatrice 主震後 1 小時的率 505 顆／天為例，暫時把這個率當成固定（真正的率在下一個小時內就會下降，精確的算法是把 $\lambda\Delta$ 換成 $\int r\,du$，一小時會是 16.3 而不是 21.0）：

| 時段長 $\Delta$ | $\lambda\Delta$ | 至少一顆的機率 $1-e^{-\lambda\Delta}$ | 兩者相差 |
|---|---|---|---|
| 1 小時 | 21.0 | 1.0000 | 無法比較 |
| 1 分鐘 | 0.3505 | 0.2957 | 18.5% |
| 1 秒 | 0.00584 | 0.00582 | 0.3% |
%! (lambda K,c,p: eq(K*((2/24+c)**(1-p)-(1/24+c)**(1-p))/(1-p),16.3,1))(D['omori']['K'],D['omori']['c'],D['omori']['p'])
%! (lambda L: eq(L/24,21.0,1) and eq(L/1440,.3505,4) and eq(1-np.exp(-L/1440),.2957,4) and eq(L/86400,.00584,5) and eq(1-np.exp(-L/86400),.00582,5) and eq(100*((L/1440)/(1-np.exp(-L/1440))-1),18.5,1) and eq(100*((L/86400)/(1-np.exp(-L/86400))-1),.3,1))(D['omori']['K']*(1/24+D['omori']['c'])**-D['omori']['p'])

時段縮小，$\lambda\Delta$ 才變成機率。「率 505」要讀成「照這個速度，一天會有 505 顆」，實際上這個速度幾小時內就會降下來。

### 和「等下一顆」的關係

假設上一顆事件在 $t_n$，之後還沒有新事件。令 $S(t)$ 為到 $t$ 為止仍沒有事件的機率（**存活函數**，survival function），$f(t)$ 為下一顆發生時間的密度。由定義

$$
\lambda^*(t)=\frac{f(t\mid H_{t_n^+})}{S(t\mid H_{t_n^+})},\qquad
S(t)=\exp\Bigl[-\int_{t_n}^t\lambda^*(u)\,du\Bigr].
$$

條件是 $H_{t_n^+}$，第 $n$ 顆自己也在歷史裡；積分中的 $\lambda^*$ 沿著「還沒有新事件」的歷史計算。右式的推導是 $S(t+\Delta)=S(t)[1-\lambda^*(t)\Delta]+o(\Delta)$，移項取極限得 $S'=-\lambda^*S$，解出指數。這正是{doc}`附錄 C <appendix_f_hazard>`中斷層復發模型的危害率。知道 $\lambda^*$，就能依序寫出每一顆事件的分布，因此在上述這一類過程裡，條件強度決定了整個點過程（把事件看成時間軸上的點，用機率描述）。

### Hawkes 過程：每顆事件都加一份

**線性 Hawkes 過程**（linear Hawkes process）是最簡單的回饋模型：

$$
\lambda^*(t)=\mu+\sum_{t_i<t}\phi(t-t_i),\qquad \mu>0,\ \phi\ge0 .
$$

$\mu$ 是**背景率**（background rate），$\phi(\tau)$ 是**觸發核**（triggering kernel），表示一顆事件在 $\tau$ 天後增加的率，$\tau\le0$ 時為零。它叫做**自激發**（self-exciting）過程，因為事件會提高後續事件的率。「線性」指各事件的貢獻直接相加，核本身可以是彎曲的。Omori–Utsu 核給的是長記憶，指數核 $\phi(\tau)=Ae^{-\delta\tau}$ 給的是短記憶，$\delta$ 是衰減率。

```{pycell}
show_diagram("d11_hawkes_process", caption="線性 Hawkes：非負觸發核沿已發生的事件相加；每顆新事件只改變其後的率。事件時間是指定的合成示意。")
```

上圖用 $\mu=0.3$、$\phi(\tau)=1.5e^{-\tau/1.3}$，三顆事件的時間是指定的。核的高度 1.5 是事件剛發生時率增加多少；核的面積 $1.5\times1.3=1.95$ 是每顆事件一生平均直接帶來幾顆後代。面積大於 1 時，每一代的期望後代數會增加，這組參數只適合示範有限的一小段，5.13 節會說明原因。
%! eq(1.5*1.3,1.95,2)

最容易寫錯的一步，是把 $t_i$ 自己算進 $\lambda^*(t_i)$。事件發生的那一刻，模型應該用**左極限**：先用過去評估現在，再把現在收進歷史。把自己算進去，等於拿答案解釋答案，下一節會看到它讓概似虛增多少。

### 帶上位置與規模

完整的條件強度是 $\lambda^*(t,x,y,m)$，單位是每天、每平方公里、每規模單位的顆數。規模是事件附帶的**標記**（mark）。通常把它拆成

$$
\lambda^*(t,x,y,m)=\lambda_g^*(t,x,y)\;s(m),
$$

$\lambda_g^*$ 叫做**基礎過程**（ground process）的強度，它仍可依賴過去事件的規模。$s(m)$ 不隨歷史改變時，標記稱為**不可預測的**（unpredictable）：新事件的規模和過去無關。這和「知道全部事件的時間與位置之後，規模仍然互相獨立」是兩回事（Reinhart 2018 第 2.3 節）。在 ETAS 裡，每顆新事件的規模確實獨立抽自固定的 GR；但規模會影響後續的事件，所以看到一顆事件後面跟著一大群後代時，回頭推測它的規模，答案會偏大。預報到格箱時，要把 $\lambda^*$ 在時間、面積與規模上積分，再對預報窗內還沒發生的歷史取平均，才是第 1 頁規格卡裡的期望數；5.12 節會說明第二步。

## 5.8 點過程的概似：完整推導

### 做法一：切成小格取極限

把觀測窗 $(S,T]$ 切成寬 $h$ 的小格，小到每格最多一顆。給定之前的歷史，第 $j$ 格有事件的機率約 $\lambda^*(u_j)h$，沒有的機率約 $1-\lambda^*(u_j)h$。用條件機率的連乘法則，把每一格依時間順序乘起來。以 $A$ 表示有事件的格子，$B$ 表示沒有事件的格子：

$$
P\approx\prod_{j\in A}\lambda^*(u_j)h\prod_{j\in B}\bigl[1-\lambda^*(u_j)h\bigr].
$$

這裡不需要各格獨立，因為每一項都已經以前面的結果為條件。取對數，用 $\ln(1-x)=-x+O(x^2)$：

$$
\ln P\approx\sum_{i=1}^N\ln\lambda^*(t_i)+N\ln h-\sum_{j\in B}\lambda^*(u_j)h .
$$

$h\to0$ 時，最後一項趨近積分（有事件的 $N$ 格只差 $O(h)$）。$N\ln h$ 發散，但它不含參數，來自「精確時刻的機率是零」；除以 $h^N$ 換成密度就消失了。於是

$$
\ell(\theta)=\sum_{i=1}^N\ln\lambda_\theta^*(t_i)-\int_S^T\lambda_\theta^*(u)\,du .
$$ (eq:point-process-loglik)

### 做法二：把等待時間的密度乘起來

第 $i$ 顆事件的等待時間密度是 $f=\lambda^*(t_i)\exp[-\int_{t_{i-1}}^{t_i}\lambda^*]$，令 $t_0=S$；最後一段從 $t_N$ 到 $T$ 沒有事件，機率是 $\exp[-\int_{t_N}^T\lambda^*]$。全部相乘，指數裡的積分首尾相接：

$$
L=\prod_{i=1}^N\lambda^*(t_i)\;\exp\Bigl[-\int_S^T\lambda^*(u)\,du\Bigr].
$$

取對數就是同一個式子。這個做法讓最後一段空白的角色很清楚：**沒有地震也是資料**。漏掉 $t_N$ 之後的積分，是常見的錯誤，會讓率估得太高。

### 怎麼讀這個式子

第一項獎勵在事件發生的地方給高的率，第二項扣掉沿著實際歷史累積的率（5.11 節稱為補償子）。率不依賴歷史時，它就是整個窗的期望顆數；率依賴歷史時，兩者不同，5.12 節會算給你看。把率全部乘上同一個倍數，第一項增加、第二項也增加，兩者平衡時累積的率剛好等於觀測數。取 $\lambda^*=r(\tau)$ 就回到 5.3 節；取常數就回到第 2 頁的齊次 Poisson。

率有單位，取對數看似不合法。把時間單位由天換成小時，每個率除以 24，$\ell$ 減少 $N\ln24$，對每個模型都一樣，所以差值不變。比較兩個模型的概似，前提是單位相同、評估窗相同、進入求和的事件也相同。

加上空間與規模時，求和的每一項代入 $(t_i,x_i,y_i,m_i)$，積分也要涵蓋同一塊時間、區域與規模範圍。窗前與區外的事件不進求和，但可以留在歷史裡貢獻率，這就是第 1 頁收集區比測試區大的理由。

### 手算：三顆事件的 Hawkes

取 $\mu=0.3$、$\phi(\tau)=0.6e^{-\tau}$（$\tau$ 以天計），事件在第 2、5、5.8 天，觀測窗 $(0,12]$。

**事件處的率**，只用更早的事件：

$$
\begin{aligned}
\lambda^*(2)&=0.3,\\
\lambda^*(5)&=0.3+0.6e^{-3}=0.3+0.02987=0.32987,\\
\lambda^*(5.8)&=0.3+0.6(e^{-3.8}+e^{-0.8})=0.3+0.6(0.02237+0.44933)=0.58302 .
\end{aligned}
$$

取對數相加：$-1.20397-1.10905-0.53953=-2.85256$。

**積分**：背景是 $0.3\times12=3.6$。每顆事件從發生到窗末的面積是 $0.6(1-e^{-(12-t_i)})$，依序為 0.59997、0.59945、0.59878，和是 1.79821。總積分 5.39821。

$$
\ell=-2.85256-5.39821=-8.2508 .
$$

@tabs 逐項核對=p05_hawkes_hand
%! 'lnL             -8.25076' in out('p05_hawkes_hand') and '-5.4083' in out('p05_hawkes_hand') and '小時段極限核對  -8.2508' in out('p05_hawkes_hand') and '-7.15888' in out('p05_hawkes_hand')
%! eq(.3+.6*np.exp(-3),.32987,5) and eq(.3+.6*(np.exp(-3.8)+np.exp(-.8)),.58302,5) and eq(3*np.log(.25)-3,-7.159,3)

程式用三種方法核對：公式、數值積分，以及真的把時間切成 12 萬個小格、每格當成一次丟銅板。三者一致。輸出倒數第二行示範錯誤的寫法，把事件自己算進歷史，概似從 $-8.25$ 變成 $-5.41$，憑空多了 2.84。這種錯誤不會讓程式當掉，只會讓模型看起來太好。

齊次 Poisson 用 $\hat\lambda=3/12$ 得到 $-7.16$，比這組 Hawkes 還高。5 天與 5.8 天的兩顆看似成對，三顆事件卻不足以支持觸發：這組 Hawkes 沿著實際歷史累積的率是 5.4，超過 3 顆，積分項扣得更多。（5.4 不是事前的期望數。從空的歷史出發，用 5.12 節的公式，事前期望是 7.9 顆。）
%! eq(.75*12-.45/.4*(1-np.exp(-4.8)),7.9,1)

## 5.9 計算成本：指數核的捷徑與冪次核的代價

### 遞迴為什麼可行

每計算一次概似，都要在每顆事件處加總所有更早的事件，共 $n(n-1)/2$ 對，成本是 $O(n^2)$。指數核有捷徑。令 $S_i=\sum_{j<i}e^{-\delta(t_i-t_j)}$，把每一項拆成兩段：

$$
S_i=\sum_{j<i}e^{-\delta(t_i-t_{i-1})}e^{-\delta(t_{i-1}-t_j)}
=e^{-\delta(t_i-t_{i-1})}\,(1+S_{i-1}),\qquad S_1=0 .
$$

括號裡的 1 是第 $i-1$ 顆自己。過去的全部影響濃縮在一個數字裡，總成本變成 $O(n)$。用手算例驗證：$S_2=e^{-3}=0.04979$，$S_3=e^{-0.8}(1.04979)=0.47170$，率是 $0.3+0.6\times0.47170=0.58302$，和前面一樣。
%! eq(np.exp(-.8)*(1+np.exp(-3)),.47170,5) and eq(.3+.6*.47170,.58302,5)

能這樣做，靠的是 $e^{-(a+b)}=e^{-a}e^{-b}$。Omori–Utsu 核沒有這個性質：$(\tau_1+\tau_2+c)^{-p}$ 不能拆成兩個因子相乘，每顆舊事件都得記住自己的年齡。ETAS 擬合的成本隨事件數平方成長，目錄從 3 千筆變成 3 萬筆，時間約變成 100 倍。

@tabs 直接加總與遞迴=p05_recursion
%! '最大相對誤差 2.8e-04' in out('p05_recursion')

輸出最後一行用上了 5.2 節的 Gamma 混合：既然 Omori 核是許多指數核的加權平均，取 30 個衰減率的加權和，就能在 0.001 到 1000 天之間以萬分之三的誤差逼近它。每個指數核各用一次遞迴，成本是 $O(30n)$。資料超過數萬筆時，這是值得的作法；幾千筆時直接加總比較簡單，也不容易出錯。

### 積分項與數值細節

來源在觀測窗內時，單一來源的積分有封閉式：指數核是 $\frac{A}{\delta}(1-e^{-\delta(T-t_i)})$，Omori 核用 5.2 節的 $I(0,T-t_i)$。來源在窗前（$t_i<S$）時，只積窗內那一段：指數核是 $\frac A\delta(e^{-\delta(S-t_i)}-e^{-\delta(T-t_i)})$，Omori 核是 $I(S-t_i,T-t_i)$。這一項只要對事件加總一次。實作時有幾個細節值得固定下來。

參數 $\mu,A,\delta$ 都要大於零，用 $\ln\mu$ 等當作最佳化變數，就不必處理邊界。$T-t_i$ 很小時用 `-expm1(-x)` 代替 `1-exp(-x)`。目錄的時間若只記到分鐘，會出現時間完全相同的事件。依定義它們互不在對方的歷史裡，程式若照陣列順序累加，就會憑空造出延遲為零的觸發；Omori 核在 $\tau=0$ 是有限值，不會報錯。可以把同時的事件一起處理，或在時間精度內加上小擾動，再看結果是否敏感。最後，$c$ 接近零時早期的貢獻極大，一兩顆幾秒內的事件就能支配擬合，換掉最早的事件重估，是便宜又有效的敏感度檢查。

## 5.10 用同一條序列比較六個模型

把 Amatrice 起 200 天、共 1082 顆 M≥3 的地震，交給六個模型。它們都用同一批事件、同一個時間窗，主震（$\tau=0$）只當歷史，不進求和。冪次核寫成 $\phi(\tau)=A(\tau+c)^{-p}$，最後兩個模型再乘上 $e^{\alpha(m-3)}$。

| 模型 | 誰可以當來源 | 參數數 | $\ln L$ | AIC |
|---|---|---|---|---|
| 齊次 Poisson | 沒有 | 1 | 744.7 | −1487 |
| 單一 Omori–Utsu | 只有 Amatrice | 3 | 1090.7 | −2175 |
| Hawkes，指數核 | 每顆，貢獻相同 | 3 | 2820.6 | −5635 |
| Hawkes，冪次核 | 每顆，貢獻相同 | 4 | 2926.1 | −5844 |
| 多來源 Omori–Utsu | 7 顆 M≥5.5，依規模 | 5 | 3051.5 | −6093 |
| 冪次核加產能律 | 每顆，依規模 | 5 | 3098.4 | −6187 |
%! (lambda f: [round(f[k]['AIC']) for k in ('poisson','omori1','hawkes_exp','hawkes_pow','omori_big','etas')]==[-1487,-2175,-5635,-5844,-6093,-6187] and [round(f[k]['lnL'],1) for k in ('poisson','omori1','hawkes_exp','hawkes_pow','omori_big','etas')]==[744.7,1090.7,2820.6,2926.1,3051.5,3098.4])(D['models']['fit']) and D['models']['N']==1082 and len(D['models']['big'])==7

AIC 的定義見第 2 頁，越小越好。表依 AIC 由差到好排列，可以讀出三件事。

第一，**讓事件影響率，比讓率隨時間下降重要得多**。單一 Omori 只讓 $\ln L$ 增加 346，指數核 Hawkes 再增加 1730，參數數目相同。第二，**記憶的形狀有影響**：冪次核比指數核多一個參數，$\ln L$ 多 106。第三，**規模很重要**。沒有規模的 Hawkes 必須讓 M6.6 和 M3.0 的產能一樣，輸給只有 7 個來源、但知道規模的模型。兩個優點合起來就是最後一列，它是{doc}`第 6 頁 <p06_etas>` ETAS 的純時間版本。
%! (lambda f: eq(f['omori1']['lnL']-f['poisson']['lnL'],346,0) and eq(f['hawkes_exp']['lnL']-f['omori1']['lnL'],1730,0) and eq(f['hawkes_pow']['lnL']-f['hawkes_exp']['lnL'],106,0))(D['models']['fit'])

參數也透露了哪裡不對勁。冪次核 Hawkes 的面積 $Ac^{1-p}/(p-1)=1.07$，表示每顆事件平均生出超過一顆直接後代，長期下來沒有穩定的平均率（單一家族仍可能自然斷絕）；只算 200 天以內的面積則是 0.97。模型不知道有大地震，只好讓每顆小地震都多生一點，來解釋暴增。看到面積接近或超過 1，先懷疑模型少了什麼，再談物理。
%! (lambda A,c,p: eq(A*c**(1-p)/(p-1),1.07,2) and eq(A*(c**(1-p)-(200+c)**(1-p))/(p-1),.97,2))(*D['models']['fit']['hawkes_pow']['par'][1:4])

這張表是樣本內的比較，用同一段資料擬合與評分，而且 7 顆來源是事後挑的，不能當成預報能力。早期漏測也沒有處理。它適合回答「缺了哪個成分」，真正的預報比較在{doc}`第 9 頁 <p09_model_comparison>`與{doc}`第 10 頁 <p10_testing>`。

## 5.11 時間變換：把任何模型變成同一個檢查

### 補償子

AIC 只告訴我們誰比較好，沒有說最好的那個夠不夠好。要檢查單一模型，先定義**補償子**（compensator），它是沿著實際歷史累積的率：

$$
\Lambda^*(t)=\int_S^t\lambda^*(u)\,du .
$$

模型認為活躍時，$\Lambda^*$ 走得快；認為平靜時走得慢。把它當成新的時鐘，令 $z_i=\Lambda^*(t_i)$。

### 定理與推導

**隨機時間變換定理**（random time change theorem）：若 $\lambda^*$ 是真正的條件強度，且 $\Lambda^*$ 連續、趨於無限，則 $z_1,z_2,\dots$ 是率為 1 的齊次 Poisson 過程。

推導分兩步。第一步是單一間隔。給定 $H_{t_{i-1}^+}$（包含第 $i-1$ 顆），下一顆晚於 $t$ 的機率是 $S(t)=\exp[-(\Lambda^*(t)-\Lambda^*(t_{i-1}))]$。令間隔 $E_i=\Lambda^*(t_i)-\Lambda^*(t_{i-1})$。$\Lambda^*$ 遞增，所以 $E_i>e$ 等價於 $t_i$ 晚於「累積量增加到 $e$ 的那個時刻」，在那個時刻 $S=e^{-e}$：

$$
P(E_i>e\mid H_{t_{i-1}^+})=e^{-e}.
$$

這是平均為 1 的指數分布，和歷史無關。第二步是獨立性：條件分布不管歷史是什麼都一樣，所以 $E_i$ 和 $E_1,\dots,E_{i-1}$ 獨立。間隔是獨立的單位指數，就是率為 1 的 Poisson 過程。

直觀上，這等於對每個模型做一次「扣除預期」。率高的時段，時鐘走得快，原本擠在一起的事件被拉開；若模型對，剩下的應該只有純粹的隨機。把它系統地用在地震資料的經典是 Ogata（1988），稱為**殘差分析**（residual analysis）。

### 三種檢查

1. **累積圖**：畫 $i$ 對 $z_i$，應該沿著對角線。高於對角線的斜率表示活動比模型預期多，較平的段落表示**相對平靜**（relative quiescence）。
2. **間隔分布**：$U_i=1-e^{-E_i}$ 應該均勻分布在 0 到 1。用 **KS 檢定**（Kolmogorov–Smirnov test）量測經驗分布與均勻分布的最大垂直距離 $D_N$，參數全部已知時，5% 臨界值約 $1.358/\sqrt N$。
3. **間隔相依**：$U_i$ 與 $U_{i+1}$ 應該無關，可看自相關，或用 Ljung–Box 檢定（檢查一串數前後有沒有相關）。

@tabs 對 Poisson 與 Hawkes 做檢查=p05_residual
%! '0.204' in out('p05_residual') and '0.029' in out('p05_residual') and '9.1e-01' in out('p05_residual')

這份合成資料來自 Hawkes。齊次 Poisson 模型的 KS 距離是 0.204，間隔也明顯相依；換成 Hawkes，距離降到 0.029，也偵測不到相依。接著看真實序列。

```{pycell}
M = D['models']['fit']; N = D['models']['N']; i = np.arange(1, N+1)
fig = make_subplots(rows=1, cols=2, horizontal_spacing=.12, subplot_titles=('累積數減去補償子', '變換後間隔的分布，減去理論'))
for k, name, col, dash in (('omori_big', '多來源 Omori', PALETTE[2], 'dot'), ('hawkes_exp', 'Hawkes 指數核', PALETTE[1], 'dash'), ('hawkes_pow', 'Hawkes 冪次核', PALETTE[3], 'dashdot'), ('etas', '冪次核加產能律', ACCENT, 'solid')):
    L = np.array(M[k]['comp'])[1:] if len(M[k]['comp']) == N+1 else np.array(M[k]['comp']); u = np.sort(1-np.exp(-np.diff(np.r_[0, L])))
    fig.add_scatter(x=L, y=np.arange(1, len(L)+1)-L, name=name, line=dict(color=col, dash=dash), row=1, col=1); fig.add_scatter(x=u, y=np.arange(1, len(u)+1)/len(u)-u, line=dict(color=col, dash=dash), showlegend=False, name=name, row=1, col=2)
for s in (1, -1): fig.add_hline(y=s*1.358/np.sqrt(N), line_dash='dot', line_color=QUAKE_COLOR, row=1, col=2)
fig.add_hline(y=0, line_color=GRAY, line_width=1); fig.update_xaxes(title_text='變換後的時間', row=1, col=1); fig.update_xaxes(title_text='U', row=1, col=2); fig.update_yaxes(title_text='顆數差', row=1, col=1); fig.update_yaxes(title_text='累積比例差', row=1, col=2)
apply_layout(fig, height=430, legend=dict(orientation='h', y=-.22)); fig
```

| 模型 | KS 距離 | 相鄰 $U$ 的相關 |
|---|---|---|
| 單一 Omori–Utsu | 0.408 | 0.69 |
| Hawkes，指數核 | 0.035 | 0.28 |
| Hawkes，冪次核 | 0.060 | 0.25 |
| 多來源 Omori–Utsu | 0.031 | 0.16 |
| 冪次核加產能律 | 0.027 | 0.10 |
%! (lambda f: [round(f[k]['ks'],3) for k in ('omori1','hawkes_exp','hawkes_pow','omori_big','etas')]==[.408,.035,.060,.031,.027] and [round(f[k]['ac1'],2) for k in ('omori1','hawkes_exp','hawkes_pow','omori_big','etas')]==[.69,.28,.25,.16,.10] and eq(1.358/1082**.5,.041,3))(D['models']['fit'])

這裡有一個漂亮的反例。$N=1082$ 的名義臨界值是 0.041，指數核 Hawkes 的 0.035「通過」了 KS 檢定，但它的 AIC 比最好的模型差了 552，相鄰間隔的相關高達 0.28（獨立時的標準差約 0.03）。KS 只看間隔的分布，把所有間隔打亂順序，結果完全一樣，所以它看不出「短的間隔接著短的間隔」。只報告 KS 通過，等於只檢查了一半。連最好的模型也還有 0.10 的殘餘相關，可能的原因包括早期漏測、$c,p$ 在各次大震不同，以及 30 公里的範圍裡其實有好幾條斷層。
%! eq(D['models']['fit']['hawkes_exp']['AIC']-D['models']['fit']['etas']['AIC'],552,0) and eq(1/1082**.5,.03,2)

### 參數是估出來的，臨界值就變了

$1.358/\sqrt N$ 假設參數事先知道。用同一份資料估參數，模型已經被調整到貼近資料，KS 距離通常會變小，名義上的 p 值因此偏大。正確的做法是**參數式 bootstrap**：由擬合模型模擬，**每一份都重新估計參數**，再算 KS 距離，用這個分布當參考。

以 Amatrice 前 60 天的 Omori–Utsu 為例，有兩種 KS：一種檢查間隔 $E_i$ 是否為指數分布，另一種檢查事件在變換時間上是否均勻（也就是累積圖離對角線多遠）。400 次模擬的結果：

| 檢查 | KS 距離 | 名義 p 值 | 重新估計後的 p 值 |
|---|---|---|---|
| 間隔分布 | 0.058 | 0.26 | 0.11 |
| 累積形狀 | 0.047 | 0.50 | 0.04 |
%! eq(D['residual']['ks'],.058,3) and eq(D['residual']['p_naive'],.26,2) and eq(D['residual']['p_boot'],.11,2) and eq(D['residual']['pos_ks'],.047,3) and eq(D['residual']['pos_naive'],.50,2) and eq(D['residual']['pos_boot'],.04,2)

第二列的結論翻轉了：名義上完全正常，校正後落在 5% 邊緣。累積形狀受影響比較大，因為估 $K_O$ 時強迫終點相等，估 $p$ 與 $c$ 又把中段拉近，三個自由度都用在縮小這個距離。400 次模擬的 p 值本身有約 0.01 到 0.02 的誤差，所以 0.04 該讀成「有一點跡象」。

### 常見誤讀

累積曲線在終點與模型相遇，是估計造成的，不能當成證據。曲線沿著對角線，只檢查了時間；位置與規模要另外檢查。圖上某段變平，可能是真正的平靜，也可能是當時測站故障或門檻改變。先挑出最平的一段、再檢定那一段，p 值會過小，因為你已經看過所有的段落。

```{admonition} 常見誤讀：KS 沒有拒絕，所以模型是對的？
:class: pitfall
KS 檢定在樣本少時很難拒絕任何模型，樣本很大時，再小的偏離也會被拒絕，即使對用途毫無影響。沒有拒絕只表示這個特定的角度沒看到問題。比較有用的做法是看偏離出現在哪裡：哪個時段、多大的事件之後，再回去改模型。
```

## 5.12 發報時的期望，與事後的補償子

補償子是事後沿著**實際**歷史積分的，窗內每發生一顆，率就更新一次。發報時還不知道窗內會發生什麼，要回答「未來 10 天期望幾顆」，得對所有可能的未來取平均：

$$
\mathbb E[N(t_0,T)\mid H_{t_0^+}]=\mathbb E\Bigl[\int_{t_0}^T\lambda^*(u)\,du\ \Big|\ H_{t_0^+}\Bigr].
$$

右邊的 $\lambda^*(u)$ 是隨機的，因為它依賴窗內還沒發生的事件。把歷史凍結在 $t_0$ 直接積分，會漏掉「新事件再觸發」的部分。指數核可以算出差多少。令 $\bar\lambda(s)=\mathbb E[\lambda^*(t_0+s)\mid H_{t_0^+}]$，$n=A/\delta$ 是核的面積，以下假設 $n<1$。觸發部分以 $\delta$ 的速度衰減，又以平均 $\bar\lambda$ 的速度得到新的跳升 $A$，所以

$$
\frac{d\bar\lambda}{ds}=-\delta(\bar\lambda-\mu)+A\bar\lambda
\ \Longrightarrow\
\bar\lambda(s)=\lambda_\infty+(\lambda_0-\lambda_\infty)\,e^{-\delta(1-n)s},\qquad n=\frac A\delta,\ \lambda_\infty=\frac{\mu}{1-n}.
$$

**手算**。沿用 5.8 節的例子，第三顆事件剛發生後 $\lambda_0=0.583+0.6=1.183$，$n=0.6$，$\lambda_\infty=0.3/0.4=0.75$。未來 10 天，凍結歷史得到 $0.3\times10+0.883(1-e^{-10})=3.88$ 顆；完整期望是 $0.75\times10+\frac{0.433}{0.4}(1-e^{-4})=8.56$ 顆。兩者差 2.2 倍。
%! eq(3+.88302*(1-np.exp(-10)),3.88,2) and eq(7.5+.43302/.4*(1-np.exp(-4)),8.56,2) and eq(8.563/3.883,2.2,1)

本站主線的 ETAS 採用「背景加已知歷史的第一代」，就是凍結歷史的近似。它少算多少、什麼時候可以接受，由{doc}`第 7 頁 <p07_short_term>`用完整模擬來回答。

## 5.13 模擬與分支比

### Thinning：先多抽，再丟掉

多數模型沒有現成的公式可以直接抽出事件時間。**稀疏化**（thinning）只需要會算 $\lambda^*$ 和它的一個上界。先看非齊次 Poisson。以固定率 $M\ge\lambda(t)$ 抽候選點，每個候選以機率 $\lambda(t)/M$ 留下。小時段 $(t,t+\Delta]$ 內留下一點的機率是

$$
M\Delta\times\frac{\lambda(t)}{M}=\lambda(t)\Delta ,
$$

$M$ 消掉了，不重疊的時段又互相獨立，所以留下的就是率 $\lambda(t)$ 的 Poisson 過程（Lewis 與 Shedler 1979）。

Ogata（1981）把它推廣到依賴歷史的過程。上面的論證只用到「當下」的率，所以把 $\lambda(t)$ 換成 $\lambda^*(t)$ 仍然成立，條件是上界 $M$ 在下一個候選點之前有效。對遞減的核，沒有新事件時率只會下降，現在的率就是上界：

1. 目前時刻 $s$，令 $M=\lambda^*(s^+)$（剛接受一顆時要包含它）。
2. 抽 $w\sim\operatorname{Exp}(M)$，令 $s\leftarrow s+w$。超過 $T$ 就停止。
3. 抽 $U\sim\operatorname{Unif}(0,1)$。若 $UM\le\lambda^*(s)$，接受，把 $s$ 加入歷史。
4. 不論接受與否，回到步驟 1。拒絕時時間仍然前進。

步驟 4 最常寫錯。拒絕後把時間退回去重抽，會讓平靜的時段變短，率偏高。上界無效（$\lambda^*/M>1$）時也不能把比值截成 1 了事，要另找上界；率會上升的模型，例如 EEPAS 的核或本頁後面的自我修正過程，都要這樣處理。

### 分支：照著故事生

線性 Hawkes 有另一種等價的說法。背景事件以率 $\mu$ 獨立出現；每顆事件各自以率 $\phi$ 產生 Poisson 個直接後代；後代再產生後代。率相加對應 Poisson 過程的疊加，所以兩種說法是同一個過程（Hawkes 與 Oakes 1974）。模擬就照著故事走：先抽背景，再一代一代抽，直到某一代沒有人生後代。

@tabs Thinning=p05_thinning; 分支=p05_branching
%! '199.6 顆' in out('p05_thinning') and '3.97' in out('p05_thinning') and '接受比例 0.68' in out('p05_thinning') and '199.3 顆' in out('p05_branching') and '3.77' in out('p05_branching') and '0.498' in out('p05_branching')

兩種方法平均都接近 200 顆，也都略少。理論上本來就該少一點：模擬從空的歷史開始，少了更早事件的後代，由上一節的公式，不足的總數是 $(\lambda_\infty-\mu)/[\delta(1-n)]=0.5/1=0.5$ 顆。2,000 次模擬的平均另有約 $\sqrt{4\times200/2000}=0.6$ 顆的隨機誤差，所以 199.6 與 199.3 都在預期之內。核是 Omori 型時，這個**邊界效應**（edge effect）可以持續很久，做法是提早開始模擬，再丟掉前段，或把真實歷史放進來。

| | Thinning | 分支 |
|---|---|---|
| 需要什麼 | 任何可計算的 $\lambda^*$ 與上界 | 線性相加、非負的核 |
| 成本 | 每個候選重算率，冪次核是 $O(n^2)$ | 約 $O(n)$ |
| 額外得到 | 接受比例可檢查上界 | 誰生了誰的家族樹 |
| 不能用在 | 找不到上界的過程 | 事件會降低率的過程 |

### 抽 Omori 等待時間

分支法需要從 $g(\tau)$ 抽樣。令 $G(\tau)=U$ 反解：

$$
\tau=c\,\bigl[(1-U)^{-1/(p-1)}-1\bigr].
$$

@tabs 反函數與 etas 套件=p05_omori_etas
%! '11.56%' in out('p05_omori_etas') and '0.325' in out('p05_omori_etas') and '0.54%' in out('p05_omori_etas')

$c=0.02$、$p=1.2$ 時，有 $50001^{-0.2}=11.5\%$ 的後代晚於 1000 天（抽樣得到 11.6%），這就是冪次尾巴的意義：把模擬或目錄截在幾年，會系統性少掉一成的後代。`etas` 4.1.0 也提供在尾端乘上指數截尾的核；這裡把截尾尺度指定為 1000 天，1000 天以後的比例降到 0.5%，中位數也由 0.62 天變成 0.33 天。同樣寫著 $c$ 與 $p$ 的兩個程式，等待時間可以差一倍，比較參數前要先確認核的形式。

### 分支比：為什麼要小於 1

**分支比**（branching ratio）$n=\int_0^\infty\phi(\tau)\,d\tau$ 是每顆事件的平均直接後代數。一顆背景事件平均有 $n$ 個子代、$n^2$ 個孫代，連同自己總共

$$
1+n+n^2+\cdots=\frac{1}{1-n}\qquad(n<1).
$$

長期平均率因此是 $\mu/(1-n)$，而全部事件中有 $n$ 的比例是被觸發的。$n\ge1$ 時級數發散，沒有穩定的長期率。這和傳染病的再生數是同一個道理，只是再生數描述一段時間，$n$ 算到永遠。

叢集也讓計數的變異變大。家族大小 $C$ 的平均是 $1/(1-n)$，變異數是 $n/(1-n)^3$（Poisson 後代數的分支過程總數，稱為 Borel 分布）。長窗的計數是 Poisson 個家族的總和。家族數平均為 $M$ 時，總數的平均是 $M\,\mathbb E[C]$，變異數是 $M\,\mathbb E[C^2]$（複合 Poisson 的性質：每個家族各自貢獻，家族數本身也在變）。兩者之比是

$$
\frac{\mathbb E[C^2]}{\mathbb E[C]}=(1-n)\left[\frac{n}{(1-n)^3}+\frac{1}{(1-n)^2}\right]=\frac{1}{(1-n)^2}.
$$

| $n$ | 平均家族大小 | 計數的變異數／平均數 |
|---|---|---|
| 0.5 | 2 | 4 |
| 0.8 | 5 | 25 |
| 0.95 | 20 | 400 |
%! eq(1/(1-.8)**2,25,6) and eq(1/(1-.95)**2,400,6) and eq(1/(1-.95),20,6)

$n=0.5$ 的理論值 4，模擬得到 3.97 與 3.77：100 天的窗長有限，理論值本來就會降到 3.97，其餘是模擬的隨機誤差。這張表直接影響檢驗：用 Poisson 誤差去檢驗會叢集的地震，信賴區間太窄，{doc}`第 10 頁 <p10_testing>`會處理。加入規模之後，$n$ 要對 GR 分布取平均，還會牽涉 $\alpha$ 與 $\beta$ 的大小關係，那是第 6 頁的主題。

## 5.14 叢集不等於觸發

### 兩個機制，同一個過程

**Neyman–Scott 過程**：看不見的中心以率 $\rho_c$ 隨機出現，每個中心帶來平均 $\bar m$ 個點，延遲時間的密度是 $f$；點與點之間互不影響，中心本身不被觀測。**Cox 過程**：率 $\xi(t)$ 是一條隨機的外在曲線，例如流體壓力；給定這條曲線，事件是普通的 Poisson。兩者都會產生明顯的叢集，而事件完全不影響彼此。

更麻煩的是，兩者可以是同一個過程。給定中心的位置 $s_1,s_2,\dots$，Neyman–Scott 的點是率 $\sum_j\bar m\,f(t-s_j)$ 的 Poisson 過程（假設每個中心的點數是 Poisson）。把這條和看成隨機的 $\xi(t)$，它就符合 Cox 過程的定義。Daley 與 Vere-Jones（2003，第 6.2 節）因此說，對點過程本身做任何測量，都無法區分「有中心的叢集」與「起伏的環境」這兩種解釋。這是數學上的完全相同，和資料多寡無關。

### Hawkes 與 Neyman–Scott 有多像

Hawkes 和 Neyman–Scott 不是同一個過程，但可以調到非常像。指數核 Hawkes 的共變異密度（兩個時刻都有事件的率，減去兩者獨立時的值）是 $\mu\delta n(1-\frac n2)(1-n)^{-2}e^{-\delta(1-n)|y|}$（Daley 與 Vere-Jones 式 6.3.28），延遲為指數分布、衰減率 $\theta$ 的 Neyman–Scott 則是 $\frac12\rho_c\bar m^2\theta\,e^{-\theta|y|}$。令兩者的率與共變異都相等：

$$
\theta=\delta(1-n),\qquad \bar m=\frac{2n(1-n/2)}{(1-n)^2},\qquad \rho_c=\frac{\mu}{(1-n)\,\bar m}.
$$

取 $\mu=0.5$、$n=0.5$、$\delta=2$，得 $\theta=1$、$\bar m=3$、$\rho_c=1/3$。這兩個過程的平均率相同，任何長度時段的計數變異數也相同。
%! eq(2*.5*.75/.25,3,6) and eq(.5/.5/3,1/3,6) and eq(D['cluster']['mbar'],3,6)

```{pycell}
q = D['cluster']; fig = go.Figure(); G = np.array(q['grid'])
fig.add_scatter(x=G, y=q['surv'][0], name='Hawkes（有觸發，n = 0.5）', line=dict(color=ACCENT, width=3)); fig.add_scatter(x=G, y=q['surv'][1], name='Neyman–Scott（沒有觸發）', line=dict(color=PALETTE[1], width=3, dash='dash')); fig.add_scatter(x=G, y=np.exp(-G), name='齊次 Poisson', line=dict(color=GRAY, dash='dot'))
fig.update_xaxes(type='log', title_text='間隔（平均為 1）', tickvals=[.01, .1, 1, 10], ticktext=['0.01', '0.1', '1', '10']); fig.update_yaxes(type='log', title_text='間隔更長的比例', range=[-2.2, .05], tickvals=[.01, .1, 1], ticktext=['0.01', '0.1', '1'])
apply_layout(fig, title='間隔分布：兩種叢集機制，各約 10 萬顆事件', height=420, legend=dict(orientation='h', y=-.22)); fig
```

兩條曲線都遠離 Poisson，彼此卻靠得很近。10 萬顆事件時，兩者的間隔分布最大差 0.040，還是分得出來。換成地震序列常見的大小，每份約 300 顆，用雙樣本 KS 檢定比較，200 次中只有 18.5% 說兩者不同。表面上看，這高於名義水準 5%。但這個檢定假設間隔互相獨立，叢集資料並不符合。拿兩份**同一機制**的資料來比，它也有 20.5%（Hawkes）與 11%（Neyman–Scott）的機會說不同。18.5% 就落在這個範圍裡，所以 300 顆時，這個檢定實際上分不出兩種機制。更實際的處境是我們只有一條序列，也不知道對照組長什麼樣，單看間隔分布無法判斷機制。
%! eq(D['cluster']['ks_big'],.040,3) and eq(100*D['cluster']['reject300'],18.5,1) and eq(100*D['cluster']['same300'][0],20.5,1) and eq(100*D['cluster']['same300'][1],11,0)

### 沒有觸發，也能擬合出分支比

如果直接拿 Hawkes 去擬合呢？

@tabs 四種資料，同一個 Hawkes 擬合=p05_not_triggering
%! '估得分支比 0.50' in out('p05_not_triggering') and '估得分支比 0.58' in out('p05_not_triggering') and '估得分支比 0.82' in out('p05_not_triggering') and '估得分支比 0.00' in out('p05_not_triggering')

Neyman–Scott 資料得到 $\hat n=0.58$，概似比 Poisson 高出 702。率每 50 天高低切換的 Poisson 資料，事件之間毫無關係，卻得到 $\hat n=0.82$，因為模型把「背景率變高」誤認成「事件觸發事件」。這四份資料裡，只有真正的齊次 Poisson 估出（四捨五入後的）零。而且零也不是保證：重複 200 次齊次 Poisson 的資料，仍有 5% 的分支比估計值超過 0.11。概似大幅改善、分支比遠大於零，說明固定率的 Poisson 不夠用，沒有證明觸發。
%! eq(D['cluster']['null_n95'],.11,2)
%! '701.9' in out('p05_not_triggering')

有幾種額外資訊可以幫忙。規模是第一種：觸發模型預期大事件之後有更多後代，共同環境沒有理由認得哪顆事件比較大，5.10 節規模帶來的 AIC 改善因此比間隔分布更有說服力。位置是第二種：後代應該集中在來源附近，並沿破裂面分布。背景率是第三種：讓 $\mu$ 隨時間改變，看 $\hat n$ 掉多少；義大利的群震與火山地區尤其需要。最後是預報：觸發模型應該能在大事件發生後，**事前**給出較高的率。

### 除叢，以及它做不到的事

**除叢**（declustering）想從目錄分離出獨立的背景事件。Gardner 與 Knopoff（1974）的方法依主震規模給出時空窗，窗內較小的事件一律移除。規則簡單，但窗的大小是人定的，留下來的事件也不會因此變成已證實的獨立事件。第 6 頁的隨機除叢改用機率：由擬合的 $\lambda^*$ 算出每顆事件有多少機率屬於背景。它的前提正是本節的警告：機率以模型正確為條件，模型把環境變化當成觸發，除叢的結果也會跟著錯。

## 5.15 四個模型放在一起

| | 齊次 Poisson | 非齊次 Poisson | 單一 Omori–Utsu | Hawkes |
|---|---|---|---|---|
| 率依賴什麼 | 常數 | 指定的時間函數 | 距指定主震的時間 | 全部歷史 |
| 新事件會改變率嗎 | 不會 | 不會 | 不會 | 會 |
| 新增的假設 | — | 知道率的形狀 | 冪次衰減、主震已知 | 貢獻可相加、核相同 |
| 參數數 | 1 | 依形狀 | 3 | 3 到 4 |
| 不重疊時段 | 獨立 | 獨立 | 獨立 | 不獨立 |
| 概似成本 | $O(1)$ | $O(n)$ | $O(n)$ | $O(n)$ 或 $O(n^2)$ |
| 發報時的期望 | 率乘時間 | 積分 | 積分 | 對未來歷史取平均 |
| 適用情境 | 長期、粗略 | 已知的外在變化 | 大震後、無第二個大震 | 序列持續更新 |

這張表也是一條動機鏈。固定率解釋不了暴增；讓率隨時間表改變，得有人先給時間表；Omori–Utsu 律給了大震後的時間表，卻要人指定主震；Hawkes 讓每顆事件自己當來源，代價是事件不再獨立，計數變異變大，發報時的期望也要考慮還沒發生的事件。它仍缺兩樣東西：規模與空間，這是第 6 頁的起點。

### 其他依賴歷史的方式

Hawkes 只是回饋的一種。依「事件發生後率怎麼變」來分類，比較容易記住各模型的位置。

| 模型 | 率用到什麼資訊 | 事件發生後 |
|---|---|---|
| Cox | 外在的隨機曲線 | 率本身不變，只更新我們對它的猜測 |
| 更新過程（renewal） | 距上一次指定事件多久 | 年齡歸零，率怎麼跳由間隔分布決定 |
| 自我修正（self-correcting） | 持續的載入減去已釋放的量 | 率下降，平靜時再慢慢上升 |
| Hawkes | 全部過去事件 | 率上升，再衰減 |

更新過程常用來描述同一條斷層的反覆破裂，間隔若是指數分布，就回到齊次 Poisson。自我修正過程的一個例子是應力釋放模型 $\lambda^*(t)=\lambda_{\rm ref}\exp\{\gamma X(t^-)\}$，狀態 $X$ 隨載入穩定增加、隨每次地震的釋放下降（Mangira 等 2019 有整理）。它和 Hawkes 的方向相反，兩者卻都有觀測支持：短時間、小範圍看到觸發，長時間、單一斷層看到恢復。這些類別不互斥，也沒有窮盡所有模型；公式與危害計算見{doc}`附錄 C <appendix_f_hazard>`。

## 5.16 把論文的方法段落翻成操作

讀到「以最大概似估計條件強度的參數」時，依序問六個問題，就能把文字對回資料處理。

1. 誰進入求和？評估哪段時間、哪個區域、哪個規模以上的事件。
2. 誰進入歷史？窗前與區外的事件有沒有當來源。Amatrice 主震在本頁只當來源，不進求和。
3. 積分範圍和求和範圍一致嗎？沒有地震的日子與區域也要積分。
4. 核有沒有正規化？$K_O(\tau+c)^{-p}$ 與 $\kappa\,g(\tau)$ 的係數差 $(p-1)c^{p-1}$ 倍，不能直接比較。
5. 早期漏測怎麼處理？起算時間 $S$、門檻，或模型化的完整規模。
6. 怎麼檢查？只報 AIC，還是有殘差分析；臨界值有沒有考慮參數是估出來的。

例如窗前有一顆大地震沒有出現在求和裡，它仍會提高窗內的強度與積分；若作者把它一併刪掉，背景率就會被估高。這類細節通常不寫在摘要裡，卻會改變參數。

讀一條餘震率曲線時，則先對齊三個尺度：規模門檻、空間範圍、時間箱寬。門檻由 3.0 降到 2.5，以 $b=1.084$ 計算，顆數大約變成 3.5 倍；半徑放大，可能混進別的序列；箱寬改變，計數跟著變，率才可以比較。
%! eq(10**(.5*1.084),3.5,1) and eq(100*50001**-.2,11.5,1)

### 換成自己的序列：建議順序

先畫規模對時間的圖，看早期有沒有一塊缺掉的三角形，決定門檻與 $S$。用至少兩個門檻擬合 Omori–Utsu，看 $c$ 會不會隨門檻縮小。畫 $(c,p)$ 的概似等高線，再報告數值。把擬合外推到後面一段沒有用過的時間，畫累積圖；彎折的位置通常就是下一顆大事件。殘差仍有結構時，才進到 Hawkes 或 ETAS。最後，用估得的參數模擬、重新估計一次，確認在這個樣本數下估得回來。整套流程需要的程式都在本頁，資料取得見{doc}`附錄 B <appendix_b_catalog>`。

## 5.17 速查表

| 量 | 公式 | 讀法 |
|---|---|---|
| Omori–Utsu 率 | $K_O(\tau+c)^{-p}$ | 顆／天；$\tau\gg c$ 時加倍時間變 $2^{-p}$ 倍 |
| 累積數 | $K_O[(b+c)^{1-p}-(a+c)^{1-p}]/(1-p)$ | $p=1$ 時改用對數 |
| 時間密度 | $\frac{p-1}{c}(1+\tau/c)^{-p}$ | 需要 $p>1$ |
| 半數時間 | $c\,(2^{1/(p-1)}-1)$ | 對 $p$ 極度敏感 |
| $K_O$ 的估計 | $N/I(S,T;c,p)$ | 總數必然吻合 |
| 產能 | $Ke^{\alpha(m-m_0)}$ | 規模加 1 變 $e^\alpha$ 倍 |
| 最大餘震的規模差 | 平均 $-(\ln K+0.577)/\beta$，標準差 $1.28/\beta$ | 需要 $\alpha=\beta$、Poisson 計數、產能夠大 |
| 點過程概似 | $\sum\ln\lambda^*(t_i)-\int\lambda^*$ | 沒有地震的時段也要積分 |
| 指數核遞迴 | $S_i=e^{-\delta(t_i-t_{i-1})}(1+S_{i-1})$ | $O(n)$ |
| 時間變換 | $z_i=\int_S^{t_i}\lambda^*$ | 模型正確時是率 1 的 Poisson |
| 分支比 | $n=\int\phi$ | 小於 1 才穩定；平均家族大小 $1/(1-n)$ |

```{pycell}
display(HTML(italy.spec_card([('本頁新增', '率依賴歷史：λ*(t) 只用 t 以前的事件'), ('示範序列', f"Amatrice 2016；30 km；M≥3；主震後 60 天，{F['N']} 顆"), ('Omori–Utsu', f"K_O = {F['K']:.1f}、c = {F['c']:.4f} 天、p = {F['p']:.3f} ± {F['sep']:.3f}"), ('產能', f"α = {D['productivity']['nb']['alpha']:.2f} ± {D['productivity']['nb']['se']:.2f}（30 天、30 km，含所有世代）"), ('主線預報', '門檻不變：m₀ = 2.45、m_T = 5.0；ETAS 參數見第 6 頁')])))
```

本頁的序列分析只用來示範方法，沒有改變預報實驗的規格。Amatrice 與 Norcia 都落在測試期內，這裡估出的參數不會回頭用在 2012–2021 年的預報上，否則就是{doc}`第 1 頁 <p01_forecast_experiment>`說的資料洩漏。下一頁把規模與空間加進來，組成完整的 ETAS。

## 參考資料與延伸閱讀

建議先讀 1995 年的 Omori 回顧，建立對資料的感覺；再讀 Reinhart 的回顧，補齊條件強度的語言；最後看 Ogata 1999，它把兩邊接起來。

- Utsu、Ogata 與 Matsu’ura（1995），[The Centenary of the Omori Formula for a Decay Law of Aftershock Activity](https://doi.org/10.4294/jpe1952.43.1)。[免費全文](https://www.jstage.jst.go.jp/article/jpe1952/43/1/43_1_1/_article)。本頁 5.2、5.3 與 5.6 節的主要依據。先看圖 1 的百年衰減與圖 2 的漏測，再看第 6 節對 $c$ 的討論。
- Reinhart（2018），[A Review of Self-Exciting Spatio-Temporal Point Processes and Their Applications](https://doi.org/10.1214/17-STS629)。[免費作者稿](https://arxiv.org/abs/1708.02647)。條件強度、分支、模擬與殘差寫得最順，也包含地震以外的應用。
- Ogata（1999），[Seismicity Analysis through Point-process Modeling: A Review](https://doi.org/10.1007/s000240050275)。全文可能需要訂閱。附錄 A 有 thinning 的完整步驟與殘差分析，正文第 3 節是 Omori–Utsu 的 MLE 與起算時間。
- Ogata（1988），[Statistical Models for Earthquake Occurrences and Residual Analysis for Point Processes](https://doi.org/10.1080/01621459.1988.10478560)。時間變換用在地震資料的經典，也是 ETAS 的起點。
- Daley 與 Vere-Jones（2003），[An Introduction to the Theory of Point Processes, Volume I](https://doi.org/10.1007/b97277)。需要館藏或訂閱。對照本頁：第 6.2、6.3 節是 Cox、Neyman–Scott 與 Hawkes，第 7.2 節是概似，第 7.4 節是時間變換，第 7.5 節是 thinning。
- Mangira 等（2019），[Modeling the earthquake occurrence with time-dependent processes: a brief review](https://doi.org/10.1007/s11600-019-00284-4)。用一張地圖排開更新過程、應力釋放、ETAS 與 EEPAS，適合回答「還有哪些模型」。
- Naylor 等（2023），[Bayesian modeling of the temporal evolution of seismicity using the ETAS.inlabru package](https://doi.org/10.3389/fams.2023.1126759)。免費全文。圖 10 到 12 示範短期漏測如何帶偏全部觸發參數。
- Mancini 與 Marzocchi（2023 線上發表），[SimplETAS: A Benchmark Earthquake Forecasting Model Suitable for Operational Purposes and Seismic Hazard Analysis](https://doi.org/10.1785/0220230199)，*Seismological Research Letters* 95(1)，2024 年刊。說明為何可以把 $c$、$p$ 固定，並設 $\alpha=\beta$ 來重現 Båth 定律；程式公開在 [GitHub](https://github.com/smancini2/simplETAS)。
- [CORSSA 第五主題：Models and Techniques for Analyzing Seismicity](https://www.corssa.org/en/articles/theme_5/)。免費的地震統計教材，收錄餘震率與點過程模型的教學文章。
- Jalilian（2019），[ETAS: An R Package for Fitting the Space-Time ETAS Model to Earthquake Data](https://www.jstatsoft.org/article/view/v088c01)。免費全文，可對照套件怎麼寫條件強度與概似。
- Båth（1965），Lateral inhomogeneities of the upper mantle，*Tectonophysics* 2, 483–514。Båth 定律的原始出處。
- Vere-Jones（1969），A note on the statistical interpretation of Båth’s law，*Bulletin of the Seismological Society of America* 59, 1535–1541；Lombardi（2002），Probabilistic interpretation of «Bath’s Law»，*Annals of Geophysics* 45。兩篇都從統計角度解釋 Båth 定律，可以和 5.5 節的本站推導對照。
