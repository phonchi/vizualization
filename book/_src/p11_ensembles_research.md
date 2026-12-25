# 11. 模型組合，以及接到研究的三條路

前面的考試有一個意外的贏家，它還沒有名字。把 ETAS 與 EEPAS 的期望數以 0.77 比 0.23 加權平均，權重只看學習期決定，再拿到 2012–2021 年評分：每顆地震比 EEPAS 高 0.42，也比 ETAS 高 0.06。如果事先偷看測試期再選最好的權重，也只能再多 0.002。一個在 2011 年底就能定下來的比例，十年後幾乎就是最佳答案。
%! (lambda w: eq(w['hat'],.77,2) and eq(w['gain']['testing']['vsE'],.42,2) and eq(w['gain']['testing']['vsT'],.06,2) and eq(w['gain']['testing']['bestE']-w['gain']['testing']['vsE'],.002,3))(D['weight'])

這一頁分兩半。前半談**組合**：加法與乘法混合怎麼做、權重怎麼估、什麼時候真的有用，以及預報怎麼變成危害與行動。後半是**研究入口**：EEPAS／Ψ、ETAS 與短期預報、組合與檢驗三條線，各給出論文閱讀順序、公開程式的對照、最小可重現流程與可以做的題目。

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
D = json.loads((Path(gdms_toolkit.__file__).resolve().parents[1]/'book/_data/p11.json').read_text())
COL = dict(SUP='#7b8794', PPE=PALETTE[2], ETAS=PALETTE[1], EEPAS=ACCENT); GRAY = '#7b8794'; W = np.array(D['w'])
```

## 11.1 為什麼要混合，而不是選一個

選模型像在考前押題：押錯了，整份預報跟著錯。{doc}`第 9 頁 <p09_model_comparison>`看到各模型有不同的主場，而發報時並不知道下一顆地震會落在誰的主場。

對數分數把這件事變得很尖銳。某顆地震落在模型給率極低的格箱，會扣掉很多分。只要混合裡有一個成分給了合理的率，扣分就有下限：權重 $\pi_k$ 的成分若在該箱給率 $\Lambda_k$，混合的率至少是 $\pi_k\Lambda_k$，這一項最多只比那個成分差 $-\ln\pi_k$。給 ETAS 0.1 的權重，就保證任何一顆地震的率不會低於 ETAS 的十分之一，也就是對數率最多少 2.30。完整的 Poisson 分數還有總期望數那一項，要另外算。
%! eq(-np.log(.1),2.30,2)

這也是混合的本質：**用一點點平時的分數，買一份避免大錯的保險。**

```{pycell}
show_diagram('d19_convex_mix', caption='加法混合：同一組權重套用在每一個格箱。')
```

## 11.2 加法混合

**凸組合**（convex combination）把各模型的期望數加權平均：

$$
\Lambda^{\rm mix}_b=\sum_{k=1}^{K_m}\pi_k\,\Lambda_{k,b},\qquad
\pi_k\geq0,\quad \sum_k\pi_k=1 .
$$

$b$ 是窗、格、規模箱的編號。相加之前要先確認四件事：同一組窗、同一組格箱、同樣的單位、同樣的發報資訊。把每年的率加到每三個月的期望數上，是最常見的錯誤。

它有三個性質，用一行代數就能確認。

**總數也是加權平均。** 對 $b$ 求和，$\Lambda^{\rm mix}=\sum_k\pi_k\Lambda_k$。測試期的總數是 $0.769\times7.502+0.231\times14.437=9.10$ 顆。成分都偏低時，混合也會偏低，沒有辦法補救。
%! eq(D['weight']['total'],9.10,2) and eq(.769*7.502+.231*14.437,9.10,2)

**只能內插。** 每一箱的率都落在成分的最小與最大之間。

**它是一個機率模型。** 可以想成 $K_m$ 個獨立的 Poisson 過程疊在一起，第 $k$ 個的強度是 $\pi_k\Lambda_{k,b}$。隨機抽一顆地震，它來自成分 $k$ 的機率是

$$
\alpha_k=\frac{\pi_k\Lambda_k}{\sum_l\pi_l\Lambda_l},
$$

與 $\pi_k$ 不同，除非各成分的總數相同。測試期 ETAS 的權重是 0.77，但因為它的總數較低，只負責 $0.769\times7.502/9.10=0.63$ 的地震。每顆地震各有一個看不見的「來源」，這種讀法稱為**潛在變數**（latent variable）。11.4 節把各成分先縮放到總數相同，那時 $\alpha_k=\pi_k$。
%! eq(.768798*7.50218/9.104151,.6337,3)

```{admonition} 混合期望數，不要混合機率
:class: pitfall
在 Poisson 假設下，「至少一顆」的機率是 $1-e^{-\Lambda}$，對 $\Lambda$ 不是線性。先平均兩個模型的機率，和先平均期望數再換成機率，結果不同。本頁一律先混合期望數。ETAS 模擬目錄的混合另有做法：依權重從各模型抽出整份目錄，這樣計數分布的寬度才會保留。
```

```{admonition} 進階：先抽模型再抽地震，波動會更大
:class: dropdown
混合期望數 $\bar\Lambda=\sum_i\pi_i\Lambda_i$ 之後當成 Poisson，變異數就是 $\bar\Lambda$。若改成「先依權重抽一個模型，整份目錄都由它產生」，而且選到模型 $i$ 時顆數服從平均 $\Lambda_i$ 的 Poisson 分布，全變異數公式給出

$$
\text{Var}(N)=\bar\Lambda+\sum_i\pi_i(\Lambda_i-\bar\Lambda)^2 .
$$

平均相同，多出來的是模型之間的分歧。例如兩個模型各占一半，期望 4 顆與 16 顆，平均 10 顆，變異數是 $10+36=46$。這種分布一般不是負二項，要用模擬或直接加總機率。
```
%! .5*36+.5*36==36

### 為什麼相加可能更好：一個三格的例子

全部地震落在三格。模型 P 給 (0.7, 0.2, 0.1)，模型 Q 給 (0.1, 0.2, 0.7)。如果真相是兩者各半，也就是 (0.4, 0.2, 0.4)，用 P 預報時每顆的期望損失是 KL 散度（第 2 頁）

$$
0.4\ln\frac{0.4}{0.7}+0.2\ln\frac{0.2}{0.2}+0.4\ln\frac{0.4}{0.1}
=-0.2238+0+0.5545=0.3307 .
$$

用 Q 也一樣。混合 0.5／0.5 剛好等於真相，損失為 0。兩個都不完美的模型，加起來可以比任何一個都好。
%! eq(.4*np.log(.4/.7),-.2238,4) and eq(.4*np.log(4),.5545,4) and eq(D['toy']['vsP'],.3307,4)

反過來，如果真相就是 P，最佳權重會是 P 佔 1，混合沒有好處。混合要贏過最好的成分，得有**其他成分說中一部分它沒說中的事**。

## 11.3 對數分數是權重的凹函數

固定目標，聯合對數分數（省略與權重無關的階乘項）是

$$
\ell(\boldsymbol\pi)=\sum_{i=1}^{N}\ln\Bigl(\sum_k\pi_k\Lambda_{k,b_i}\Bigr)-\sum_k\pi_k\Lambda_k .
$$

對數裡面是 $\boldsymbol\pi$ 的線性函數，對數是凹的，凹函數相加仍是凹的，後面減去線性項也不改變凹性。所以在權重的單體（每個權重不小於 0、總和等於 1）上，$\ell$ 沒有假的局部高點：找到一個局部最大值，就找到了全域最大值。這和 ETAS、EEPAS 的參數估計很不一樣，那裡要從多個起點試。

凹性還給出一個下界：混合的分數，至少是各成分分數的加權平均。但這**不保證**贏過最好的那個成分。

在邊界上怎麼判斷？兩個成分時，從 $\pi=0$（全部是 B）加進一點點 A，分數的斜率是

$$
\left.\frac{\mathrm d\ell}{\mathrm d\pi}\right|_{0}
=\sum_i\frac{\Lambda_{A,b_i}}{\Lambda_{B,b_i}}-N-(\Lambda_A-\Lambda_B).
$$

這裡假設 B 在每個目標箱的率都大於零。總數相同時，條件是「目標箱上 A 對 B 的率比，平均大於 1」。這是一個很好用的檢查：不用最佳化，只算一個平均，就知道加進一點新模型能不能改善目前這份預報。注意它平均的是**比值**而不是對數比，所以只要有少數幾顆地震，A 給的率遠高於 B，就值得加入，即使 A 整體分數比較差。

### 每個成分的最佳條件

成分多於兩個時，用拉格朗日乘數處理 $\sum_k\pi_k=1$。先看只混合形狀的情形：令 $q_{k,b}=\Lambda_{k,b}/\Lambda_k$，也就是模型 $k$ 縮放到總數為 1 之後在格箱 $b$ 的值（不是第 10 頁的分位數分數）。總數項是常數，目標是最大化 $\sum_i\ln\sum_k\pi_kq_{k,b_i}$。令 $\mathcal L=\ell-\gamma(\sum_k\pi_k-1)$，對 $\pi_k$ 微分：

$$
\frac{\partial\mathcal L}{\partial\pi_k}
=\sum_i\frac{q_{k,b_i}}{q^{\rm mix}_{b_i}}-\gamma .
$$

乘上 $\pi_k$ 再對 $k$ 相加，左邊第一項變成 $N$，所以 $\gamma=N$。加上 $\pi_k\geq0$ 的限制，最佳解要滿足

$$
\frac1N\sum_i\frac{q_{k,b_i}}{q^{\rm mix}_{b_i}}
\begin{cases}=1,&\pi_k>0\\ \leq1,&\pi_k=0.\end{cases}
$$

這組條件（Karush–Kuhn–Tucker，KKT）有很清楚的意思：有權重的成分，在目標箱上對混合的平均率比恰好是 1；沒有權重的成分，平均率比不超過 1。往任何一個成分多移一點權重，分數都不會再上升。平均的是率比而不是對數率比，所以這不表示各成分的分數相同。因為目標函數是凹的，滿足它就保證是全域最大。

用學習期核對：ETAS 1.000、EEPAS 1.000、PPE 0.816。PPE 的值小於 1，所以它的權重確實該是零，與最佳化有沒有收斂無關。任何人給你一組權重，都可以用這三個平均值，在一分鐘內檢查對不對。

@tabs KKT、分歧與反聚合=p11_check

%! 'ETAS  目標箱上對混合的平均率比 1.000' in out('p11_check') and 'PPE   目標箱上對混合的平均率比 0.816' in out('p11_check')

```{pycell}
fig = go.Figure()
for p, lab, c, dash in (('learning', '學習期 1990–2011（27 顆）', ACCENT, 'solid'), ('testing', '測試期 2012–2021（25 顆）', PALETTE[1], 'dash')):
    y = np.array(D[p]['ll']['ETAS-EEPAS']); fig.add_scatter(x=W, y=(y-y[0])/D[p]['N'], name=lab, line=dict(color=c, dash=dash))
fig.add_vline(x=D['weight']['hat'], line_dash='dot', line_color=GRAY, annotation_text='學習期選出 0.77', annotation_position='top left')
fig.update_xaxes(title_text='ETAS 的權重'); fig.update_yaxes(title_text='每顆相對 EEPAS 的分數差')
apply_layout(fig, title='兩段時期，幾乎同一個最佳權重', height=420, legend=dict(orientation='h', y=-.22)); fig
```

曲線是凹的，頂端很平。權重從 0.5 變到 0.9，分數都差不多，這表示權重不必估得很準，也表示資料無法把它估得很準。

## 11.4 用 EM 估權重

EM（期望最大化）輪流做兩步：先用目前的權重猜每顆地震來自哪個成分，再用猜到的結果重算權重。

潛在變數的讀法給出一個不需要微分的演算法。先把各模型縮放到總數為 1，只混合「形狀」$q_{k,b}=\Lambda_{k,b}/\Lambda_k$。如果知道每顆地震來自哪個成分，權重就是各成分的顆數比例。不知道時，用目前的權重推測：

$$
r_{ik}=\frac{\pi_k\,q_{k,b_i}}{\sum_l\pi_l\,q_{l,b_i}},\qquad
\pi_k^{\rm new}=\frac1N\sum_{i=1}^{N}r_{ik}.
$$

左式是 E 步，$r_{ik}$ 稱為**責任**（responsibility），是第 $i$ 顆由成分 $k$ 產生的後驗機率。右式是 M 步，取平均。EM 保證每一輪的概似都不會下降。起始權重要全部大於零：某個成分一旦是零，責任也是零，就永遠回不來。跑完再用 11.3 節的 KKT 條件確認它停在最大值。這和{doc}`第 6 頁 <p06_etas>`估計 ETAS 親代機率的 EM 是同一個想法，只是這裡的成分固定不動。

@tabs EM=p11_weights; scipy=p11_weights_scipy

%! D['em']['w']==[.90102,.09898,0.0] and '0.839 0.14  0.021' in out('p11_weights') and '0.769' in out('p11_weights_scipy')

第一輪之後，權重就由三等分移到 (0.47, 0.30, 0.24)，十輪後是 (0.84, 0.14, 0.02)，最後停在 ETAS 0.90、EEPAS 0.10、PPE 0。PPE 拿到零，與 11.3 節算出的 0.816 一致。一個合理的解釋是 EEPAS 本身就含有 PPE 那一項（$\mu_E=0.18$），兩者的資訊有重疊；換一批地震，資料仍可能要求更多 PPE。

兩個分頁的答案不同：EM 給 ETAS 0.90，`scipy` 給 0.77。差別在總數。EM 只比形狀；`scipy` 用原始期望數，ETAS 的學習期總數只有 13.1 顆（實際 27），多分一點給總數 27.8 的 EEPAS，可以修正總數。**先決定混合的是形狀還是率，權重才有意義。**
%! eq(D['learning']['T']['ETAS'],13.1,1) and eq(D['learning']['T']['EEPAS'],27.8,1) and D['learning']['N']==27

## 11.5 測試期的成績，以及它從哪裡來

| 每顆的增益 | 學習期 | 測試期 |
|---|---|---|
| 混合（0.77）對 EEPAS | 0.45 | 0.42 |
| 混合（0.77）對 ETAS | 0.07 | 0.06 |
| 等權重對 EEPAS | 0.40 | 0.39 |
| 等權重對 ETAS | 0.02 | 0.04 |

%! (lambda g: all(eq(g[p][k],v,2) for p,k,v in [('learning','vsE',.45),('testing','vsE',.42),('learning','vsT',.07),('testing','vsT',.06),('learning','eqE',.40),('testing','eqE',.39),('learning','eqT',.02),('testing','eqT',.04)]))(D['weight']['gain'])

兩段時期的數字很接近，這是混合最吸引人的地方：表現穩定。連最懶的等權重，在兩段時期都同時勝過兩個成分。

增益從哪裡來？把它拆成總數與形狀（第 10 頁 10.10 節）。對 EEPAS，形狀貢獻 +0.66，總數貢獻 −0.25：混合把率放到更對的地方，代價是總數更低。對 ETAS，方向相反，總數貢獻 +0.13，形狀貢獻 −0.07。也就是說，混合勝過本站的 ETAS，主要是因為補足了 ETAS 少算的顆數。本站的 ETAS 只含**第一代近似**，這是總數偏低的一個原因；改用包含全部世代的版本，這部分的優勢可能縮小，要重算才知道。
%! (lambda s: eq(s['EEPAS'][1],.66,2) and eq(s['EEPAS'][0],-.25,2) and eq(s['ETAS'][0],.13,2) and eq(s['ETAS'][1],-.07,2))(D['weight']['split'])

這個拆解是必要的習慣。看到混合贏了，先問它修正的是總數還是位置；修正總數有更直接的辦法。

以序列為單位重抽，測試期增益的 95% 區間是：對 EEPAS −0.31 到 1.03，對 ETAS −0.07 到 0.27。十個序列還不足以確認。這裡重抽時，兩個模型的總數差保持不變；若讓它隨抽到的顆數縮放，區間會更寬，結論不變。{doc}`第 10 頁 <p10_testing>` 10.21 節用每日更新、M≥4.0、276 顆目標再做一次，權重是 ETAS 0.905、EEPAS 0.095；混合對 ETAS 是 −0.02，看不出差別，對 EEPAS 則是 +2.18。
%! (lambda w: eq(w['test_ci_vsE'][0],-.31,2) and eq(w['test_ci_vsE'][1],1.03,2) and eq(w['test_ci_vsT'][0],-.07,2) and eq(w['test_ci_vsT'][1],.27,2))(D['weight']) and eq(D['home']['final']['C']['4.0']['I'],-.02,2) and eq(D['home']['final']['C2']['EEPAS']['4.0']['I'],2.18,2) and np.round(D['home']['holdout']['weights'],3).tolist()==[.905,.095,.0]

把兩次實驗放在一起，看到的現象很實用：**混合的成績都接近最好的成分，並且遠高於較差的成分。** 你事前不知道哪個成分會是較差的那個，這正是混合的價值。這是義大利這兩次實驗的觀察，換一組成分要重新檢查。Herrmann 與 Marzocchi（2023）用義大利作業系統的資料得到相同的看法。

### 逐顆看：誰受惠

```{pycell}
z = np.array(D['weight']['per_event']); s = np.array(D['testing']['seq']); big = [np.bincount(s).argsort()[::-1][i] for i in (0, 1)]
c = [QUAKE_COLOR if v == big[0] else PALETTE[1] if v == big[1] else '#a9b7bd' for v in s]
fig = go.Figure(go.Bar(x=np.arange(1, len(z)+1), y=z, marker_color=c, hovertext=D['testing']['day']))
fig.add_hline(y=np.log(1-D['weight']['hat']), line_dash='dot', line_color=GRAY, annotation_text='理論下限 ln 0.23', annotation_position='bottom right')
fig.update_xaxes(title_text='目標地震（依時間）'); fig.update_yaxes(title_text='混合對 EEPAS 的對數率比')
apply_layout(fig, title='小賠多次，大賺幾次（紅：義大利中部；橘：Emilia）', height=380, showlegend=False); fig
```

混合對 EEPAS 有 16 顆是負的，最多賠 0.96；9 顆是正的，最多賺 2.38。下限 $\ln(1-0.769)=-1.47$ 保證不會更糟。賺的多半是 2016–17 年序列中已經被前一窗地震照亮的格子。
%! (lambda z: (z<0).sum()==16 and (z>0).sum()==9 and eq(z.min(),-.96,2) and eq(z.max(),2.38,2))(np.array(D['weight']['per_event'])) and eq(np.log(1-.769),-1.47,2)

## 11.6 權重有多不確定

27 顆學習期目標能把權重估多準？三個答案。

| 方法 | ETAS 權重的範圍 |
|---|---|
| 剖面概似（下降 1.92，近似 95%） | 0.45–0.9995 |
| 以 13 個序列為單位的 bootstrap（95%） | 0.38–1.00 |
| 逐一去掉一個序列（敏感度，不是信賴區間） | 0.71–0.94 |

%! (lambda w: eq(w['prof'][0],.45,2) and w['prof'][1]>.995 and eq(w['boot'][0],.38,2) and w['boot'][2]==1.0 and min(w['loo'])==.71 and eq(max(w['loo']),.94,2))(D['weight']) and D['learning']['n_seq']==13

最佳估計偏向 ETAS，但前兩種區間都容許等權重；純 ETAS 則剛好在剖面區間的邊上（概似下降 1.93，門檻是 1.92）。逐一去掉序列時，點估計在 0.71 到 0.94 之間移動，沒有哪個序列單獨決定答案。要幾顆才夠？取本頁這兩張形狀圖，以「真相就是各半」獨立抽出合成目標再估回來，25 顆時 95% 範圍是 0 到 1，等於沒有資訊；100 顆是 0.25–0.74；400 顆是 0.40–0.61；1,600 顆是 0.44–0.56。真實地震會成群，需要的顆數更多；兩個成分越相像，也需要越多。
%! D['wsize']['25'][0]==0 and D['wsize']['25'][2]==1 and D['wsize']['100'][::2]==[.25,.74] and D['wsize']['400'][::2]==[.40,.61] and D['wsize']['1600'][::2]==[.44,.56]

這裡有三個常用的對策。

**用較小的地震學權重。** 目標是 M≥5，權重可以由 M≥4 的地震估計，樣本多出十倍。Herrmann 與 Marzocchi（2023）預報 $M_L\geq3.95$，但用 $M_L\geq2.95$ 學權重，混合對最佳單一模型的增益由不顯著變成每顆 $0.050\pm0.019$。前提是兩種規模的最佳權重相近，這需要檢查。

**向等權重收縮。** 樣本少時，等權重常常不輸給估計出來的權重。本頁的測試期就是如此：0.39 對 0.42。

**設定下限。** 每個成分至少給 0.05，均勻率給 0.01，其餘 $0.99-0.05K_m$ 依估計出來的權重分配，總和仍是 1。這就是 11.1 節的保險。

## 11.7 三種定權重的方法

權重可以有不同的意思，混用會出問題。

**貝氏模型平均**（Bayesian model averaging，BMA）把 $\pi_k$ 當成「模型 $k$ 是真相」的機率，正比於先驗乘以邊際概似，也就是把參數的不確定性積分掉的概似。這裡簡化成參數固定、先驗相等，用 $e^{\ell_k}$ 代替。學習期 ETAS 的對數分數比 EEPAS 高 10.29，所以 EEPAS 的權重是 $1/(1+e^{10.29})=0.000034$。只要有一個模型的預報確實比較好，樣本增加時 BMA 的權重就會集中到它身上。它回答「哪個是真的」，而這裡沒有一個是真的。
%! eq(D['bma']['diff'],10.29,2) and eq(D['bma']['pE'],.000034,6)

**分數平均**（score model averaging，SMA）依各模型**自己的**表現給權重，例如義大利作業系統用的規則：與各模型 Poisson 對數分數的大小成反比，再縮放到總和為 1。它通常比 BMA 溫和，但兩個幾乎相同的模型會各拿一份，等於重複計算。

**最大化混合的分數**，也就是本頁的做法，直接問「怎麼加，整體最好」。兩個相同的模型只會合計拿到一份；一個單獨表現普通、但補上缺口的模型，也能拿到權重。

| 方法 | 權重的意思 | 樣本增加時 |
|---|---|---|
| BMA | 模型為真的機率 | 集中到一個 |
| SMA | 個別成績 | 依成績分配，重複者占便宜 |
| 最佳化混合 | 對整體的貢獻 | 收斂到最佳組合 |

Herrmann 與 Marzocchi（2023）在義大利比較了 SMA 與一種以整體表現定權重的方法，後者每顆多 $0.064\pm0.017$（95% 區間）。他們的權重由邏輯迴歸的係數轉換而來，和本頁直接最大化 Poisson 分數不完全相同。

### 他們怎麼做：把估權重變成邏輯迴歸

他們的資料有 6,227 個重疊的預報窗、8,993 格，相乘約 5,600 萬個樣本，99.994% 沒有地震。直接做 EM 不方便，於是改問「這一格有沒有地震」：

$$
\ln\frac{p_j}{1-p_j}=\beta_0+\sum_k\beta_k\ln\Lambda_{k,j}.
$$

自變數是各模型率的對數，所以在勝算 $p/(1-p)$ 的尺度上，這是各模型率的乘冪相乘；機率很小時，勝算與機率幾乎相等。任何統計軟體都能估 $\beta_k$，沒有地震的格子還能抽一成來用，再校正截距。

直接拿這條迴歸當預報，成績反而比 SMA 差。原因在截距 $\beta_0$：它記住了過去的模型整體偏高或偏低，序列一來就失準。他們的解法是丟掉截距，只保留 $\beta_k$，取 $w_k=\max(e^{\beta_k}-1,0)$，除以總和後當作權重，再回去做**加法**混合。這是很好的一課：估計時用方便的形式，預報時用穩健的形式。

### 權重該不該隨時間改變

他們也試過只用最近一年的資料估權重，對 SMA 的增益由 0.064 變成 0.078，兩者的誤差範圍重疊。「遺忘」讓權重跟得上序列，代價是樣本更少、多一個窗長要選。先用固定權重當基準，證明固定的不夠好，再讓它變動。

### 成分之間的分歧也是資訊

混合只留下平均值，成分之間差多少同樣值得報告。ETAS 與 EEPAS 十年地圖的逐格比值（總數相同時），中央九成落在 0.43 到 3.54 倍之間。分歧大的格子，表示答案取決於相信哪個機制，這屬於**知識不確定性**（epistemic uncertainty），再多模擬幾次也不會縮小。危害分析慣用邏輯樹（每種假設當一個分支，各給一個權重）把這些分支分開保留，道理相同。
%! '0.43–3.54' in out('p11_check') and abs(6227*8993/56e6-1)<.01

## 11.8 乘法混合：能外推，也更危險

加法只能在成分之間內插。乘法可以走到外面。最簡單的形式是**加權幾何平均**（log-linear pool）：

$$
q^{\rm mult}_b=\frac{q_{A,b}^{\,\theta}\;q_{B,b}^{\,1-\theta}}
{\sum_{b'}q_{A,b'}^{\,\theta}\;q_{B,b'}^{\,1-\theta}} .
$$

$q$ 是縮放到總和為 1 的形狀，每一箱都要大於零；總數另外指定。$\theta=0$ 是 B，$\theta=1$ 是 A，$\theta>1$ 會把 A 與 B 的差異**放大**。Rhoades 等（2014）的乘法 hybrid 更有彈性：以一個模型為基準，其他模型轉成乘數，

$$
\lambda_H(j,k)=\lambda_1(j,k)\exp\Bigl[a+\sum_{i\geq2}b_i\bigl\{\ln(1+\lambda_i(j))\bigr\}^{c_i}\Bigr].
$$

其中 $b_i\geq0$、$c_i>0$，$\lambda_i(j)$ 是模型 $i$ 在第 $j$ 格的總率，只用到「哪一格比較高」，所以成分不必是預報模型，應變率圖、斷層滑移率都可以放進來。這是它最大的長處。加州的結果很漂亮：以平滑地震圖為基準，最佳三模型乘法 hybrid 每顆多 $0.35\pm0.17$（已扣除參數個數的懲罰，$\pm$ 是標準誤）；最佳的兩模型乘法組合，總對數概似增加 11.4，而把全部候選模型放進來最佳化的加法組合只增加 4.8。

```{pycell}
M_ = D['mult']; fig = make_subplots(1, 2, subplot_titles=('加法：權重 π', '乘法：指數 θ'), shared_yaxes=True, horizontal_spacing=.05)
for c, (x, s) in enumerate(((W, '_add'), (M_['theta'], '')), 1):
    for p, lab, col, dash in (('learning', '學習期', ACCENT, 'solid'), ('testing', '測試期', PALETTE[1], 'dash')): fig.add_scatter(x=x, y=M_[p+s], name=lab, line=dict(color=col, dash=dash), showlegend=c == 1, row=1, col=c)
fig.add_vline(x=M_['pick']['w'], line_dash='dot', line_color=GRAY, row=1, col=1); fig.add_vline(x=M_['pick']['theta'], line_dash='dot', line_color=GRAY, row=1, col=2)
fig.update_yaxes(title_text='每顆相對 EEPAS 的形狀增益', col=1); apply_layout(fig, title='ETAS 與 EEPAS 的兩種混合（只比形狀）', height=400, legend=dict(orientation='h', y=-.2)); fig
```

義大利的例子裡，學習期選出 $\theta=1.15$，測試期每顆比 EEPAS 多 0.73（只比形狀，總數縮放到相同）；加法選出 $\pi=0.90$，測試期 0.72。兩者打平，也都和單獨的 ETAS 相同（0.73）。
%! (lambda p: eq(p['theta'],1.15,2) and eq(p['test'],.73,2) and p['w']==.9 and eq(p['test_add'],.72,2))(D['mult']['pick']) and eq(D['shape']['test']['ETAS']-D['shape']['test']['EEPAS'],.73,2)

```{admonition} 進階：常數 a 決定總顆數
:class: dropdown
把 $a$ 拿掉，先算乘完之後的總數 $Z=\sum_{j,k}\lambda_1(j,k)\exp[\sum_{i\ge2} b_i\{\ln(1+\lambda_i(j))\}^{c_i}]$。

- 想固定總數為 $N_*$，就取 $a=\ln(N_*/Z)$。
- 讓 $a$ 自由，用 Poisson 概似估計，對 $a$ 微分得 $N_{\rm learn}-e^{a}Z=0$，總數會自動等於學習期的實際顆數。

三格的例子：基準 $(2,3,5)$，乘數 $(1,2,3)$，乘完是 $(2,6,15)$，總數由 10 變 23。要維持 10 顆，全部乘上 $10/23$，得到 $(0.87,2.61,6.52)$。

兩個限制也由式子看得出來。基準給零的格子，乘多少還是零。輔助圖帶有單位時（例如應變率），換單位會改變 $\ln(1+\lambda_i)$，所以要先固定單位再估參數。
```
%! 2+6+15==23 and eq(20/23,.87,2) and eq(60/23,2.61,2) and eq(150/23,6.52,2)

### 一個從興奮到冷靜的故事

Rhoades 等（2014）的 16 個乘法 hybrid，5 個用全加州的 31 顆地震調整，11 個用南加州的 22 顆，回溯時都勝過基準。它們被送進前瞻測試。十年後，Bayona 等（2022）用 40 顆新地震評分：以 BIRD、PI、SHEN（三張輔助地圖的代號）為乘數的三個代表，對原本的基準是 −0.42、−0.71、−0.68，**符號全部翻轉**，沒有一個顯著較好。

作者列出的可能原因包括參數隨時間改變、測試期缺少發生在大斷層上的地震，以及個別成分的預報能力下降。數學上還有兩個弱點值得記住：乘法會把某些格子壓到所有成分之下，地震一旦落在那裡，扣分沒有下限；二、三十顆地震也很難決定那些乘數。加法對第一點有天然的防護。

| | 加法 | 乘法 |
|---|---|---|
| 每格的率 | 在成分之間 | 可以更高或更低 |
| 單顆地震的對數率 | 最多比成分 $k$ 少 $-\ln\pi_k$ | 沒有下限 |
| 能放進來的資訊 | 完整的預報 | 任何格點圖 |
| 適合 | 成分說的是同一類事 | 成分帶來獨立的資訊 |
| 需要的目標數 | 較少 | 較多 |

這個故事也說明前瞻測試的價值。沒有那十年，乘法 hybrid 會被當成定論寫進教科書。

## 11.9 做一個混合模型的完整流程

1. **列出成分，並說明為什麼互補。** 用第 9 頁的反應函數圖確認它們在時間、規模或空間上真的不同。
2. **對齊。** 窗、格箱、單位、發報時刻、資料延遲、是否含後代。
3. **決定混合率還是形狀。** 混合率時，權重同時負責修正總數。
4. **切資料。** 成分參數、權重、最終評估，各用一段。成分已經用過的資料再拿來估權重，會偏袒擬合得最用力的成分。
5. **估權重**，所有成分都從正的權重開始。
6. **用 KKT 條件檢查**（11.3 節）：以最佳混合為基準，零權重成分的平均率比都不超過 1，才算完成。不要先拿單一模型當基準剔除成分，那可能刪掉混合之後才顯出價值的模型。接著以序列為單位估不確定性，和等權重比較。
7. **加上下限**，寫下權重，不再更動。
8. **評分**：對每個成分、對等權重、對參考模型，逐窗計算，再拆成總數與形狀。

第 4 步在本頁有一個弱點：ETAS 與 EEPAS 的參數和權重都來自 1990–2011 年。第 10 頁 10.21 節的實驗把兩者分開，成分用 1990–2003 年，權重用 2004–2011 年。

## 11.10 從預報到地動危害

一般人關心的不是震源，而是腳下會搖多大。**機率式地震危害分析**（probabilistic seismic hazard analysis，PSHA）把預報的率和地動分布合起來。把每個震源、每個規模的率乘上「在這個場址造成地動超過 $a$ 的機率」，再加總：

$$
\Lambda_{a}=\sum_j\sum_k\Lambda_{jk}\;P\bigl(Y>a\mid m_k,r_j\bigr),\qquad
P(\text{exceed})=1-e^{-\Lambda_a} .
$$

$\Lambda_a$ 是這個窗內超越 $a$ 的期望次數，$Y$ 是場址的地動，$r_j$ 是距離。右式假設超越次數是 Poisson。ETAS 的次數更分散，嚴格的做法是逐份模擬目錄判斷有沒有超越，再取平均；這裡用固定窗內率的 Poisson 近似。條件機率來自**地動預估式**（ground-motion model，GMM），通常假設 $\ln Y$ 是常態分布。左邊的 $\Lambda_{jk}$ 就是前十頁一直在算的東西，所以**任何一份格箱預報，都可以接上期望超越次數的計算**，換一個模型只要換一個陣列。

### 手算一個場址

地動用最大地動加速度（peak ground acceleration，PGA）表示，單位 $g$ 是重力加速度。

取 2016 年 9 月 30 日發報、Amatrice 所在格的三個月預報。這是該窗 ETAS 率最高的一格，四個模型的差距在這裡特別大，不代表一般場址。場址距離 20 公里。教學用的合成地動式是

$$
\ln Y_{\rm med}=-4+m-1.3\ln(r+10),\qquad \sigma=0.65 .
$$

$m=6.05$ 時，$-4+6.05-1.3\ln30=-2.372$，中位數 $e^{-2.372}=0.093\,g$。超過 $0.1\,g$ 的標準分數是 $(\ln0.1+2.372)/0.65=0.106$，機率 0.458。$m=5.05$ 時中位數只有 $0.034\,g$，機率 0.050。小地震雖然不太會搖到這個程度，但依 Gutenberg–Richter 律數量約是十二倍，仍占不少危害。
%! eq(-4+6.05-1.3*np.log(30),-2.372,3) and eq(np.exp(-2.372),.093,3) and eq(D['hazard']['med5'],.034,3) and eq(norm.sf((np.log(.1)+4-6.05+1.3*np.log(30))/.65),.458,3) and eq(norm.sf((np.log(.1)+4-5.05+1.3*np.log(30))/.65),.050,3) and abs(10**1.084-12)<.2

把 25 個規模箱加起來，ETAS 的三個月超越機率是 1.15%，EEPAS 0.12%，PPE 0.10%，SUP 0.03%。

@tabs 期望數→搖動→行動=p11_hazard

%! '0.01149' in out('p11_hazard') and '0.00123' in out('p11_hazard') and '0.00095' in out('p11_hazard') and '0.00028' in out('p11_hazard')

```{pycell}
H = D['hazard']; fig = go.Figure()
for m in ('ETAS', 'EEPAS', 'PPE', 'SUP'): fig.add_scatter(x=H['a'], y=-np.expm1(-np.array(H[m])), name=m, line=dict(color=COL[m]))
fig.update_xaxes(type='log', title_text='PGA 門檻（g）', tickvals=[.01, .03, .1, .3, 1]); fig.update_yaxes(type='log', title_text='三個月內超越機率', exponentformat='power')
apply_layout(fig, title='同一個場址，換四個預報（合成地動式，示意）', height=410, legend=dict(orientation='h', y=-.22)); fig
```

### 反聚合：哪種地震在主導

把 $\Lambda_a$ 拆回各規模的貢獻，稱為**反聚合**（deaggregation）。下表是 ETAS，它的規模分布是截到 7.5 的 Gutenberg–Richter。

| PGA 門檻 | M5.0–5.5 | M5.5–6.5 | M6.5–7.5 | 平均規模 |
|---|---|---|---|---|
| 0.05 g | 56% | 40% | 5% | 5.55 |
| 0.10 g | 36% | 53% | 11% | 5.78 |
| 0.30 g | 7% | 46% | 47% | 6.42 |

%! all(s in out('p11_check') for s in ('占 56%，M5.5–6.5 占 40%，M6.5–7.5 占 5%，平均規模 5.55','占 36%，M5.5–6.5 占 53%，M6.5–7.5 占 11%，平均規模 5.78','占 7%，M5.5–6.5 占 46%，M6.5–7.5 占 47%，平均規模 6.42'))

門檻越高，越由大地震決定。這告訴預報者該把力氣放在哪裡：想改善輕微搖動的預報，重點是 M5 的位置與數量；想改善強烈搖動，重點是規模分布的尾巴。EEPAS 是四個模型中唯一會改變規模分布的。在這個時刻，它預期的較大地震比較少：同樣是 0.30 g，M6.5–7.5 在 EEPAS 只占 20%，平均規模 6.07。上圖右側 EEPAS 與 PPE 的交叉就是這個原因。
%! any(l.startswith('EEPAS PGA>0.30') and 'M6.5–7.5 占 20%，平均規模 6.07' in l for l in out('p11_check').splitlines())

圖中只算一個震源格，也用了合成的地動式，不能當成義大利的危害評估。真正的計算要加總所有震源、處理破裂尺寸與場址條件，建議使用 [OpenQuake](https://github.com/gem/oq-engine)。長期危害常寫成年超越率 $\nu_a$，$\Delta t$ 年的期望次數是 $\nu_a\Delta t$。只有當這個**累積**次數遠小於 1，它才約等於機率：年率 0.01 看起來很小，五十年累積 0.5，機率是 $1-e^{-0.5}=0.39$。短期危害變化快，窗長要寫清楚。
%! eq(1-np.exp(-.5),.39,2)

等待時間分布與全機率積分的推導在{doc}`附錄 C <appendix_f_hazard>`。

```{admonition} 兩個都叫 hazard
:class: term-card
**地動危害**（seismic hazard）是某場址地動超過門檻的率或機率。**危害函數**（hazard function，$h(t)=f(t)/S(t)$）是等到 $t$ 還沒發生時的瞬時率。兩者的定義、條件與預測的對象都不同。**風險**（risk）再乘上建築的脆弱度與暴露量。
```

## 11.11 從機率到行動：成本與損失

預報有沒有用，要看它能不能改變決定。最簡單的模型只有兩個數字：採取行動的成本 $C_a$，以及沒有行動而地震發生時多出的損失 $L$。行動的期望代價是 $C_a$，不行動是 $PL$，所以

$$
\text{act}\iff P>\frac{C_a}{L} .
$$

門檻是成本與損失的比，和機率絕對值的大小無關。檢查瓦斯與通道的成本很低，比值可能是 0.001；疏散一座城市的比值可能是 0.3。例如 6.8% 的機率（下面 ETAS 的例子），足以支持前者，不足以支持後者。

用上面的例子，若某項準備措施針對的是「這一格發生 M≥5 地震」，比值是 0.02，ETAS 的三個月機率 6.8% 會建議行動，EEPAS 的 0.8%、PPE 的 0.6%、SUP 的 0.17% 都不會。**換一個模型，決定就不同。** 事件的定義也會改變決定：若措施針對的是「場址 PGA 超過 0.1 g」，ETAS 的機率是 1.15%，低於 2%，四個模型都不建議行動。先說清楚要防的是哪一件事，再談機率。
%! '0.0678' in out('p11_hazard') and '0.0081' in out('p11_hazard') and '0.0058' in out('p11_hazard') and '0.0017' in out('p11_hazard')

所以只報「機率增益 40 倍」是不夠的，還要給絕對機率、時段、區域，以及對照的平時機率。給公眾的說法可以是：「未來三個月，這一帶發生規模 5 以上地震的機率約 7%，平時約 0.2%；也就是有九成以上的機會不會發生。」各國作業系統怎麼選擇用語，見 Mizrahi 等（2024）的回顧。
%! 38<.0678/.0017<42

```{admonition} 進階：預報值多少錢——相對經濟價值
:class: dropdown
令 $\alpha=C_a/L$，介於 0 和 1 之間。所有預報中，事件發生的比例是 $s$，發出警報的比例是 $\tau$；在真的發生的那些次數裡，沒發警報的比例是 $\nu$。假設行動能完全避免損失，每次的平均支出除以 $L$：

- 照預報行動：$e_f=\alpha\tau+s\nu$
- 沒有預報，只能永遠行動或永遠不行動：$e_c=\min(\alpha,s)$
- 完美預報：$e_p=\alpha s$

**相對經濟價值** $V=(e_c-e_f)/(e_c-e_p)$ 說明預報補上了多少差距，1 是完美，0 是和沒有預報一樣，負值表示不如不用。例如 $\alpha=0.02$、$s=0.01$、$\tau=0.05$、$\nu=0.4$，得 $e_f=0.005$、$e_c=0.01$、$e_p=0.0002$，$V=0.51$。

同一份預報，對成本比不同的使用者價值不同，所以要畫成 $V$ 對 $\alpha$ 的曲線，不能只報一個數字。
```
%! eq(.02*.05+.01*.4,.005,4) and eq((.01-.005)/(.01-.0002),.51,2)

## 11.12 讀一篇模型比較論文

以 Biondini 等（2023）的圖 8 為例，示範怎麼把別人的結果接到自己的研究。

[![Biondini 2023 圖 8：五種預報窗長下各模型相對 SUP 的每活動箱資訊增益與信賴區間](_static/reading/biondini2023_fig8.png)](_static/reading/biondini2023_fig8.png)

*圖：Biondini、Rhoades 與 Gasperini（2023），Fig. 8，[原論文](https://doi.org/10.1093/gji/ggad123)。黑線為 95%，灰線為 97.5% 信賴區間。點圖可放大。*

**先讀設定。** 誰當參考？SUP。用什麼分數？每**活動箱**的資訊增益（IGPA），一箱裡有兩顆也只算一次，所以不能和本站的每顆增益直接相減。目標有幾顆？27 顆，只取主震時 9 顆。

**再讀趨勢。** 由左到右窗長從三個月到十年。三個月時 ETAS 最高；窗長拉長，EEPAS 逐漸領先。這與第 9 頁的反應函數預測一致，表示機制說得通。

**然後讀區間。** 圖上的區間都是對 SUP 的。兩個 EEPAS 版本在五種窗長的區間下界都高於零，所以對 SUP 的優勢很清楚。但兩個模型各自對 SUP 的區間，不能直接回答「EEPAS 是否顯著勝過 ETAS」，那需要兩者配對相減。論文的文字指出，EEPAS 作為最佳模型的優勢，在主震加餘震的目標下只有五年與十年窗才顯著；只取主震時（論文圖 13）任何窗長都不顯著。

**最後讀條件。** 177 格的選法用到 2021 年以前的資訊；ETAS 每窗只發報一次；目標集中在兩個序列。這些條件沒有推翻結論，但決定了它能推廣到哪裡。

| 讀到的 | 可以接著做的 |
|---|---|
| ETAS 在三個月窗領先 | 更新頻率再高，領先多少？ |
| EEPAS 在長窗領先 | 目標規模改變時，交叉點移到哪裡？ |
| 只有 27 顆目標 | 併入其他地區，效果能否確認？ |
| 兩者主場不同 | 混合在哪個窗長最有用？ |

一篇論文的限制，常常就是下一篇論文的題目。

## 11.13 研究入口一：EEPAS 與 Ψ

**現在知道什麼。** 三條尺度關係在多個地區重現；EEPAS 在紐西蘭、加州、日本、義大利的長窗或較大目標上勝過 PPE。**還不知道什麼。** 前兆的物理成因；參數能不能依地區的應變率調整；前兆與觸發怎麼放進同一個模型。

### 閱讀順序

1. Rhoades、Rastin 與 Christophersen（2022）的二十年回顧：先知道整個故事。
2. Rhoades 與 Evison（2004）：模型怎麼從尺度關係推出來。
3. Biondini 等（2023）附錄 A：公式最完整，可以逐式對照程式。
4. Christophersen 等（2024）：自動辨識 Ψ，以及多重辨識的統計問題。
5. Rastin 等（2021）：時間與面積的互換，目前最活躍的方向之一。

### 公式與程式的對照

[PyEEPAS](https://github.com/phonchi/EEPAS/tree/3bc8b258bd71efe6a648bbf7a3008c3d76f89ee9) 固定在 commit `3bc8b258`。

| 公式 | 檔案與函式 |
|---|---|
| PPE 的 $a,d,s$ 估計 | `ppe_learning.py`：`ppe_learning_fast` |
| EEPAS 的概似與三個核 | `eepas_likelihood.py`：`compute_eepas_contributions_inner` |
| 分階段最佳化 | `eepas_learning_auto_boundary.py` |
| 事件權重 | `calculate_earthquake_weights.py` |
| 空間標準差 $\sigma_A10^{b_Am/2}$ | `eepas_make_forecast.py`：`spatial_sigma` |
| 時間完整度補償 | `utils/time_compensation.py` |

最後兩列請特別留意版本。這個 commit 修正了預報端的空間標準差，它還沒有併入主分支；使用較早版本做出的預報需要重新產生。

### 最小可重現流程

```bash
git clone https://github.com/phonchi/EEPAS && cd EEPAS
git checkout 3bc8b258
C=config_italy_reproduce.json
python3 ppe_learning.py --config $C
python3 fit_aftershock_params.py --config $C --ppe-ref-mag mT --target-mag mT
python3 eepas_learning_auto_boundary.py --config $C --three-stage --ppe-ref-mag mT --max-rounds 1
python3 ppe_make_forecast.py --config $C --ppe-ref-mag mT
python3 eepas_make_forecast.py --config $C --ppe-ref-mag mT
```

先核對期望總數與本站第 8 頁的數字，再改設定。

### 可以做的題目

- **EEPAS 的主場在哪裡。** 固定其他設定，把目標門檻由 4.0 逐步升到 5.5，在事件較多的地區測量對 PPE 的增益。預測寫在前面：增益應隨規模上升。第 10 頁 10.21 節在義大利 M≥4.0 沒有看到優勢，日本的 M5 以上卻有 2.77 倍，這個題目直接連接兩者。
- **目標混有餘震時怎麼辦。** 比較 EAS、只取序列第一顆、除叢後的目標，檢查參數是否停在邊界。
- **多重辨識的階層模型。** 把主震內與主震間的變異分開，尺度關係的不確定性再傳進 EEPAS。
- **目錄長度補償。** 逐步截短一份長目錄，檢查時間完整度修正能不能把總數補回來。

台灣的在地化工作正在進行中，這裡不報告結果。本站第二部（台灣地球物理觀測）整理的觀測資料與目錄品質，是參與之前需要的背景。

## 11.14 研究入口二：ETAS 與短期預報

**現在知道什麼。** 觸發是短期可預報性的主要來源，每日更新的 ETAS 有穩定的優勢。**還不知道什麼。** 個別序列的產能為何差這麼多；大震後漏記的地震怎麼處理最好；背景隨時間改變時怎麼和觸發分開。

### 閱讀順序

1. Ogata（1999）的回顧：點過程與殘差分析。
2. Ogata 與 Zhuang（2006）：時空核的形式。
3. Veen 與 Schoenberg（2008）：為什麼直接最大化不穩定，EM 怎麼解決。
4. Mancini 與 Marzocchi（2023）的 simplETAS：少估參數的理由。
5. Mizrahi 等（2024）：作業系統實際怎麼做。

### 公式與程式的對照

[lmizrahi/etas](https://github.com/lmizrahi/etas/tree/a644aae6c52070a3d5ee3f3e39ffea6262d7caa6) 固定在 commit `a644aae`。

| 公式 | 檔案與函式 |
|---|---|
| 觸發核 | `etas/inversion.py`：`triggering_kernel` |
| 分支比 | `etas/inversion.py`：`branching_ratio` |
| EM 反演 | `etas/inversion.py`：`ETASParameterCalculation` |
| 後代模擬 | `etas/simulation.py`：`generate_aftershocks` |
| 延續目錄的預報 | `etas/simulation.py`：`simulate_catalog_continuation` |
| $M_c$ 估計 | `etas/mc_b_est.py`：`estimate_mc` |

最小流程是依序執行 `runnable_code/` 的 `estimate_mc.py`、`invert_etas.py`、`simulate_catalog_continuation.py`，設定檔在 `config/`。先用內附的範例，再換成自己的目錄。參數的換算見第 6 頁 6.3 節。

### 可以做的題目

- **更新頻率值多少。** 同一批目標、同一個模型，每小時、每天、每週、每季各發報一次，測量增益的曲線。第 9 頁 9.9 節已經算出理論上錯過的後代比例，可以直接和實測比較。這是最推薦的起點：問題清楚，工具齊全，結果不論正負都有用。
- **序列產能的階層模型。** 讓每個序列有自己的產能，由全體的分布收縮。第 7 頁 7.16 節試過兩種簡單的作法，驗證期有效，最終期失效；更好的先驗可能是解答。
- **偵測率與 ETAS 一起估。** 大震後的 $M_c(t)$ 不先固定，和參數一起估計。
- **有限震源的核。** M6 以上改用沿斷層的核，檢查第一天地圖的分數。
- **殘差的 bootstrap。** 把參數估計的不確定性算進時間變換殘差的檢定。

## 11.15 研究入口三：組合與檢驗

**現在知道什麼。** 在義大利與紐西蘭的例子裡，加法混合表現穩定；依整體表現定權重，比依個別表現好；叢集讓標準檢驗失準。**還不知道什麼。** 目標很少時怎麼可靠地比較；權重該不該隨時間改變；乘法什麼時候值得冒險。

### 閱讀順序

1. Rhoades 等（2011）：T 檢定與資訊增益。
2. Serafini 等（2022）：為什麼要用適當評分。
3. Rhoades 與 Gerstenberger（2009）：短期與長期模型的加法混合。
4. Rhoades 等（2014），接著讀 Bayona 等（2022）：乘法混合的提出與前瞻檢驗，一定要兩篇連著讀。
5. Herrmann 與 Marzocchi（2023）：權重怎麼定。

程式從 [pyCSEP](https://docs.cseptesting.org/) 開始，第 10 頁的 `_code` 範例可以直接改。

### 可以做的題目

- **以序列為單位的檢定，需要多少序列。** 用 ETAS 模擬真實的叢集，比較群聚 t、bootstrap、符號翻轉的誤判率與功效。第 10 頁 10.14 節的合成例子可以當起點。
- **隨情境改變的權重。** 平靜期偏向 EEPAS，序列期間偏向 ETAS。規則要先寫下來，例如以 ETAS 近期的率決定。
- **不同規模各有權重。** 目標規模越大，EEPAS 的權重是不是越高？Rhoades 與 Gerstenberger（2009）試過讓權重隨規模改變，沒有明顯改善，但他們的樣本不大。
- **把觀測量放進乘法混合。** 應變率、地下水、地磁異常都可以是乘數。第二部說明一個觀測量要先通過哪些檢查，才值得放進來。

## 11.16 一個研究計畫的骨架

三條線的題目，都可以用同一張表起草。以「更新頻率值多少」為例：

| 欄位 | 內容 |
|---|---|
| 問題 | 發報間隔由 91 天縮到 1 天，ETAS 對平滑地震圖的每顆增益增加多少？ |
| 事前的預測 | 直接後代的可見比例由 28% 升到 60%，增益應明顯上升，且多半來自大序列 |
| 資料切分 | 參數 1990–2003，驗證 2004–2011，最終 2012–2021 |
| 主要指標 | M≥4.0 的每顆增益差。季發報版也換算到同一組逐日格箱，兩者逐日計分後再按曆季彙整配對 |
| 不確定性 | 以曆季為區塊；另報告以序列為單位、去掉最大序列 |
| 判準 | 兩段同號，最終期區間不含 0 |
| 什麼結果會推翻想法 | 去掉最大序列後增益消失 |
| 計算量 | 三千多次發報，每次對數千來源乘上空間矩陣，單機可行 |

寫完這張表就存檔、記下日期，然後才跑程式。第 10 頁的主場實驗就是這樣做的，它的規格檔、修訂紀錄與全部結果都留著，包括三個沒有過關的比較。

**怎麼回報結果。** 正面結果要說清楚條件，也要說清楚強度：「在 A 條件下，X 比 Y 好 Z，兩段時期一致」。沒有過關的結果，說明排除了什麼、功效多少。兩種都是貢獻。最常見的損失，是只留下圖而沒有留下設定，半年後連自己都無法重做。

## 11.17 工具地圖

這份表依工作流程排列，完整清單見 [Awesome earthquake predictions](https://github.com/phonchi/Awesome-earthquake-predictions)。

| 階段 | 工具 | 用途 |
|---|---|---|
| 波形到目錄 | SeisBench、PhaseNet、GaMMA、[QuakeFlow](https://github.com/AI4EPS/QuakeFlow) | 挑波、關聯、整合流程 |
| 目錄統計 | [SeismoStats](https://github.com/swiss-seismological-service/SeismoStats) | $b$ 值、$M_c$ |
| 觸發模型 | [etas](https://github.com/lmizrahi/etas)、[simplETAS](https://github.com/smancini2/simplETAS) | 反演、模擬 |
| 神經點過程 | [RECAST](https://github.com/keliankaz/recast)、[DeepSTPP](https://github.com/Rose-STL-Lab/DeepSTPP) | 以神經網路學觸發規則 |
| 中長期模型 | [PyEEPAS](https://github.com/phonchi/EEPAS) | PPE、EEPAS |
| 檢驗 | [pyCSEP](https://github.com/SCECCode/pycsep) | 一致性與比較 |
| 危害 | [OpenQuake](https://github.com/gem/oq-engine)、[OpenSHA](https://github.com/opensha/opensha) | PSHA、風險 |

神經點過程是活躍的新方向，RECAST 在大型目錄上報告了勝過 ETAS 的結果。評估它們時，同樣適用本站的規則：同樣的資訊、同樣的目標、強的參考模型，以及一段沒碰過的資料。

## 11.18 速查表

| 項目 | 式子或數字 |
|---|---|
| 加法混合 | $\sum_k\pi_k\Lambda_{k,b}$，總數也是加權平均 |
| 單顆地震的下限 | 對數率比成分 $k$ 最多少 $-\ln\pi_k$ |
| 值得加入的條件 | 總數相同時，目標箱上對目前混合的平均率比大於 1 |
| EM 更新 | 責任的平均 |
| 乘法混合 | $q_A^{\theta}q_B^{1-\theta}$ 再正規化 |
| 本站權重（三個月窗，率） | ETAS 0.77、EEPAS 0.23，範圍 0.4–1.0 |
| 本站權重（每日，M≥4.0） | ETAS 0.905、EEPAS 0.095 |
| 危害 | $\Lambda_a=\sum\Lambda\,P(Y>a)$ |
| 行動門檻 | $P>C_a/L$ |

第一部到這裡結束。你已經能從目錄走到預報，再走到檢驗、組合與決策。每一步用到的地震目錄，來自測站、波形與一連串的人為決定；第二部從{doc}`儀器與觀測資料 <01_overview>`開始，把這些來源補上，也看看地震以外的觀測量有沒有機會成為下一個成分。

## 參考資料與延伸閱讀

- Herrmann 與 Marzocchi（2023），[Maximizing the forecasting skill of an ensemble model](https://doi.org/10.1093/gji/ggad020)。權重應該最大化整體的表現；方法程式公開於 [Zenodo](https://doi.org/10.5281/zenodo.7477998)。
- Rhoades 等（2014），[Regional Earthquake Likelihood Models II: Information Gains of Multiplicative Hybrids](https://doi.org/10.1785/0120140035)。乘法混合的定義與回溯成績。
- Bayona 等（2022），[Prospective evaluation of multiplicative hybrid earthquake forecasting models in California](https://doi.org/10.1093/gji/ggac018)。同一批模型的前瞻成績，請和上一篇一起讀。
- Rhoades 與 Gerstenberger（2009），[Mixture Models for Improved Short-Term Earthquake Forecasting](https://doi.org/10.1785/0120080063)。STEP 與 EEPAS 的加法混合。
- Mizrahi 等（2024），[Developing, Testing, and Communicating Earthquake Forecasts: Current Practices and Future Directions](https://doi.org/10.1029/2023RG000823)。作業系統、檢驗與溝通的回顧。
- Rhoades、Rastin 與 Christophersen（2022），[A 20-Year Journey of Forecasting with the “Every Earthquake a Precursor According to Scale” Model](https://doi.org/10.3390/geosciences12090349)。免費全文。結尾列出 EEPAS 的未解問題。
- Rhoades 等（2011），[Efficient testing of earthquake forecasting models](https://doi.org/10.2478/s11600-011-0013-5)。資訊增益與 T 檢定。
- Serafini 等（2022），[Ranking earthquake forecasts using proper scoring rules: binary events in a low probability environment](https://doi.org/10.1093/gji/ggac124)。適當評分。
- Baker（2013），[Introduction to Probabilistic Seismic Hazard Analysis](https://scits.stanford.edu/sites/g/files/sbiybj22081/files/media/file/baker_2013_intro_psha_v2_0.pdf)。免費教材，五個步驟寫得很清楚。
- [USGS 餘震預報說明](https://earthquake.usgs.gov/data/oaf/overview.php)。實際對外發布的格式。
