# ---
# jupyter:
#   jupytext:
#     cell_metadata_filter: tags,-all
#     formats: ipynb,py:percent
#     notebook_metadata_filter: kernelspec,jupytext
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.5
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # 8. Ψ 與 EEPAS：把每顆小震放進三種尺度
#
# 2016 年 8 月 24 日，義大利中部的 Amatrice 發生規模 6.2 的地震。回頭看之前的目錄，一套公開的搜尋演算法可以在它周圍找到 16 段「活動突然變多、變大」的時期：最短的 3 年，最長的 20 年；最小的範圍 37 公里見方，最大的 189 公里見方。這一頁要回答兩個問題：這 16 段到底是 16 個證據，還是同一件事的 16 種看法？以及，能不能不去挑哪一段才算數，直接讓每顆小震都替未來的大震出一份力？
#
# 第二個問題的答案就是 **EEPAS**（Every Earthquake a Precursor According to Scale，每顆地震都是其尺度上的前兆）。它是目前中期地震預報（數月到數十年）裡發展最久的統計模型之一，也是本站研究主線的起點。

# %% tags=["remove-input"]
from gdms_toolkit.viz import setup_plotly
setup_plotly()

# %% tags=["remove-input"]
import json
from pathlib import Path
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from scipy.stats import norm
from gdms_toolkit import italy, italy_models
from gdms_toolkit.viz import ACCENT, PALETTE, QUAKE_COLOR, SEQUENTIAL, apply_layout, plot_forecast_map, show_diagram
import gdms_toolkit
D = json.loads((Path(gdms_toolkit.__file__).resolve().parents[1]/'book/_data/p08.json').read_text())
P = italy_models.PARAMS['EEPAS']

# %% [markdown]
# ## 8.1 動機：觸發模型回答不了的時間尺度
#
# {doc}`第 6 頁 <p06_etas>`的 ETAS 把地震之間的關係寫成觸發：一顆地震發生後，附近的發生率立刻升高，再依 Omori 律下降。這個機制對「大震之後」非常有效，但它有一個結構上的限制：觸發率在事件發生的當下最高，之後只會下降。如果最近幾個月沒有較大的事件，ETAS 對三個月後的預報就會退回背景率。
#
# 紐西蘭的 Evison 與 Rhoades 從另一個方向看同一份目錄。他們回顧了 47 個大地震（分布在加州與墨西哥北部、希臘與土耳其西北部、日本、紐西蘭），發現許多大震之前的數年到數十年，周圍的小地震會**同時變多且變大**，而且這種升高會維持到主震發生。這個現象叫做**前兆尺度增加**（precursory scale increase），記為 Ψ（讀作 psi）。
#
# ETAS 沒辦法表達這件事。要讓一顆地震的影響在十年後才達到高峰，時間核就不能從最高點開始衰減，它必須先上升再下降。這是 EEPAS 與 ETAS 最根本的差別，下面的每一步推導都是為了把這個差別寫成可以計算、可以檢驗的公式。
#
# | | ETAS 的觸發核 | EEPAS 的前兆核 |
# |---|---|---|
# | 事件剛發生時 | 貢獻最高 | 幾乎為零 |
# | 貢獻的高峰 | 立刻 | M4 來源約在 22 年後 |
# | 對誰的率有貢獻 | 任何規模，多半比自己小 | 平均比自己大 1.2 個規模單位 |
# | 經驗依據 | Omori 律、產能律 | Ψ 的三條尺度關係 |
#
# ## 8.2 用一條曲線找出活動的轉折：累積規模異常
#
# ### 定義
#
# 要說「活動變多且變大」，需要一個同時反映次數與規模的量。取一段時間 $(t_s,t_f]$、一個區域、一個門檻 $m_c$，每顆事件貢獻一份**規模超額** $q_i=m_i-(m_c-0.1)$。減去的是 $m_c-0.1$，因此剛好在門檻上的事件也有 0.1 的貢獻。**累積規模異常**（cumulative magnitude anomaly）定義為
#
# $$
# C(t)=\sum_{t_s<t_i\le t}q_i-k\,(t-t_s),\qquad
# k=\frac{1}{t_f-t_s}\sum_{t_s<t_i\le t_f}q_i .
# $$
#
# 第一項是到目前為止累積的規模超額，第二項是「如果活動完全均勻，應該累積多少」。$k$ 是全段的平均累積速率，單位是規模單位／天。
#
# ### 讀法：最低點在哪裡，斜率怎麼變
#
# 事件之間沒有新貢獻，曲線以斜率 $-k$ 下降；事件發生時向上跳 $q_i$。活動低於平均的時期曲線往下走，高於平均的時期往上走。所以**曲線的最低點就是活動由低轉高的候選起點**。
#
# 令 $A(u)$ 為到時刻 $u$ 為止的累積超額，$D=t_f-t_s$。把前段平均速率 $r_-=A(u)/(u-t_s)$ 與後段平均速率 $r_+=[A(t_f)-A(u)]/(t_f-u)$ 代入 $C(u)=A(u)-\frac{A(t_f)}{D}(u-t_s)$，整理後得到
#
# $$
# C(u)=\frac{(u-t_s)(t_f-u)}{D}\,\bigl[r_-(u)-r_+(u)\bigr].
# $$
#
# 這個恆等式說明了 $C(t)$ 到底在比什麼：它是前後兩段的速率差，乘上一個拋物線形的權重 $(u-t_s)(t_f-u)/D$。權重在正中央最大、兩端為零，所以同樣的速率差，出現在時窗中央時比較容易成為最低點。換句話說，$C(t)$ 天生偏好把轉折點放在中間。
#
# ### 手算：六顆事件
#
# 取 $m_c=2.5$、$t_s=0$、$t_f=1000$ 天，六顆事件如下。
#
# | $t$（天） | 100 | 260 | 420 | 640 | 760 | 900 |
# |---|---|---|---|---|---|---|
# | $m$ | 2.6 | 2.5 | 2.7 | 3.1 | 3.4 | 3.2 |
# | $q$ | 0.2 | 0.1 | 0.3 | 0.7 | 1.0 | 0.8 |
#
# 總超額是 3.1，$k=0.0031$。在第 640 天的事件發生**之前**，累積超額是 $0.2+0.1+0.3=0.6$，趨勢已走了 $0.0031\times640=1.984$，所以 $C=0.6-1.984=-1.384$。逐一檢查其他事件，這是全段最低。前段速率為 $0.6/640=0.00094$，後段為 $2.5/360=0.00694$，兩者的比 $r=7.4$。
#
# 接著就能讀出 Ψ 的幾個量。假設主震發生在第 1000 天：前兆時間 $T_P=1000-640=360$ 天；前兆規模取轉折後最大三顆的平均，$M_P=(3.1+3.4+3.2)/3=3.23$；前期規模取轉折前最大三顆的平均，$M^-=(2.6+2.5+2.7)/3=2.60$。
#
# ::::{tab-set}
# :::{tab-item} C(t) 小例
# ```{literalinclude} _code/p08_ct.py
# :language: python
# ```
# 輸出：
# ```{literalinclude} _code/p08_ct.out
# :language: text
# ```
# :::
# ::::
#
# 實作上有一個容易出錯的地方：最低點一定出現在某顆事件**跳升之前**的瞬間。如果只在事件之後取值，上例會得到 $-0.702$、$t=420$，起點錯了 220 天。
#
# ```{admonition} 常見誤讀：曲線回到零，表示活動恢復正常？
# :class: pitfall
# $C(t_s)=C(t_f)=0$ 是定義的結果，因為扣掉的直線剛好連接頭尾。任何目錄畫出來，尾端都會回到零。值得看的是中間的相對起伏。同樣地，把 $t_f$ 往後移，$k$ 會改變，最低點也可能移動；事後畫的曲線用到了整個時窗的資訊，不能當成即時監測的訊號。
# ```
#
# ## 8.3 自動辨識：為什麼一個主震會得到很多組 Ψ
#
# ### 矩形演算法
#
# 早期的 Ψ 由研究者逐一圈選。Christophersen、Rhoades 與 Hainzl（2024）把圈選規則寫成兩套自動演算法，其中矩形演算法會保留所有合格的解。它的流程如下。
#
# 1. 給定目標主震的時間、位置、規模 $M_m$，以及搜尋半徑、回溯時間 $T$、門檻 $m_c$。若 $m_c<M_m-2.5$，改用 $M_m-2.5$。
# 2. 選出主震前 $T$ 年內、主震周圍方框裡的地震。至少要有 10 顆，且最大的一顆不得超過 $M_m-0.5$。
# 3. 算 $C(t)$，以最低點為起點，把方框縮到剛好包住起點之後的事件。
# 4. 逐步提高門檻，直到再提高就會讓起點之前少於 3 顆。
# 5. 接受準則：起點落在時窗**中央 20%**，$M_m-M_P>0.4$，$M_P-M^->0.4$，活動率比 $r>3$。
# 6. 方框每次縮為 0.95 倍，共 80 次；再把時窗縮為 0.95 倍，共 240 次；全部重來。
# 7. 起始時間與 $M_P$ 都相同的解只留 $r$ 最大的；$T_P$ 與 $r$ 都相同的只留面積最小的。
#
# $T_P$ 是起點到主震的時間，$A_P$ 是最後方框的面積。把這套規則用在我們的義大利目錄上，結果如下。
#
# ::::{tab-set}
# :::{tab-item} 矩形演算法
# ```{literalinclude} _code/p08_rectangle.py
# :language: python
# ```
# 輸出：
# ```{literalinclude} _code/p08_rectangle.out
# :language: text
# ```
# :::
# ::::
#
# 2009 年 L’Aquila 有 7 組，2012 年 Emilia 有 10 組，2016 年 Amatrice 有 16 組；1997 年的 Umbria–Marche 主震與 2016 年 10 月 30 日的 Norcia 主震一組都沒有。

# %% tags=["remove-input"]
fig = go.Figure()
names = {'2009-04-06': 'L’Aquila 2009，Mw 6.3', '2012-05-20': 'Emilia 2012，Mw 6.1', '2016-08-24': 'Amatrice 2016，Mw 6.2'}
for (day, label), color, sym in zip(names.items(), (PALETTE[1], PALETTE[2], ACCENT), ('square', 'diamond', 'circle')):
    d = D['detections'][day]
    fig.add_scatter(x=np.array(d['TP'])/365.25, y=d['AP'], mode='markers', name=f"{label}（{len(d['TP'])} 組）",
                    marker=dict(color=color, symbol=sym, size=9, line=dict(color='white', width=.6)), customdata=d['MP'],
                    hovertemplate='T_P %{x:.1f} 年<br>A_P %{y:.0f} km²<br>M_P %{customdata:.2f}<extra></extra>')
d = D['detections']['2016-08-24']; lt, la = np.log10(d['TP']), np.log10(d['AP'])
x = np.array([lt.min(), lt.max()]); fig.add_scatter(x=10**x/365.25, y=10**(la.mean()-(x-lt.mean())), mode='lines',
    name='斜率 −1 參考線（過 Amatrice 平均）', line=dict(color=ACCENT, dash='dash'))
fig.update_xaxes(type='log', title_text='前兆時間 T_P（年）', tickvals=[1, 2, 5, 10, 20]); fig.update_yaxes(type='log', title_text='前兆面積 A_P（km²）', tickvals=[1000, 2000, 5000, 10000, 20000, 50000], ticktext=['1,000', '2,000', '5,000', '10,000', '20,000', '50,000'])
apply_layout(fig, title='三個義大利主震的多組 Ψ 辨識', height=460, legend=dict(orientation='h', y=-.25), hovermode='closest')
fig

# %% [markdown]
# ### 三件從演算法就能推出的事
#
# **多組解幾乎是必然的。** 起點必須落在時窗中央 20%，也就是 $0.4T\le T_P\le0.6T$。時窗 $T$ 從最長一路縮到很短，每個 $T$ 只允許一小段 $T_P$，所以不同的 $T$ 會挑出不同的轉折。這 16 組解共用大量相同的地震，彼此高度相關。
#
# **面積和時間會互相補償。** Amatrice 的 16 組解中，$T_P$ 相差 6.4 倍，$A_P$ 相差 26 倍，雙對數圖上的斜率是 $-1.14$：看得久就可以看得窄，看得廣就可以看得短。這叫做**時空互換**（space–time trade-off）。
#
# **沒找到也有原因。** Norcia 主震（Mw 6.6）前兩個月，附近已經發生了 Mw 6.2 的 Amatrice 主震，違反步驟 2 的「最大事件不得超過 $M_m-0.5=6.1$」。這個零並不表示 Norcia 之前沒有活動增加，只表示這套定義無法處理連續的大震。分析「成功辨識的主震」時，樣本已經被接受準則篩過一次。
#
# 原論文在 47 個候選主震中成功辨識 34 個，共 109 組，平均每個主震 3.21 組，最多 10 組；在物理模擬器 RSQSim 產生的目錄裡，376 個候選中有 369 個成功，共 3113 組，平均 8.44 組。把目錄的時間隨機打亂後，Ψ 幾乎消失，表示這個現象來自真實的時空叢集結構。
#
# ## 8.4 三條尺度關係
#
# 把許多主震的 Ψ 放在一起，三個量都隨前兆規模增加：
#
# $$
# \begin{aligned}
# M_m&=a_M+b_MM_P+\varepsilon_M,\\
# \log_{10}T_P&=a_T+b_TM_P+\varepsilon_T,\\
# \log_{10}A_P&=a_A+b_AM_P+\varepsilon_A.
# \end{aligned}
# $$
#
# $T_P$ 以天計，$A_P$ 以平方公里計，$\varepsilon$ 是迴歸殘差。Rhoades 與 Evison（2004）表 1 列出當時的估計值。
#
# | 關係 | 截距（標準誤） | 斜率（標準誤） | 代入 $M_P=4$ |
# |---|---|---|---|
# | 規模 | $a_M=3.16$（0.35） | $b_M=0.65$（0.06） | $M_m=5.76$ |
# | 時間 | $a_T=1.36$（0.25） | $b_T=0.40$（0.04） | $10^{2.96}=912$ 天，約 2.5 年 |
# | 面積 | $a_A=1.88$（0.31） | $b_A=0.35$（0.07） | $10^{3.28}=1905$ km² |
#
# 這三條線就是 EEPAS 的全部經驗基礎：前兆規模每大 1，主震約大 0.65，等待時間變成 $10^{0.4}=2.5$ 倍，面積變成 $10^{0.35}=2.2$ 倍。殘差的大小同樣重要，因為同一個 $M_P$ 會對應到一個範圍的主震規模與等待時間。8.7 節會把這個範圍直接變成機率密度。
#
# ## 8.5 多重辨識的迴歸：五個統計問題
#
# 2024 年的論文用自動演算法重估尺度關係，也因此得到每個主震多筆、彼此相關的資料。這是很好的統計教材，因為迴歸課裡分開教的幾個問題，在這裡會一起出現。記主震為 $i$、該主震的第 $j$ 組辨識為 $j$，令 $x_{ij}=\log_{10}T_{P,ij}$、$y_{ij}=\log_{10}A_{P,ij}$。
#
# ### 群內和群間是兩個不同的問題
#
# 「同一個主震，換一種看法會怎樣？」是群內問題，預期斜率為負。「大主震的前兆是不是又久又廣？」是群間問題，預期斜率為正。全部混在一起做一條迴歸，兩個方向會互相抵消。這可以由全共變異數公式看出，$G$ 表示主震：
#
# $$
# \operatorname{Cov}(X,Y)=\mathbb E[\operatorname{Cov}(X,Y\mid G)]+\operatorname{Cov}\bigl(\mathbb E[X\mid G],\mathbb E[Y\mid G]\bigr).
# $$
#
# 第一項是群內共變異，第二項是群間共變異。總和接近零時，兩層都可能有很強的關係。
#
# 原論文的做法是讓每個主震有自己的截距、共用一個斜率：$y_{ij}=a_i+bx_{ij}+\varepsilon_{ij}$。固定 $b$，對每個 $a_i$ 最小化平方和得到 $\hat a_i=\bar y_i-b\bar x_i$；代回去後截距消失，只剩去掉群平均的資料：
#
# $$
# \hat b=\frac{\sum_{ij}(x_{ij}-\bar x_i)(y_{ij}-\bar y_i)}{\sum_{ij}(x_{ij}-\bar x_i)^2}.
# $$
#
# 所以估群內斜率只要兩步：每筆資料減去自己主震的平均，再做一次通過原點的迴歸。只有一組辨識的主震減完是零，對斜率沒有貢獻。
#
# ### 問題一：兩個軸都有誤差，斜率會被壓扁
#
# 設真正的橫軸值是 $x^*$，觀測到 $x=x^*+u$，$u$ 與 $x^*$ 無關。最小平方斜率的母體值是
#
# $$
# \frac{\operatorname{Cov}(x,y)}{\operatorname{Var}(x)}
# =\frac{b\,\operatorname{Var}(x^*)}{\operatorname{Var}(x^*)+\operatorname{Var}(u)} .
# $$
#
# 分母多出來的變異把斜率往零壓，叫做**衰減**（attenuation）。如果真斜率是 $-1$，誤差變異是真實變異的四分之一，觀測到的就是 $-0.8$。
#
# 2024 年論文的真實資料得到 $\hat b=-0.56\pm0.14$（面積對時間）與 $\hat b'=-0.33\pm0.08$（時間對面積）。把第二條線換回同一座標，斜率是 $1/\hat b'=-3.0$。兩條線之間差了五倍，原因可以算出來：
#
# $$
# \hat b\,\hat b'=\frac{S_{xy}^2}{S_{xx}S_{yy}}=r_W^2=0.56\times0.33=0.185 .
# $$
#
# 群內相關只有 $|r_W|=0.43$，橫軸只解釋縱軸 18% 的變異。模擬目錄的兩個斜率是 $-0.77$ 與 $-0.67$，$r_W^2=0.52$，兩條線就接近得多。
#
# ### 對稱的擬合：RMA 與 Deming
#
# 想描述兩個都有誤差的量之間的結構關係時，可以改用對稱的方法。**縮減主軸迴歸**（reduced major axis，RMA）把斜率定為兩軸標準差之比：
#
# $$
# \hat b_{\rm RMA}=\operatorname{sign}(S_{xy})\sqrt{\frac{S_{yy}}{S_{xx}}}=\frac{\hat b}{|r_W|}.
# $$
#
# 它也是 $\hat b$ 與 $1/\hat b'$ 的幾何平均。代入論文數字，真實資料得 $-0.56/0.43=-1.30$，模擬資料得 $-0.77/0.718=-1.07$，兩者都比單向迴歸更接近「面積乘時間守恆」的 $-1$。
#
# RMA 沒有用到任何關於誤差大小的資訊，它只在一種特殊情況下等於真斜率：兩軸的誤差變異比剛好等於 $b^2$。**Deming 迴歸**把這個比值 $\delta=\sigma_y^2/\sigma_x^2$ 寫成必須由外部提供的輸入：
#
# $$
# \hat b_{\rm D}=\frac{S_{yy}-\delta S_{xx}+\sqrt{(S_{yy}-\delta S_{xx})^2+4\delta S_{xy}^2}}{2S_{xy}} .
# $$
#
# $\delta\to\infty$（誤差全在縱軸）時回到普通迴歸，$\delta\to0$ 時回到反向迴歸，$\delta=S_{yy}/S_{xx}$ 時等於 RMA。Ψ 的困難在於 $\delta$ 沒有可靠的來源：換一個搜尋視窗，改變的可能是被定義的對象本身，不能直接當成同一個量的重複測量。
#
# ### 問題二：第一步的估計被當成第二步的已知數
#
# 要估尺度關係時，論文先把各主震調整到共同的 $\bar x$，取 $\tilde y_i=\hat a_i+\hat b\bar x$，再拿 $\tilde y_i$ 對 $M_P$ 做第二次迴歸。$\tilde y_i$ 是估出來的，它的變異是
#
# $$
# \operatorname{Var}(\tilde y_i)=\operatorname{Var}(\bar y_i)+(\bar x-\bar x_i)^2\operatorname{Var}(\hat b)+2(\bar x-\bar x_i)\operatorname{Cov}(\bar y_i,\hat b),
# $$
#
# 而且所有主震共用同一個 $\hat b$，誤差彼此相關。補救方法是以主震為單位重抽樣，**每次都重做兩個步驟**。只對第二步重抽，會漏掉第一步的不確定性。
#
# ### 問題三：群內相關讓標準誤太小
#
# 同一主震的 16 組辨識共用大部分地震。若每筆變異為 $\sigma^2$、任兩筆相關 $\rho$，平均值的變異是
#
# $$
# \operatorname{Var}(\bar Y)=\frac{\sigma^2}{n}\,[1+(n-1)\rho] .
# $$
#
# 令它等於 $\sigma^2/n_{\rm eff}$，得有效樣本數 $n_{\rm eff}=n/[1+(n-1)\rho]$。16 組資料、$\rho=0.5$ 時，$n_{\rm eff}=16/8.5=1.9$：16 組辨識的資訊量大約等於 2 組獨立資料。斜率的情況沒有這麼簡單的公式，實務上改用**群聚穩健標準誤**（cluster-robust standard error），以主震為單位加總殘差後再算變異。
#
# ### 問題四與五：篩選與權重
#
# 接受準則會刪掉不合格的辨識。依 $x$ 篩選，且條件平均確實是直線時，斜率不受影響；依 $y$、$r$ 或規模差篩選時，留下的點已經不是原來的母體，偏誤的方向取決於篩選規則。
#
# 權重決定誰的發言權大。每組辨識等權時，16 組的主震影響力是 2 組的 8 倍；想描述「典型主震」，就應該先在主震內平均。活動率比 $r$ 較大不代表量測較準，拿 $r$ 當精確度權重需要另外校準。
#
# ### 混合效應模型：把群內與群間寫在同一條式子
#
# 固定截距模型替每個主震各估一個 $a_i$，兩筆資料的主震也得獨自撐起一個截距。**混合效應模型**（mixed-effects model）改成假設截距來自共同的分布：
#
# $$
# y_{ij}=\gamma_0+\gamma_1M_i+b_W(x_{ij}-\bar x_i)+b_B\bar x_i+u_i+\varepsilon_{ij},\qquad
# u_i\sim N(0,\tau^2),\ \ \varepsilon_{ij}\sim N(0,\sigma^2).
# $$
#
# $b_W$ 是群內互換斜率，$b_B$ 是控制主震規模後的群間斜率，$\tau$ 是主震之間剩下的差異。給定變異參數後，每個主震的截距是「自己的資料」與「群體預期」的加權平均。推導是兩個常態密度相乘後配方：自己的估計變異為 $\sigma^2/n_i$，群體分布的變異為 $\tau^2$，以變異的倒數加權得到
#
# $$
# \hat a_i=\omega_i\,\hat a_i^{\rm own}+(1-\omega_i)\,\hat a_i^{\rm group},\qquad
# \omega_i=\frac{\tau^2}{\tau^2+\sigma^2/n_i}.
# $$
#
# 資料多的主震 $\omega_i$ 接近 1，相信自己；資料少的主震向群體靠攏。這叫**部分匯聚**（partial pooling）。
#
# 下面的模擬把真正的群內斜率設為 $-1$，兩軸都加上散布。用 NumPy 逐步計算，再用 statsmodels 的混合效應模型核對。
#
# ::::{tab-set}
# :::{tab-item} NumPy 逐步計算
# ```{literalinclude} _code/p08_detections.py
# :language: python
# ```
# 輸出：
# ```{literalinclude} _code/p08_detections.out
# :language: text
# ```
# :::
# :::{tab-item} statsmodels 混合效應
# ```{literalinclude} _code/p08_detections_statsmodels.py
# :language: python
# ```
# 輸出：
# ```{literalinclude} _code/p08_detections_statsmodels.out
# :language: text
# ```
# :::
# ::::
#
# 忽略主震得到 $-0.34$；去掉群平均後得到 $-0.79$，混合效應模型的 $b_W$ 完全相同，因為兩者用的是同一份群內資訊。剩下的 $-0.79$ 與 $-1$ 的差距就是衰減：橫軸真實散布 0.30、誤差 0.15，理論比值為 $0.09/(0.09+0.0225)=0.80$。混合效應模型處理了分層，但不會自動校正橫軸誤差。
#
# ### 階層貝氏：把看不見的真值也寫進模型
#
# 再往前一步，可以把 $x^*_{ij}$、$y^*_{ij}$ 都當成未知量，和其他參數一起估：
#
# $$
# x^*_{ij}\sim N(\mu_i,\omega_x^2),\quad
# y^*_{ij}=\alpha_i+bx^*_{ij},\quad
# x_{ij}\sim N(x^*_{ij},\sigma_x^2),\quad
# y_{ij}\sim N(y^*_{ij},\sigma_y^2).
# $$
#
# 這個寫法最誠實，也最容易讓人誤以為問題已經解決。看群內的二階矩：
#
# $$
# V_x=\omega_x^2+\sigma_x^2,\qquad V_y=b^2\omega_x^2+\sigma_y^2,\qquad C_{xy}=b\,\omega_x^2 .
# $$
#
# 資料只提供三個數，未知數卻有四個（$b,\omega_x^2,\sigma_x^2,\sigma_y^2$）。例如 $V_x=2$、$V_y=1.25$、$C_{xy}=-1$ 時，$(b,\omega_x^2,\sigma_x^2,\sigma_y^2)=(-1,1,1,0.25)$ 與 $(-0.8,1.25,0.75,0.45)$ 給出完全相同的觀測分布。無論樣本多大，資料都分不出兩者，這叫**不可辨識**（non-identifiability）。貝氏方法會給出後驗分布，但這時決定答案的是先驗。真正需要的是額外資訊，例如由重複測量或重抽目錄得到的誤差大小。
#
# | 方法 | 多處理了什麼 | 仍然需要什麼 |
# |---|---|---|
# | 混合所有資料的 OLS | 無 | 混淆群內與群間 |
# | 主震固定截距 | 分開主震水準 | 橫軸誤差、相關、篩選 |
# | RMA／Deming | 對稱處理兩軸 | $\delta$ 的外部依據 |
# | 混合效應 | 部分匯聚、兩層斜率 | 橫軸誤差仍在 |
# | 階層貝氏 | 潛在真值與全部不確定性 | 可辨識資訊與選擇機制 |
#
# ```{admonition} 這一節和預報有什麼關係？
# :class: keypoint
# 尺度迴歸提供的是 EEPAS 的函數形式與起始值。最後使用的 EEPAS 參數由 8.11 節的點過程概似決定，因為模型的輸入是單顆地震，不是事後圈選的 $M_P$。迴歸斜率的爭議仍然重要，它決定我們要不要相信「面積與時間可以互換」，而這正是 8.12 節混合模型的依據。
# ```
#
# ## 8.6 關鍵的一步：放棄辨識
#
# Ψ 是事後整理的。知道主震在哪裡、何時發生，才能圈出它的前兆。要拿來預報，就得在大震發生之前判斷哪一群小震是前兆，而目前沒有人能可靠地做到。
#
# Rhoades 與 Evison（2004）的做法是把這個判斷拿掉。他們假設**每一顆地震都是前兆，前兆的尺度由它自己的規模決定**。規模 4 的地震就按照 $M_P=4$ 的尺度關係，對未來某個規模、某段時間、某個範圍貢獻一小份發生率。真正的前兆群會有很多顆地震在相近的位置、時間投下相近的貢獻，加總之後自然隆起；零星的地震只會留下很淡的痕跡。
#
# 代價是訊號被稀釋。兩位作者自己稱它是「弱」的預報模型：在紐西蘭的學習資料中，單一地震的最大概似比約為 30，而事先辨識出明顯前兆群時可以達到 114。換來的是一個不需要人工判斷、對每個時間、地點、規模都有數值的模型，因此可以接受{doc}`第 10 頁 <p10_testing>`的嚴格檢驗。
#
# ## 8.7 從三條迴歸到三個機率密度
#
# 迴歸殘差假設為常態，給定來源規模 $m_i$，目標的規模、對數時間就各自服從常態分布。這給出兩個核，第三個核需要多一個假設。
#
# ### 規模核
#
# $$
# g(m\mid m_i)=\frac{1}{\sigma_M\sqrt{2\pi}}\exp\left[-\frac{(m-a_M-b_Mm_i)^2}{2\sigma_M^2}\right].
# $$
#
# 以義大利參數（Biondini 等 2023，表 3，EEPAS-NW）$a_M=1.22$、$b_M=1$、$\sigma_M=0.25$ 為例，規模 4.0 的來源以 5.22 為中心，落在 5.0 以上的比例是 $1-\Phi((5-5.22)/0.25)=1-\Phi(-0.88)=0.81$。規模 3.5 的來源中心在 4.72，只有 $1-\Phi(1.12)=0.13$ 落在 5.0 以上。
#
# ### 時間核與 Jacobian
#
# 令 $\tau=t-t_i$，$z=\log_{10}\tau$ 服從中心 $a_T+b_Tm_i$、標準差 $\sigma_T$ 的常態。我們需要的是「每天」的密度，所以要換變數：$dz/d\tau=1/(\tau\ln10)$，
#
# $$
# f(\tau\mid m_i)=\frac{1}{\tau\,\ln10\;\sigma_T\sqrt{2\pi}}
# \exp\left[-\frac{(\log_{10}\tau-a_T-b_Tm_i)^2}{2\sigma_T^2}\right],\qquad \tau>0 .
# $$
#
# 分母的 $\tau\ln10$ 就是 Jacobian。2004 年原論文的式子漏印了 $\ln10$，後來的論文補上；少了它，積分會是 2.30 而不是 1。讀早期 EEPAS 論文時要核對這一項。
#
# 對數常態分布偏斜，三個「典型時間」不一樣。令 $\mu=a_T+b_Tm_i$、$L=\ln10$：
#
# $$
# \text{中位數}=10^{\mu},\qquad
# \text{平均數}=10^{\mu}\,e^{(L\sigma_T)^2/2},\qquad
# \text{眾數}=10^{\mu}\,e^{-(L\sigma_T)^2}.
# $$
#
# 平均數來自常態變數的動差生成函數 $\mathbb E[e^{LZ}]=e^{L\mu+L^2\sigma_T^2/2}$；眾數由 $\ln f$ 對 $\tau$ 微分為零解出。以規模 4 的來源為例，$\mu=2.55+0.35\times4=3.95$，中位數 8,913 天（24.4 年），平均 9,460 天，眾數 7,910 天。
#
# ### 空間核
#
# 面積隨規模按 $10^{b_Am}$ 增加，但「面積有多大」並沒有說明「事件落在面積裡的哪個位置」。EEPAS 另外假設位置服從圓對稱的二維常態，每個方向的標準差為 $s_i=\sigma_A10^{b_Am_i/2}$：
#
# $$
# h(x,y\mid x_i,y_i,m_i)=\frac{1}{2\pi s_i^2}\exp\left[-\frac{(x-x_i)^2+(y-y_i)^2}{2s_i^2}\right].
# $$
#
# 指數裡的除以 2 來自「面積是長度的平方」。規模 4 的來源 $s_i=1.00\times10^{0.52\times2}=11.0$ 公里。離震央的距離服從 Rayleigh 分布，一半的質量落在 $1.18\,s_i=12.9$ 公里內。

# %% tags=["remove-input"]
show_diagram("d15_eepas_kernels", caption="一顆輸入事件在規模、時間、空間三個方向提供貢獻。可切換來源規模，觀察三個核如何一起改變。")

# %% [markdown]
# | 來源 $m_i$ | 目標中心 | 時間中位數（年） | 5%–95%（年） | $s_i$（km） |
# |---|---|---|---|---|
# | 2.5 | 3.72 | 7.3 | 4.1–12.9 | 4.5 |
# | 3.5 | 4.72 | 16.3 | 9.2–28.8 | 8.1 |
# | 4.0 | 5.22 | 24.4 | 13.8–43.1 | 11.0 |
# | 4.5 | 5.72 | 36.5 | 20.7–64.4 | 14.8 |
# | 5.0 | 6.22 | 54.6 | 30.9–96.4 | 20.0 |
# | 6.0 | 7.22 | 122 | 69–216 | 36.3 |
#
# 這張表已經透露義大利實驗的一個重點：目錄從 1960 年開始，到 2012 年只有 52 年。規模 5 的來源要等 55 年才走到中位數，規模 6 的要等 122 年。它們的貢獻大多還沒到來，也有大量更早的來源沒被記錄。
#
# 把三個核相乘，就得到單顆來源的率密度形狀 $f\,g\,h$。相乘的意思是：給定來源後，目標的時間、規模、位置互相獨立。這是為了可計算而做的假設，8.12 節會看到放寬它的方法。
#
# ## 8.8 正規化：η 與 Δ 從哪裡來
#
# 三個核的積分都是 1，直接相加會得到什麼？每顆來源都「產生」一顆目標，小震有幾萬顆，預報的大震也會有幾萬顆。所以還需要一個函數 $\eta(m_i)$，把每顆來源的總貢獻縮到合理的大小。
#
# ### 推導 η
#
# 要求是：長期平均下，所有來源加起來的規模分布，要還原 Gutenberg–Richter 律的 $(1-\mu_E)$ 倍。剩下的 $\mu_E$ 留給背景。假設來源的長期率密度為 $Ce^{-\beta z}$，$\beta=b\ln10$。時間與空間核積分為 1，條件變成
#
# $$
# \int \eta(z)\,g(m\mid z)\,Ce^{-\beta z}\,dz=(1-\mu_E)\,Ce^{-\beta m}\qquad\text{對所有 }m .
# $$
#
# 令 $u=a_M+b_Mz$，即 $z=(u-a_M)/b_M$、$dz=du/b_M$。猜測 $\eta(z)=\eta_0e^{-\beta[a_M+(b_M-1)z]}$，這樣 $\eta(z)e^{-\beta z}=\eta_0e^{-\beta(a_M+b_Mz)}=\eta_0e^{-\beta u}$，$z$ 完全消失：
#
# $$
# \text{左邊}=\frac{C\eta_0}{b_M}\int e^{-\beta u}\,\phi_{\sigma_M}(m-u)\,du .
# $$
#
# $\phi_{\sigma_M}$ 是平均為零的常態密度。令 $v=m-u$，利用常態的動差生成函數 $\int e^{\beta v}\phi_{\sigma_M}(v)\,dv=e^{\beta^2\sigma_M^2/2}$，左邊等於 $\frac{C\eta_0}{b_M}e^{-\beta m}e^{\beta^2\sigma_M^2/2}$。與右邊比較，解出 $\eta_0=b_M(1-\mu_E)e^{-\beta^2\sigma_M^2/2}$，因此
#
# $$
# \eta(m_i)=\frac{b_M(1-\mu_E)}{E(w)}\exp\left[-\beta\left(a_M+(b_M-1)m_i+\frac{\beta\sigma_M^2}{2}\right)\right].
# $$
#
# $E(w)$ 是 8.10 節事件權重的平均，等權時為 1。指數裡的兩項各有意思：$e^{-\beta a_M}$ 是因為目標比來源大 $a_M$，依 GR 律本來就比較少；$e^{-\beta^2\sigma_M^2/2}$ 是散布的修正，小震比大震多，散布會讓更多小來源「往上」漏進目標規模，必須扣回來。
#
# $b_M=1$ 時 $\eta$ 不隨規模改變。代入義大利參數，$\beta=1.084\times2.3026=2.496$：
#
# $$
# \eta=0.82\times e^{-2.496\,(1.22+2.496\times0.0625/2)}=0.82\times e^{-3.240}=0.0321 .
# $$
#
# 也就是說，每顆 M≥2.45 的地震，替未來貢獻約 0.032 顆（各種目標規模合計，還沒乘上門檻補償），大約 31 顆小震換 1 顆。
#
# ### 推導 Δ：目錄收不到的小震
#
# 上面的積分對所有 $z$ 進行，實際目錄只有 $z\ge m_0$。少掉的部分有多少？把被積函數配方：
#
# $$
# -\beta u-\frac{(m-u)^2}{2\sigma_M^2}
# =-\frac{[u-(m-\beta\sigma_M^2)]^2}{2\sigma_M^2}-\beta m+\frac{\beta^2\sigma_M^2}{2}.
# $$
#
# 所以對目標規模 $m$ 有貢獻的來源，$u$ 服從中心 $m-\beta\sigma_M^2$、標準差 $\sigma_M$ 的常態。保留 $u\ge a_M+b_Mm_0$ 的比例是
#
# $$
# \Delta(m)=\Phi\!\left(\frac{m-a_M-b_Mm_0-\beta\sigma_M^2}{\sigma_M}\right).
# $$
#
# 除以 $\Delta(m)$ 就能補回規模截斷的損失。以 $m_0=2.45$ 代入，$\Delta(5.0)=0.999999$、$\Delta(4.5)=0.996$、$\Delta(4.0)=0.757$、$\Delta(3.5)=0.096$。目標門檻 5.0 比輸入門檻高 2.55，補償可以忽略；若把目標降到 3.5，九成的貢獻都要靠補償，結果就完全由假設決定。Rhoades 等（2022）的回顧也因此建議，目標門檻至少要比輸入門檻高約 2。
#
# 兩個公式都能用數值積分檢查。下面第一欄應為 1，第二欄應等於 $\Delta(m)$。
#
# ::::{tab-set}
# :::{tab-item} 數值檢查 η 與 Δ
# ```{literalinclude} _code/p08_norm.py
# :language: python
# ```
# 輸出：
# ```{literalinclude} _code/p08_norm.out
# :language: text
# ```
# :::
# ::::
#
# ```{admonition} 推導用到的假設，也就是模型會失準的地方
# :class: pitfall
# 來源與目標共用同一個 $b$ 值；來源規模沒有上限；平均權重不隨規模改變；時間與空間核的質量全部收得到。有限長度的目錄違反最後一項，見 8.12 節。Biondini 等（2023）式 A9 把 $\Delta$ 寫成 erf 時，「+1」印在 erf 的括號內，應在括號外；照印刷的式子寫程式會得到錯誤的值。
# ```
#
# ## 8.9 完整的 EEPAS，以及一次從頭到尾的手算
#
# ### 模型
#
# 把所有來源相加，再加上背景：
#
# $$
# \lambda(t,x,y,m)=\mu_E\,\lambda_0(t,x,y,m)+
# \sum_{\substack{t_i\le t_f-\tau_d\\ m_i\ge m_0}}\frac{w_i\,\eta(m_i)}{\Delta(m)}\;f(t-t_i\mid m_i)\,g(m\mid m_i)\,h(x,y\mid x_i,y_i,m_i).
# $$
#
# $\lambda_0$ 是{doc}`第 4 頁 <p04_spatial_baselines>`的 PPE，$t_f$ 是發報時刻，$\tau_d=50$ 天是輸入延遲。延遲的用意是不讓剛發生的餘震群主導參數，它不會把時間核往後平移。
#
# Biondini 等（2023）說 $\mu_E$「可以解讀為沒有前兆而發生的地震比例」。在推導的理想條件下，這個解讀成立：$\mu_E$ 是長期率中分給背景的份額。實際使用時要多留意兩點。第一，有限的目錄會讓前兆項收不到全部質量，擬合時 $\mu_E$ 可能變大來補足總數，於是混入「前兆在目錄開始之前」的地震。第二，$\mu_E$ 的估計有很大的不確定性。紐西蘭 2004 年的擬合給出 0，義大利給出 0.18，不宜直接說成「紐西蘭的地震都有前兆，義大利有兩成沒有」。
#
# ### 從率密度到格箱期望數
#
# 預報要的是「這三個月、這一格、這個規模範圍，期望幾顆」。核可以分離，三重積分變成三個一維或二維積分的乘積：
#
# $$
# \Lambda^{(i)}=\eta(m_i)\;
# \underbrace{\int_{t_1}^{t_2}f\,dt}_{\text{兩個常態 CDF 之差}}\;
# \underbrace{\int_{m_1}^{m_2}\frac{g}{\Delta}\,dm}_{\text{規模}}\;
# \underbrace{\iint_{\rm cell}h\,dx\,dy}_{\text{兩方向各一個 CDF 差}} .
# $$
#
# 這是 EEPAS 計算上的優點：整個預報不需要任何模擬或數值積分，全部是常態累積分布函數。
#
# ### 手算：一顆 1986 年的地震，對 2016 年的 Norcia
#
# 取 2016-09-30 到 12-31 的預報窗，以及包含 Norcia 的那一格（$x$ 由 7080.0 到 7122.4，$y$ 由 4733.6 到 4776.0 公里）。貢獻最大的單顆來源是 1986 年 10 月 13 日 05:10 的規模 4.2 地震，位於 $(7096.7,\,4747.8)$。
#
# **時間。** 窗首、窗末距來源 10,945.7 與 11,037.0 天。中心 $\mu=2.55+0.35\times4.2=4.02$，標準化後
#
# $$
# z_1=\frac{\log_{10}10945.7-4.02}{0.15}=0.1283,\qquad
# z_2=\frac{\log_{10}11037.0-4.02}{0.15}=0.1523,
# $$
#
# $\Phi(z_2)-\Phi(z_1)=0.00950$。這顆 30 年前的地震，正好接近它時間核的中位數（28.7 年），三個月收到約 1% 的質量。
#
# **規模。** 中心 $1.22+4.2=5.42$，$1-\Phi((5-5.42)/0.25)=1-\Phi(-1.68)=0.9535$。
#
# **空間。** $s=10^{0.52\times2.1}=12.36$ 公里。$x$ 方向的標準化邊界是 $-1.351$ 與 $2.082$，機率 0.893；$y$ 方向是 $-1.153$ 與 $2.279$，機率 0.864。相乘得 0.772。
#
# **相乘。** $0.03212\times0.00950\times0.9535\times0.7718=2.25\times10^{-4}$ 顆。
#
# ::::{tab-set}
# :::{tab-item} SciPy 手算
# ```{literalinclude} _code/p08_one_event.py
# :language: python
# ```
# 輸出：
# ```{literalinclude} _code/p08_one_event.out
# :language: text
# ```
# :::
# ::::
#
# 單顆地震的貢獻小得可以忽略。但當時有 30,625 顆來源可用，把它們對這一格的貢獻全部相加，得到 0.01310。再加上背景 $0.18\times0.00524=0.00094$，EEPAS 對這一格、這三個月的期望數是 **0.0140**，換成至少一次的機率約 1.4%。同一格的 PPE 是 0.0052，均勻的 SUP 是 0.0017。
#
# 那三個月裡，這一格實際發生了四顆 M≥5：10 月 26 日的 5.5 與 6.1、10 月 30 日的 6.6、11 月 1 日的 5.0。EEPAS 的率是 SUP 的 8 倍，仍然只有 1.4%。這就是中期預報的實際樣貌：它能指出哪裡相對偏高，但絕對機率仍然很低，而且四顆連續發生的地震屬於短期觸發，要由{doc}`第 7 頁 <p07_short_term>`的模型處理。
#
# ### 誰在貢獻？
#
# 把測試期全部 40 個窗、177 格的前兆項按來源規模拆開，總數是 11.92 顆，分布如下。

# %% tags=["remove-input"]
b = D['by_mag']; share = 100*np.array(b['contribution'])/b['total']; num = 100*np.array(b['n'])/sum(b['n'])
fig = go.Figure()
fig.add_bar(x=b['labels'], y=num, name='來源顆數占比', marker_color='#9fb4bd', text=[f'{v:.1f}%' for v in num], textposition='outside')
fig.add_bar(x=b['labels'], y=share, name='對 M≥5 期望數的貢獻占比', marker_color=ACCENT, text=[f'{v:.1f}%' for v in share], textposition='outside')
fig.update_xaxes(title_text='來源地震規模', type='category'); fig.update_yaxes(title_text='占比（%）', range=[0, 72])
apply_layout(fig, title='義大利測試期：顆數最多的來源，不是貢獻最大的來源', height=430, barmode='group', legend=dict(orientation='h', y=-.22))
fig

# %% [markdown]
# **八成的貢獻來自規模 3.5 到 4.4 的地震。** 更小的來源雖然有三萬多顆，但它們的目標中心低於 4.7，很少跨過 5.0。更大的來源一方面稀少，一方面時間核太長：規模 5 以上只貢獻 1.3%。所以做義大利 EEPAS 時，1960 到 1990 年代規模 3.5 到 4.4 的地震記錄得好不好，比有沒有漏掉 2.5 的小震更重要。
#
# ```{admonition} 規模箱的慣例會改變總數
# :class: pitfall
# 目錄規模取整到 0.1，名目 5.0 的地震，原始規模在 4.95 到 5.05 之間。本站與 PyEEPAS 都從 5.0 開始積分。若改從 4.95 積分，上面的 11.92 會變成 13.39，增加 12%。PPE 的參考門檻同步平移時總數不變，EEPAS 的規模核固定在來源規模上，平移就會改變總數。比較不同團隊的預報時，要先確認這個慣例。
# ```
#
# ## 8.10 餘震該不該算前兆：事件權重
#
# 餘震群會在同一個地方投下大量貢獻，但它們的成因是前一個大震。EEPAS 有兩個版本：等權版（EEPAS-NW）讓每顆地震的 $w_i=1$；降權版（EEPAS-W）用一個餘震模型算出每顆地震是獨立事件的機率。
#
# 做法是先建一個以 PPE 為背景、包含餘震的率
#
# $$
# \lambda'(t,x,y,m)=\nu\,\lambda_0(t,x,y,m)+\kappa\sum_{t_j<t}f'(t-t_j)\,g'(m\mid m_j)\,h'(x,y\mid x_j,y_j,m_j),
# $$
#
# 其中 $f'$ 是 Omori 律（$c=0.03$ 天、$p=1.2$），$g'$ 是 GR 律但限制餘震規模不超過 $m_j-\delta$（$\delta=0.7$），$h'$ 是標準差 $\sigma_U10^{m_j/2}$ 的二維常態（$\sigma_U=0.006$ 公里）。再取背景所占的比例
#
# $$
# w_i=\frac{\nu\,\lambda_0(t_i,x_i,y_i,m_i)}{\lambda'(t_i,x_i,y_i,m_i)}\in(0,1].
# $$
#
# 這和 ETAS 的隨機除叢是同一個想法（{doc}`第 6 頁 <p06_etas>`），差別在 $g'$ 要求餘震必須明顯小於主震。Biondini 等（2023）以 1990–2011 年的 M≥5 地震估得 $\nu=0.61$、$\kappa=0.13$。
#
# 用這些已發表參數替義大利 1961 年以後的來源地震計算權重，得到兩極化的分布：38% 的事件權重低於 0.1，48% 高於 0.9，平均 0.55。

# %% tags=["remove-input"]
h = np.array(D['weights']['hist']); e = np.linspace(0, 1, 21)
fig = make_subplots(rows=1, cols=2, subplot_titles=('全部來源的權重分布', '各規模的平均權重'), column_widths=[.55, .45])
fig.add_bar(x=(e[:-1]+e[1:])/2, y=h, width=.048, marker_color=ACCENT, row=1, col=1, showlegend=False)
fig.add_scatter(x=D['by_mag']['labels'], y=D['weights']['mean_by_mag'], mode='lines+markers', line_color=ACCENT, row=1, col=2, showlegend=False)
fig.update_xaxes(title_text='權重 w', row=1, col=1); fig.update_yaxes(title_text='顆數', row=1, col=1)
fig.update_xaxes(title_text='來源規模', type='category', row=1, col=2); fig.update_yaxes(title_text='平均權重', range=[0, 1], row=1, col=2)
apply_layout(fig, height=390); fig

# %% [markdown]
# 右圖透露一個與推導有關的問題：平均權重從規模 2.5 的 0.52 升到 4.5 以上的 0.7 左右。8.8 節推導 $\eta$ 時假設 $E(w)$ 不隨規模改變，這個假設在義大利只是近似成立。
#
# 8.9 節手算的那顆 1986 年 M4.2，兩分鐘前、7 公里外才發生過 M3.9。憑時間與距離它很像餘震，權重卻有 0.96。原因就是 $\delta=0.7$：M3.9 最多只能有 M3.2 的餘震，更大的事件不算它的餘震。這個設計保留了「規模相近、成群出現」的震群，因為 Ψ 往往就是這種樣子。
#
# 降權不一定比較好。南加州把目標門檻降到 4.95 時，目標本身就混入大量餘震，等權版的對數概似反而高出約 20（Rhoades 2007）。在義大利，W 版的學習期概似略高（$-496.06$ 對 $-500.39$），測試期三個月預報的總期望數則相近（13.70 對 14.41；Biondini 等 2023，表 5、7）。本站的預報使用 NW。
#
# ## 8.11 估計：點過程概似與分階段最佳化
#
# ### 目標函數
#
# {doc}`第 5 頁 <p05_clustering_intensity>`推導過點過程的對數概似：
#
# $$
# \ln L(\theta)=\sum_{k=1}^{N}\ln\lambda(t_k,x_k,y_k,m_k)-\int_{T_0}^{T_1}\!\!\int_{m_T}^{\infty}\!\!\iint_R\lambda\;dx\,dy\,dm\,dt .
# $$
#
# $k$ 只跑過**目標**地震，也就是學習期、測試區 R 內、規模 5 以上的 27 顆。來源則是收集區 S 內規模 2.45 以上、從 1960 年起的全部地震。這個不對稱很重要：三萬顆來源提供預報，27 顆目標提供評分。決定參數準不準的是 27，不是三萬。
#
# EEPAS 的積分項有解析解。對每顆來源，時間積分從 $\max(T_0,t_i+50)$ 開始到 $T_1$，空間積分對 177 格的 CDF 差求和。每評估一次概似，需要計算「目標數 × 來源數」個核值，再加上「來源數 × 格數」個空間積分，約 $27\times38442+38442\times177\approx8\times10^6$ 次運算，在筆電上不到一秒。
#
# ### 分階段最佳化
#
# 八個參數一起估容易卡住。標準做法分三階段，$b_M=1$ 全程固定：
#
# | 階段 | 固定 | 估計 |
# |---|---|---|
# | 一 | $b_T=0.40,\ b_A=0.35,\ \sigma_M=0.32,\ \sigma_T=0.23$（取自尺度迴歸） | $a_M,a_T,\sigma_A,\mu_E$ |
# | 二 | 階段一的 $a_M,a_T,\sigma_A$ | $b_T,b_A,\sigma_M,\sigma_T,\mu_E$ |
# | 三 | 只有 $b_M$ | 全部八個，由前兩階段的結果出發 |
#
# 階段一先決定位置（中心在哪裡），階段二再決定形狀（多寬、隨規模怎麼變），階段三讓兩者一起微調。下面用 SciPy 完成階段一；完整三階段的 PyEEPAS 指令列在程式後面的方框。
#
# ::::{tab-set}
# :::{tab-item} SciPy：階段一
# ```{literalinclude} _code/p08_fit.py
# :language: python
# ```
# 輸出：
# ```{literalinclude} _code/p08_fit.out
# :language: text
# ```
# :::
# ::::
#
# ```{admonition} 用 PyEEPAS 跑完整三階段
# :class: tip
# 公開程式 [phonchi/EEPAS](https://github.com/phonchi/EEPAS) 提供完整流程。預報端的空間尺度在 commit `3bc8b258`（分支 `fix/forecast-spatial-sigma`）修正，請用這個版本或之後的版本。
#
#     python ppe_learning.py                  --config config_italy_reproduce.json --ppe-ref-mag mT
#     python fit_aftershock_params.py         --config config_italy_reproduce.json --ppe-ref-mag mT --target-mag mT
#     python eepas_learning_auto_boundary.py  --config config_italy_reproduce.json --three-stage --ppe-ref-mag mT
#     python ppe_make_forecast.py             --config config_italy_reproduce.json --ppe-ref-mag mT
#     python eepas_make_forecast.py           --config config_italy_reproduce.json --ppe-ref-mag mT
#
# 五個步驟依序估 PPE、餘震模型、EEPAS 三階段，再產生兩份滾動預報。請用 Python 3.10；3.12 以上會在第二步觸發 numba 的編譯錯誤。把表 3 的參數直接交給 PyEEPAS 與本站程式，40 個窗的總期望數分別是 14.4369 與 14.4371，單格合計最大相差 0.3%。
# ```
#
# ### 參數差很多，預報卻差很少
#
# 階段一的結果是 $a_T=2.36$、$\sigma_A=2.09$，和表 3 的 $a_T=2.55$、$\sigma_A=1.00$ 看起來差很多。先看概似：
#
# | | 自由參數 | $\ln L$（學習期） | 相對 PPE |
# |---|---|---|---|
# | PPE | 3 | $-514.17$ | — |
# | EEPAS 階段一 | 3＋4 | $-501.46$ | $+12.7$ |
# | EEPAS-NW（表 3） | 3＋8 | $-500.47$ | $+13.7$ |
#
# 多估四個參數只換來 1.0 的對數概似。以 AIC（$2k-2\ln L$）計算，階段一比表 3 好 6.0。2004 年的紐西蘭研究也遇到同樣情況，作者因此決定不估全部參數。
#
# 再看尺度。對規模 4 的來源，階段一的時間中位數是 $10^{2.36+0.40\times4}=9{,}120$ 天，表 3 是 8,913 天；空間尺度分別是 $2.09\times10^{0.35\times2}=10.5$ 與 11.0 公里。**在真正有貢獻的規模 3.5 到 4.4，兩組參數幾乎是同一個模型。** 截距和斜率的差異只在沒有資料的規模上才顯現。
#
# 所以比較不同研究的 EEPAS 參數時，不要逐一比較 $a_T$ 或 $\sigma_A$，要在有貢獻的來源規模上比較 $10^{a_T+b_Tm}$ 與 $\sigma_A10^{b_Am/2}$。
#
# ### 27 顆事件能把參數估得多準？
#
# 固定其他參數，畫出 $a_T$ 與 $\sigma_A$ 的概似曲面（每一點都重新最佳化 $\mu_E$）。

# %% tags=["remove-input"]
s = D['surface']; Z = np.array(s['lnL']) - s['best']['lnL']
fig = make_subplots(rows=1, cols=2, column_widths=[.58, .42], subplot_titles=('ΔlnL：a_T 與 σ_A', 'σ_T 的剖面概似'), horizontal_spacing=.14)
fig.add_contour(x=s['aT'], y=np.log10(s['sA']), z=Z, colorscale=SEQUENTIAL, zmin=-14, zmax=0, contours=dict(start=-14, end=0, size=2),
                colorbar=dict(title='ΔlnL', x=.52, len=.9), row=1, col=1, hovertemplate='a_T %{x:.2f}<br>ΔlnL %{z:.1f}<extra></extra>')
fig.add_contour(x=s['aT'], y=np.log10(s['sA']), z=Z, contours=dict(start=-3, end=-3, size=1, coloring='lines'), line=dict(width=3), colorscale=[[0, QUAKE_COLOR], [1, QUAKE_COLOR]],
                showscale=False, row=1, col=1, hoverinfo='skip', showlegend=False)
fig.add_scatter(x=[P['aT']], y=[np.log10(P['sA'])], mode='markers', marker=dict(symbol='x', size=11, color=QUAKE_COLOR), row=1, col=1, showlegend=False, name='表 3')
q = D['sigmaT_profile']; top = max(v['lnL'] for v in q)
fig.add_scatter(x=[v['sT'] for v in q], y=[v['lnL']-top for v in q], mode='lines+markers', line_color=ACCENT, row=1, col=2, showlegend=False)
fig.add_hline(y=-1.92, line_dash='dash', line_color=QUAKE_COLOR, row=1, col=2)
fig.update_xaxes(title_text='a_T', row=1, col=1); fig.update_yaxes(title_text='σ_A（km）', tickvals=np.log10([.4, .6, 1, 1.5, 2.5]), ticktext=['0.4', '0.6', '1.0', '1.5', '2.5'], row=1, col=1)
fig.update_xaxes(title_text='σ_T', row=1, col=2); fig.update_yaxes(title_text='ΔlnL', row=1, col=2)
apply_layout(fig, height=430); fig

# %% [markdown]
# 左圖的紅線是下降 3 的等高線，約為兩個參數的 95% 聯合信賴區（卡方兩個自由度的臨界值 5.99 除以 2）；叉號是表 3 的參數。本站獨立計算的最高點在 $a_T=2.55$、$\sigma_A=1.02$、$\mu_E=0.17$，與已發表值一致。
#
# 右圖是 $\sigma_T$ 的剖面概似，紅色虛線是單一參數的 95% 界線（下降 1.92）。$\sigma_T$ 從 0.08（計算的最小值）到約 0.36 都在界線之內。一個標準差換成倍數，0.08 是 1.2 倍，0.36 是 2.3 倍，這是完全不同的物理意義，而 27 顆目標分不出來。表 3 的 0.150 應該讀成「資料支持的寬範圍中的一點」。
#
# ### 數值上要小心的地方
#
# - **對數裡的零。** 目標若遠離所有來源，$\lambda$ 可能小到下溢，$\ln\lambda=-\infty$ 會毀掉最佳化。背景項 $\mu_E\lambda_0$ 提供下限，因此 $\mu_E$ 不宜固定為零。
# - **區域最佳解。** 換幾組起始值，確認概似相同。PyEEPAS 的階段二預設使用多個起點。
# - **撞到邊界。** 估計值落在設定的上下界時，要放寬界線重估，或畫剖面概似確認。
# - **單位。** $a_T$ 以天為準，換成年要減 $\log_{10}365.25=2.56$。$\sigma_A$ 以公里為準，座標若用公尺，$\sigma_A$ 要乘 1000。
#
# ## 8.12 目錄不夠長時，以及三種延伸
#
# ### 時間完整度
#
# 規模 $m$ 的目標，需要多長的歷史才收得到大部分前兆貢獻？對所有可能的來源規模 $z$，以它們對目標 $m$ 的貢獻 $\eta(z)g(m\mid z)e^{-\beta z}$ 加權，平均時間核在 $L$ 年內累積的比例：
#
# $$
# p(L,m)=\frac{\int \eta(z)\,g(m\mid z)\,e^{-\beta z}\,F_z(L)\,dz}{\int \eta(z)\,g(m\mid z)\,e^{-\beta z}\,dz}.
# $$
#
# 其中 $F_z(L)=\Phi[(\log_{10}L-a_T-b_Tz)/\sigma_T]$ 是時間核的累積分布，代入時 $L$ 要換成天。

# %% tags=["remove-input"]
c = D['completeness']; fig = go.Figure()
for M, color, dash in zip(('5.0', '6.0', '7.0'), (ACCENT, PALETTE[1], PALETTE[2]), ('solid', 'dash', 'dot')):
    fig.add_scatter(x=c['years'], y=c['p'][M], mode='lines', name=f'目標 M {M}', line=dict(color=color, dash=dash, width=3))
fig.add_scatter(x=[52, 62, 62, 52], y=[0, 0, 1.05, 1.05], fill='toself', mode='none', fillcolor='rgba(229,188,118,.35)', name='1960 年起的目錄在測試期的長度（52–62 年）', hoverinfo='skip')
fig.update_xaxes(type='log', range=[np.log10(5), np.log10(500)], tickvals=[5, 10, 20, 50, 100, 200, 500], title_text='目錄長度 L（年）'); fig.update_yaxes(title_text='收到的前兆貢獻比例', range=[0, 1.05])
apply_layout(fig, title='目標越大，需要的歷史越長（義大利 EEPAS-NW 參數）', height=410, legend=dict(orientation='h', y=-.24)); fig

# %% [markdown]
# 以表 3 的參數計算，62 年的目錄能收到規模 5 目標 99.9% 的貢獻、規模 6 的 86%，規模 7 只有 17%。**義大利 EEPAS 對 M7 的預報，超過八成的前兆貢獻發生在目錄開始之前。** 這時模型會系統性低估大目標的率，而 $\Delta(m)$ 幫不上忙：它補的是規模門檻，不是時間。
#
# Rhoades 等（2020）提出兩種補法。記時變部分為 $v$、$p=p(L,m)$：
#
# $$
# \lambda_A=[\mu_E+(1-\mu_E)(1-p)]\,\lambda_0+v,\qquad
# \lambda_B=\mu_E\lambda_0+\frac{v}{p}.
# $$
#
# $\lambda_A$ 把缺的份量交給背景，$\lambda_B$ 放大現有的前兆訊號，兩者的長期平均都正確，再取加權組合。$p$ 很小時，$\lambda_B$ 會把少數幾顆來源放大數倍，誤差也跟著放大。
#
# 四個時間量容易混淆，讀文獻時要分清楚。
#
# | 名稱 | 從哪裡到哪裡 | 本站的值 |
# |---|---|---|
# | 目錄前置時間（catalogue lead time） | 目錄起點 → 目標 | 52–62 年 |
# | 輸入延遲（delay） | 資料截止 → 發報 | 50 天 |
# | 預報期限（horizon） | 發報 → 窗末 | 91.31 天 |
# | 歷史時間差（time lag） | 資料截止 → 目標 | 50–141 天 |
#
# ### 延伸一：沿著互換線混合
#
# 若面積與時間可以互換，那麼 $a_T$ 增加 $\Delta a$ 時，$\sigma_A^2$ 應縮小為 $10^{-\Delta a}$ 倍，乘積 $\sigma_A^2\,10^{a_T}$ 保持不變。Rastin 等（2021）在加州與紐西蘭有系統地改變其中一個參數、重估另一個，得到的關係接近這條線。他們再取線上的三組參數（$\Delta a=-0.5,0,+0.5$）各算一份預報，等權平均。這相當於放寬「單一尺度」的假設：同一顆來源可以同時代表「近而慢」與「遠而快」的前兆。
#
# 上一節的概似曲面沒有顯示這條線：固定其他參數時，義大利的最佳 $\sigma_A$ 在 $a_T$ 由 1.9 到 2.7 之間都停在 1.0 公里附近。兩個結果的作法不同（加州與紐西蘭的研究有更多目標，也重估其他參數），不能直接說誰對誰錯。但這提醒我們，互換線是需要在每個地區重新檢查的假設，不能直接搬用。
#
# ### 延伸二：EAS，把未來主震的餘震也算進去
#
# EEPAS 預報的是主震，目標目錄卻包含餘震。EAS（EEPAS with aftershocks；Rhoades 2009）對每個可能的未來主震，再加上它會帶來的餘震：
#
# $$
# \lambda_{\rm EAS}=\mu_E\lambda_0+\lambda_M+\int_{t_f}^{t}\!\!\int\!\!\iint
# \lambda_M(u,\mathbf r,m')\;k_A(t-u,\mathbf x-\mathbf r,m\mid m')\,d\mathbf r\,dm'\,du .
# $$
#
# 看起來是高維積分，但有兩個簡化。第一，餘震的時間尺度（天）遠短於前兆的時間尺度（年），時間卷積近似為原來的時間核。第二，主震位置是變異 $\sigma_A^210^{b_Am_i}$ 的常態，餘震相對主震的位移是變異 $\sigma_U^210^{m'}$ 的常態，兩個獨立常態相加仍是常態，變異相加：
#
# $$
# s_{\rm EAS}^2=\sigma_A^2\,10^{b_Am_i}+\sigma_U^2\,10^{m'} .
# $$
#
# 以 M4 來源、M6 主震為例，$s^2=10.96^2+(0.006\times10^3)^2=120+36=156$，$s=12.5$ 公里，只比原來的 11.0 公里略寬。在加州與日本關東的獨立測試期，EAS 每顆目標約多 0.1 的資訊增益；從 PPE 到原始 EEPAS 則是約 0.5。
#
# ### 延伸三：與短期模型混合
#
# 觸發與前兆的時間尺度不同，可以相加。Rhoades 等（2022）回顧的 Janus 模型以 $(1-q)\lambda_{\rm EEPAS}+q\lambda_{\rm ETAS}$ 組合兩者：預報期限只有幾天時 ETAS 占絕大部分，紐西蘭超過約 6 個月、加州超過約 2 年之後，EEPAS 成為主要成分。{doc}`第 11 頁 <p11_ensembles_research>`會說明怎麼估計與檢驗這種組合。
#
# ## 8.13 義大利的 EEPAS 預報
#
# 把同一套計算對測試期的 40 個窗、177 格、25 個規模箱全部做一次，就得到 EEPAS 的標準預報。下圖是 40 次滾動預報的合計，紅點是事後的目標地震。

# %% tags=["remove-input"]
eepas = italy_models.get_forecast('EEPAS', 'testing'); ppe = italy_models.get_forecast('PPE', 'testing')
targets = italy.target_events(italy.experiment_catalog(), 'testing')
fig = plot_forecast_map(eepas.sum(axis=(0, 2)), targets=targets, title=f'EEPAS：40 窗合計期望 {eepas.sum():.2f} 顆（實際 {len(targets)} 顆）')
fig

# %% tags=["remove-input"]
ratio = eepas.sum(axis=(0, 2))/ppe.sum(axis=(0, 2))
fig = go.Figure(go.Histogram(x=np.log10(ratio), nbinsx=30, marker_color=ACCENT))
fig.add_vline(x=0, line_dash='dash', line_color=QUAKE_COLOR)
fig.update_xaxes(title_text='每格的 EEPAS／PPE 期望數比', tickvals=np.log10([.1, .2, .5, 1, 2, 5]), ticktext=['0.1', '0.2', '0.5', '1', '2', '5']); fig.update_yaxes(title_text='格數')
apply_layout(fig, title=f'EEPAS 在 {int((ratio > 1).sum())} 格高於 PPE，在 {int((ratio < 1).sum())} 格較低', height=340); fig

# %% [markdown]
# 兩份預報的總數接近（14.44 與 14.01），空間分配不同：PPE 的 Cauchy 核帶寬 30 公里、尾巴很長，把率鋪得很平；EEPAS 的主要來源 $s_i$ 只有 8 到 15 公里，率集中在過去 10 到 40 年有較多 M3.5–4.4 活動的地方。兩者都低於實際的 25 顆，這和學習期地震率較低有關，評分留到{doc}`第 10 頁 <p10_testing>`。
#
# ## 8.14 二十年的檢驗紀錄
#
# 單一地區、27 顆目標的學習概似，不足以判斷一個模型有沒有預報能力。EEPAS 的證據主要來自換地區、換時間的獨立測試。
#
# | 研究 | 測試方式 | 結果 |
# |---|---|---|
# | 紐西蘭（2004） | 1965–2000 年 M>5.75，擬合 | $\ln L$：SUP −785.8、PPE −785.2、EEPAS −767.5 |
# | 加州（2004） | 參數由紐西蘭搬來，不重估 | 預期 37.9 顆、實際 40 顆；$\ln L$ 比 PPE 高 34.8 |
# | 加州、關東（2009） | 前 10 年擬合、後 10 年測試 | 每顆目標比 PPE 多約 0.5（加州 0.7、關東 0.2） |
# | 日本本土（2011） | 三個規模級距分別擬合 | 機率增益 1.27（M4 級）、1.52（M4.5 級）、2.77（M5 以上） |
#
# 加州的結果最有說服力，因為 EEPAS 的核心參數完全沒有看過加州的資料。原作者另外做了隨機化對照：把目標地震的時間、規模、位置分別打亂 1000 次，EEPAS 對打亂目錄的概似中位數都低於真實目錄，表示三個核各自都有貢獻，並非只靠空間平滑。
#
# 日本的結果說明增益隨目標規模上升，這和 Ψ 是大地震現象的想法一致。同一研究也發現，把一個級距的參數套到另一個級距，表現會比 PPE 還差（增益 0.61 與 0.74）。**EEPAS 的參數不能跨目標規模搬用。**
#
# **機率增益**是每顆目標平均資訊增益的指數。2.77 表示：在實際發生地震的地方，EEPAS 給的率（調整總數後）平均是 PPE 的 2.77 倍。個別地震的增益從 0.05 到 20 都有，平均值不能拿來保證任何一顆地震。
#
# ## 8.15 和前面的模型相比，EEPAS 多了什麼
#
# | | SUP | PPE | ETAS | EEPAS |
# |---|---|---|---|---|
# | 解釋不了什麼，才需要下一個 | 空間差異 | 時間變化 | 觸發之前的長期升高 | 短期觸發 |
# | 新增的假設 | 率固定且均勻 | 大震附近較危險 | 每顆地震立刻觸發後代 | 每顆地震依尺度預告更大的地震 |
# | 主要來源規模 | — | M≥5 | 各種規模，近期為主 | M3.5–4.4，10–40 年前 |
# | 時間核 | 常數 | $1/t$ | 立即高峰、冪次衰減 | 對數常態，數十年 |
# | 期望數怎麼算 | 乘法 | 數值空間積分 | 需模擬後代 | 全部是 CDF 差 |
#
# 還有幾個限制應該一起記住。EEPAS 預報的是率，沒有指出哪顆小震是哪個大震的前兆。預報期間新發生的地震，要等下一次發報、且超過 50 天才會進入模型。義大利的參數只由 27 顆目標決定。Ψ 的物理成因仍未確立，EEPAS 的預報能力也不能當成物理機制的證明。
#
# ## 8.16 速查表
#
# | 量 | 公式 | 義大利 NW 參數 |
# |---|---|---|
# | 目標規模中心 | $a_M+b_Mm_i$，散布 $\sigma_M$ | $1.22,\ 1,\ 0.25$ |
# | 時間中位數（天） | $10^{a_T+b_Tm_i}$，散布 $\sigma_T$ | $2.55,\ 0.35,\ 0.150$ |
# | 空間標準差（km） | $\sigma_A10^{b_Am_i/2}$ | $\sigma_A=1.00,\ b_A=0.52$ |
# | 產能 | $\eta=b_M(1-\mu_E)e^{-\beta[a_M+(b_M-1)m_i+\beta\sigma_M^2/2]}/E(w)$ | 0.0321 |
# | 規模門檻補償 | $\Delta(m)=\Phi[(m-a_M-b_Mm_0-\beta\sigma_M^2)/\sigma_M]$ | $\Delta(5)\approx1$ |
# | 背景份額 | $\mu_E$ | 0.18 |
# | 輸入延遲 | $\tau_d$ | 50 天 |
# | 時空互換 | $\sigma_A^2\,10^{a_T}$ 不變 | 需逐區檢查 |
#
# 讀一篇新的 EEPAS 論文時，可以依序檢查：$m_0$ 與 $m_T$ 差多少；目錄多長，對目標規模的時間完整度多少；等權還是降權；哪些參數固定；目標有幾顆；時間核有沒有 $\ln10$；預報是滾動更新還是一次發出。
#
# ## 參考資料與延伸閱讀
#
# 建議的閱讀順序是先讀 2022 年回顧，再讀 2023 年義大利應用的附錄 A，最後回到 2004 年原論文。
#
# - Rhoades、Rastin 與 Christophersen（2022），[A 20-Year Journey of Forecasting with the “Every Earthquake a Precursor According to Scale” Model](https://doi.org/10.3390/geosciences12090349)。免費全文。涵蓋 Ψ、公式、各種延伸與七個未解問題，是最好的入口。
# - Biondini、Rhoades 與 Gasperini（2023），[Application of the EEPAS earthquake forecasting model to Italy](https://doi.org/10.1093/gji/ggad123)。[免費機構典藏](https://www.earth-prints.org/handle/2122/17084)。本頁的參數來自表 3，公式對照附錄 A；讀的時候留意 8.8 節提到的 A9 排印。
# - Rhoades 與 Evison（2004），[Long-range Earthquake Forecasting with Every Earthquake a Precursor According to Scale](https://doi.org/10.1007/s00024-003-2434-9)。原始論文。重點看他們怎麼由尺度關係走到模型，以及為何決定不估全部參數。
# - Christophersen、Rhoades 與 Hainzl（2024），[Algorithmic Identification of the Precursory Scale Increase Phenomenon in Earthquake Catalogs](https://doi.org/10.1785/0220240233)。[免費機構典藏](https://gfzpublic.gfz.de/rest/items/item_5029405_4/component/file_5029659/content)。兩套辨識演算法、隨機化對照與表 2 的多重辨識迴歸。
# - Rastin、Rhoades 與 Christophersen（2021），[Space–Time Trade-Off of Precursory Seismicity in New Zealand and California](https://doi.org/10.3390/app112110215)。免費全文。互換線與三點混合。
# - Rhoades、Rastin 與 Christophersen（2020），[The Effect of Catalogue Lead Time on Medium-Term Earthquake Forecasting](https://doi.org/10.3390/e22111264)。免費全文。時間完整度與兩種補償。
# - Rhoades（2009），[Long-range earthquake forecasting allowing for aftershocks](https://doi.org/10.1111/j.1365-246X.2008.04083.x)。EAS 的推導。
# - Rhoades（2007），Application of the EEPAS Model to Forecasting Earthquakes of Moderate Magnitude in Southern California，*Seismological Research Letters* 78(1), 110–115。目標門檻太低時，參數會去遷就餘震的實例。
# - Warton 等（2006），[Bivariate line-fitting methods for allometry](https://doi.org/10.1017/S1464793106007007)。OLS、RMA 與 Deming 各自回答什麼問題，寫得最清楚的一篇。
# - Bell 與 Jones（2015），[Explaining Fixed Effects](https://doi.org/10.1017/psrm.2014.7)。群內與群間斜率的分解。
# - [PyEEPAS 公開程式](https://github.com/phonchi/EEPAS)，MIT 授權。8.11 節的指令與本站的交叉核對都使用 commit `3bc8b258`。
