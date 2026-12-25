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
# # 0. 第一次來，先讀這頁：地震的五個規律
#
# 這一頁給沒有學過地震學的你。讀完大約二十分鐘，不需要公式。我們跟著 2016 年義大利中部的一串地震，一次認識一個現象。每個現象都先看資料，再告訴你它叫什麼名字。後面各頁會用到的名詞，大多在這裡第一次出現。

# %% tags=["remove-input"]
from gdms_toolkit.viz import setup_plotly
setup_plotly()

# %% tags=["remove-input"]
import json
from pathlib import Path
import numpy as np
import plotly.graph_objects as go
from gdms_toolkit.viz import ACCENT, PALETTE, QUAKE_COLOR, apply_layout
import gdms_toolkit
D = json.loads((Path(gdms_toolkit.__file__).resolve().parents[1]/'book/_data/p00.json').read_text())

# %% [markdown]
# ## 0.1 一顆地震，記成一列資料
#
# 2016 年 8 月 24 日凌晨，義大利中部的小鎮 Amatrice 發生大地震。地震站收到搖晃，算出四件事：什麼時候、在哪裡、多深、多大。
#
# - **震源**是地底下開始破裂的位置，**震央**是它正上方的地面。地圖上畫的點就是震央。
# - **規模**描述地震本身有多大。這一顆是 6.2。規模有好幾種算法，本站統一用**矩規模**，寫成 Mw；它由斷層的面積、滑動量與岩石的硬度算出；很多小地震的 Mw 是用其他規模換算來的。看到「M≥5」，意思是規模 5 以上。
# - 規模和**搖晃程度**不同。規模說的是整顆地震多大；各地感受到的搖晃不一樣，通常離得越遠搖得越小，地質也有影響。
#
# 把每顆地震寫成一列，累積幾十年，就是一份**地震目錄**。本站用的義大利目錄叫 HORUS，從 1960 年開始，將近五十萬列。下面是 Amatrice 地震之後五個月內，附近規模 3 以上的地震。

# %% tags=["remove-input"]
q = np.array(D['map']); big = q[:, 2] >= 5.45; fig = go.Figure()
fig.add_scatter(x=q[~big, 0], y=q[~big, 1], mode='markers', name='規模 3.0–5.4', marker=dict(size=2 + 3*(q[~big, 2]-2.6), color=ACCENT, opacity=.45), hovertemplate='規模 %{customdata:.1f}<extra></extra>', customdata=q[~big, 2])
fig.add_scatter(x=q[big, 0], y=q[big, 1], mode='markers+text', name='規模 5.5 以上', text=[f'{m:.1f}' for m in q[big, 2]], textposition='middle right', marker=dict(size=13, color=QUAKE_COLOR, line=dict(color='white', width=1)), hovertemplate='規模 %{customdata:.1f}<extra></extra>', customdata=q[big, 2])
fig.update_xaxes(title='往東（公里，以 Amatrice 地震為原點）', range=[-62, 62], dtick=20); fig.update_yaxes(title='往北（公里）', range=[-62, 62], dtick=20, scaleanchor='x', constrain='domain'); fig.update_xaxes(constrain='domain')
apply_layout(fig, title='Amatrice 之後五個月：每個點是一顆地震的震央', height=600, legend=dict(orientation='h', y=-.18)); fig

# %% [markdown]
# 這張圖有兩件事值得注意：小地震比大地震多很多，而且大家擠在一起。接下來一件一件看。
#
# ## 0.2 規律一：小地震很多，大地震很少（Gutenberg–Richter 律）
#
# 數一數 1990 到 2011 年，義大利與周圍的地震：

# %% tags=["remove-input"]
g = np.array(D['gr']); fig = go.Figure(go.Bar(x=[f'{m:.1f} 以上' for m in g[:, 0]], y=g[:, 1], marker_color=ACCENT, text=[f'{int(n):,}' for n in g[:, 1]], textposition='outside'))
fig.update_yaxes(type='log', title='顆數（每格差十倍）', range=[1, 4.7]); fig.update_xaxes(title='規模')
apply_layout(fig, title='1990–2011 年：規模越大，顆數越少', height=380, showlegend=False); fig

# %% [markdown]
# 規模 3 以上有 6,015 顆，規模 4 以上剩 638 顆。**規模每加 1，數量大約剩十分之一。** 全世界幾乎都這樣，這個規律叫 **Gutenberg–Richter 律**，簡稱 **GR 律**，以兩位地震學家命名。
#
# 「大約剩十分之一」的精確程度，用一個數字 **b 值**表示。b 等於 1，剛好剩十分之一；b 比 1 小，大地震的比例就高一點。
#
# 為什麼要學它？大地震太少，光靠大地震很難算準「多久來一次」。有了這條規律，就能用很多小地震去推算大地震的機會。
#
# 還有一個實際的麻煩：太小的地震，儀器常常沒記到。「從哪個規模開始幾乎都記到了」，叫做**完整規模**，寫成 $M_c$。{doc}`第 3 頁 <p03_catalog_statistics>`會教怎麼估 b 值與 $M_c$。
#
# ## 0.3 規律二：大地震之後突然變多，再慢慢變少（Omori 律）
#
# 一串地震裡最大的那顆叫**主震**，之後在附近發生的叫**餘震**。看看 Amatrice 周圍 30 公里，每天有幾顆規模 3 以上的地震：

# %% tags=["remove-input"]
d = np.array(D['daily']); fig = go.Figure(go.Bar(x=d[:, 0], y=d[:, 1], marker_color=[QUAKE_COLOR if k == 0 else ACCENT for k in d[:, 0]], hovertemplate='主震後第 %{x} 天起：%{y} 顆<extra></extra>'))
fig.add_annotation(x=0, y=134, text='主震後第一天：134 顆', showarrow=True, ax=110, ay=10)
fig.update_xaxes(title='距離主震幾天'); fig.update_yaxes(title='這一天的顆數')
apply_layout(fig, title='Amatrice 主震前後，每天規模 3 以上的地震', height=380, showlegend=False); fig

# %% [markdown]
# 主震之前整整一年，只有 3 顆。主震後第一天有 134 顆，第二天剩 13 顆。之後每天有多有少，整體越來越少，兩個月後仍偶爾出現。
#
# 減少的方式很有規律：一開始掉得很快，後來越掉越慢。1894 年，日本學者大森房吉（Omori）發現，餘震發生的快慢，大致和「經過的時間」成反比：時間拉長十倍，發生率大約剩十分之一。這就是 **Omori 律**。後來 Utsu（宇津德治）把它改得更有彈性，所以也叫 Omori–Utsu 律。
#
# 為什麼要學它？剛發生大地震時，大家最想問「接下來一週還會有多少」。Omori 律就是回答這個問題的起點。{doc}`第 5 頁 <p05_clustering_intensity>`會從這條規律出發。
#
# ## 0.4 規律三：最大的餘震，平均比主震小 1 級多（Båth 定律）
#
# 餘震裡最大的一顆會有多大？許多序列平均起來，它比主震小約 1.2。這叫 **Båth 定律**，以瑞典地震學家 Markus Båth 命名。
#
# 「平均」兩個字很重要。義大利這五次，差距多半比較小（都只算主震後 30 天、50 公里以內）：
#
# | 主震 | 主震規模 | 最大餘震 | 相差 |
# |---|---|---|---|
# | Umbria–Marche 1997 | 6.0 | 5.6 | 0.4 |
# | L’Aquila 2009 | 6.3 | 5.5 | 0.8 |
# | Emilia 2012 | 6.1 | 5.9 | 0.2 |
# | Amatrice 2016 | 6.2 | 5.5 | 0.7 |
# | Norcia 2016 | 6.6 | 5.0 | 1.6 |
#
# 有的只差 0.2，有的差 1.6。所以 Båth 定律適合描述很多次地震的平均，不能拿來保證「下一顆一定小很多」。
#
# Amatrice 還給了更大的教訓。10 月 30 日，附近的 Norcia 發生規模 6.6 的地震，比 8 月的「主震」還大。把這兩個月看成同一串，Norcia 才是主震，8 月那顆就變成**前震**。**誰是前震、主震、餘震，要事後回頭看才知道。** 做預報時還不知道結局，所以很多模型乾脆不分類。
#
# ## 0.5 規律四：地震喜歡擠在一起（叢集）
#
# 把義大利切成 177 個方格，每格邊長約 42 公里。1960 到 2021 年規模 2.5 以上的地震，有 55% 落在最活躍的 18 格，而這些格子只占一成。時間上也一樣：安靜很久，然後一次來一大串。這種成群出現的現象叫做**叢集**。
#
# 叢集有兩種可能的原因，後面會一直用到：
#
# - 有些地方本來就容易地震，例如活動斷層附近。這種長期、平穩的部分叫**背景**。
# - 一顆地震改變了周圍的受力，讓別的地震提早發生。這叫**觸發**。
#
# 把背景和觸發分開，是地震統計最重要的工作之一。
#
# ## 0.6 規律五：有些大地震之前，小地震先變多
#
# Omori 律和 Båth 定律講的是大地震**之後**。研究者也往前看：有些大地震發生前幾年到幾十年，附近的中小地震會變多，也變大一點。紐西蘭的 Evison 與 Rhoades 整理了許多案例，把這個現象叫做**前兆尺度增加**，代號是希臘字母 **Ψ**（讀作 psi）。**前兆**指的就是「發生在大地震之前、可能透露一點消息的變化」。
#
# Omori 律看的是震後幾小時到幾個月，Ψ 看的是震前幾年到幾十年。不過，小地震變多之後，也常常什麼大事都沒有。所以它不能用來喊「要地震了」，頂多把機會往上調一點；調多少、有沒有用，要拿成功和落空的例子一起檢驗。這是{doc}`第 8 頁 <p08_psi_eepas>`的主題。
#
# ## 0.7 預報：把規律變成一個可以檢查的數字
#
# 沒有人能說出下一顆大地震的時間和地點。我們能做的是**預報**：先說好範圍，再給一個數字。例如：
#
# > Norcia 所在的方格，2016 年 9 月 30 日起三個月，規模 5 以上的地震，0.014 顆。
#
# 0.014 顆不是「地震的碎片」，它是**期望數**：同樣的情況重複一千次，平均共有 14 顆。如果地震一顆一顆獨立地來，數字又這麼小，它也差不多等於「至少來一顆的機率」，約 1.4%。
#
# 幾個常用的詞：
#
# - **率**：單位時間內平均幾顆，例如每年 1.2 顆。
# - **窗**：預報管的那段時間，本站多半用三個月。
# - **發報**：把預報寫下來、交出去的那一刻。之後才發生的事，一律不能偷看。
# - **學習期**與**測試期**：先用 1990 到 2011 年的資料調整模型，再用 2012 到 2021 年的地震打分數。就像先練習、再考試，考題不能先看過。
# - **目標地震**：拿來打分數的地震，本站是規模 5 以上。
#
# ## 0.8 兩個主角：ETAS 與 EEPAS
#
# **模型**就是把規律寫成算式，讓它自動算出每格、每個窗的期望數。本站有兩個主角，都用已經發生的地震來預報未來，但記得的時間長短不同。
#
# | | ETAS | EEPAS |
# |---|---|---|
# | 想法 | 每顆地震都可能觸發下一代，像傳染病一代傳一代 | 每顆地震都替幾年到幾十年後、附近、更大的地震加一點機會 |
# | 用到的規律 | GR 律、Omori 律、觸發 | GR 律、Ψ |
# | 擅長 | 大地震後幾小時到幾個月 | 幾個月到幾十年 |
# | 名字的意思 | 流行型餘震序列（epidemic-type aftershock sequence） | 每顆地震都是依規模而定的前兆（every earthquake a precursor according to scale） |
# | 在哪裡學 | {doc}`第 6 頁 <p06_etas>`、{doc}`第 7 頁 <p07_short_term>` | {doc}`第 8 頁 <p08_psi_eepas>` |
#
# 要說主角厲害，得有人陪考。本站用兩個簡單的模型當參考：**SUP** 假設每個地方、每一天都一樣；**PPE** 假設越靠近過去的大地震，機會越高。和它們一比，才知道加進觸發或前兆之後，預報有沒有變好。它們在{doc}`第 4 頁 <p04_spatial_baselines>`。
#
# ```{admonition} 其他會遇到的模型
# :class: dropdown
# - **SVP**：把過去的小地震抹成一張固定的地圖（第 4 頁）。
# - **R–J**（Reasenberg–Jones）：把 GR 律和 Omori 律相乘，只管一個主震的餘震（第 7 頁）。
# - **STEP**：把許多條 R–J 曲線畫到地圖上（第 7 頁）。
# - **混合模型**：把幾個模型加權合起來（第 11 頁）。
# ```
#
# 同一格、同一個三個月，不同想法會給出不同數字：

# %% tags=["remove-input"]
f = D['cell']['forecast']; names = dict(SUP='均勻（SUP）', PPE='靠近過去的地震（PPE）', EEPAS='小地震當前兆（EEPAS）', ETAS='觸發下一代（ETAS）')
fig = go.Figure(go.Bar(y=list(names.values()), x=[f[k] for k in names], orientation='h', marker_color=[PALETTE[3], PALETTE[2], ACCENT, PALETTE[1]], text=[f'{f[k]:.4f}' for k in names], textposition='outside'))
fig.update_xaxes(title='三個月內規模 5 以上的期望數', range=[0, .044]); fig.update_yaxes(autorange='reversed')
apply_layout(fig, title='同一格，四個模型的答案（2016 年 9 月 30 日起）', height=330, showlegend=False); fig

# %% [markdown]
# ETAS 給得最高，因為它看到了 Amatrice 之後五週的密集小地震，觸發還在進行。PPE 和 EEPAS 規定不用最近 50 天的資料，還沒看到這一串。後來這一格發生了 4 顆，包含規模 6.6 的 Norcia。
#
# ## 0.9 第三個主題：怎麼檢驗
#
# 模型寫得再漂亮，也要和真實地震對答案。這是 ETAS、EEPAS 之外，本站的第三個重點。只看一格一次，說不準。把所有方格、所有窗合起來，問兩個問題。
#
# **第一，合不合理？** 模型說十年共 12 顆，實際來了 25 顆，這樣的落差算不算離譜？這類檢查叫**檢定**。國際上有個專門替地震預報打分數的合作計畫，叫 **CSEP**，本站的檢查方法多半來自它。
#
# **第二，誰比較準？** 看真正發生地震的地方，哪個模型事先給的率比較高，同時沒有到處亂報。一份預報事先給了實際結果多高的機會，這個分數叫做**概似**。兩個模型的分數取對數相減，再平均到每顆地震，就是**資訊增益**。增益大於 0，表示在這批地震上，前面那個模型比較準。
#
# {doc}`第 2 頁 <p02_counts_likelihood>`教概似，{doc}`第 10 頁 <p10_testing>`教檢定與評分。
#
# ## 0.10 接下來怎麼讀
#
# | 你想要 | 建議路線 |
# |---|---|
# | 先有整體概念 | 這一頁 → 第 1 頁的 1.1 到 1.3 節 → {doc}`第 9 頁 <p09_model_comparison>` |
# | 照順序學起來 | 第 1 頁到第 11 頁，一次讀一頁 |
# | 直接接研究 | 首頁列了三條研究路線 |
#
# 三個小工具幫你讀長頁：
#
# - **左側目錄**可以展開每一頁的小節，直接跳到想看的地方。
# - **有虛線底線的詞**可以點，會跳出一句話的解釋。
# - **收合的區塊**放程式碼、較少用到的方法與細部推導。第一次讀可以全部跳過，主線不會斷。
#
# ## 0.11 一句話複習
#
# | 名詞 | 一句話 |
# |---|---|
# | 規模 | 地震本身的大小，和你感覺到的搖晃不同 |
# | 地震目錄 | 每顆地震一列的紀錄表 |
# | Gutenberg–Richter 律、b 值 | 規模加 1，數量剩約十分之一；b 值描述剩多少 |
# | 完整規模 $M_c$ | 這個規模以上，幾乎每顆都記到了 |
# | Omori 律 | 餘震一開始來得最快，之後發生率大致和時間成反比 |
# | Båth 定律 | 最大餘震平均比主震小約 1.2 |
# | 叢集 | 地震在時間和空間上成群出現 |
# | 背景、觸發 | 本來就會有的地震；被別的地震引起的地震 |
# | 前兆、Ψ | 大地震前可能出現的變化；小地震先變多變大的現象 |
# | 期望數 | 同樣情況重複很多次，平均幾顆 |
# | 概似、資訊增益 | 預報讓結果多不意外；比另一個模型好多少 |
#
# ## 參考資料與延伸閱讀
#
# - USGS，[Can you predict earthquakes?](https://www.usgs.gov/faqs/can-you-predict-earthquakes)。免費。用一般人的語言說明預測與預報的差別。
# - Mizrahi 等（2024），[Developing, Testing, and Communicating Earthquake Forecasts](https://doi.org/10.1029/2023RG000823)。免費全文。先讀 Plain Language Summary。
