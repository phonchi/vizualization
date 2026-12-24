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
# # 18. 花蓮案例：同一場地震，不同觀測回答什麼
#
# 前面分別讀過各類觀測，現在把它們放回 2024 年 4 月 3 日花蓮 $M_L\,7.2$
# 地震。當地發震時間約為上午 7 時 58 分，對應 UTC 4 月 2 日 23 時 58 分。
# 這個時間轉換是共同時間軸的起點，但不同站的震波到時仍會晚於發震時刻。
#
# 本章不把四類資料當作四張獨立的贊成票。先問每一類資料理應對什麼過程
# 敏感，再看它是否在相應時間尺度出現可辨認的變化。地震目錄與波形並非
# 彼此獨立，因為目錄本來就由波形建構；地下水和地磁也有各自共享的背景。
#
# | 資料 | 本章測站／範圍 | 主要比較對象 |
# |---|---|---|
# | 地震目錄 | 本書春季目錄 | 主震後事件的時空分布 |
# | 波形 | HWA 花蓮站 | 起振、持續時間及分量 |
# | 地下水 | TUN 壯圍等井 | 振盪與較持久的水位偏移 |
# | 地磁 | XCG 新城 | 主震時窗與日常背景 |
#
# 站點位置不同，所以水位和磁場不能被視為震源處的直接量測。GNSS 需要
# 另有已解算位移產品才可加入，本章不包含這項成果。
#
# %% tags=["remove-input"]
from gdms_toolkit.viz import setup_plotly
setup_plotly()

# %% tags=["remove-input"]
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import plotly.express as px
from plotly.subplots import make_subplots

import gdms_toolkit as gt
from gdms_toolkit.download import CACHE_DIR
from gdms_toolkit.viz import PALETTE, ACCENT, QUAKE_COLOR, SEQUENTIAL, apply_layout

EQ_UTC = pd.Timestamp("2024-04-02 23:58:11", tz="UTC")

# %% [markdown]
# ## 18.1 從事件分布建立背景
#
# 先看主震後三十天的目錄點，顏色表示距主震的天數。這是一個時間切片，
# 不是以親代機率判定出的 ETAS 家族；圖中也可能包含區域背景活動。
# 把它稱為主震後事件分布，比先假設所有點都由主震觸發更精確。
#
# %% tags=["remove-input"]
cat_csv = CACHE_DIR / "catalog_2024spring.csv"
if cat_csv.exists():
    cat = pd.read_csv(cat_csv, parse_dates=["time"])
else:
    cat = gt.gdms_earthquake_catalog(gt.GDMSSession(), "2024-03-01", "2024-06-30",
                                     min_ml=3)
    cat.to_csv(cat_csv, index=False)
main = cat.loc[cat.ML.idxmax()]
print(f"主震：{main.time} UTC（當地時間 4/3 07:58） ML {main.ML} "
      f"深度 {main.depth} km ({main.latitude:.3f}N, {main.longitude:.3f}E)")

# 餘震時空分布：主震後 30 天
aft = cat[(cat.time >= main.time) &
          (cat.time <= main.time + pd.Timedelta(days=30))].copy()
aft["days"] = (aft.time - main.time).dt.total_seconds() / 86400
fig = px.scatter_map(aft, lat="latitude", lon="longitude",
                     size=2 ** aft.ML / 8, color="days",
                     color_continuous_scale=SEQUENTIAL,
                     zoom=7, center=dict(lat=24.0, lon=121.6),
                     map_style="carto-positron", height=560,
                     labels={"days": "主震後天數"})
apply_layout(fig, title="主震後 30 天事件分布（顏色＝發生時間）", hovermode="closest")
fig

# %% [markdown]
# 密集點帶提示活動區域，也顯示後續事件未必集中在單一位置。要將它解釋
# 為某一斷層上的破裂，還需深度、震源機制與重定位結果。Zheng et al.（2024）
# 的研究進一步結合波形與大地測量資料建立震源模型，示範的是更完整的
# 推論，不是單憑震央圖描線。
#
# ## 18.2 波形讓事件時間具體可見
#
# 三分量波形在同一時間軸上顯示強烈震動。主震紅線與到站訊號之間的差異
# 包含傳播時間；繪圖為了瀏覽而減少顯示點數，不適合從這張圖讀取精確峰值
# 或逐樣本到時。物理振幅仍需儀器響應校正。
#
# %% tags=["remove-input"]
st = gt.read_waveform(CACHE_DIR / "edu-wave-hualien2024.mseed")
fig = make_subplots(rows=3, cols=1, shared_xaxes=True, vertical_spacing=0.04,
                    subplot_titles=[tr.id for tr in st])
for i, tr in enumerate(st, 1):
    x = pd.to_datetime(tr.times("timestamp"), unit="s", utc=True)
    step = 10  # 100 Hz → 10 Hz 顯示用降頻
    fig.add_trace(go.Scattergl(x=x[::step], y=tr.data[::step], mode="lines",
                               line=dict(color=PALETTE[i - 1], width=0.8)), i, 1)
for row in (1, 2, 3):
    fig.add_vline(x=str(EQ_UTC), line_dash="dash", line_color=QUAKE_COLOR,
                  row=row, col=1)
apply_layout(fig, height=600, showlegend=False, hovermode=False,
             title="花蓮站三分量波形（UTC；紅線＝發震時刻）")
fig

# %% [markdown]
# ## 18.3 地下水：四口井，四種反應
#
# 地下水可能在震波經過時振盪，也可能震後停在不同水位。這些形狀涉及不同機制與
# 時間尺度，要分別檢查。先看一秒資料，主震前一分鐘到後五分鐘。
#
# %% tags=["remove-input"]
import json
from pathlib import Path
P2 = json.loads((Path(gt.__file__).resolve().parents[1] / "book/_data/part2.json").read_text())["step"]
NAMES = dict(TUN="壯圍，宜蘭", DON="東和，雲林", NAB="那菝，臺南", CHI="赤山，屏東")
gw_s = {s: gt.read_groundwater(CACHE_DIR / "edu-gw-hualien2024.tgz", s, start="2024-04-02",
                               end="2024-04-03", resample=None).water_level_cm for s in NAMES}
fig = make_subplots(rows=4, cols=1, shared_xaxes=True, vertical_spacing=0.06,
                    subplot_titles=[f"{s}（{n}），距震央 {P2[s]['dist']:.0f} km" for s, n in NAMES.items()])
for i, s in enumerate(NAMES, 1):
    w = gw_s[s].loc[EQ_UTC - pd.Timedelta("1min"): EQ_UTC + pd.Timedelta("5min")]
    fig.add_trace(go.Scattergl(x=w.index, y=w - w.iloc[:60].median(), mode="lines",
                               line=dict(color=PALETTE[0], width=1.2)), i, 1)
    fig.add_vline(x=str(EQ_UTC), line_dash="dash", line_color=QUAKE_COLOR, row=i, col=1)
fig.update_yaxes(title_text="cm")
apply_layout(fig, height=760, showlegend=False, hovermode=False,
             title="主震前後的水位變化，1 秒取樣（UTC；各圖縱軸不同）")
fig

# %% [markdown]
# 四口井都有強烈的振盪，而且離震央越遠，開始得越晚。以水位首次超出平常雜訊的時刻計算：
#
# | 井 | 震央距離 | 首次異動 | 視速度 | 振盪峰谷差 | 震後 30 分鐘的偏移 |
# |---|---|---|---|---|---|
# | 壯圍 TUN | 99 km | 19 秒 | 5.3 km/s | 129 cm | **+85.0 cm** |
# | 東和 DON | 104 km | 20 秒 | 5.3 km/s | 58 cm | **+7.1 cm** |
# | 那菝 NAB | 153 km | 27 秒 | 5.7 km/s | 15 cm | +0.2 cm |
# | 赤山 CHI | 173 km | 30 秒 | 5.8 km/s | 6 cm | −0.2 cm |
#
# 視速度是震源到井的直線距離（深度取 19.7 公里）除以走時，落在地殼 P 波速度的範圍附近。
# 水位計每秒記一次，判定門檻也會延後一點，所以這只是合理性檢查，不能拿來定位。
# 但它有很大的價值：**到時依距離遞增，證明這是震波造成的，也再次證明時間軸是對的**
# （{doc}`第 14 章 <03_groundwater>`的時區檢查）。
#
# ### 偏移要和平常的變動比
#
# 85 公分顯然不尋常，那 7.1 公分和 0.2 公分呢？做法是建立**對照分布**：對主震前一個月
# 的每一分鐘，計算完全相同的統計量（後段 30 分鐘平均減去前段 30 分鐘平均，中間空
# 20 分鐘讓振盪平息），看主震的值排在哪裡。
#
# | 井 | 主震偏移的大小 | 平常的 95% 分位 | 平常的最大值 | 判讀 |
# |---|---|---|---|---|
# | 壯圍 | 85.0 | 0.37 | 0.98 | 遠超過平常 |
# | 東和 | 7.1 | 0.64 | 1.6 | 遠超過平常 |
# | 那菝 | 0.21 | 0.43 | 1.4 | 在平常範圍內 |
# | 赤山 | 0.21 | 0.54 | 4.8 | 在平常範圍內 |
#
# 這個比較不需要假設常態或獨立，相鄰分鐘的相關也自然包含在內。它的限制是每一分鐘的
# 值高度重疊：四萬多個數字，以 80 分鐘為一段，只有不到 600 個互不重疊的時段。所以
# 「平常從未出現」最多支持 $p$ 值小於約 $1/600$，不是 $1/40000$。
#
# 後兩口井得到的結論也有內容。平常變動的 95% 分位約是 0.4–0.5 公分，所以可以說
# 「若有持久偏移，不太可能超過一公分」，但不能排除 0.2 公分的偏移。沒有偏移，不等於沒有反應：
# 同樣兩口井的秒對秒變動，在震後五分鐘放大為原來的 319 倍與 75 倍。
#
# ### 機制說到哪裡為止
#
# 觀測支持的說法是：四口井都回應了震波，近的兩口另有持久偏移。至於原因，常見的候選包括
# 震波改變含水層的滲透率或孔隙結構、斷層錯動造成的靜態應變，以及井或感測器本身受影響。
# 壯圍的紀錄在主震後平了約 13 天，像是碰到量測或井口的上限（第 14 章）；若是如此，
# 85 公分是下限。只有兩口井出現
# 偏移，也不足以說偏移隨距離怎麼衰減。
#
# 這些都是**同震**反應，發生在震波到達之後。它們說明含水層的敏感度，不提供震前資訊。
#
# ```{admonition} 本頁以前的版本說這裡沒有反應
# :class: pitfall
# 本站先前把地下水檔案當成 UTC，看的是主震前八小時的資料，因此寫下「沒有明顯反應」。
# 修正時區後，結論完全相反。留下這段紀錄，是因為它正好示範：分析流程、統計方法與措辭
# 都很謹慎，仍可能因為一個沒有檢查的欄位而全錯。
# ```
#
# ## 18.4 地磁：把紅線與日常背景放在一起
#
# 下圖仍使用一分鐘平均。總磁力與垂直分量的日常起伏提供背景輪廓；它們
# 來自同一組分量紀錄，不能算成兩次獨立的異常證據。
#
# %% tags=["remove-input"]
mag = gt.read_geomagnetic(CACHE_DIR / "edu-mag-hualien2024.tgz", "XCG",
                          start="2024-03-30", end="2024-04-06", resample="1min")
fig = make_subplots(rows=2, cols=1, shared_xaxes=True, vertical_spacing=0.08,
                    subplot_titles=("全磁力 F（由三分量計算）", "垂直分量 Z"))
fig.add_trace(go.Scattergl(x=mag.index, y=mag.F_calc, mode="lines",
                           line=dict(color=PALETTE[6], width=1.2)), 1, 1)
fig.add_trace(go.Scattergl(x=mag.index, y=mag.Z, mode="lines",
                           line=dict(color=PALETTE[2], width=1.2)), 2, 1)
for row in (1, 2):
    fig.add_vline(x=str(EQ_UTC), line_dash="dash", line_color=QUAKE_COLOR,
                  row=row, col=1)
apply_layout(fig, height=520, showlegend=False,
             title="新城（XCG）地磁，2024/03/30–04/06（UTC；nT）")
fig

# %% [markdown]
# 目前的圖未顯示一個可以直接歸因於地震的明顯變化。要再往前判斷，應沿用
# 地磁章的方法：查太空天氣、比較參考站、指定頻帶，並考慮儀器與局部干擾的
# 可能。本圖沒有完成這些識別步驟，因此也不宣稱排除所有震磁效應。
#
# 一秒資料則另有一件事。主震後兩分鐘內，垂直分量每秒的變動由 0.05 nT 升到約 2 nT，
# 水平分量由 0.12 升到約 0.6 nT。最簡單的解釋是**感測器被搖動**：磁力計在四萬多 nT
# 的背景場裡只要稍微傾斜，各分量就會改變。這種訊號隨震波到達而出現，不能當作地殼發出的
# 磁場變化，但它有一個用途：確認地磁檔案的時間確實是 UTC。
#
# ## 18.5 共同時間軸能比較什麼
#
# 四列圖把發震前後的紀錄對齊，但波形涵蓋的視窗比其他序列短。空白區域
# 表示這裡沒有展示該產品，不能視作零訊號。每列的單位和縱軸也不同，
# 只能比較各列相對自身背景的變化，不能把曲線高度當成共同效果量。
#
# %% tags=["remove-input"]
tr = st.select(channel="HHZ")[0].copy()
tr.detrend("demean")
wave_t = pd.to_datetime(tr.times("timestamp"), unit="s", utc=True)

t0, t1 = EQ_UTC - pd.Timedelta("12h"), EQ_UTC + pd.Timedelta("12h")
gw = gt.read_groundwater(CACHE_DIR / "edu-gw-hualien2024.tgz", "TUN",
                         start="2024-04-02", end="2024-04-03", resample="1min")
gw_w = gw.loc[t0:t1]
mag_w = mag.loc[t0:t1]
cat["time_utc"] = cat.time.dt.tz_localize("UTC")   # 目錄時間本就是 UTC
cat_w = cat[(cat.time_utc >= t0) & (cat.time_utc <= t1)]

fig = make_subplots(rows=4, cols=1, shared_xaxes=True, vertical_spacing=0.04,
                    subplot_titles=("地震（ML≥3）", "波形 HWA.HHZ（±30 分鐘）",
                                    "地下水位 TUN（cm）", "地磁 F XCG（nT）"))
fig.add_trace(go.Scatter(x=cat_w.time_utc, y=cat_w.ML, mode="markers",
                         marker=dict(color=QUAKE_COLOR, size=6, opacity=0.7)), 1, 1)
fig.add_trace(go.Scattergl(x=wave_t[::10], y=tr.data[::10], mode="lines",
                           line=dict(color=PALETTE[1], width=0.8)), 2, 1)
fig.add_trace(go.Scattergl(x=gw_w.index, y=gw_w.water_level_cm, mode="lines",
                           line=dict(color=PALETTE[0], width=1.5)), 3, 1)
fig.add_trace(go.Scattergl(x=mag_w.index, y=mag_w.F_calc, mode="lines",
                           line=dict(color=PALETTE[6], width=1.5)), 4, 1)
for row in range(1, 5):
    fig.add_vline(x=str(EQ_UTC), line_dash="dash", line_color=QUAKE_COLOR,
                  row=row, col=1)
fig.update_xaxes(range=[t0, t1], row=4, col=1)
apply_layout(fig, height=800, showlegend=False, hovermode=False,
             title="2024/4/3 花蓮地震：四類觀測同一時間軸（UTC）")
fig

# %% [markdown]
# 目錄中的群集、波形中的強震動與壯圍的水位階變，在這張圖上一眼可辨。地磁的
# 日變化則持續進行，看不出主震造成的長時間改變，需要更細緻的背景模型與敏感度
# 分析，才能判定有多小的效應仍可能存在。辨認各類觀測對哪些問題有資訊，
# 並不需要替它們排價值高低。
#
# 這個案例以已知地震時刻回看資料，適合研究伴隨效應與設計後續分析，
# 不能單靠它建立震前預報技巧。若想把某個水位或磁場指標加入預報模型，
# 還需要知道非地震時段出現相同指標的頻率，以及加入指標後是否比既有
# 基準提供更多預測資訊。
#
# {doc}`下一章 <08_explore_ideas>`把這兩個問題接起來：從可解釋的物理
# 反應，走到有對照、有不確定性、也能被新資料檢查的統計證據。
#
# %% [markdown]
# ## 參考資料與延伸閱讀
#
# - **案例背景・免費報告**：臺灣地震科學中心（TEC）（2024），〈[2024 M7.2 花蓮地震](https://tec.earth.sinica.edu.tw/specialEQ/pdf/20240403hwalien.pdf)〉。
#   先看主震位置、區域構造與觀測摘要，再與本章的事件時間軸對照；這是事件報告，閱讀時要留意版本與資料來源。
# - **對照資料・免費網站**：USGS（2024），〈[Hualien earthquake：事件頁 us7000m9g4](https://earthquake.usgs.gov/earthquakes/eventpage/us7000m9g4/executive)〉。
#   比較官方事件參數、震源機制與地動產品；USGS 與本章使用的規模尺度、定位結果及時間表示可能不同，先核對定義再比較數字。
# - **核心案例・開放取用論文**：Zheng et al.（2024），〈[Thrust-dominated unilateral rupture of a blind listric fault associated with the 2024 Hualien earthquake](https://doi.org/10.1038/s41598-024-82971-x)〉，*Scientific Reports*。
#   看作者如何結合地震波與大地測量資料推估破裂過程，特別注意不同觀測對斷層幾何的約束；這是超越本章時間序列對照、進一步建立震源模型的例子。
# - **臺灣比較案例・論文**：Wang et al.（2016），〈[Studies on Aftershocks in Taiwan: A Review](https://doi.org/10.3319/TAO.2016.09.12.01)〉，*Terrestrial, Atmospheric and Oceanic Sciences*；[期刊文章與全文入口](https://tao.cgu.org.tw/index.php/articles/archive/geophysics/item/1498-2016091201t)。
#   把花蓮序列放進臺灣其他地震的背景中，對照餘震分布與觸發機制；這篇早於 2024 年，提供的是比較框架，並非花蓮事件的分析結果。
