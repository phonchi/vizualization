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
# # 14. 地下水位：含水層如何回應外界擾動
#
# 上一章提醒我們，資料欄位不等於它背後的物理原因。地下水位正是一個例子：
# 井中的水面升高，可能因降雨補注、氣壓降低、抽水停止，也可能與地殼應變或
# 地震引起的滲透性改變有關。要研究地震，必須先理解平常的水位為什麼會動。
#
# ## 14.1 一口井如何感受到地震
#
# 含水層是能儲存並讓地下水流動的地層，水分布在孔隙或裂縫中。飽和含水層
# 受到較不透水地層覆蓋、地下水承受壓力時，稱為承壓含水層。壓力水頭可以
# 想像成這股壓力能把連通的水柱托高多少；井水位能否反映它，還要看井與
# 含水層如何連通。
#
# 在合適的承壓含水層與水力連通條件下，井水位變化能反映地下壓力水頭的變化。
# 含水層受壓縮時，孔隙與流體的反應可能使水位上升；但開放含水層、井內儲水、
# 排水速度及局部地質會改變這個對應。因此不能把所有地下水位都當作孔隙壓力
# 的直接量測，更不能把水位公分數直接換成地表位移公分數。
#
# 震波經過時可能造成短暫振盪；震後也可能出現較持久的水位偏移。兩者涉及的
# 時間尺度不同，未必同時出現。USGS 的地下水觀測整理顯示，不同井對同一場
# 地震可以有不同反應，甚至在離震源很遠的地方也可能受震波擾動。
#
# 在討論地震之前，我們先找兩種平常就存在的激勵：潮汐與氣壓。知道輸入何時
# 改變，觀察水位如何跟著變，有助於理解這口井對外界擾動的敏感度。
#
# ## 14.2 從測站清單認識觀測井
#
# 下表列本書資料中的觀測井。站碼能把時間序列接回位置與沿革，但含水層性質
# 仍需井的地質與施工資料，不能只用經緯度推斷。
#
# %% tags=["remove-input"]
from gdms_toolkit.viz import setup_plotly
setup_plotly()

# %% tags=["remove-input"]
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
from plotly.subplots import make_subplots

import gdms_toolkit as gt
from gdms_toolkit.download import CACHE_DIR
from gdms_toolkit.viz import PALETTE, ACCENT, QUAKE_COLOR, apply_layout

wells = gt.load_stations("GW")
wells[["station_code", "chinese_station_name", "lat", "lon",
       "elevation", "location_county", "start_time"]]

# %% [markdown]
# ## 14.3 先看一段完整的日常變化
#
# 以下使用本書儲存的 2024 年 3 月 1 日至 5 月 1 日壯圍站（TUN）資料。原始取樣間隔為
# 一秒，長時間圖先用一分鐘平均，讓日夜尺度的起伏容易閱讀。平均會減弱
# 短暫振盪，因此這張圖適合看背景，不能替代同震短窗分析。
#
# 同一份資料同時有水位、氣壓與水溫。本圖先並列水位與氣壓，看看水位變動時，
# 氣壓是否也有變化，或兩欄是否一起中斷。水溫留到後面的缺測案例再看。
#
# %% tags=["remove-input", "remove-output"]
tgz = CACHE_DIR / "edu-gw-hualien2024.tgz"
gw = gt.read_groundwater(tgz, "TUN", resample="1min")
gw.info()
gw.head(3)

# %% [markdown]
# ## 14.4 先確認時鐘：檔案裡的時間是哪一種時間
#
# 這份 CSV 的時間欄沒有寫時區。差八小時，就會把地震放在錯的地方，所以先用
# 資料自己檢查，不靠猜測。有兩個互相獨立的線索。
#
# **大氣潮。** 太陽加熱使氣壓每天起伏兩次，低緯度地區的高峰通常在當地時間早上
# 9–10 點，低谷在下午 3–4 點。把壯圍的氣壓依檔內的小時平均，若欄位是當地時間，
# 高峰應該落在 9；若是 UTC，應該落在 1 或 2。
#
# %% tags=["remove-input"]
import json
from pathlib import Path
P2 = json.loads((Path(gt.__file__).resolve().parents[1] / "book/_data/part2.json").read_text())
fig = go.Figure(go.Scatter(x=list(range(24)), y=P2["tide_p"], mode="lines+markers",
                           line=dict(color=PALETTE[1], width=2)))
fig.add_vrect(x0=8.5, x1=10.5, fillcolor=PALETTE[0], opacity=0.12, line_width=0,
              annotation_text="當地時間的典型高峰", annotation_position="top right")
apply_layout(fig, title="氣壓的平均日變化：高峰在檔內 9 時，低谷在 15 時",
             xaxis_title="檔案時間欄的小時", yaxis_title="去日平均後的氣壓（hPa）",
             showlegend=False)
fig

# %% [markdown]
# **震波。** 花蓮主震發生在 4 月 2 日 23:58:11 UTC，也就是臺灣時間 4 月 3 日 07:58:11。
# 四口井的劇烈振盪都出現在檔內的 07:58:30 之後。同一時刻若解讀為 UTC，目錄裡找不到
# 對應的地震。
#
# 兩個線索一致：地下水檔案是**臺灣時間**。本站的讀取器把它減去八小時，全站的圖都以
# UTC 呈現。地磁檔案經過同樣的檢查，則本來就是 UTC。同一個資料中心的兩種產品，
# 時間慣例可以不同，每一種都要檢查。
#
# ```{admonition} 時區錯了，會得到一個很有說服力的錯誤結論
# :class: pitfall
# 把這份檔案誤當成 UTC，主震紅線前後的水位非常平靜，你會寫下「水位沒有反應」；
# 八小時後的大跳動，則會被當成儀器維修。兩個結論都說得通，也都是錯的。
# 在解釋任何「沒有訊號」之前，先確認你看的是對的時刻。
# ```
#
# ## 14.5 水位與氣壓放在一起看
#
# 紅線標示花蓮主震的發震時刻。水位與氣壓各自使用不同縱軸，不能按曲線高度比較強弱。
#
# %% tags=["remove-input"]
fig = make_subplots(rows=2, cols=1, shared_xaxes=True, vertical_spacing=0.06,
                    subplot_titles=("水位（cm）", "氣壓（hPa）"))
fig.add_trace(go.Scattergl(x=gw.index, y=gw.water_level_cm, name="水位",
                           line=dict(color=PALETTE[0], width=1.5)), 1, 1)
fig.add_trace(go.Scattergl(x=gw.index, y=gw.pressure_hPa, name="氣壓",
                           line=dict(color=PALETTE[1], width=1.5)), 2, 1)
# 2024/4/3 花蓮地震（UTC 23:58 於 4/2）
eq_t = "2024-04-02 23:58:11"
for row in (1, 2):
    fig.add_vline(x=eq_t, line_dash="dash", line_color=QUAKE_COLOR, row=row, col=1)
fig.add_annotation(x=eq_t, y=1, yref="paper", text="M7.2 花蓮地震",
                   showarrow=False, font=dict(color=QUAKE_COLOR), xanchor="left")
apply_layout(fig, height=520, title="壯圍（TUN）觀測井，2024/03/01–05/01（UTC）",
             showlegend=False)
fig

# %% [markdown]
# 這張圖有兩件事。主震時水位在一分多鐘內上升約 85 公分，之後停在新的高度。
# 平常的潮汐起伏在那之後也幾乎消失：去掉一日平均後，標準差由 0.43 公分降到
# 0.08 公分。再往後看，水位在 996 公分附近平了約 13 天，4 月 16 日開始下降後，才又
# 出現平常的起伏。一個合理的解釋是水位碰到了某個上限，例如井口高度或感測器的量測範圍，
# 等含水層的壓力降下來，紀錄才恢復。若是如此，85 公分是實際上升量的**下限**。
# 感測器本身受影響的可能也還在；人工水位量測與井的施工資料可以分辨兩者。
# {doc}`花蓮案例 <07_case_hualien2024>`會用四口井一起比較。
#
# 因為主震前後像是兩口不同的井，**以下的背景分析只用主震前的資料。**
#
# 若水位與氣壓在某些時段呈反向變化，這與承壓含水層的氣壓反應相容，
# 但光憑視覺同步還不能估出一個通用的物理係數。降雨、抽水、潮汐和延遲反應
# 可能同時存在。後面的簡單迴歸是一個描述起點，完整分析需要把這些因素
# 及其不確定性一起考慮。
#
# ## 14.6 規律起伏提供了什麼資訊
#
# 放大到 3 月 10–17 日這八天後，可以辨認接近半日尺度的起伏。重複訊號讓我們能
# 多次比較：同樣的外界激勵，水位的振幅與延遲是否穩定？若要把變化歸於
# 地震，先要建立這種平常反應的範圍。
#
# %% tags=["remove-input"]
week = gw.loc["2024-03-10":"2024-03-17"]
fig = px.line(week, y="water_level_cm",
              labels={"Time": "時間（UTC）", "water_level_cm": "水位（cm）"},
              color_discrete_sequence=[ACCENT])
fig.update_traces(line_width=1.5)
apply_layout(fig, title="3 月 10–17 日水位：接近半日尺度的起伏", showlegend=False)
fig

# %% [markdown]
# 接近一天兩次的起伏提示半日週期成分，潮汐是其中的重要候選來源。
# 不過 M2 月球半日潮與 S2 太陽半日潮的頻率很近，氣壓也可能有日週期；
# 僅憑一週曲線數出兩個波峰，還不能把各來源分離。
#
# ## 14.7 頻譜把「多久重複一次」放到橫軸
#
# 下面將同一條水位序列表示成不同頻率的功率。橫軸改成週期後，越靠近
# 十二小時的峰，表示序列含有越明顯的半日尺度變化。這是時間圖的另一種
# 摘要，不是增加了新的觀測；峰值的寬度與高度還會受資料長度、缺測處理
# 和估計設定影響。
#
# %% tags=["remove-input"]
import numpy as np
from scipy import signal

pre = gw.loc[:"2024-04-02 22:00"]          # 只用主震前
x = pre.water_level_cm.interpolate().dropna()
freq, psd = signal.welch((x - x.mean()).to_numpy(), fs=1 / 60, nperseg=2 ** 14)
period_hr = 1 / freq[1:] / 3600
fig = go.Figure(go.Scattergl(x=period_hr, y=psd[1:], mode="lines",
                             line=dict(color=ACCENT, width=1.5)))
for p, name in [(12.42, "　半日潮 M2、S2"), (12.0, ""), (25.82, "　全日潮 K1、O1"), (24.0, "")]:
    fig.add_vline(x=p, line_dash="dot", line_color="#999")
    if name:
        fig.add_annotation(x=np.log10(p), y=1, yref="paper", text=name, xanchor="left",
                           showarrow=False, font=dict(size=12))
apply_layout(fig, title="水位功率譜（Welch 法）",
             xaxis=dict(type="log", title="週期（小時）",
                        range=[np.log10(3), np.log10(200)]),
             yaxis=dict(type="log", title="功率譜密度（cm²/Hz）", exponentformat="power"), hovermode="x")
fig

# %% [markdown]
# 接近十二與二十四小時的峰，值得與理論潮汐及氣壓頻譜對照。頻率相近
# 不等於原因已確定，還要比較相位、跨時段穩定性及外界激勵。若要把水位
# 換成含水層應變，需要另外校準水文地質響應，不能把幾公分水位變化直接
# 解讀成幾公分地殼形變。
#
# ### 要看多久，才分得開兩個潮汐
#
# M2 的週期是 12.42 小時，S2 是 12.00 小時。長度為 $T$ 的資料，頻率解析度約是 $1/T$。
# 要分開兩個頻率，至少需要
#
# $$
# T\geq\frac{1}{1/12.00-1/12.42}\approx355\ \mathrm{h}\approx14.8\ \mathrm{d}.
# $$
#
# 這就是大潮與小潮交替的半個月週期：看不完一輪大小潮，就無法區分兩者。上圖的
# Welch 法把資料切成 11.4 天的小段再平均，所以半日峰必然混在一起，與儀器好壞無關。
# 下圖把同一段主震前資料，用三種段長各算一次。
#
# %% tags=["remove-input"]
fig = go.Figure()
for (d, v), c in zip(P2["psd"].items(), ("#9aa5ab", PALETTE[1], ACCENT)):
    fig.add_trace(go.Scatter(x=v["period"], y=v["P"], mode="lines", name=f"段長 {d} 天（{v['seg']} 段）",
                             line=dict(color=c, width=2)))
for p, name in [(12.4206, "M2"), (12.0, "S2")]:
    fig.add_vline(x=p, line_dash="dot", line_color="#999", annotation_text=name)
apply_layout(fig, title="段長 32 天才看見兩個峰", legend=dict(orientation="h", y=-0.22),
             xaxis=dict(title="週期（小時）", range=[11.2, 13.6]),
             yaxis=dict(title="功率譜密度（cm²·h）"))
fig

# %% [markdown]
# 代價在另一邊。段數越少，每個頻率的估計越不穩。Welch 估計約服從自由度 $\nu$ 的
# 卡方分布，用 Hann 視窗、重疊一半時，$\nu\approx\tfrac83\times$（資料長度／段長）。
# 本例資料約 33 天：
#
# | 段長 | 分得開 M2 與 S2？ | 自由度 $\nu$ | 真值的 95% 範圍（估計值的倍數） |
# |---|---|---|---|
# | 4 天 | 不能 | 約 22 | 0.60–2.0 |
# | 16 天 | 勉強 | 約 5.5 | 0.40–5.3 |
# | 32 天 | 能 | 約 2 | 0.27–39.5 |
#
# 同一份資料，**解析度與穩定性只能換，不能兼得**。想兩者都好，只有加長觀測。
# 如果頻率已經由天文學給定，就不必估整條頻譜，可以直接用正弦與餘弦迴歸求振幅。
# 本段資料得到 M2 約 0.37 公分、S2 約 0.22 公分。M2 只能來自潮汐，S2 則混有氣壓的
# 半日變化，所以水文地質分析多半優先使用 M2。
#
# ## 14.8 不同井的差異也有科學意義
#
# 以下用相同的頻譜設定比較壯圍與赤山（CHI）。顯示的是半日頻帶內的
# 峰值指標，便於相對比較；它不是經過完整潮汐分析估得的 M2 振幅。頻譜
# 指標的單位與限制見{doc}`附錄 D <appendix_g_observations>`。
#
# %% tags=["remove-input"]
def m2_amplitude(df):
    """半日頻帶 PSD 峰值的平方根（cm/√Hz），不是水位振幅。"""
    x = df.water_level_cm.interpolate().dropna().to_numpy()
    f, p = signal.welch(x - x.mean(), fs=1 / 60, nperseg=2 ** 14)
    per = 1 / f[1:] / 3600
    band = (per > 11.5) & (per < 13)
    return float(np.sqrt(p[1:][band].max()))

chi = gt.read_groundwater(CACHE_DIR / "edu-gw-hualien2024.tgz", "CHI",
                          resample="1min")
for name, df in [("壯圍 TUN", gw), ("赤山 CHI", chi)]:
    df = df.loc[:"2024-04-02 22:00"]
    print(f"{name}：半日頻帶峰值指標（cm/√Hz） = {m2_amplitude(df):.1f}")

# %% [markdown]
# 兩口井的指標不同，可能與含水層的承壓程度、透水性、井內儲水、背景干擾
# 及儀器條件有關。若想分辨這些原因，下一步應比較已知潮汐輸入與水位輸出，
# 而非只用較高的峰值判定哪口井比較好。跨站差異能幫助設計研究，但不能
# 單靠一個數字反推出含水層是否封閉。
#
# ## 14.9 用迴歸描述氣壓反應
#
# 這裡先將相鄰有效紀錄取差分，再迴歸水位變化對氣壓變化。這會弱化部分
# 慢趨勢，但不保證排除潮汐，也沒有建模延遲效應。輸出的斜率單位是 cm/hPa，
# 應稱為氣壓響應斜率；水文地質學常用的無量綱氣壓效率，還需壓力水頭換算
# 及符號約定。
#
# %% tags=["remove-input"]
def barometric_efficiency(df):
    d = df[["water_level_cm", "pressure_hPa"]].dropna().diff().dropna()
    slope = np.polyfit(d.pressure_hPa, d.water_level_cm, 1)[0]
    return float(slope)

for name, df in [("壯圍 TUN", gw), ("赤山 CHI", chi)]:
    df = df.loc[:"2024-04-02 22:00"]
    be = barometric_efficiency(df)
    print(f"{name}：氣壓響應斜率 = {be:+.3f} cm/hPa")

# %% [markdown]
# 氣壓反應可以幫助解釋水位，也能提醒我們模型有多簡化。如果背景關係隨
# 季節改變，拿一段時間的斜率去扣除全年資料，殘差就可能出現系統性偏差。
# 因此「扣除背景」應理解為建立可檢查的背景模型，而非保證剩下的全是地震。
#
# ### 同一份資料，斜率可以由正變負
#
# 迴歸的結果很依賴處理方式。下面用壯圍主震前 33 天、每小時一點的資料，
# 估計氣壓每增加 1 hPa，水位改變幾公分。
#
# | 做法 | 斜率 | 一般標準誤 | 考慮自相關的標準誤 | 殘差的一階自相關 |
# |---|---|---|---|---|
# | 水位直接對氣壓 | **+1.36** | 0.10 | 0.68 | 0.998 |
# | 加入二次趨勢 | −0.16 | 0.03 | 0.14 | 0.998 |
# | 去掉兩日移動平均、加入潮汐項 | **−0.13** | 0.008 | 0.017 | 0.93 |
# | 逐時差分、加入潮汐項 | −0.12 | 0.015 | 0.018 | 0.61 |
#
# 第一列的符號是錯的。氣壓上升會壓低開口井的水位，斜率應該是負的。它是正的，
# 因為這個月水位與氣壓各自有緩慢的漂移，兩條漂移剛好同向。用一般標準誤來看，
# $1.36/0.10$，是標準誤的十三倍多，「極度顯著」。
#
# 這稱為**虛假迴歸**（spurious regression）。兩條完全無關的隨機漫步，長度取 800，
# 斜率的 $|t|$ 超過 1.96 的比例不是 5%，而是 **90%**，$|t|$ 的中位數是 12。
# 所以看到兩條緩慢變化的曲線「高度相關」時，先懷疑漂移。
#
# ### 799 筆資料，其實只有幾筆
#
# 一般標準誤假設殘差互相獨立。殘差的一階自相關若是 $\rho$，平均值的有效樣本數約為
#
# $$
# n_{\rm eff}\approx n\,\frac{1-\rho}{1+\rho}.
# $$
#
# 第三列 $\rho=0.93$，752 筆只相當於約 $752\times0.07/1.93=27$ 筆。前兩列
# $\rho=0.998$，算出來不到 1，表示這條公式與任何標準誤都已經不可靠，模型本身要改。
# 這也是判斷順序：**先把殘差的自相關降下來，再談標準誤。**
#
# 剩下的自相關，用 **Newey–West** 標準誤處理。它把相隔 $l$ 小時的殘差乘積也加進
# 變異數，權重隨 $l$ 遞減，這裡取到 48 小時。第三列的標準誤因此由 0.008 變成 0.017。
# 另一個辦法是**區塊 bootstrap**：以數天為一塊重抽，原理與{doc}`第 10 頁 <p10_testing>`
# 以序列為單位重抽相同。
#
# 後兩列用不同方法得到 −0.13 與 −0.12，互相吻合，這比任何一個標準誤都更有說服力。
# 1 hPa 相當於 1.02 公分水柱，所以氣壓效率約是 $0.128/1.02\approx0.13$：氣壓變化中約
# 13% 反映在水位上。
#
# ```{admonition} 用公開套件怎麼做
# :class: note
# `statsmodels` 的 `OLS(y, X).fit(cov_type="HAC", cov_kwds={"maxlags": 48})` 直接給出
# Newey–West 標準誤；`statsmodels.tsa.stattools.acf` 可以畫殘差自相關。
# 時間序列迴歸，這兩步應該和斜率一起報告。
# ```
#
# ## 14.10 缺測欄位與仍在工作的感測器
#
# 花蓮井（HWA）在這段教材資料中的水位有部分時段缺測，並非整欄沒有紀錄；
# 水溫也有自己的資料涵蓋範圍。下面先列出各欄在十分鐘平均後的非缺值點數，
# 再畫出水溫，讓我們分別檢查各欄。
#
# 圖中突然跳到 99°C 的幾段顯然不是水溫，而是另一種異常旗標，沒有列在讀取器的缺值
# 清單裡。先畫圖再計算，就能避免它混進平均值。
#
# 非缺值只表示該數值經過讀取器的缺值旗標轉換後仍有保留，不保證儀器與資料
# 品質正常。缺測原因還需查維運或資料釋出紀錄，也不能由缺測判定那段時間
# 水位沒有反應。
#
# %% tags=["remove-input"]
hwa = gt.read_groundwater(CACHE_DIR / "edu-gw-hualien2024.tgz", "HWA",
                          resample="10min")
print("水位非缺值點數（10 分鐘平均後）：", hwa.water_level_cm.notna().sum())
print("上層水溫非缺值點數（10 分鐘平均後）：", hwa.temp_upper_C.notna().sum())
fig = px.line(hwa.dropna(subset=["temp_upper_C"]), y="temp_upper_C",
              labels={"Time": "時間（UTC）", "temp_upper_C": "上層水溫（°C）"},
              color_discrete_sequence=[PALETTE[1]])
fig.update_traces(line_width=1.5)
apply_layout(fig, title="花蓮（HWA）井：水位部分時段缺測，水溫另行檢視",
             showlegend=False)
fig

# %% [markdown]
# 地下水研究也能回答前兆以外的問題。辨認一口井的潮汐與氣壓反應、瞭解
# 地震後含水層是否改變、量化觀測不到訊號時的上限，都能增加對地下系統的
# 認識。這些目標需要不同資料窗，也支持不同程度的結論。
#
# 接下來的{doc}`地磁觀測 <04_geomagnetic>`會遇到相似的分離問題：一條
# 看似反映局部變化的曲線，可能主要由遠方的共同來源驅動。那時多站比較會比單站放大
# 更有幫助。
#
# %% [markdown]
# ## 參考資料與延伸閱讀
#
# - **入門・免費網站**：USGS，〈[How does an earthquake affect groundwater levels and water quality in wells?](https://www.usgs.gov/faqs/how-does-earthquake-affect-groundwater-levels-and-water-quality-wells)〉。
#   先分清震波經過時的水位振盪、震後水位偏移與水質變化，再回頭判斷本章各口井究竟觀測到了哪一種反應。
# - **觀測機制・免費官方教材**：USGS（2003），〈[Earthquakes—Rattling the Earth's Plumbing System](https://pubs.usgs.gov/fs/fs-096-03/)〉，Fact Sheet 096-03。
#   用不同地點的觀測說明地震如何擾動地下水，適合延伸本章「同一場地震，不同井反應不同」的討論。
# - **核心綜述・全文需訂閱**：Roeloffs, E. A.（1988），〈[Hydrologic precursors to earthquakes: A review](https://doi.org/10.1007/BF00878996)〉，*Pure and Applied Geophysics*。
#   重點讀潮汐響應、承壓含水層與應變的關係，以及如何排除氣壓、降雨與抽水影響；文獻整理的候選前兆不能直接當成已驗證的預測方法。
#
# - **頻譜單位・免費檔案**：SciPy 開發團隊，〈[welch](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.welch.html)〉。對照本章半日頻帶指標，特別檢視功率譜密度與功率譜的單位差異；PSD 峰值開根號不能直接當作水位振幅。
