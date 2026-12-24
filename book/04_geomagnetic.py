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
# # 15. 地磁觀測：共同背景與局部變化
#
# 地下水讓我們看到，一種觀測可以同時回應多個原因。地磁的情況更明顯：
# 磁力儀量到的是地表總磁場，其中包括地核、地殼，以及電離層與磁層電流的
# 貢獻。測站就在花蓮，不表示曲線的主要變化也來自花蓮地下。
#
# ## 15.1 從來源理解時間尺度
#
# 主磁場的長期變化、岩石磁化造成的空間差異，以及日變化和磁擾，會疊加在
# 同一份紀錄。地震相關研究另外提出應力改變岩石磁化、地下流體造成電流等
# 機制。機制上可能產生磁場，不代表每個測站都量得到，更不代表訊號必然
# 在地震之前出現。Johnston（1997）的綜述因此同時討論物理來源和觀測限制。
#
# 新城（XCG）的紀錄呈現日常背景，多站比較與磁場分量比值則讓我們進一步
# 辨認資料中的變化。這個順序讓候選解釋先有參照，不必
# 一開始就把起伏分成「正常」和「前兆」。
#
# ## 15.2 測站與分量
#
# 本書使用的 IAGA-2002 資料含 X（向北）、Y（向東）、Z（垂直向下）分量。
# 下表是教材儲存的測站清單。分析前先確認方向、單位與有效欄位，站數不能
# 當作本時段全部可用秒資料的數量。
#
# %% tags=["remove-input"]
from gdms_toolkit.viz import setup_plotly
setup_plotly()

# %% tags=["remove-input"]
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

import gdms_toolkit as gt
from gdms_toolkit.download import CACHE_DIR
from gdms_toolkit.viz import PALETTE, QUAKE_COLOR, apply_layout

mags = gt.load_stations("MAGNET")
mags[["station_code", "chinese_station_name", "lat", "lon", "location_county"]]

# %% tags=["remove-input"]
tgz = CACHE_DIR / "edu-mag-hualien2024.tgz"
mag = gt.read_geomagnetic(tgz, "XCG", resample="1min")
mag.describe().round(1)

# %% [markdown]
# ## 15.3 三分量不一定一起變化
#
# 此處使用一分鐘平均的新城紀錄。全磁力可由三分量平方和開根號計算，但
# 推算值與獨立感測器量到的全磁力不是同一項觀測；本書以 `F_calc` 明確區分。
# 先看 X、Y、Z 各自的日常變化，紅線只標示主震時刻。
#
# %% tags=["remove-input"]
comps = [("X", "X（北向，nT）"), ("Y", "Y（東向，nT）"), ("Z", "Z（垂直，nT）")]
fig = make_subplots(rows=3, cols=1, shared_xaxes=True, vertical_spacing=0.05,
                    subplot_titles=[t for _, t in comps])
for i, (c, _) in enumerate(comps, 1):
    fig.add_trace(go.Scattergl(x=mag.index, y=mag[c], name=c,
                               line=dict(color=PALETTE[i - 1], width=1.2)), i, 1)
eq_t = "2024-04-02 23:58:11"
for row in (1, 2, 3):
    fig.add_vline(x=eq_t, line_dash="dash", line_color=QUAKE_COLOR, row=row, col=1)
apply_layout(fig, height=640, showlegend=False,
             title="新城（XCG）地磁三分量，1 分鐘平均（UTC）")
fig

# %% [markdown]
# 每天相似的起伏，與日變化背景相容；不同分量的形狀未必相同，因為磁場
# 是向量。較不規則的日期值得再與 GFZ 的 Kp 指數對照，但要判定某個起伏
# 是否為磁暴，不能只憑曲線振幅。Kp 描述大範圍地磁活動，也不是本站每一段
# 局部干擾的完整紀錄。
#
# ## 15.4 把不同日期對齊
#
# 下面以 UTC 時刻對齊每日 X 分量，並扣掉各日平均值。這會凸顯日內形狀，
# 同時移除每日平均的差異。如果研究的是持續數天的偏移，就不能只用這張圖，
# 因為處理本身已經拿掉了部分目標訊號。
#
# %% tags=["remove-input"]
z = mag["X"].copy()
daily = z.groupby(z.index.date)
fig = go.Figure()
for i, (day, s) in enumerate(daily):
    hours = s.index.hour + s.index.minute / 60
    fig.add_trace(go.Scattergl(
        x=hours, y=s - s.mean(), mode="lines", name=str(day),
        line=dict(width=1, color="rgba(42,120,214,0.35)"), showlegend=False))
apply_layout(fig, title="每日 X 分量疊圖（各日去平均）：日變化的形狀",
             xaxis_title="UTC 時（台灣時間 = UTC+8）",
             yaxis_title="ΔX（nT）", hovermode=False)
fig

# %% [markdown]
# 多日曲線的相似部分勾勒出背景；偏離背景的日期則提示還有其他
# 來源。它們可以引導後續查證，卻尚不是對地震原因的判定。
#
# ## 15.5 參考站讓共同成分有機會被辨認
#
# 若兩站共享相近的外源場，相減能減弱共同變化。本書先用池上（CSG）當
# 新城的參考站。效果取決於外源場的空間差異、地方地下導電構造、儀器與
# 取樣一致性，因此相減後留下的不一定全是局部地殼訊號。
#
# %% tags=["remove-input"]
mag_csg = gt.read_geomagnetic(CACHE_DIR / "edu-mag-csg.tgz", "CSG",
                              resample="1min")
diff = (mag["F_calc"] - mag_csg["F_calc"]).dropna()
fig = go.Figure(go.Scattergl(x=diff.index, y=diff - diff.mean(), mode="lines",
                             line=dict(color=PALETTE[6], width=1.2)))
fig.add_vline(x=eq_t, line_dash="dash", line_color=QUAKE_COLOR)
apply_layout(fig, title="全磁力兩站差：新城（XCG）－ 池上（CSG），去平均",
             yaxis_title="ΔF（nT）", showlegend=False)
fig

# %% [markdown]
# 比較差分圖與原始圖時，先看哪些變化被減弱、哪些仍在。某段起伏若在兩站
# 都有，差分後較小是預期結果；若只在一站有，差分仍會保留它。但「只在一站」
# 可能來自地下局部來源，也可能是附近的人為干擾，還不足以分辨兩者。
#
# ## 15.6 參考站選擇本身也是模型選擇
#
# 接著嘗試換用卑南（TTN）。比較殘差之前，要先確認新城與參考站在相同時刻
# 有多少可計算的配對，再檢查標準差是否為有限值。資料不足時，這次比較就
# 無法成立；即使兩組都能計算，不同的共同時段也可能影響標準差。
#
# %% tags=["remove-input"]
mag_ttn = gt.read_geomagnetic(CACHE_DIR / "edu-mag-ttn.tgz", "TTN",
                              resample="1min")
diff_ttn = (mag["F_calc"] - mag_ttn["F_calc"]).dropna()
for ref_station, residual in [("CSG", diff), ("TTN", diff_ttn)]:
    paired = residual[np.isfinite(residual)]
    n_pairs = len(paired)
    if n_pairs < 2:
        print(f"減 {ref_station}：可計算配對只有 {n_pairs} 筆，資料不足，"
              "無法比較殘差標準差。")
        continue
    residual_std = (paired - paired.mean()).std()
    if not np.isfinite(residual_std):
        print(f"減 {ref_station}：有 {n_pairs} 筆可計算配對，但標準差不是有限值，"
              "無法比較，需再查數值與資料品質。")
        continue
    print(f"減 {ref_station} 後殘差標準差：{residual_std:.2f} nT"
          f"（可計算配對 {n_pairs} 筆）")

# %% [markdown]
# 本書這段資料中，TTN沒有得到可比較的殘差標準差，因此這次不能替兩個
# 參考站排名。應先查共同時段的非缺值資料與品質標記；僅憑這項輸出，還
# 不能確定是哪個環節造成資料不足。
#
# 在資料可比較的條件下，較小的殘差表示差分組合在該資料窗中更平穩，卻
# 不能證明背景已完全去除；目標訊號也可能被共同減掉。若在看過地震時間之後反覆挑選參考站，
# 直到得到漂亮的候選異常，便增加了選擇偏差。較好的做法是在訓練時段決定
# 比較規則，再用其他時段檢查效果。
#
# ### 相減還是迴歸
#
# 直接相減假設兩站對外源場的反應一樣大。放寬成迴歸，讓資料決定比例：
#
# $$
# F_{\rm XCG}(t)=a+b\,F_{\rm CSG}(t)+e(t).
# $$
#
# 以兩站共同的 17 天、408 個小時平均估計，$b=0.86$，相關係數 0.96。
#
# | 處理 | 殘差標準差 | 占原始變異 |
# |---|---|---|
# | 只去平均 | 15.1 nT | 100% |
# | 直接相減（$b=1$） | 4.9 nT | 11% |
# | 迴歸（$b=0.86$） | 4.3 nT | 8% |
#
# 參考站的主要功勞是把變異去掉九成左右，迴歸再多一點。真正要做事件分析時，$b$ 應該
# 只用事件以前的資料估計，再套用到事件時段；若用全部資料，目標訊號也會參與估計，
# 被自己的背景模型吃掉一部分。
#
# ### 殘差裡有幾次「異常」
#
# 常見的做法是把殘差超過兩倍標準差的時刻標為異常。這 408 個小時裡有 23 個，獨立常態
# 分布下的預期是 $408\times0.0455=18.6$，看起來相近。問題在它們出現的方式：
#
# %% tags=["remove-input"]
import json
from pathlib import Path
R = json.loads((Path(gt.__file__).resolve().parents[1] / "book/_data/part2.json").read_text())["mag"]
z = np.array(R["z"])
fig = go.Figure(go.Bar(x=R["t"], y=z, marker_color=np.where(np.abs(z) > 2, QUAKE_COLOR, "#a9b7bd")))
for v in (-2, 2):
    fig.add_hline(y=v, line_dash="dot", line_color="#888")
fig.add_vline(x=eq_t, line_dash="dash", line_color=QUAKE_COLOR)
apply_layout(fig, title="迴歸殘差：超過兩倍標準差的 23 個小時，分布在 9 個日期",
             yaxis_title="殘差／標準差", showlegend=False, bargap=0)
fig

# %% [markdown]
# 17 天裡有 9 天至少出現一次「異常」。只要事後任選一場地震，往前一兩天幾乎都找得到。
# 再看時刻：23 個之中有 21 個落在 UTC 0–3 時，也就是當地上午 8 時到中午前。它們是兩站
# 日變化形狀的差異沒有完全扣除，不是突發事件。背景模型還缺一項「隨時刻變化的比例」。
#
# 殘差的一階自相關是 0.91，408 個小時只相當於 $408\times0.09/1.91\approx19$ 個獨立值。
#
# 忽略這件事有多嚴重？用自相關 0.9 的模擬序列試驗：真實平均是零，長度 408，照一般
# $t$ 檢定去問「平均是否偏離零」，**64% 的序列會被判為顯著**，而不是 5%。標準誤應該放大
# $\sqrt{(1+0.9)/(1-0.9)}=4.4$ 倍。{doc}`第 14 章 <03_groundwater>`介紹的自相關標準誤，
# 在這裡同樣必要。
#
# ### 選得越多，越容易找到
#
# 選參考站（5 個）、頻帶（10 個）、時間窗（4 種），就有 200 種組合。每一種都以 5% 判定，
# 即使沒有任何訊號，也預期有 10 種「顯著」，至少一種的機率是 $1-0.95^{200}=0.99996$
# （假設各組合獨立；相關時會低一些）。兩種標準的處理：
#
# - **Bonferroni**：門檻改成 $0.05/200=0.00025$，控制「出現任何一個假陽性」的機率。
# - **Benjamini–Hochberg**：把 $p$ 值由小到大排列，找最大的 $k$ 使
#   $p_{(k)}\leq 0.05\,k/200$，前 $k$ 個算發現。它控制的是「發現之中假的比例」，較不嚴苛。
#
# 兩者都需要誠實回報總共試了幾種。更乾淨的辦法是把選擇放在一段資料，檢驗放在另一段，
# 如{doc}`第 10 頁 <p10_testing>`的主場實驗。
#
# ## 15.7 同一個比值，可以回答不同問題
#
# 最後看看垂直與水平磁場的比值 Z/H。下面直接從原始場分量算出每日中位數，
# 主要反映磁場方向及其緩慢變化。ULF（ultra-low-frequency）指超低頻
# 磁場擾動，研究時仍須指定實際採用的頻帶。文獻中的 ULF 極化指標，會先
# 選定頻帶再比較擾動功率，與這裡直接計算原始場的比值不同。
#
# %% tags=["remove-input"]
zh = (mag.Z / mag.H)
zh_daily = zh.groupby(zh.index.date).median()
fig = go.Figure(go.Scatter(x=list(map(str, zh_daily.index)), y=zh_daily.values,
                           mode="lines+markers",
                           line=dict(color=PALETTE[6], width=2)))
fig.add_vline(x="2024-04-03", line_dash="dash", line_color=QUAKE_COLOR)
apply_layout(fig, title="新城（XCG）每日 Z/H 中位數",
             xaxis_title="日期", yaxis_title="Z / H", showlegend=False)
fig

# %% [markdown]
# 若 Z/H 大致穩定，表示本圖呈現的場方向沒有很大的每日變化；它不能直接
# 排除特定頻帶內的微弱擾動。頻帶分析要先定義觀測量、去趨勢與濾波
# 方式，再檢查每個頻帶的背景和不確定性。
#
# Nyquist 頻率是取樣率的一半，表示取樣對可解析頻率設下的界線。一秒取樣
# 的 Nyquist 頻率是 0.5 Hz；一分鐘取樣則是約 0.0083 Hz。後者仍可能保留
# 更慢的變化，但無法完整分析較高頻率的 ULF 訊號。降取樣前還須適當抑制
# 高頻成分，避免混疊；平均如何改變資訊，見{doc}`附錄 D <appendix_g_observations>`。
#
# USGS 對若干知名電磁前兆宣稱的重新檢查，指出全球磁場變化與資料問題可以
# 造成誤判。這些案例提醒我們，需要把來源識別與預報能力分別驗證。即使確認
# 了同震磁場變化，也只能先說明地震伴隨的效應，不能倒推成震前預報證據。
#
# {doc}`下一章 <05_seismic>`回到與地震最直接相關的震波，看看連續訊號
# 如何整理成前一部模型使用的事件目錄。
#
# %% [markdown]
# ## 參考資料與延伸閱讀
#
# - **背景查詢・免費網站**：GFZ，〈[Kp index](https://kp.gfz.de/en/)〉。
#   查閱全球地磁活動指數與說明，對照本章的擾動日；先檢查太空天氣背景，再討論單站或兩站差值中的局部異常。
# - **入門・免費官方文章**：USGS Geomagnetism Program，〈[Overview](https://www.usgs.gov/programs/geomagnetism/science/overview)〉。
#   閱讀 USGS 對若干磁場前兆宣稱的重新檢驗，瞭解全球背景與資料問題如何影響來源判斷；這不是對所有候選效應的單一總結。
# - **核心綜述・全文可能需訂閱**：Johnston, M. J. S.（1997），〈[Review of electric and magnetic fields accompanying seismic and volcanic activity](https://doi.org/10.1023/A:1006500408086)〉，*Surveys in Geophysics*；[USGS 免費摘要](https://www.usgs.gov/publications/review-electric-and-magnetic-fields-accompanying-seismic-and-volcanic-activity)。
#   對照壓磁效應、流體相關電磁效應與觀測頻帶，特別區分同震訊號和震前訊號；看到地震伴隨的磁場變化，不等於能據此提前預測地震。
