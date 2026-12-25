# 全站教學撰寫規範（內部文件，不列入 _toc.yml）

2026-12-24 版（研究銜接版）。第一部由 20 章合併成 11 個長頁，目標讀者改為專題生與碩士生。
撰寫或修改任何一頁之前先讀這裡。舊章號與新頁的對照見第 12 節。

---

## 0. 全書主線與讀者

- 讀者：修過基礎統計（機率、期望值、常態分布、簡單迴歸、p 值）的專題生與碩士生；沒有地震學與點過程背景，會一點 Python。
- 可驗收的承諾：讀完能**推導、重算、修改**書中的模型，並接上三條研究線：EEPAS／Ψ、ETAS 與短期預報、模型組合與檢驗。
- 主線句：一份義大利 2012–2021 的擬前瞻預報實驗，從讀目錄、訂規格、做預報，到檢驗、比較與組合。
- 第一部只用義大利資料（HORUS）與合成小例；台灣資料只出現在第二部。

### 寫給第一次來的讀者（2026-12-25，優先於其他寫作規則）

- 主軸只有三條：**ETAS、EEPAS、檢驗**。其他模型是參考或旁支，放進收合區。
- 先講直覺（一個具體情境、一張圖、一個數字），再給名字，最後才是公式。
- 名詞在每一頁第一次出現時，同一句就要有白話。標題、表格、圖標題、圖說、頁首預告都算。別頁才正式介紹的，白話之後再附節連結；只寫「見第 N 頁」不算介紹。
- 收合（標題留在外面）：程式碼、推導細節、數值技巧、少用的方法。整節收合寫在 `book/_data/folds.json`，`>` 開頭表示只收子節、前言留外面；段落收合用 `:class: dropdown` 的 admonition；`@tabs` 自動收合。
- 我們自己提出、尚未發表的延伸（Ψ 的 Deming／混合效應／階層貝氏）要標明「我們的延伸」並收合。
- 一句話詞彙在 `book/_data/glossary.json`；頁首「會遇到的詞」與點開說明都由它產生。

### 每頁骨架（內容清單，不以字數湊數；參考篇幅 1.5–2.2 萬中文字）

1. 動機：一個具體的數字或圖，加上「前一個模型解釋不了什麼」，附文獻。
2. 定義：符號、單位、定義域一次說清楚。
3. 推導：主文走完整推導；每一步說明用了哪個假設。次要的代數可放 `:class: dropdown` 的 admonition，但主線不可藏。
4. 手算：代入真實參數或小資料，逐步算出數字；數字由 `book/_code/` 的程式產生並核對。
5. 估計與計算：目標函數、演算法步驟、複雜度、數值穩定性、怎麼知道估壞了。
6. 程式分頁：同一件事的不同做法並列（SciPy 手寫／公開套件），附實際輸出。
7. 反例與常見誤讀：給出會出錯的具體情境。
8. 與前一模型對照表：新增假設、代價、參數數、適用時距。
9. 速查表：公式、單位、參數讀法。
10. 參考資料與延伸閱讀，附中文導讀，至少一項免費可讀。

不出習題、不放 quiz。

## 1. 標準預報實驗規格（Biondini et al. 2023；工具箱 `gdms_toolkit.italy.SPEC`）

| 欄位 | 內容 | 首次填入 |
|---|---|---|
| 目錄與規模尺度 | HORUS（Lolli et al. 2020），Mw 均一化，1960 年起；規模取整到 0.1 | 1 |
| 深度 | ≤ 40 km | 1 |
| 收集區 S | CPTI15 polygon（`EEPAS/data/CPTI15.mat`） | 1 |
| 測試區 R | 177 個 30√2 km 方格（`CELLE_ter.mat`，EPSG:7794 公里座標） | 1 |
| 三段期間 | warm-up 1960–1989、learning 1990–2011、testing 2012–2021 | 1 |
| 發報時間軸 | 測試期切 40 個 91.31 天的窗；每窗只用發報時刻前的事件；PPE／EEPAS 另加 50 天 delay | 1 |
| 門檻 | $m_0=2.45$（輸入，名目 2.5）、$m_T=5.0$（目標，有效 4.95）、$M_c$ 由第 3 頁估 | 1、3 |
| 規模箱 | 5.0–7.5，寬 0.1，共 25 箱；模型由 5.0 起積分（見下） | 1 |
| 輸出格式 | 每窗 × 177 格 × 25 箱的期望數；CSEP 十欄示範與重新分格見第 10 頁 | 1、10 |
| 評分方式 | 一致性（N／S／M／cL／L）與比較（IGPE、配對 T）| 10 |

- 目標地震數：學習期 27 顆（與論文一致）；測試期在 2021-05、2024-06、2026-12 版 HORUS 為 25 顆，2022-10 版為 27 顆（論文 27）。差異來自門檻旁的規模改版；論文無逐顆清單，不寫定是哪兩顆（第 1 頁 1.16 節）。
- 論文的 177 格選區用到 2021 年前的資訊，正文要說這是「既有研究區的重演」，不能宣稱實驗設計全在測試前凍結。
- **規模箱慣例**：觀測用取整規模，名目 5.0 代表原始規模 $[4.95,5.05)$；模型積分則由 5.0 起（本站與 PyEEPAS 相同，稱「論文慣例」）。若 EEPAS 改由 4.95 起積分，前兆項總期望數由 11.92 變 13.39。手算一律用論文慣例，第 8 頁說明差異。
- SUP 本站以有限箱的事件數估率，再乘 GR 箱質量；27 顆會變成 26.95（因為 7.5 以上被截掉）。
- PPE 是 quasi time-dependent；SUP 使用凍結的學習期率；PPE、ETAS、EEPAS 逐窗更新可用歷史。PPE 與 EEPAS 均提前 50 天截止。
- ETAS 教學版＝背景＋已知歷史事件的第一代期望率，**明標為近似**；EEPAS 採等權重（EEPAS-NW 參數）。

## 2. 統一記號

| 概念 | 寫法 | 說明 |
|---|---|---|
| 事件 | $(t_i, x_i, y_i, m_i)$ | 時間（自 1960-01-01 起算的天數）、公里座標、取整規模 |
| 歷史 | $H_t$ | $t$ 之前的全部事件 |
| 條件強度 | $\lambda^*(t,x,y,m)\equiv\lambda(t,x,y,m\mid H_t)$ | 星號＝條件於歷史 |
| 格內期望數 | $\Lambda_{jk}$（窗、格 $j$、規模箱 $k$） | 預報陣列的一個元素 |
| 觀測數 | $\omega_{jk}$ | 同一格箱的目標地震數 |
| 三門檻 | $M_c$（目錄性質）、$m_0$（模型輸入）、$m_T$（預報目標） | 第 1 頁擁有定義、第 3 頁給數值 |
| GR | $b$；$\beta=b\ln 10$；$s(m)=\beta e^{-\beta(m-m_0)}$ | $\beta$ 只代表 $b\ln10$ |
| Omori 密度 | $g(\tau)=\frac{p-1}{c}\left(1+\frac{\tau}{c}\right)^{-p}$ | 需 $p>1$ |
| 產能 | $\kappa(m)=K e^{\alpha(m-m_0)}$ | Biondini 記號 |
| 分支比 | $n$ | 第 6 頁 |
| PPE | $a, d, s$；$h_0(x,y)$ | 第 4 頁 |
| EEPAS | $a_M,b_M,\sigma_M$／$a_T,b_T,\sigma_T$／$b_A,\sigma_A$／$\eta(m)$、$\Delta(m)$、$\mu_E$ | 混合權重寫 $\mu_E$，不寫 $\mu$ |
| Ψ | $M_P, T_P, A_P, M_m, C(t)$ | 第 8 頁 |
| 檢驗 | POLL、jPOLL、BILL、$\delta_1,\delta_2$、分位數分數 $q$、IGPE | 第 10 頁 |
| 機率 | 一律 $P(\cdot)$ | $p$ 保留給 Omori 指數與 p 值（後者寫「p 值」） |

**合併後同頁撞名的處理**（下標固定，不可省略）：

| 裸字母 | 固定寫法 |
|---|---|
| K | 產能 $K$（正規化 Omori 核）；論文未正規化係數 $K_B$；檢驗個數寫 $n_{\rm test}$ |
| d | PPE 平滑距離 $d$；輸入延遲 $\tau_d$；逐事件對數率比 $x_i$；ETAS 空間尺度 $d_i$、係數 $D$ |
| Δ | 門檻補償 $\Delta(m)$；預報窗長 $\Delta t$；規模箱寬 $\delta_m$ |
| σ | $\sigma_M,\sigma_T,\sigma_A$；單顆事件的空間標準差 $s_i=\sigma_A10^{b_Am_i/2}$ |
| n | 分支比 $n$；有限窗分支比 $n(T)$；截斷分支比 $n_{\rm trunc}$；樣本數寫 $N$ |
| b | GR 的 $b$；Ψ 迴歸斜率 $b_W,b_B$；尺度係數 $b_M,b_T,b_A$ |
| w | EEPAS 事件權重 $w_i$；部分匯聚權重 $\omega_i$；組合權重 $\pi_k$ |

- PPE 的 $s$：Rhoades & Evison 2004 放在每顆事件的核內、乘以 $a(m_i-m_c)$；Biondini 2023 式 A15 沒有括號，照運算順序是在總和外加一次；PyEEPAS 預報端加一次、擬合端在迴圈內累加。本站與預報端相同，只加一次。只在第 4 頁說明一次。
- Biondini 2023 附錄 A 有幾處疑似排印：A9 的「+1」應在 erf 外、A13 分母應為預報時刻 $t$、A14 應為目標規模 $m$。引用時註明「疑似排印」。
- $\mu_E$：先引 Biondini 原文的解讀（無前兆而發生的地震比例），再說明有限窗與估計的限制。

衝突改名沿用舊規範：BPT 平均複發時間 $T_r$、aperiodicity $c_v$、Weibull 形狀 $k$、Janus 權重 $\pi_{\rm ETAS}$。

## 3. 公式所有權（其他頁只引用、可簡短重述，不重推）

| 頁 | 擁有的公式與主題 |
|---|---|
| p01 | 三種問題、規格卡、三期三門檻、資料洩漏、格箱與十欄格式 |
| p02 | Poisson 分布與過程、$P(N\ge1)$、MLE、Fisher／Hessian、剖面概似、概似比、AIC、bootstrap、分位數與 p 值 |
| p03 | GR、Aki 與分箱修正、b-positive、$M_c$ 三法 |
| p04 | SUP、SVP 帶寬、PPE 核與 $a,d,s$ 估計 |
| p05 | Omori–Utsu MLE、產能律、Båth、條件強度、點過程概似、時間變換、thinning |
| p06 | ETAS 全式、$K$ 換算、三種分支比、邊界積分、EM、隨機除叢、可辨識性 |
| p07 | R-J、STEP、第一代近似與完整模擬、模擬目錄預報、大震後缺測 |
| p08 | $C(t)$、Ψ 尺度迴歸與多重辨識、EEPAS 三核、$\eta$、$\Delta$、分階段擬合、降權、前置時間、EAS |
| p09 | 模型動機鏈、總比較表、率的反應函數 |
| p10 | N／S／M／cL／L、二元與負二項、T／W、功效、適當評分、catalog-based 檢驗 |
| p11 | 凸組合、權重估計、乘法 hybrid、危害銜接、三條研究線 |

## 4. 兩套術語（第 1 頁對照表；正文以左欄為主，首次出現括號附右欄）

| CSEP／EEPAS（本站用語） | ETAS R 套件（Jalilian 2019） |
|---|---|
| 測試區 R（testing region） | study region |
| 收集區 S（collection／neighbourhood region） | complementary events 所在區 |
| learning period／testing period | study period |
| 目標地震（target） | target events |
| 提供歷史的事件（precursor／trigger） | complementary events |
| decimal days 自 1960-01-01 | decimal days 自 `time.begin` |

polygon 頂點順序：ETAS R 要求反時針、EEPAS 框架要求順時針，第 1 頁明講。

## 5. 教學主線與句法

- 主線推導留在主文；附錄只放符號表、資料取得、危害理論與重現指南。
- 寫成段落，不要一句一行的提醒清單。一段處理一個想法，段內講清楚因果。
- 術語先定義再使用：第一次出現時用一句話定義並附英文；縮寫第一次出現時展開。
- 每節先給能抓住的東西（數字、資料、圖、問題），再講公式、判斷與限制。
- 限制只在它會改變讀者決定時說明一次，不逐段重複「不能過度解讀」。
- 主詞明確；避免「不是 X，而是 Y」的套句與空泛總結。
- 真實資料、模擬與示意不得混稱；圖說數字一律由程式帶入。
- 分數集中在第 10 頁；模型頁只給結構、反應與期望數。

## 6. 規格卡、定義框與術語卡（HTML／CSS 契約）

- 規格卡：`gdms_toolkit.italy.spec_card(rows)` 產生 `<div class="spec-card">`，以 `display(HTML(...))` 輸出；或 MyST admonition ```{admonition} 規格卡``` 加 `:class: spec-card`。
- 定義框：```{admonition} 定義：條件強度``` 加 `:class: definition`。
- 術語卡（英文對照）：`:class: term-card`。
- 互動示意圖：`display(HTML(open(_static/diagrams/xxx.html).read()))`，樣板見 `book/_static/diagrams/README.md`；SVG 需 `viewBox`＋`max-width:100%`，互動只用 hover 與逐步揭露，無外部資源。
- 深色模式 selector 依 `book/_static/teaching.css` 檔頭註解。

## 7. 排版規則（違反會導致渲染失敗）

1. 粗體前後的標點放粗體外面：寫 `**內文**。`，不要 `**內文。**`。
2. 未啟用 amsmath：多行推導用 `$$\begin{aligned}…\end{aligned}$$`。
3. 數學式內不放中文（含 `\text{}`）；中文與行內 `$…$` 間留半形空格。
4. 表格 ≤ 5 欄。
5. 只有跨章引用的式子才編號。
6. 每行約 70–75 個全形字寬折行。

## 8. 程式與圖

- **來源檔是 `book/_src/<頁名>.md`**，由 `python3 scripts/draft_to_page.py <頁名>` 產生 `book/<頁名>.py`；不要手改產生的 `.py`。語法：
  - 繪圖 cell：```` ```{pycell} ```` 區塊（產生時加 `remove-input`）。
  - 程式分頁：單獨一行 `@tabs 標題=程式名; 標題=程式名`，對應 `book/_code/<程式名>.py` 與 `.out`。
  - **數字斷言**：單獨一行 `%! 運算式`，產生頁面時執行，為假就中止，不會顯示。可用 `np`、`norm`、`quad`、`D`（`book/_data/pNN.json`）、`out('程式名')`、`eq(a, b, 小數位)`。每個手寫的計算結果旁都要有斷言；文獻數字註明出處（作者、年份、表號）。
- 預先計算的資料由 `scripts/build_pNN_data.py` 產生 `book/_data/pNN.json`，保留參數與來源；一次執行約一分鐘內。
- 預覽：`scripts/preview_pages.sh <頁名>`；只執行不建置加 `NO_BUILD=1`。

- 章首固定 cell：`# %% tags=["remove-input"]` → `from gdms_toolkit.viz import setup_plotly; setup_plotly()`。
- 畫圖用的 cell 仍用 `tags=["remove-input"]`；每 cell < 30 秒；亂數 `np.random.default_rng(seed)`。
- **教學程式放 `book/_code/pNN_<主題>[_套件].py`**，每支可獨立執行、20–45 行、輸出簡短。由 `scripts/run_code_examples.py` 執行並存成同名 `.out`，頁面以 sphinx-design 的 `tab-set` ＋ `literalinclude` 同時引入程式與輸出，因此畫面上的程式就是跑過的程式。
- 公開套件優先：pyCSEP 0.8.2、etas 4.1.0、SeismoStats 1.0.1、statsmodels、SciPy、PyEEPAS。pyCSEP 可直接用 177 個公里座標方格（`scripts/check_pycsep_italy.py` 已與教學實作核對）。
- 套件只裝在 `data/cache/research_env/`，不加進網站建置環境。PyEEPAS 用 GitHub 最新版並固定 commit（目前 `3bc8b258`），需 Python 3.10 與 numba 0.60。
- 資料一律經 `gdms_toolkit.italy`（`experiment_catalog()`、`target_events()`、`forecast_windows()`）與 `italy_models.get_forecast(model, period)`（讀 `data/cache/italy_forecasts/` 快取，不在章內重算）。檢驗用 `csep_teaching`。
- **記憶體**：任何模擬先估 n_sim × n_bins × 8 bytes；超過幾百 MB 改稀疏或分塊。章內 n_sim ≤ 3,000。
- 圖：Plotly＋`apply_layout()`；`ACCENT` 藍、`QUAKE_COLOR` 紅只給目標地震、`SEQUENTIAL="Blues"`；預報圖用 `viz.plot_forecast_map()` 統一樣式。
- 頁內畫圖 cell 可用 numpy、scipy、pandas、plotly、matplotlib、pyproj；其餘套件的結果由 `scripts/` 預先算好再讀快取。

## 9. 內容紅線

- **Embargo**：`[2026] PyEEPAS`(+sup)、`[2025] EEPAS_Software` 稿件中的擬合結果、log-likelihood、檢驗分數、加速倍數不得出現；`[2026] Taiwan_EEPAS`(+sup) 與 `EEPAS_TW` 任何結果不得出現，台灣 EEPAS 只能寫「在地化工作正在進行中」。
- 可用（2026-12-24 使用者確認）：公開 GitHub（https://github.com/phonchi/EEPAS）的程式、設定、文件與範例輸出，以及用它跑出的義大利結果；須標明 commit。《Ψ 多重辨識統計建模》講義可公開改寫。
- 修正前（`3bc8b258` 之前）repo 內的預報圖、檢驗分數與「通過所有檢驗」不可引用，因預報端空間核已更正，須重跑。
- 未核實項不得寫入：STEP 的 5 km 網格、USGS「20 分鐘首報／第一年 75 次更新」出處、`generic/sequence-specific/spatially-varying` 是否為 2005 原文用語。STEP 不是 USGS 現行系統（現行為 OAF）。Baker PSHA 是五步驟。
- 引用一律已發表文獻作者與年份；找不到出處的數字不寫。

## 10. 素材對照

`reference/notes/`：`etas.md`→p05–p07｜`eepas.md`→p04、p08（2026 與 2025 稿件段不可引用）｜`psi.md`→p08｜`testing.md`→p10｜`ensemble.md`→p11｜`oef.md`→p01、p07、p11｜`stats.md`→p03｜`psha_step_websearch.md`→p07、p11｜`taiwan.md`→第二部。
本輪工作紀錄：`reference/notes/rewrite_20260913/`（`toc_draft.yml`、`chapter_map.json`、驗證紀錄）。

## 11. 互動科學展與格式驗收

- 術語採 `**中文名詞**（English）`；不得將結尾括號包在粗體中又直接接中文字，避免CommonMark保留星號。
- Matplotlib在匯入前由執行入口設定可寫的`data/cache/matplotlib`；stderr保存在診斷log並使執行失敗，不進入公開輸出。
- 展件依概念採地圖、時間軸、率曲線、分支、等高線、分布與比較矩陣；共享`exhibits.css/js`，不以單一方框模板替代所有圖形。
- 網站用`museum_layout`保留原URL與全文；目錄、搜尋、明暗與閱讀位置可用鍵盤操作。
- 可重建的離線展件在`_static/diagrams/standalone/`；notebook保存內容與靜態圖，完整展件操作在網站或獨立HTML進行。
- 文獻覆蓋位置及核對深度見`reference/notes/refresh_20260913_exhibition/literature_coverage.md`，不得將索引成功當成全文核對完成。

## 12. 新頁與舊章對照

| 新頁檔名 | 併入舊章 |
|---|---|
| p01_forecast_experiment | 01、02、03 |
| p02_counts_likelihood | 04（前半）、05、06 |
| p03_catalog_statistics | 07、08 |
| p04_spatial_baselines | 04（後半）、09 |
| p05_clustering_intensity | 10、11 |
| p06_etas | 12、13（前半）、附錄 C |
| p07_short_term | 13（後半）、附錄 C |
| p08_psi_eepas | 14、15、附錄 D |
| p09_model_comparison | 新增 |
| p10_testing | 16、17、18、附錄 E |
| p11_ensembles_research | 19、20、附錄 E |

舊網址由建置後的轉址頁處理（含舊錨點）。第二部檔名與網址不變，顯示章號改為 12–20。
