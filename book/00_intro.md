# 地震統計與預報：從一份義大利實驗到臺灣觀測

2016 年 8 月 24 日凌晨，義大利中部的 Amatrice 發生取整 Mw 6.2 地震。約兩個月後，
10 月 26 至 30 日，同一區域再出現三次取整規模 5.5 以上的地震。事後回頭看，這一串地震落在哪裡、
間隔多久，都有跡可循。真正的問題是：**在它們發生之前**，一份寫好的預報
能說出多少？

這個網站帶你親手回答這個問題。你會用一份公開的義大利地震目錄，訂出一張「預報實驗規格卡」，
做出 SUP、PPE、ETAS、EEPAS 四份預報，再用 2012–2021 年真正發生的目標地震去檢驗它們。
每個模型都從「前一個模型解釋不了什麼」開始，走完推導、代入數字手算、估計與程式。

寫給準備做專題或碩士研究的讀者。你需要修過一門基礎統計，會一點 Python；地震學與點過程在路上補齊。
讀完第一部，你應該能讀懂 EEPAS、ETAS 與預報檢驗的論文，重算其中的數字，並知道從哪裡開始改。

## 第一部：一份地震預報實驗，從資料到檢驗（第 1–11 頁）

| 頁 | 主題 | 讀完能做什麼 |
|---|---|---|
| {doc}`1 <p01_forecast_experiment>` | 預報問題與實驗規格 | 把一個模糊的問題寫成可檢驗的規格卡 |
| {doc}`2 <p02_counts_likelihood>` | 計數、概似與模擬推論 | 推導並計算 Poisson 概似、標準誤與 p 值 |
| {doc}`3 <p03_catalog_statistics>` | b 值與完整度 | 判斷一份目錄從哪個規模開始可用 |
| {doc}`4 <p04_spatial_baselines>` | SUP、SVP 與 PPE | 建立並估計空間基準模型 |
| {doc}`5 <p05_clustering_intensity>` | 叢集律與條件強度 | 寫出點過程的概似並檢查殘差 |
| {doc}`6 <p06_etas>` | ETAS 的結構與估計 | 估 ETAS 參數、算分支比、做隨機除叢 |
| {doc}`7 <p07_short_term>` | R-J、STEP 與 ETAS 模擬 | 做出主震後的短期預報 |
| {doc}`8 <p08_psi_eepas>` | Ψ 與 EEPAS | 從尺度關係推導並計算中期預報 |
| {doc}`9 <p09_model_comparison>` | 模型總比較 | 依期限、資料與用途選模型 |
| {doc}`10 <p10_testing>` | 預報檢驗 | 判斷預報與觀測是否相符、誰比較好 |
| {doc}`11 <p11_ensembles_research>` | 模型組合與研究銜接 | 組合模型，並找到自己的研究起點 |

每頁都很長，頁首有目錄，不需要一次讀完。趕時間的讀者可以依研究方向走捷徑：

- **EEPAS 與 Ψ**：1 → 2 → 3（3.2、3.7、3.14 節）→ 4 → 5（5.8–5.10 節）→ 8 → 9 → 10 → 11
- **ETAS 與短期預報**：1 → 2 → 3 → 4（4.1–4.6 節）→ 5 → 6 → 7 → 8（8.1、8.15 節）→ 9 → 10 → 11（11.14 節起）
- **模型檢驗與組合**：1 → 2 → 9 → 10 → 11。第 9 頁的手算要用到 5.2 節（Omori）、6.2 節（ETAS 全式）與 8.7–8.9 節（EEPAS 三核、$\eta$、$\Delta$）；沒讀過也能往下，9.5 與 9.11 節先當結果接受

同一個字母在不同文獻有不同意思，遇到時查{doc}`附錄 A 的對照表 <appendix_a_point_process>`。

本站使用修訂後的目錄做擬前瞻重演，並非當年的即時發報。

## 第二部：臺灣地球物理觀測（第 12–20 頁）

第二部從地下水、地磁、地動與 GNSS 的儀器紀錄出發，用第一部學到的統計判斷去讀真實觀測。
2024 年花蓮地震的案例把不同觀測放在同一條時間軸上；最後一頁整理臺灣地震目錄的統計面貌，
以及「義大利規格卡換成臺灣版要改哪些欄」。已熟悉統計模型的讀者可以直接從{doc}`01_overview`進入。

## 第三部：技術附錄

| 想查的內容 | 入口 |
|---|---|
| 記號表、兩套術語對照、點過程補充 | {doc}`appendix_a_point_process` |
| HORUS 取得、完整度、叢集律 | {doc}`appendix_b_catalog` |
| 危害與複發模型 | {doc}`appendix_f_hazard` |
| 觀測資料處理與重現指南 | {doc}`appendix_g_observations` |

原始 notebook 保留產生每張圖的程式。閱讀正文不需要安裝環境；
想重現時，依 `README.md` 的資料準備步驟取得 HORUS 目錄與觀測資料，
並遵守資料提供者的使用規範。

## 參考資料與延伸閱讀

- Biondini, E., Rhoades, D. A. 與 Gasperini, P.（2023），[Application of the EEPAS earthquake forecasting model to Italy](https://doi.org/10.1093/gji/ggad123)，*Geophysical Journal International* 234, 1681–1700，開放取用。這篇提供本站義大利實驗的設定與已發表參數；本站的目錄版本、ETAS 近似與檢驗實作另有差異，分數另行計算。建議先讀 APPLICATION TO ITALY 一節，再對照第 1 頁的規格卡。
- Mizrahi, L. 等（2024），[Developing, Testing, and Communicating Earthquake Forecasts: Current Practices and Future Directions](https://doi.org/10.1029/2023RG000823)，*Reviews of Geophysics*，開放取用。先讀 Plain Language Summary，看模型開發、檢驗與溝通如何串成一個流程。
- USGS，[Can you predict earthquakes?](https://www.usgs.gov/faqs/can-you-predict-earthquakes)，免費官方說明。釐清「預測特定地震」與「機率預報」的差別。
- 蕭乃祺（2019），[臺灣地震測報的發展](https://www.ntsec.edu.tw/liveSupply/detail.aspx?a=6829&cat=6841&lid=16154&p=1&print=1)，《科學研習》58 卷 6 期，免費文章。認識第二部觀測系統的建置背景。
