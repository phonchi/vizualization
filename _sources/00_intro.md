# 地震統計與預報：從一份義大利實驗到臺灣觀測

2016 年 8 月 24 日凌晨，義大利中部的 Amatrice 發生規模 6.2 的地震。約兩個月後，
10 月 26 至 30 日，同一區域再出現三次規模 5.5 以上的地震。事後回頭看，這一串地震落在哪裡、
間隔多久，都有跡可循。真正的問題是：**在它們發生之前**，一份寫好的預報
能說出多少？

這個網站帶你親手回答這個問題。全站有三個主軸：

- **ETAS**：每顆地震都可能引發下一顆。它擅長回答「剛發生大地震，接下來幾天會怎樣」。
- **EEPAS**：大地震之前，附近的小地震有時會先變多。它把這個線索用在「未來幾個月到幾十年」。
- **檢驗**：把預報和後來真正發生的地震對答案，看模型合不合理、誰比較準。

**沒學過地震學，請先讀{doc}`第一次來，先讀這頁 <p00_first_steps>`。** 它用真實的地震資料，帶你認識後面會用到的規律與名詞，大約二十分鐘。

本站寫給準備做專題或碩士研究的讀者，需要修過基礎統計、會一點 Python。讀完第一部，你應該能讀懂這三個主題的論文，
重算其中的數字，並知道從哪裡開始改。

## 第一部：一份地震預報實驗，從資料到檢驗（第 0–11 頁）

| 頁 | 要回答的問題 | 讀完能做什麼 |
|---|---|---|
| **起步** | | |
| {doc}`0 <p00_first_steps>` | 地震有哪些規律？ | 認得後面會用到的名詞 |
| {doc}`1 <p01_forecast_experiment>` | 一份預報要先說清楚哪些事？ | 把模糊的問題寫成可以檢查的規格 |
| **基礎工具** | | |
| {doc}`2 <p02_counts_likelihood>` | 數到 27 顆，能說多少話？ | 從資料估計參數，並說出誤差 |
| {doc}`3 <p03_catalog_statistics>` | 大小地震的比例是多少？哪些沒記到？ | 判斷一份地震目錄從哪個規模開始可用 |
| {doc}`4 <p04_spatial_baselines>` | 只看過去的位置，能預報多準？ | 做出參考模型，讓主角有對手 |
| {doc}`5 <p05_clustering_intensity>` | 餘震怎麼增加、怎麼減少？ | 使用 Omori 律（餘震隨時間減少）與 Båth 定律（最大餘震有多大） |
| **主軸一：ETAS** | | |
| {doc}`6 <p06_etas>` | 每顆地震都能引發下一顆，怎麼算？ | 寫出 ETAS、估計參數 |
| {doc}`7 <p07_short_term>` | 大地震之後，明天會怎樣？ | 做出短期預報 |
| **主軸二：EEPAS** | | |
| {doc}`8 <p08_psi_eepas>` | 小地震變多，代表什麼？ | 推導並計算 EEPAS 預報 |
| {doc}`9 <p09_model_comparison>` | 每個模型各擅長什麼？ | 依時間長短、資料與用途選模型 |
| **主軸三：檢驗** | | |
| {doc}`10 <p10_testing>` | 預報和實際相符嗎？誰比較準？ | 執行並解讀各種檢驗 |
| {doc}`11 <p11_ensembles_research>` | 把模型合起來會更好嗎？ | 組合模型，找到自己的研究起點 |

每頁都很長，不需要一次讀完。程式碼、細部推導與少用的方法都收合起來，第一次讀可以跳過。

```{admonition} 已經有研究方向的人，可以走捷徑
:class: dropdown
- **EEPAS**：0 → 1 → 2 → 3（3.2、3.7、3.14 節）→ 4 → 5（5.8–5.10 節）→ 8 → 9 → 10 → 11
- **ETAS 與短期預報**：0 → 1 → 2 → 3 → 4（4.1–4.6 節）→ 5 → 6 → 7 → 9 → 10 → 11（11.14 節起）
- **檢驗與組合**：0 → 1 → 2 → 9 → 10 → 11。第 9 頁的手算會引用第 5、6、8 頁的公式，第一次讀先看結果就好
```

同一個字母在不同文獻有不同意思，遇到時查{doc}`附錄 A 的對照表 <appendix_a_point_process>`。
所有預報都是用過去的資料重演，每一步假裝不知道後來的事，並非當年真的發布過。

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
