# 資源規則（最優先；2026-12-24 曾因同時執行太多而耗盡整台機器）

- 任何會跑超過幾秒或用超過 500 MB 的指令（建資料、擬合、模擬、測試片段、渲染）一律寫成 `scripts/heavy.sh <指令>`：它全域排隊、限 4 GB。`run_code_examples.py` 與 `preview_pages.sh` 已自動經過它。
- 不要同時送出兩個執行程式的指令，不要用背景執行，不要自己開 multiprocessing 或 `n_jobs`。
- 動手前先估：次數 × 筆數 × 8 bytes；超過 1 GB 就分塊。檢查用的模擬以一分鐘內為目標。
- 不要建置整個網站、不要開瀏覽器；整合者會做。不要再開子代理。
- 搜尋論文文字版時指定檔名，不要對整個 `reference/` 或 `document_cache/` 遞迴搜尋（含禁讀稿件）。

# 撰寫一頁的共同說明

專案：/home/phonchi/vizualization（Jupyter Book 教學網站，地震統計與預報）。使用者是統計地震學老師，嫌現有網站太淺，要求：比照他的演算法自學站的密度全面豐富；尤其要**對比各模型、說明每個模型的動機**；讓專題生與碩士生讀完能接上後續研究；**計算和統計多說一點**；完整推導＋代入數字手算＋精簡程式，程式盡量用公開套件；不出習題、不放 quiz。

## 先讀（依序）
1. `book/_conventions.md`：全部規則，含符號、公式所有權、排版、embargo。
2. `book/_src/p08_psi_eepas.md`：已完成的樣板。學它的密度、節奏、段落寫法、手算與斷言用法；不要複製句子。
3. 你負責的舊章（`book/NN_*.py`、`book/appendix_*.md`）與指定的 `reference/notes/*.md`。原始論文文字版在 `reference/document_cache/text/`，引用數字要回查。

## 只能動這些檔案
`book/_src/<你的頁>.md`、`book/<你的頁>.py/.ipynb`（由工具產生）、`book/_code/pNN_*.py/.out`、`book/_data/pNN.json`、`scripts/build_pNN_data.py`。不改別人的頁、共用工具、`gdms_toolkit/`、`_toc.yml`、CSS。需要改共用檔時寫在回報裡。不要 git commit、push，不要刪檔。

## 內容要求
- 每頁骨架見規範第 0 節。篇幅參考 1.2–1.8 萬中文字（工具會印 CJK 字數，不含程式），30 個以上小節標題；不足時先找缺了哪個概念、推導、反例或手算，不灌水。
- 開頭用一個具體數字或圖提出問題，說清楚「前一個模型解釋不了什麼」。
- 推導每一步說明用了哪個假設。手算要能照著按計算機。
- 計算面要講：目標函數、演算法步驟、複雜度、數值陷阱、怎麼知道估壞了。
- 同一件事盡量給兩種做法的程式分頁（自己寫的 20–45 行，加上公開套件），輸出要真的跑過。
- 結尾有對照表、速查表、延伸閱讀（附中文導讀、DOI、至少一項免費可讀；連結與 DOI 只用筆記或論文內查得到的）。
- 併入舊章的重要內容與互動展件（`show_diagram("dNN_...")`），不可漏掉仍正確的概念；舊章有錯就改正並回報。
- 別頁擁有的公式只簡短重述並用 `{doc}` 連結（文件名 p01_forecast_experiment … p11_ensembles_research；第二部 01_overview … 23_taiwan_outlook；附錄 appendix_a_point_process、appendix_b_catalog、appendix_f_hazard、appendix_g_observations）。不要連到舊章檔名。

## 文字
繁體中文、台灣用語、全形標點。成段敘述，不要一句一行、不要條列堆砌。避免「不是 X，而是 Y」「值得注意的是」「總而言之」「關鍵在於」這類套句，避免破折號插語。術語第一次出現時定義並附英文。不誇大：區分已發表事實、本站計算、推論。

## 正確性
- 每個手寫的計算結果旁放 `%!` 斷言；資料數字由 `build_pNN_data.py` 或 `_code` 產生。
- 本站模型的數字從 `gdms_toolkit.italy_models.get_forecast()` 與 `italy` 取得，不要另造一份實作。
- 沒跑過的不要寫成結果。套件輸出和自己的實作不同時，如實寫出並解釋。

## 環境
- 頁面 cell 用 `.venv`；教學程式由 `python3 scripts/run_code_examples.py pNN` 執行（預設用 `data/cache/research_env/venv`，含 pycsep 0.8.2、etas 4.1.0、seismostats 1.0.1、statsmodels；R 在 `data/cache/research_env/r/bin/Rscript`，含 CRAN ETAS 0.7.2）。
- 記憶體 16 GB 且多人同時工作：每個程序先 `ulimit -v 4000000`，單支程式約一分鐘內；大量模擬請用稀疏或分塊。不要自己跑 `jupyter-book build`（會互相覆寫），用 `NO_BUILD=1 scripts/preview_pages.sh <頁名>` 檢查 cell 能執行即可，整合者負責建置與截圖。

## Embargo（違反就作廢）
不得讀取或引用：檔名含 `2026`、`PyEEPAS`、`EEPAS_Software`、`Taiwan_EEPAS`、`EEPAS_TW` 的論文檔與文字版；`reference/notes/eepas.md` 第 235 行之後；任何台灣 EEPAS 結果。公開 GitHub（phonchi/EEPAS，commit 3bc8b258）可用。

## 回報（300 字內）
字數與小節數、斷言數、跑過的檢查與結果、發現舊章的錯誤、需要整合者處理的事、任何沒有把握的敘述。
