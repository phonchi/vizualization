# 測試期 25 顆對論文 27 顆：查證紀錄（2026-12-25）

結論：差的是 2012-05-20 02:06:12 與 02:06:26（UTC）兩顆 Emilia 餘震，ML 4.8、無矩張量。
較早的 HORUS 用 Mw=1.066ML−0.164（4.953→5.0）；本站 2024-06 版對 2011 年以後改用 1.035ML−0.030（4.938→4.9）。

- 直接證據：Biondini 博士論文表 S7（https://amsdottorato.unibo.it/id/eprint/10926/）把兩顆列為 5.0。
- 佐證：區內 ML≥4.75、只靠 ML 換算的四顆，表 S7 的規模全部符合舊式、全部不符新式。
- 重算：只換這條換算式，學習/測試目標 27/27，主震 9，與論文相同（`scripts/build_p01_data.py` 的 target27 區塊）。
- 換算式是由 HORUS 來源檔反推；「論文版在 2012 年仍用舊式」由上述四顆推得，未取得論文當時的目錄檔。
- 已排除：2022-10-25 版也湊成 27 顆，但多的是 2012-05-29 08:25 與 2013-02-16 兩顆（缺 RCMT 來源），前者不在表 S7、後者也不在，且主震變 10 顆。見 horus_versions.py/json。

腳本：target27_thesis_table.py、target27_thesis_match.py；輸出 target27_run.log。
論文 PDF 下載於 data/cache/ext/biondini/（不進版控），文字由 `pdftotext -layout` 產生。
