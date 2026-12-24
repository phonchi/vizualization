#!/bin/bash
# 用法：review_page.sh <頁名> <主題> <可讀論文清單>；結果寫到 review_<頁>/astra.{json,md}
set -u; cd /home/phonchi/vizualization; R=reference/notes/deepen_20261224; p=$1; n=${p%%_*}; d=$R/review_$n; mkdir -p $d
cat > $d/prompt_astra.txt <<P
你是獨立審查者，唯讀，請勿修改任何檔案。

審查對象：book/_src/$p.md（繁體中文教學長頁，主題：$2；讀者是專題生與碩士生）。程式在 book/_code/${n}_*.py，輸出是同名 .out，資料在 book/_data/$n.json，產生資料的腳本是 scripts/build_${n}_*.py。以 %! 開頭的行是建置時執行的數字斷言，不會出現在頁面；它只檢查寫入的數字，推論與公式仍需你查。

任務：
1. 獨立重新推導並用程式重算公式與手寫數字，挑出錯誤或不成立的條件。
2. 檢查科學主張有沒有超過證據，或與原始論文不符。論文文字版在 reference/document_cache/text/，請只讀：$3。
3. 檢查程式、圖表與正文敘述是否一致；全頁前後是否矛盾；記號是否前後衝突或未定義。
4. 核對參考文獻的篇名、年份、卷號、DOI 是否明顯有誤（憑你的知識，標明把握程度）。

禁止讀取：檔名含 pyeepas、eepas-software、taiwan 的檔案，以及 reference 底下任何 2025、2026 年的 EEPAS 稿件，和 reference/notes/eepas.md 第 235 行之後。搜尋時請指定檔名，不要對整個 reference 遞迴搜尋。每個程序記憶體請控制在 3 GB 內。

輸出：依嚴重度（高、中、低）排序的清單，每項寫：位置（節號與原句）、問題、證據（算式、程式輸出或論文檔名與行號）、建議改法。沒有問題的部分用一句話說明已檢查。不要評論文風，不要提議加測驗或習題。繁體中文。
P
python3 $(readlink -f ~/.claude/skills/claude-codex-collab)/scripts/collab.py run --target codex --model gpt-6.3-astra --cwd $PWD --prompt-file $d/prompt_astra.txt --timeout-seconds 3000 > $d/astra.json 2> $d/astra.err; c=$?
python3 -c "import json;d=json.load(open('$d/astra.json'));open('$d/astra.md','w').write(d.get('result') or '')"; echo "exit $c"; wc -c $d/astra.md
