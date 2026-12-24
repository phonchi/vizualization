"""對草稿做逐字替換；每段舊文字必須恰好出現一次，否則整批不寫入。用法：from apply_edits import run; run(路徑, [(舊, 新), ...])"""
from pathlib import Path
def run(path, pairs):
    s = Path(path).read_text(); bad = []
    for old, new in pairs:
        if s.count(old) != 1: bad.append((s.count(old), old[:70])); continue
        s = s.replace(old, new)
    if bad: print('未寫入：', *bad, sep='\n  '); raise SystemExit(1)
    Path(path).write_text(s); print(path, len(pairs), '處已改')
