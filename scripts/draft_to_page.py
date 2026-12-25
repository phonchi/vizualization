"""把草稿（Markdown＋```{pycell} 區塊）轉成 book/<page>.py（jupytext py:percent）。

用法：draft_to_page.py <page_stem> ...（來源 book/_src/<page_stem>.md）。
以 %! 開頭的行是數字斷言，不會出現在頁面上；任一為假就中止。可用 np、norm、quad、D（_data/pNN.json）、
out(程式名)（_code/程式名.out 的文字）、eq(a, b, 小數位)：a 四捨五入後等於手寫的 b。{pycell} 內為要執行的繪圖程式，一律加 remove-input。
"""
from pathlib import Path
import json, re, sys
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm
HEAD = '''# ---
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
'''
def tabs(match):
    """@tabs 標題=程式名; 標題=程式名 → tab-set，每頁先程式後輸出。"""
    items = []
    for item in match.group(1).split(';'):
        title, stem = item.strip().split('=')
        items.append(f":::{{tab-item}} {title}\n```{{literalinclude}} _code/{stem}.py\n:language: python\n```\n輸出：\n```{{literalinclude}} _code/{stem}.out\n:language: text\n```\n:::")
    names = '、'.join(i.strip().split('=')[0] for i in match.group(1).split(';'))
    return f':::::{{dropdown}} 程式與輸出：{names}\n:class-container: code-fold\n\n::::{{tab-set}}\n' + '\n'.join(items) + '\n::::\n:::::'
BOOK = Path(__file__).resolve().parents[1]/'book'
def eq(a, b, digits): return abs(a-b) <= 0.5000001*10**-digits
def build(stem):
    raw = (BOOK/f'_src/{stem}.md').read_text(); data = BOOK/f'_data/{stem[:3]}.json'
    env = dict(np=np, norm=norm, quad=quad, eq=eq, D=json.loads(data.read_text()) if data.exists() else {}, out=lambda n: (BOOK/f'_code/{n}.out').read_text())
    checks = re.findall(r'^%! (.+)$', raw, flags=re.M); bad = [c for c in checks if not eval(c, env)]
    if bad: sys.exit(f'{stem} 數字斷言失敗：\n' + '\n'.join(bad))
    text = re.sub(r'^%! .+\n', '', raw, flags=re.M); text = re.sub(r'^@tabs (.+)$', tabs, text, flags=re.M); out = [HEAD]
    for i, part in enumerate(re.split(r'^```\{pycell\}\n(.*?)^```$\n?', text, flags=re.S | re.M)):
        if i % 2: out.append('# %% tags=["remove-input"]\n' + part.rstrip() + '\n')
        elif part.strip(): out.append('# %% [markdown]\n' + '\n'.join(('# ' + l).rstrip() for l in part.strip('\n').split('\n')) + '\n')
    target = BOOK/f'{stem}.py'
    target.write_text('\n'.join(out)); body = re.sub(r'```\{pycell\}.*?^```', '', text, flags=re.S | re.M)
    print(target.name, 'CJK', len(re.findall(r'[\u4e00-\u9fff]', body)), 'h2', len(re.findall(r'^## ', body, re.M)), 'h3', len(re.findall(r'^### ', body, re.M)), '斷言', len(checks))
for stem in sys.argv[1:]: build(stem)
