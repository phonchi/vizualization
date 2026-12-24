"""把草稿（Markdown＋```{pycell} 區塊）轉成 book/<page>.py（jupytext py:percent）。

用法：draft_to_page.py draft.md page_stem。{pycell} 內為要執行的繪圖程式，一律加 remove-input。
"""
from pathlib import Path
import re, sys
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
    return '::::{tab-set}\n' + '\n'.join(items) + '\n::::'
text = re.sub(r'^@tabs (.+)$', tabs, Path(sys.argv[1]).read_text(), flags=re.M); out = [HEAD]
for i, part in enumerate(re.split(r'^```\{pycell\}\n(.*?)^```$\n?', text, flags=re.S | re.M)):
    if i % 2: out.append('# %% tags=["remove-input"]\n' + part.rstrip() + '\n')
    elif part.strip(): out.append('# %% [markdown]\n' + '\n'.join(('# ' + l).rstrip() for l in part.strip('\n').split('\n')) + '\n')
target = Path(__file__).resolve().parents[1]/'book'/f'{sys.argv[2]}.py'
target.write_text('\n'.join(out)); body = re.sub(r'```\{pycell\}.*?^```', '', text, flags=re.S | re.M)
print(target.name, 'CJK', len(re.findall(r'[\u4e00-\u9fff]', body)), 'h2', len(re.findall(r'^## ', body, re.M)), 'h3', len(re.findall(r'^### ', body, re.M)))
