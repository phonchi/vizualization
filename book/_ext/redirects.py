"""舊章網址轉到新長頁。對照表在 book/_data/redirects.json：舊頁 → [新頁, 標題文字]。

建置結束時寫出靜態轉址頁；第二欄標題若存在，轉到該節，找不到就視為警告（-W 會中止建置）。
"""
import json
from pathlib import Path
from bs4 import BeautifulSoup
from sphinx.util import logging
log = logging.getLogger(__name__)
PAGE = '''<!DOCTYPE html><html lang="zh-Hant-TW"><head><meta charset="utf-8"><title>頁面已搬移</title>
<meta name="robots" content="noindex"><link rel="canonical" href="{url}"><meta http-equiv="refresh" content="0; url={url}">
<script>location.replace({js})</script></head><body><p>這一章已併入新的長頁：<a href="{url}">{title}</a></p></body></html>
'''
def write(app, exception):
    if exception or app.builder.name != 'html': return
    table = json.loads((Path(app.srcdir)/'_data/redirects.json').read_text()); out = Path(app.outdir); soups = {}
    for old, (new, heading) in table.items():
        if new not in app.env.found_docs: log.warning('轉址目標不存在：%s → %s', old, new); continue
        soup = soups.get(new) or soups.setdefault(new, BeautifulSoup((out/f'{new}.html').read_text(), 'html.parser')); anchor = ''
        if heading:
            hit = next((h for h in soup.find_all(['h2', 'h3']) if h.get_text().startswith(heading)), None)
            if hit is None: log.warning('轉址小節不存在：%s → %s「%s」', old, new, heading)
            else: anchor = '#' + hit.find_parent('section')['id']
        url = f'{new}.html{anchor}'; title = soup.find('h1').get_text().replace('#', '').replace('¶', '').strip()
        (out/f'{old}.html').write_text(PAGE.format(url=url, js=json.dumps(url), title=title))
def setup(app):
    app.connect('build-finished', write); return dict(version='1', parallel_read_safe=True, parallel_write_safe=True)
