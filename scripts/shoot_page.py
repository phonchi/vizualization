"""本機預覽截圖與基本檢查。用法：shoot_page.py <page> <outdir> [desktop|mobile] [light|dark]"""
import sys, json
from pathlib import Path
from playwright.sync_api import sync_playwright
page_name, out = sys.argv[1], Path(sys.argv[2]); kind = sys.argv[3] if len(sys.argv) > 3 else 'desktop'; theme = sys.argv[4] if len(sys.argv) > 4 else 'light'
root = Path(__file__).resolve().parents[1]/'book/_build/html'
size = {'desktop': (1440, 1000), 'mobile': (390, 844)}[kind]
with sync_playwright() as p:
    b = p.chromium.launch(); ctx = b.new_context(viewport=dict(width=size[0], height=size[1]))
    ctx.add_init_script(f"localStorage.setItem('mode','{theme}');localStorage.setItem('theme','{theme}')")
    pg = ctx.new_page(); errs = []
    pg.on('pageerror', lambda e: errs.append(str(e)[:200])); pg.on('requestfailed', lambda r: errs.append('FAIL ' + r.url[:120]))
    pg.goto((root/f'{page_name}.html').as_uri(), wait_until='load'); pg.wait_for_timeout(3500)
    info = pg.evaluate("""() => {const w=innerWidth, bad=[];
      document.querySelectorAll('article *, main *').forEach(e=>{const r=e.getBoundingClientRect(); if(r.width&&r.right>w+2&&!e.closest('pre,.math,mjx-container,table,.js-plotly-plot,.pst-scrollable-table-container')) bad.push(e.tagName+'.'+String(e.className).slice(0,40)+':'+Math.round(r.right))});
      return {height:document.documentElement.scrollHeight, scrollW:document.documentElement.scrollWidth, w, mathErr:document.querySelectorAll('mjx-merror,.MathJax_Error').length,
        rawDollar:[...document.querySelectorAll('article p, article li, article td')].filter(e=>/\\$|\\*\\*/.test(e.innerText)).slice(0,6).map(e=>e.innerText.slice(0,120)),
        math:document.querySelectorAll('mjx-container').length, plots:document.querySelectorAll('.js-plotly-plot').length, tabs:document.querySelectorAll('.sd-tab-set').length, overflow:[...new Set(bad)].slice(0,8)}}""")
    print(json.dumps(dict(page=page_name, kind=kind, theme=theme, errors=errs[:6], **info), ensure_ascii=False))
    H = info['height']; step = 1700 if kind == 'desktop' else 2600; pg.set_viewport_size(dict(width=size[0], height=step)); pg.wait_for_timeout(500)
    n = 0; y = 0
    while y < H and n < 24:
        pg.evaluate(f'scrollTo(0,{y})'); pg.wait_for_timeout(250); pg.screenshot(path=str(out/f'{page_name}-{kind}-{theme}-{n:02d}.png')); y += step - 120; n += 1
    b.close()
