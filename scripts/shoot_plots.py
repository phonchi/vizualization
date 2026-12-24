"""逐張截取頁面中的 Plotly 圖並回報寬度。用法：shoot_plots.py <頁> <輸出資料夾> [視窗寬]"""
import sys
from pathlib import Path
from playwright.sync_api import sync_playwright
page, out, w = sys.argv[1], Path(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 1440
with sync_playwright() as p:
    b = p.chromium.launch(); g = b.new_page(viewport=dict(width=w, height=1000))
    g.goto((Path(__file__).resolve().parents[1]/f'book/_build/html/{page}.html').as_uri(), wait_until='commit')
    for t in (3000, 3000):
        g.wait_for_timeout(t); print(t, g.evaluate("[...document.querySelectorAll('.js-plotly-plot')].map(e=>(e._fullLayout?.width||0)+'/'+e.clientWidth).join(' ')"))
    for n, e in enumerate(g.query_selector_all('.js-plotly-plot')):
        e.scroll_into_view_if_needed(); g.wait_for_timeout(300); e.screenshot(path=out/f'plot-{page}-{n:02d}.png')
    b.close()
