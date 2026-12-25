"""Server-render the science-exhibition shell without changing document routes."""
from pathlib import Path
from html import escape
import json
from sphinx.util import logging
import re
import yaml
from bs4 import BeautifulSoup
from docutils import nodes

KINDS = {
 'p00_first_steps':('protocol','先看現象，再認名字'),
 'p01_forecast_experiment':('protocol','先把問題與實驗說清楚'), 'p02_counts_likelihood':('statistics','把直覺寫成機率，再從資料找參數'),
 'p03_catalog_statistics':('catalog','讀出大小地震的比例與目錄的邊界'), 'p04_spatial_baselines':('model','先問歷史位置能說多少'),
 'p05_clustering_intensity':('pattern','每顆事件，都能改變下一刻'), 'p06_etas':('model','一顆事件，展開一個家族'),
 'p07_short_term':('case','大震之後，明天會怎樣？'), 'p08_psi_eepas':('model','把一顆小震放進三種尺度'),
 'p09_model_comparison':('synthesis','每個模型，補上前一個解釋不了的事'), 'p10_testing':('evaluation','讓預報接受檢驗'),
 'p11_ensembles_research':('outlook','讓模型相遇，接上你的研究'),
 '01_overview':('observation','回到地表，回到觀測'), '02_download':('practice','資料從哪裡來'),
 '03_groundwater':('observation','地下水留下的線索'), '04_geomagnetic':('observation','讀懂看不見的磁場'),
 '05_seismic':('observation','把搖晃變成可以分析的資料'), '06_gnss':('observation','量出地表的微小位移'),
 '07_case_hualien2024':('case','讓不同儀器對準同一場地震'), '08_explore_ideas':('outlook','從觀察走向證據'),
 '23_taiwan_outlook':('case','把義大利的問題，帶回臺灣'),
}


log=logging.getLogger(__name__)


def outline(app, name):
    """第一部長頁的 h2 小節（文字, 錨點），供目錄展開；參考資料不列。"""
    toc=app.env.tocs.get(name)
    if toc is None or not re.match(r'p\d\d_',name):return []
    top=toc.children[0] if toc.children else None
    if top is None or len(top.children)<2:return []
    refs=[item.children[0].next_node(nodes.reference) for item in top.children[1].children]
    return [(ref.astext(),ref['anchorname']) for ref in refs if ref is not None and re.match(r'\d+\.\d+',ref.astext())]


def plain(tag):
    return tag.get_text().replace('¶','').strip().rstrip('#').strip()


def key(text):
    return re.sub(r'\\[()]|[$\s]','',text)


def fold(soup, src, pagename):
    """把 folds.json 列出的小節內容收合；標題與錨點留在外面。找不到的標題視為錯誤。"""
    wanted=json.loads((src/'_data/folds.json').read_text()).get(pagename,[]); missing=[]
    for entry in wanted:
        inner=entry.startswith('>');prefix=entry.lstrip('>')
        heading=next((h for h in soup.find_all(['h2','h3']) if key(plain(h)).startswith(key(prefix))),None)
        if heading is None:missing.append(prefix);continue
        rest=list(heading.next_siblings)
        if inner:  # 只收子節，前言留在外面
            first=heading.find_next_sibling('section')
            heading=first.find_previous_sibling()
            rest=[first,*first.next_siblings]
        box=soup.new_tag('details',attrs={'class':'museum-fold'})
        summary=soup.new_tag('summary')
        summary.string='展開：進階內容（第一次讀可跳過）' if inner else '展開這一節'
        box.append(summary)
        for item in rest:box.append(item.extract())
        heading.insert_after(box)
    return missing


def gloss(soup, src, pagename, names, link):
    """每頁第一次出現的詞加上可點的一句話解釋；定義該詞的那一頁不加。回傳本頁用到的詞。"""
    used=[]
    for word,pattern,meaning,home,section in json.loads((src/'_data/glossary.json').read_text()):
        if home==pagename or home not in names or (names.index(home)>=0 and pagename=='p00_first_steps'):continue
        pat=re.compile(r'(?<![A-Za-z–])(?:'+pattern+r')(?![A-Za-z])')
        for node in soup.find_all(string=pat):
            if any(p.name in ('a','code','pre','script','style','h1','h2','h3','h4','summary','svg','button','dt') or {'math','cell_output','term-card','teaching-diagram','sd-tab-set'}&set(p.get('class') or []) for p in node.parents):continue
            hit=pat.search(node); mark=soup.new_tag('button',attrs={'type':'button','class':'museum-term','data-term':word,'data-meaning':meaning,'data-href':link(home),'data-where':f'第 {section} 節'}); mark.string=hit.group(0)
            before,after=node[:hit.start()],node[hit.end():]; node.replace_with(before,mark,after); used.append((word,meaning,home,section)); break
    return used


def decorate(app,pagename,templatename,context,doctree):
    src=Path(app.srcdir)
    toc=yaml.safe_load((src/'_toc.yml').read_text())
    names=[toc['root']]+[c['file'] for part in toc['parts'] for c in part['chapters']]
    if pagename not in names or not context.get('body'):
        return
    link=context['pathto']
    titles={n:app.env.titles[n].astext() if n in app.env.titles else n for n in names}
    soup=BeautifulSoup(context['body'],'html.parser')
    heading=soup.find('h1')
    if heading is None:return
    home=pagename==toc['root']
    kind,kicker=KINDS.get(pagename,('appendix','深入推導，回查方法'))
    chapter_match=re.match(r'(\d+)\.\s*',heading.get_text())
    chapter=chapter_match.group(1) if chapter_match else (re.sub(r'^附錄\s*(\w).*',r'\1',heading.get_text().strip()) if pagename.startswith('appendix_') else '')
    missing=fold(soup,src,pagename)
    if missing:log.warning('收合清單找不到小節：%s %s',pagename,missing)
    section_items=[]
    for section in soup.find_all('section'):
        h=section.find(['h2','h3'],recursive=False)
        if h is None:continue
        classes=list(section.get('class',[]))+['museum-section']
        if section.select('.teaching-diagram'):classes+=['section-stage']
        elif section.select('.js-plotly-plot'):classes+=['section-data']
        elif section.find('table'):classes+=['section-comparison']
        elif section.select('.math'):classes+=['section-theory']
        section['class']=classes
        if h.name=='h2':section_items.append((section.get('id',''),re.sub(r'\\[()]','',plain(h)).replace('\\','')))
    nav=''.join(f'<a href="{escape(link(n))}">{label}</a>' for n,label in [('p00_first_steps','第一次來'),('p01_forecast_experiment','義大利實驗'),('01_overview','臺灣觀測'),('appendix_a_point_process','技術附錄')])
    groups=[]
    for part in toc['parts']:
        def sections(name):
            rows=outline(app,name)
            if not rows:return ''
            base='' if name==pagename else link(name)
            return f'<details class="museum-outline" data-for="{escape(name)}"{" open" if name==pagename else ""}><summary>{len(rows)} 節</summary>'+''.join(f'<a href="{escape(base+anchor)}">{escape(text)}</a>' for text,anchor in rows)+'</details>'
        links=''.join(f'<a {"aria-current=page" if c["file"]==pagename else ""} href="{escape(link(c["file"]))}">{escape(titles[c["file"]])}</a>{sections(c["file"])}' for c in part['chapters'])
        groups.append(f'<section><h3>{escape(part["caption"])}</h3>{links}</section>')
    chrome=f'''<header class="museum-topbar"><a class="museum-brand" href="{escape(link(toc['root']))}"><b>地震統計與預報</b><span>從義大利實驗到臺灣觀測</span></a><nav class="museum-primary" aria-label="主要入口">{nav}</nav><div class="museum-actions"><a class="museum-search" href="{escape(link('search'))}" aria-label="搜尋全書"><svg viewBox="0 0 24 24" aria-hidden="true"><circle cx="10" cy="10" r="6.5"/><path d="m15 15 6 6"/></svg></a><span data-museum-theme-slot></span><button type="button" data-museum-menu aria-label="開啟章節目錄">目錄 <span aria-hidden="true">☰</span></button></div><div class="museum-reading-progress" aria-hidden="true"></div></header><dialog class="museum-menu" aria-label="全書章節目錄"><div class="museum-menu-heading"><h2>選一條路，開始探索。</h2><button type="button" data-museum-close aria-label="關閉目錄">關閉 ×</button></div><div class="museum-menu-columns">{''.join(groups)}</div></dialog>'''
    if home:
        data_path=src/'_static/diagrams/data/italy_exhibit_data.json'
        data=json.loads(data_path.read_text()) if data_path.exists() else {}
        payload=json.dumps({k:data.get(k,[]) for k in ['cells','polygon','targets']},ensure_ascii=False).replace('</','<\\/')
        hero=f'''<section class="museum-home-hero"><div class="museum-home-copy"><p class="museum-eyebrow">一份真實資料，兩條探索路線</p><h1>地震會來。<br><em>預報能說多少？</em></h1><p class="museum-home-lead">從義大利的一份預報實驗出發，學會讀資料、看模型、辨認證據。再回到臺灣，聽見儀器記下的地球。</p><div class="museum-home-links"><a class="museum-enter" href="{escape(link('p00_first_steps'))}">第一次來，從這裡開始 <span aria-hidden="true">↗</span></a><a href="{escape(link('01_overview'))}">從臺灣觀測開始 →</a></div><div class="museum-facts"><span><b>177</b>測試方格</span><span><b>40</b>預報窗口</span><span><b>{len(data.get('targets',[]))}</b>目標地震</span></div></div><div class="museum-atlas"><div class="museum-atlas-label"><span>義大利實驗格網</span><b data-atlas-year>2021</b></div><svg data-museum-atlas viewBox="0 0 520 600" role="img" aria-label="義大利177格測試區與2012至2021年目標地震的事後回放"></svg><div class="museum-atlas-controls"><button type="button" data-atlas-play aria-label="播放目標地震回放">播放回放</button><input type="range" min="2012" max="2021" step="1" value="2021" aria-label="目標地震回放年份" data-atlas-range><output data-atlas-count></output></div><p class="museum-atlas-caption">紅點是事後觀測；格網沿用既有研究區。這是資料回放，不是即時預警。</p></div><script type="application/json" id="museum-atlas-data">{payload}</script></section>'''
        anchor=heading.parent.get('id','')
        heading.replace_with(BeautifulSoup(hero,'html.parser'))
    else:
        clean_title=re.sub(r'^\d+\.\s*','',heading.get_text().replace('¶','').strip().rstrip('#').strip())
        headid=heading.get('id')
        first=heading.find_next_sibling('p')
        used=gloss(soup,src,pagename,names,link)
        lead=str(first.extract()) if first is not None else ''
        card=''
        if used and re.match(r'p\d\d_',pagename):
            rows=''.join(f'<li><b>{escape(w)}</b>：{escape(m)}<a href="{escape(link(h))}">第 {escape(s)} 節</a></li>' for w,m,h,s in used)
            card=f'<details class="museum-fold museum-words"><summary>這一頁會遇到的 {len(used)} 個詞，一句話先認識</summary><ul>{rows}</ul></details>'
        longpage=bool(re.match(r'p\d\d_',pagename))
        waypoints=''.join(f'<a href="#{escape(sid)}"><span>{i+1:02d}</span>{escape(title)}</a>' for i,(sid,title) in enumerate(section_items if longpage else section_items[:3]))
        hero=f'''<header class="museum-chapter-header" data-chapter-kind="{kind}"><div class="museum-chapter-label"><span>{'技術附錄' if kind=='appendix' else ('第一部 · 義大利實驗' if pagename.startswith('p') else '第二部 · 臺灣觀測')}</span><b>{escape(chapter)}</b></div><div class="museum-chapter-heading"><p class="museum-kicker">{escape(kicker)}</p><h1{f' id="{escape(headid)}"' if headid else ''}>{escape(clean_title)}</h1><div class="museum-chapter-lead">{lead}</div></div>{card}{f'<details class="museum-fold museum-contents"><summary>本頁目錄：{len(section_items)} 節</summary>' if longpage else ''}<nav class="museum-waypoints{" waypoints-all" if longpage else ""}" aria-label="本頁目錄">{waypoints}</nav>{'</details>' if longpage else ''}</header>'''
        heading.replace_with(BeautifulSoup(hero,'html.parser'))
    context['body']=f'<div class="museum-shell museum-{kind}{" museum-home" if home else ""}" data-page="{escape(pagename)}">{chrome}{str(soup)}</div>'


def setup(app):
    app.connect('html-page-context',decorate,priority=800)
    return {'version':'1.0','parallel_read_safe':True,'parallel_write_safe':True}
