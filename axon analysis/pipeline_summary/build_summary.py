"""Build plots/pipeline_summary/index.html from PIPELINE.md, the figures, the clips and the per-session whisking table.   dlc-tf python (has `markdown`):

    python build_summary.py

PIPELINE.md is the single source: figures (![](plots/pipeline_summary/figures/x.png)) become <img>, lines  **Video** [title](plots/pipeline_summary/media/x.mp4)
become <video> players.  Nothing is typed twice, so the page cannot drift from the markdown (check_pipeline_doc.py compares the markdown with the code).
"""
import csv
import datetime
import html
import json
import os
import re

import markdown

import ps_common as pc

MD = os.path.join(pc.AX, 'PIPELINE.md')
OUT = os.path.join(pc.OUT, 'index.html')
PREFIX = 'plots/pipeline_summary/'

CSS = """
:root{--fg:#111827;--mut:#6B7280;--line:#E5E7EB;--acc:#2563EB;--bg:#fff;--card:#F9FAFB}
*{box-sizing:border-box}
body{margin:0;font:15px/1.55 system-ui,-apple-system,Segoe UI,Roboto,sans-serif;color:var(--fg);background:var(--bg)}
header{padding:28px 32px 12px;border-bottom:1px solid var(--line)}
header h1{margin:0 0 6px;font-size:24px}
header p{margin:0;color:var(--mut)}
.wrap{display:flex;align-items:flex-start;max-width:1500px;margin:0 auto}
nav{position:sticky;top:0;align-self:flex-start;width:270px;flex:none;max-height:100vh;overflow:auto;padding:18px 12px 30px 24px;font-size:13px;border-right:1px solid var(--line)}
nav a{display:block;color:var(--fg);text-decoration:none;padding:2px 0}
nav a:hover{color:var(--acc)}
nav a.h3{padding-left:14px;color:var(--mut)}
main{flex:1;min-width:0;padding:8px 34px 80px;max-width:1180px}
h2{margin-top:44px;padding-top:12px;border-top:1px solid var(--line);font-size:21px}
h3{margin-top:30px;font-size:17px}
table{border-collapse:collapse;width:100%;margin:14px 0;font-size:13px}
th,td{border:1px solid var(--line);padding:5px 8px;vertical-align:top;text-align:left}
th{background:var(--card)}
code{background:var(--card);padding:1px 4px;border-radius:3px;font-size:12.5px}
pre{background:var(--card);padding:12px;overflow:auto;border:1px solid var(--line);border-radius:6px;font-size:12px;line-height:1.35}
pre code{background:none;padding:0}
img{max-width:100%;height:auto;border:1px solid var(--line);border-radius:4px;margin:8px 0}
figure{margin:18px 0}
video{width:100%;max-width:1120px;background:#000;border-radius:4px}
figcaption{font-size:13px;color:var(--mut);margin-top:4px}
.meta{font-size:12px;color:var(--mut)}
.pill{display:inline-block;padding:0 7px;border-radius:9px;background:#DBEAFE;color:#1E3A8A;font-size:11px;margin-left:6px}
@media (max-width:900px){.wrap{display:block}nav{position:static;width:auto;max-height:none;border:0}}
"""


def video_block(title, src):
    name = os.path.splitext(os.path.basename(src))[0]
    return ('<figure id="%s"><video controls preload="metadata" playsinline src="%s"></video><figcaption>%s <span class="meta">(%s)</span></figcaption></figure>'
            % (name, src, title, os.path.basename(src)))


def convert(md_text):
    md = markdown.Markdown(extensions=['tables', 'fenced_code', 'toc', 'sane_lists'], extension_configs={'toc': {'toc_depth': '2-3'}})
    body = md.convert(md_text)
    toc = md.toc_tokens
    # videos: <p><strong>Video</strong> <a href="plots/pipeline_summary/media/x.mp4">title</a></p>
    body = re.sub(r'<p><strong>Video</strong>\s*<a href="%smedia/([^"]+\.mp4)">(.*?)</a></p>' % re.escape(PREFIX),
                  lambda m: video_block(m.group(2), 'media/' + m.group(1)), body, flags=re.S)
    body = body.replace('src="%s' % PREFIX, 'src="').replace('href="%s' % PREFIX, 'href="')
    body = body.replace('href="CLEANUP_MANIFEST.md"', 'href="../../CLEANUP_MANIFEST.md"')
    return body, toc


def nav_html(toc):
    out = []
    for h2 in toc:
        out.append('<a href="#%s">%s</a>' % (h2['id'], html.escape(re.sub(r'<.*?>', '', h2['name']))))
        for h3 in h2.get('children', []):
            out.append('<a class="h3" href="#%s">%s</a>' % (h3['id'], html.escape(re.sub(r'<.*?>', '', h3['name']))))
    return '\n'.join(out)


def clip_table():
    p = os.path.join(pc.MEDIA, 'clips.json')
    if not os.path.exists(p):
        return ''
    rows = []
    for c in sorted(json.load(open(p))['clips'], key=lambda c: c['name']):
        sync = c.get('sync_corr', c.get('sync_pupil_area_r'))
        rows.append('<tr><td><a href="#%s">%s</a></td><td>%s</td><td>%.1f-%.1f s</td><td>%s</td><td>%.1f MB</td><td>%s</td><td>%s</td></tr>' % (
            c['name'], c['name'], c['session'].replace('Animal', ''), c['t0_s'], c['t0_s'] + c['dur_s'], c['codec'], c['size_mb'], sync, html.escape(c.get('note') or '')))
    return ('<h3 id="clip-index">Clip index</h3><p class="meta">sync = correlation between the motion energy computed from the clip\'s own decoded frames and the stored csv '
            '(V1-V8), or between the aggregated pupil area and the eye csv (V6); 1.0 = frame-exact.</p><table><tr><th>clip</th><th>recording</th><th>window</th><th>codec</th><th>size</th><th>sync</th>'
            '<th>note</th></tr>%s</table>' % ''.join(rows))


def session_table():
    p = os.path.join(pc.OUT, 'whisker_session_table.csv')
    rows = list(csv.DictReader(open(p)))
    rows.sort(key=lambda r: r['session'])
    cols = [('session', 'session'), ('codec', 'codec'), ('rest', 'REST'), ('off_below', 'off <'), ('on_above', 'on >'), ('minutes', 'min'), ('fraction_whisking', 'whisking'),
            ('fraction_artifact', 'artifact'), ('n_bouts', 'bouts'), ('median_bout_s', 'median bout s'), ('index_p5', 'idx p5'), ('index_median', 'idx median'), ('index_p95', 'idx p95')]
    head = ''.join('<th>%s</th>' % h for _, h in cols)
    body = []
    for r in rows:
        cells = []
        for k, _ in cols:
            v = r[k]
            if k == 'session':
                v = v.replace('Animal', '')
            if k in ('off_below', 'on_above') and v == '':
                v = {'mpeg4': '1.44' if k == 'off_below' else '1.76'}.get(r['codec'], '') + ('*' if r['codec'] == 'mpeg4' else '')
            if k == 'fraction_whisking' and v:
                v = '%.0f %%' % (100 * float(v))
            if k == 'fraction_artifact' and v:
                v = '%.1f %%' % (100 * float(v))
            cells.append('<td>%s</td>' % v)
        body.append('<tr>%s</tr>' % ''.join(cells))
    return ('<h2 id="appendix-sessions">Appendix: whisking summary of every session with stored results (' + str(len(rows)) + ')</h2><p class="meta">From the stored whisker json '
            '(DLC\\work first, then the archived copies on Z:). * = MPEG-4 json of the older format that stores 1.6 x REST +-10 % instead of the two levels. '
            'Fraction whisking is over non-artifact frames. csv: whisker_session_table.csv</p><table><tr>' + head + '</tr>' + ''.join(body) + '</table>')


def main():
    text = open(MD, encoding='utf-8').read()
    body, toc = convert(text)
    facts = json.load(open(os.path.join(pc.OUT, 'facts.json')))
    nav = nav_html(toc) + '\n<a href="#clip-index">Clip index</a>\n<a href="#appendix-sessions">Appendix: sessions</a>'
    page = ('<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
            '<title>Analysis pipeline: LC axons RB22-24</title><style>%s</style></head><body>'
            '<header><h1>Analysis pipeline of the LC-axon recordings (RB22-24)</h1><p>Steps, exact definitions, annotated mouse videos, validation and caveats. '
            'Built %s from PIPELINE.md; codec levels in the code: MPEG-4 %s, H.264 %s.</p></header>'
            '<div class="wrap"><nav>%s</nav><main>%s%s%s</main></div></body></html>') % (
        CSS, datetime.datetime.now().strftime('%Y-%m-%d %H:%M'),
        '/'.join(str(v) for v in facts['code']['face_motion']['ON_OFF']['mpeg4'][::-1]), '/'.join(str(v) for v in facts['code']['face_motion']['ON_OFF']['h264'][::-1]),
        nav, body, clip_table(), session_table())
    open(OUT, 'w', encoding='utf-8').write(page)
    print('wrote', OUT, '(%.0f KB)' % (os.path.getsize(OUT) / 1e3))


if __name__ == '__main__':
    main()
