"""Your check of the movement classes: short clips, class hidden, one click each; then the comparison.   Read-only on the data.
    python class_check.py make                       after movement_classes.py (jaw tracks, calibrate, classify) for CHECK_SESSIONS
    python class_check.py score <my_classes.csv>
Output: C:\\Users\\rbondarenko\\DLC\\class_check\\ (1_class_check.html, clips, KEY_do_not_open); the score goes to ../plots/face_whisk_check/classes/.
Pass mark, fixed before any answer was seen: at least 8 of 10 right in every class.  The jaw-rhythm level comes from the lick sensor, not from these answers.
Sixth answer "nose movement, no whisking" (the rules have no such class), added 2026-11-26 at the user's request, also before any answer was seen:
  on a twitch / whisking / chewing clip it is a miss; quiet clips are scored twice (nose counted as wrong, and nose left out) and both are reported.
"""
import json
import os
import sys

import cv2
import numpy as np
import pandas as pd

import movement_classes as mc
import rating_test as rt

CHECK_SESSIONS = ('AnimalRB22_261027_1138', 'AnimalRB24_261105_1549')      # no spout: in lick recordings nearly every pad bout starts with a lick
FOLDER = r'C:\Users\rbondarenko\DLC\class_check'
KEY = os.path.join(FOLDER, 'KEY_do_not_open', 'answer_key.csv')
PER_CLASS = 10                       # clips per class and recording
N_REPEAT = 4
CLIP_N, ONSET_AT = 100, 38           # 2 s; the moment to judge is 0.76 s into the clip
DOT_N = 15                           # the dot stays 0.3 s
PASS = 0.8
LABEL = {'quiet': 'quiet', 'twitch': 'twitch', 'whisking': 'active whisking', 'other': 'chewing / grooming / pawing', 'nose': 'nose movement, no whisking',
         'unsure': 'cannot tell'}


def used_before(name):
    """frames of the earlier rating clips: not shown again"""
    f = os.path.join(rt.WORK, 'rating_' + name, 'KEY_do_not_open', 'answer_key.csv')
    return [(a, a + rt.CLIP_N) for a in pd.read_csv(f).start_frame] if os.path.exists(f) else []


def choose(name, rng):
    s = mc.signals(name)
    if not s['has_jaw']:
        raise SystemExit('%s: no jaw track / level yet (movement_classes.py jaw, calibrate)' % name)
    ev = mc.events(s)
    blocked = used_before(name)
    taken = []

    def free(p):
        a, b = p - ONSET_AT, p - ONSET_AT + CLIP_N
        return a > 20 * mc.FPS and b < s['n'] - 20 * mc.FPS and all(b < x or a > y for x, y in blocked) and all(abs(p - q) > 5 * mc.FPS for q in taken)

    out = []
    for cls in ('other', 'twitch', 'whisking', 'quiet'):                    # 'other' first: it has the fewest places
        cand = []
        for e in ev:
            if e['cls'] != cls:
                continue
            if cls == 'quiet':
                lo, hi = e['start'] + mc.FPS, e['stop'] - int(1.5 * mc.FPS)
                point = int(rng.integers(lo, hi + 1)) if hi > lo else int((e['start'] + e['stop']) // 2)
            elif cls == 'other':
                # the rhythm window cannot time the edge of an event: show a moment just inside it (its middle, at most 0.5 s in)
                point = e['start'] + min((e['stop'] - e['start']) // 2, mc.FPS // 2)
            else:
                point = e['start']
            src = mc.other_source(s, e) if cls == 'other' else ''
            cand.append((point, src, (e['stop'] - e['start']) / mc.FPS))
        if cls == 'other':
            # chewing / pawing candidates first (licks are already known from the sensor), and long enough to be seen
            cand = [c for c in cand if c[2] >= 0.4]
            no_lick = [c for c in cand if 'lick' not in c[1]]
            lick = [c for c in cand if 'lick' in c[1]]
            order = [no_lick[i] for i in rng.permutation(len(no_lick))]
            n_lick = min(2, len(lick))
            picked = []
            for pool, want in ((order, PER_CLASS - n_lick), ([lick[i] for i in rng.permutation(len(lick))], PER_CLASS)):
                for c in pool:
                    if len(picked) >= want:
                        break
                    if free(c[0]):
                        taken.append(c[0])
                        picked.append(c)
        else:
            picked = []
            for i in rng.permutation(len(cand)):
                if len(picked) == PER_CLASS:
                    break
                if free(cand[i][0]):
                    taken.append(cand[i][0])
                    picked.append(cand[i])
        print('%s %-9s %2d clips (from %d places)' % (name, cls, len(picked), len(cand)), flush=True)
        out += [dict(session=name, point=p, cls=cls, source=src, duration_s=round(d, 2)) for p, src, d in picked]
    return out


def frames_with_dot(s, point):
    start = point - ONSET_AT
    f = s.frames(start, CLIP_N)
    for i, x in enumerate(f):
        img = rt.show(x)
        if ONSET_AT <= i < ONSET_AT + DOT_N:
            cv2.circle(img, (34, 34), 16, 0, -1)
            cv2.circle(img, (34, 34), 12, 255, -1)
        yield img


def make():
    if os.path.exists(KEY):
        raise SystemExit(KEY + ' exists: your answers are tied to it; delete the folder only if you want new clips')
    os.makedirs(os.path.join(FOLDER, 'clips'), exist_ok=True)
    os.makedirs(os.path.dirname(KEY), exist_ok=True)
    rng = np.random.default_rng(7)
    items = []
    for name in CHECK_SESSIONS:
        items += choose(name, rng)
    for i, x in enumerate(items):
        x['uid'] = i
    items += [dict(items[i]) for i in rng.choice(len(items), N_REPEAT, replace=False)]
    while True:
        order = rng.permutation(len(items))
        pos = {}
        for p, i in enumerate(order):
            pos.setdefault(items[i]['uid'], []).append(p)
        if all(abs(v[0] - v[1]) >= 10 for v in pos.values() if len(v) == 2):
            break
    items = [items[i] for i in order]
    sessions = {name: rt.Session(name) for name in CHECK_SESSIONS}
    rows, worst = [], 0.0
    for k, x in enumerate(items, 1):
        clip = 'clip_%02d' % k
        s = sessions[x['session']]
        me, _ = s.motion(x['point'] - ONSET_AT, CLIP_N)
        rel = s.check_alignment(x['point'] - ONSET_AT, me)[1]                # the video frames must be the csv frames
        worst = max(worst, rel)
        if rel > 0.05:
            raise RuntimeError('%s: video frames do not match the csv (relative difference %.2f)' % (clip, rel))
        rt.encode(os.path.join(FOLDER, 'clips', clip + '.mp4'), frames_with_dot(s, x['point']), rt.PLAY_FPS)
        rows.append(dict(clip=clip, **x))
        if k % 10 == 0:
            print(k, 'clips written', flush=True)
    pd.DataFrame(rows).to_csv(KEY, index=False)
    with open(os.path.join(FOLDER, '1_class_check.html'), 'w', encoding='utf-8') as f:
        f.write(PAGE.replace('__CLIPS__', json.dumps([r['clip'] for r in rows])))
    print('%d clips; largest video-to-csv difference %.3f; open %s' % (len(rows), worst, os.path.join(FOLDER, '1_class_check.html')))


PAGE = """<!doctype html><html><head><meta charset="utf-8"><title>Movement class check</title>
<style>
body{font-family:Segoe UI,Arial,sans-serif;background:#16181c;color:#e8e8e8;margin:0 auto;max-width:860px;padding:14px}
h1{font-size:18px;margin:4px 0} p,li{font-size:14px;line-height:1.4;color:#c9c9c9;margin:3px 0}
video{width:100%;max-width:760px;display:block;margin:8px auto;background:#000}
.row{display:flex;gap:8px;align-items:center;margin:8px 0;flex-wrap:wrap;justify-content:center}
button{background:#2a2e35;color:#eee;border:1px solid #444;border-radius:6px;padding:10px 14px;font-size:14px;cursor:pointer}
button.sel{background:#2563eb;border-color:#60a5fa} #done{color:#86efac;margin-left:10px}
details{background:#1e2127;border-radius:8px;padding:6px 12px}
</style></head><body>
<h1>What happens at the white dot?</h1>
<details open><summary><b>How to answer</b> (read once)</summary>
<ul>
<li><b>1 quiet</b>: neither the whisker pad nor the nose moves at the dot.</li>
<li><b>2 twitch</b>: a brief flick of the whisker pad starts at the dot and is over within half a second.</li>
<li><b>3 active whisking</b>: the pad starts moving at the dot and keeps going (back-and-forth).</li>
<li><b>4 chewing / grooming / pawing</b>: chewing or licking, grooming, or a paw at the face. Pick which one if you can.</li>
<li><b>5 cannot tell</b></li>
<li><b>6 nose movement, no whisking</b>: the nose or snout moves at the dot, but the whiskers are not actively sweeping (the pad skin may be dragged along). If it is chewing or grooming, pick 4.</li>
</ul>
<p>Keys: 1-6 answer (moves on by itself) &middot; &larr; &rarr; back / next &middot; space pause &middot; , . single frames. Answers are saved as you go. <b>Download</b> at the end.</p>
</details>
<div class="row"><b id="title"></b><span id="done"></span></div>
<video id="v" autoplay loop muted playsinline></video>
<div class="row" id="main"></div>
<div class="row" id="sub"></div>
<div class="row"><button data-rate="1">half speed</button><button data-rate="0.5">quarter speed</button><button data-rate="2">real time</button></div>
<div class="row"><button id="prev">&larr; back</button><button id="next">next &rarr;</button><button id="dl">Download my_classes.csv</button></div>
<script>
const CLIPS=__CLIPS__, KEY="class_check_v1";
const MAIN=[["quiet","1 quiet"],["twitch","2 twitch"],["whisking","3 active whisking"],["other","4 chewing / grooming / pawing"],["unsure","5 cannot tell"],["nose","6 nose movement, no whisking"]];
const SUB=[["chewing","chewing"],["grooming","grooming / pawing"],["licking","licking"]];
let A={}; try{A=JSON.parse(localStorage.getItem(KEY))||{}}catch(e){}
let i=0, rate=1; const v=document.getElementById("v");
function save(){try{localStorage.setItem(KEY,JSON.stringify(A))}catch(e){}}
function cur(){return A[CLIPS[i]]||(A[CLIPS[i]]={})}
function answer(a){cur().answer=a; if(a!=="other") delete cur().sub; save(); draw(false); if(a!=="other") setTimeout(()=>go(1),220)}
for(const [k,t] of MAIN){const b=document.createElement("button"); b.textContent=t; b.dataset.k=k; b.onclick=()=>{answer(k); b.blur()}; document.getElementById("main").appendChild(b)}
for(const [k,t] of SUB){const b=document.createElement("button"); b.textContent=t; b.dataset.s=k; b.onclick=()=>{cur().sub=k; save(); draw(false); b.blur(); setTimeout(()=>go(1),220)}; document.getElementById("sub").appendChild(b)}
document.querySelectorAll("[data-rate]").forEach(b=>b.onclick=()=>{rate=+b.dataset.rate; v.playbackRate=rate; draw(false); b.blur()});
function draw(load){const c=CLIPS[i], a=A[c]||{};
  if(load){v.src="clips/"+c+".mp4"; v.playbackRate=rate; v.defaultPlaybackRate=rate; v.play().catch(()=>{})}
  document.getElementById("title").textContent="Clip "+(i+1)+" of "+CLIPS.length;
  document.getElementById("done").textContent=CLIPS.filter(c=>(A[c]||{}).answer).length+" answered";
  document.querySelectorAll("#main button").forEach(b=>b.classList.toggle("sel",a.answer===b.dataset.k));
  document.getElementById("sub").style.visibility=a.answer==="other"?"visible":"hidden";
  document.querySelectorAll("#sub button").forEach(b=>b.classList.toggle("sel",a.sub===b.dataset.s));
  document.querySelectorAll("[data-rate]").forEach(b=>b.classList.toggle("sel",+b.dataset.rate===rate))}
function go(d){const j=Math.min(CLIPS.length-1,Math.max(0,i+d)); if(j!==i){i=j; draw(true)}}
document.getElementById("prev").onclick=e=>{go(-1); e.target.blur()};
document.getElementById("next").onclick=e=>{go(1); e.target.blur()};
document.addEventListener("keydown",e=>{
  if(e.key>="1"&&e.key<="6") answer(MAIN[+e.key-1][0]);
  else if(e.key==="ArrowRight")go(1); else if(e.key==="ArrowLeft")go(-1);
  else if(e.key===" "){e.preventDefault(); v.paused?v.play():v.pause()}
  else if(e.key===","||e.key==="."){v.pause(); v.currentTime+=(e.key===","?-1:1)/25}});
document.getElementById("dl").onclick=()=>{const n=CLIPS.filter(c=>!(A[c]||{}).answer).length;
  if(n && !confirm(n+" clips are not answered yet. Download anyway?"))return;
  let t="clip,answer,sub\\n"; for(const c of CLIPS){const a=A[c]||{}; t+=[c,a.answer||"",a.sub||""].join(",")+"\\n"}
  const l=document.createElement("a"); l.href=URL.createObjectURL(new Blob([t],{type:"text/csv"})); l.download="my_classes.csv"; document.body.appendChild(l); l.click(); l.remove()};
i=Math.max(0,CLIPS.findIndex(c=>!(A[c]||{}).answer)); draw(true);
</script></body></html>"""


def score(answers, key_file=KEY, out=None):
    out = out or mc.OUT
    os.makedirs(out, exist_ok=True)
    d = pd.read_csv(key_file).merge(pd.read_csv(answers), on='clip', how='left')
    lines = []
    say = lambda t='': (lines.append(t), print(t))
    d['answer'] = d['answer'].fillna('')
    say('%d of %d clips answered' % ((d.answer != '').sum(), len(d)))
    rep = d.groupby('uid').filter(lambda g: len(g) == 2 and (g.answer != '').all())
    if len(rep):
        same = rep.groupby('uid').answer.nunique().eq(1)
        say('repeated clips: same answer on %d of %d' % (same.sum(), len(same)))
    u = d.drop_duplicates('uid')
    u = u[u.answer != '']
    classes = list(mc.CLASSES)
    for scope, g in [('both recordings', u)] + [(n.replace('Animal', ''), u[u.session == n]) for n in CHECK_SESSIONS]:
        say('\n== %s   (rows: the rule, columns: your answer)' % scope)
        columns = classes + ['nose', 'unsure']
        say('%-12s' % '' + ''.join('%10s' % c[:9] for c in columns) + '    right (of those you could tell)')
        verdict = lambda right, total: '%d of %d  %s' % (right, total, 'PASS' if right / total >= PASS else 'FAIL') if total else '-'
        for c in classes:
            row = g[g.cls == c]
            decided = row[row.answer != 'unsure']                   # 'nose' is a decided answer: a miss for every class
            say('%-12s' % c + ''.join('%10d' % (row.answer == a).sum() for a in columns) + '    ' + verdict((decided.answer == c).sum(), len(decided)))
            n_nose = (decided.answer == 'nose').sum()
            if c == 'quiet' and n_nose:
                strict = verdict((decided.answer == c).sum(), len(decided))
                lenient = verdict((decided.answer == c).sum(), len(decided) - n_nose)
                say('  quiet with %d nose-movement clips: counted as wrong (line above) %s; left out %s' % (n_nose, strict, lenient))
                if strict.split()[-1] != lenient.split()[-1]:
                    say('  -> pass or fail depends on whether nose movement may be part of "quiet": your call')
        for c in classes + ['nose']:
            claimed = g[(g.answer == c) & (g.cls != c)]
            if len(claimed):
                where = ', '.join('%s %d' % (k, v) for k, v in claimed.cls.value_counts().items())
                say('  you saw "%s" in %d clips the rule put elsewhere (%s)' % (LABEL[c], len(claimed), where))
    other = u[u.cls == 'other']
    if len(other):
        say('\nchewing / grooming / pawing clips by what triggered the rule:')
        for src, g in other.groupby('source'):
            say('  %-10s %2d clips, you agreed on %2d   %s' % (src, len(g), (g.answer == 'other').sum(),
                                                               ', '.join('%s %d' % (k, v) for k, v in g['sub'].dropna().value_counts().items()) if 'sub' in g else ''))
    say('\nPass mark: 8 of 10 per class.  Clips were chosen per rule class, so these shares say how often the rule is right when it makes a call, not how much it misses overall.')
    d.to_csv(os.path.join(out, 'check_answers.csv'), index=False)
    open(os.path.join(out, 'check_score.txt'), 'w', encoding='utf-8').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'make':
        make()
    elif len(sys.argv) > 2 and sys.argv[1] == 'score':
        score(sys.argv[2])
    else:
        print(__doc__)
