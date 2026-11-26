"""Second check, on fresh clips: is a "movement start" (the event the axon analysis will use) really the snout / whiskers starting to move?   Read-only on the data.
    python start_check.py make                      after "movement_classes.py jaw" for every session in SESSIONS
    python start_check.py score <my_starts.csv>
Output: C:\\Users\\rbondarenko\\DLC\\start_check\\ (1_start_check.html, clips, KEY_do_not_open with the key and per-clip motion maps); score -> ../plots/face_whisk_check/starts/.

Rules, fixed before any answer to these clips was seen
  chewing        jaw rhythm lasting >= 1.5 s (the cutoff was picked from the FIRST check, so it is tested here on new events), or paw at face
  movement start whisker pad moving > 1 s, after 1 s without movement or chewing, with no chewing in its first 3 s
  A recording is used if >= 8 of its 10 start clips are answered "whiskers" or "nose only" AND not marked "already moving".
  Quiet and chewing clips are judged over all recordings together, >= 80 %: quiet is right if answered "still", chewing if answered "mouth" or "paw / grooming".
"""
import json
import os
import sys

import cv2
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

import movement_classes as mc
import rating_test as rt

# the recordings marked valid (Recordings_DB, pool = yes) without a spout; RB23_261027_1423 has only 1 movement start and is left out
SESSIONS = ('AnimalRB22_261023_1314', 'AnimalRB24_261021_1630', 'AnimalRB24_261023_1538', 'AnimalRB24_261027_1456', 'AnimalRB24_261105_1549')
FOLDER = r'C:\Users\rbondarenko\DLC\start_check'
OUT = os.path.join(mc.HERE, '..', 'plots', 'face_whisk_check', 'starts')
PER_RECORDING = {'start': 10, 'chewing': 3, 'quiet': 3}
N_REPEAT = 4
CHEW_MIN_S = 1.5
CLIP_N, ONSET_AT = 150, 60          # 3 s, the dot comes 1.2 s into the clip (so "still before" can be seen)
DOT_N = 15
PASS = 0.8
ANSWERS = ('still', 'whiskers', 'nose', 'mouth', 'paw', 'head', 'unsure')


def signals(name):
    """movement_classes signals, with 'other' reduced to long jaw-rhythm / chewing stretches and paw frames"""
    s = mc.signals(name)
    if not s['has_jaw']:
        raise SystemExit('%s: no jaw track yet (movement_classes.py jaw)' % name)
    long_run = np.zeros(s['n'], bool)
    for a, b in mc.runs(s['other']):
        if b - a >= CHEW_MIN_S * mc.FPS:
            long_run[a:b] = True
    s['other'] = long_run | s['art']
    return s


def starts_of(s):
    return [e for e in mc.events(s) if e['cls'] == 'whisking']


def shown_before(name):
    """(first frame, last frame) of every clip of the two earlier tests"""
    out = []
    f = os.path.join(rt.WORK, 'rating_' + name, 'KEY_do_not_open', 'answer_key.csv')
    if os.path.exists(f):
        out += [(a, a + rt.CLIP_N) for a in pd.read_csv(f).start_frame]
    f = os.path.join(rt.WORK, 'class_check', 'KEY_do_not_open', 'answer_key.csv')
    if os.path.exists(f):
        k = pd.read_csv(f)
        out += [(p - 38, p + 62) for p in k[k.session == name].point]
    return out


def choose(name, rng):
    s = signals(name)
    ev = mc.events(s)
    blocked = shown_before(name)
    taken = []

    def free(p):
        a, b = p - ONSET_AT, p - ONSET_AT + CLIP_N
        return a > 20 * mc.FPS and b < s['n'] - 20 * mc.FPS and all(b < x or a > y for x, y in blocked) and all(abs(p - q) > 5 * mc.FPS for q in taken)

    places = {'start': [], 'chewing': [], 'quiet': []}
    for e in ev:
        length = e['stop'] - e['start']
        if e['cls'] == 'whisking':
            places['start'].append((e['start'], length))
        elif e['cls'] == 'other' and length >= CHEW_MIN_S * mc.FPS and s['rhythm'][e['start']:e['stop']].any():
            places['chewing'].append((e['start'] + min(length // 2, mc.FPS // 2), length))
        elif e['cls'] == 'quiet':
            lo, hi = e['start'] + ONSET_AT, e['stop'] - ONSET_AT
            places['quiet'].append((int(rng.integers(lo, hi + 1)) if hi > lo else int((e['start'] + e['stop']) // 2), length))
    out = []
    for kind in ('chewing', 'start', 'quiet'):
        picked = []
        for i in rng.permutation(len(places[kind])):
            if len(picked) == PER_RECORDING[kind]:
                break
            p, length = places[kind][i]
            if free(p):
                taken.append(p)
                picked.append((p, length))
        print('%s %-8s %2d clips (from %d places)' % (name, kind, len(picked), len(places[kind])), flush=True)
        out += [dict(session=name, point=int(p), kind=kind, duration_s=round(length / mc.FPS, 2)) for p, length in picked]
    return out


def clip_frames(s, point):
    for i, x in enumerate(s.frames(point - ONSET_AT, CLIP_N)):
        img = rt.show(x)
        if ONSET_AT <= i < ONSET_AT + DOT_N:
            cv2.circle(img, (34, 34), 16, 0, -1)
            cv2.circle(img, (34, 34), 12, 255, -1)
        yield img


def half(x):
    return cv2.resize(x.astype(np.float32), None, fx=0.5, fy=0.5, interpolation=cv2.INTER_AREA).astype(np.float16)


def alignment(v, start, me):
    """the video frames must be the csv frames: correlation of the green-box motion with the csv trace at lags -3 .. +3 frames, and the median relative difference.
    (In the dark RB24_261023_1538 video the size differs by up to 7 % with no shift, so the shift is tested directly.)"""
    x0, y0, x1, y1 = v.box('front_top')
    a = me[:, y0:y1, x0:x1].mean((1, 2))
    full = gaussian_filter1d(v.me['front_top'], mc.fm.SMOOTH_SIGMA_FRAMES)
    r = {k: float(np.corrcoef(a, full[start + k:start + k + len(a)])[0, 1]) for k in range(-3, 4)}
    b = full[start:start + len(a)]
    rel = float(np.median(np.abs(a - b) / b))
    ok = r[0] >= 0.98 and max(r.values()) - r[0] <= 0.002 and rel <= 0.10
    return ok, r[0], rel


def make(sessions=SESSIONS, folder=FOLDER, limit=None):
    key_file = os.path.join(folder, 'KEY_do_not_open', 'answer_key.csv')
    if os.path.exists(key_file):
        raise SystemExit(key_file + ' exists: your answers are tied to it; delete the folder only if you want new clips')
    os.makedirs(os.path.join(folder, 'clips'), exist_ok=True)
    os.makedirs(os.path.dirname(key_file), exist_ok=True)
    rng = np.random.default_rng(11)
    items = []
    for name in sessions:
        items += choose(name, rng)
    items = items[:limit]
    for i, x in enumerate(items):
        x['uid'] = i
    items += [dict(items[i]) for i in rng.choice(len(items), min(N_REPEAT, len(items)), replace=False)]
    while True:
        order = rng.permutation(len(items))
        pos = {}
        for p, i in enumerate(order):
            pos.setdefault(items[i]['uid'], []).append(p)
        if all(abs(v[0] - v[1]) >= min(10, len(items) // 3) for v in pos.values() if len(v) == 2):
            break
    items = [items[i] for i in order]
    videos = {name: rt.Session(name) for name in sessions}
    rows, maps, worst, lowest = [], {}, 0.0, 1.0
    for k, x in enumerate(items, 1):
        clip = 'clip_%02d' % k
        v = videos[x['session']]
        me, frames = v.motion(x['point'] - ONSET_AT, CLIP_N)
        ok, corr, rel = alignment(v, x['point'] - ONSET_AT, me)
        worst, lowest = max(worst, rel), min(lowest, corr)
        if not ok:
            raise RuntimeError('%s (%s, frame %d): video frames do not match the csv (r %.3f, relative difference %.3f)' % (clip, x['session'], x['point'], corr, rel))
        maps[clip + '_before'] = half(me[ONSET_AT - mc.FPS:ONSET_AT].mean(0))   # for the heatmaps afterwards
        maps[clip + '_after'] = half(me[ONSET_AT:ONSET_AT + mc.FPS].mean(0))
        maps[clip + '_frame'] = half(frames[ONSET_AT])
        rt.encode(os.path.join(folder, 'clips', clip + '.mp4'), clip_frames(v, x['point']), rt.PLAY_FPS)
        rows.append(dict(clip=clip, **x))
        if k % 10 == 0 or k == len(items):
            print(k, 'of', len(items), 'clips written', flush=True)
    pd.DataFrame(rows).to_csv(key_file, index=False)
    np.savez_compressed(os.path.join(folder, 'KEY_do_not_open', 'clip_maps.npz'), **maps)
    with open(os.path.join(folder, '1_start_check.html'), 'w', encoding='utf-8') as f:
        f.write(PAGE.replace('__CLIPS__', json.dumps([r['clip'] for r in rows])))
    print('%d clips; video against csv: lowest r %.3f, largest difference %.3f; open %s' % (len(rows), lowest, worst, os.path.join(folder, '1_start_check.html')))


PAGE = """<!doctype html><html><head><meta charset="utf-8"><title>Movement start check</title>
<style>
body{font-family:Segoe UI,Arial,sans-serif;background:#16181c;color:#e8e8e8;margin:0 auto;max-width:860px;padding:14px}
h1{font-size:18px;margin:4px 0} p,li{font-size:14px;line-height:1.4;color:#c9c9c9;margin:3px 0}
video{width:100%;max-width:700px;display:block;margin:8px auto;background:#000}
.row{display:flex;gap:8px;align-items:center;margin:8px 0;flex-wrap:wrap;justify-content:center}
button{background:#2a2e35;color:#eee;border:1px solid #444;border-radius:6px;padding:10px 14px;font-size:14px;cursor:pointer}
button.sel{background:#2563eb;border-color:#60a5fa} #moving.sel{background:#b45309;border-color:#f59e0b} #done{color:#86efac;margin-left:10px}
details{background:#1e2127;border-radius:8px;padding:6px 12px}
</style></head><body>
<h1>What starts moving at the white dot?</h1>
<details open><summary><b>How to answer</b> (read once)</summary>
<ul>
<li><b>1 still</b>: nothing on the face moves.</li>
<li><b>2 whiskers</b>: the whiskers sweep (active whisking), with or without the nose.</li>
<li><b>3 nose only</b>: the nose or snout moves, the whiskers do not sweep.</li>
<li><b>4 mouth</b>: chewing or licking.</li>
<li><b>5 paw / grooming</b>: a paw at the face, or grooming.</li>
<li><b>6 head or body</b>: the whole head or body moves and the snout only rides along.</li>
<li><b>7 cannot tell</b></li>
<li><b>A already moving</b>: if that movement was clearly going on <i>before</i> the dot, press <b>A first</b>, then the number.</li>
</ul>
<p>Keys: A, then 1-7 (moves on by itself) &middot; &larr; &rarr; back / next &middot; space pause &middot; , . single frames. Answers are saved as you go. <b>Download</b> at the end.</p>
</details>
<div class="row"><b id="title"></b><span id="done"></span></div>
<video id="v" autoplay loop muted playsinline></video>
<div class="row"><button id="moving">A already moving before the dot</button></div>
<div class="row" id="main"></div>
<div class="row"><button data-rate="1">half speed</button><button data-rate="0.5">quarter speed</button><button data-rate="2">real time</button></div>
<div class="row"><button id="prev">&larr; back</button><button id="next">next &rarr;</button><button id="dl">Download my_starts.csv</button></div>
<script>
const CLIPS=__CLIPS__, KEY="start_check_v1";
const MAIN=[["still","1 still"],["whiskers","2 whiskers"],["nose","3 nose only"],["mouth","4 mouth"],["paw","5 paw / grooming"],["head","6 head or body"],["unsure","7 cannot tell"]];
let A={}; try{A=JSON.parse(localStorage.getItem(KEY))||{}}catch(e){}
let i=0, rate=1; const v=document.getElementById("v");
function save(){try{localStorage.setItem(KEY,JSON.stringify(A))}catch(e){}}
function cur(){return A[CLIPS[i]]||(A[CLIPS[i]]={})}
function answer(a){cur().answer=a; save(); draw(false); setTimeout(()=>go(1),220)}
function flag(){cur().moving=!cur().moving; save(); draw(false)}
for(const [k,t] of MAIN){const b=document.createElement("button"); b.textContent=t; b.dataset.k=k; b.onclick=()=>{answer(k); b.blur()}; document.getElementById("main").appendChild(b)}
document.getElementById("moving").onclick=e=>{flag(); e.target.blur()};
document.querySelectorAll("[data-rate]").forEach(b=>b.onclick=()=>{rate=+b.dataset.rate; v.playbackRate=rate; draw(false); b.blur()});
function draw(load){const c=CLIPS[i], a=A[c]||{};
  if(load){v.src="clips/"+c+".mp4"; v.playbackRate=rate; v.defaultPlaybackRate=rate; v.play().catch(()=>{})}
  document.getElementById("title").textContent="Clip "+(i+1)+" of "+CLIPS.length;
  document.getElementById("done").textContent=CLIPS.filter(c=>(A[c]||{}).answer).length+" answered";
  document.querySelectorAll("#main button").forEach(b=>b.classList.toggle("sel",a.answer===b.dataset.k));
  document.getElementById("moving").classList.toggle("sel",!!a.moving);
  document.querySelectorAll("[data-rate]").forEach(b=>b.classList.toggle("sel",+b.dataset.rate===rate))}
function go(d){const j=Math.min(CLIPS.length-1,Math.max(0,i+d)); if(j!==i){i=j; draw(true)}}
document.getElementById("prev").onclick=e=>{go(-1); e.target.blur()};
document.getElementById("next").onclick=e=>{go(1); e.target.blur()};
document.addEventListener("keydown",e=>{
  if(e.key>="1"&&e.key<="7") answer(MAIN[+e.key-1][0]);
  else if(e.key==="a"||e.key==="A") flag();
  else if(e.key==="ArrowRight")go(1); else if(e.key==="ArrowLeft")go(-1);
  else if(e.key===" "){e.preventDefault(); v.paused?v.play():v.pause()}
  else if(e.key===","||e.key==="."){v.pause(); v.currentTime+=(e.key===","?-1:1)/25}});
document.getElementById("dl").onclick=()=>{const n=CLIPS.filter(c=>!(A[c]||{}).answer).length;
  if(n && !confirm(n+" clips are not answered yet. Download anyway?"))return;
  let t="clip,answer,already_moving\\n"; for(const c of CLIPS){const a=A[c]||{}; t+=[c,a.answer||"",a.moving?1:0].join(",")+"\\n"}
  const l=document.createElement("a"); l.href=URL.createObjectURL(new Blob([t],{type:"text/csv"})); l.download="my_starts.csv"; document.body.appendChild(l); l.click(); l.remove()};
i=Math.max(0,CLIPS.findIndex(c=>!(A[c]||{}).answer)); draw(true);
</script></body></html>"""


def score(answers, key_file=None, out=None):
    key_file = key_file or os.path.join(FOLDER, 'KEY_do_not_open', 'answer_key.csv')
    out = out or OUT
    os.makedirs(out, exist_ok=True)
    d = pd.read_csv(key_file).merge(pd.read_csv(answers), on='clip', how='left')
    d['answer'] = d['answer'].fillna('')
    d['already_moving'] = d['already_moving'].fillna(0).astype(int)
    lines = []
    say = lambda t='': (lines.append(t), print(t))
    say('%d of %d clips answered' % ((d.answer != '').sum(), len(d)))
    rep = d.groupby('uid').filter(lambda g: len(g) == 2 and (g.answer != '').all())
    if len(rep):
        same = rep.groupby('uid').answer.nunique().eq(1)
        say('repeated clips: same answer on %d of %d' % (same.sum(), len(same)))
    u = d.drop_duplicates('uid')
    u = u[u.answer != '']

    def verdict(ok, total):
        return '%d of %d  %s' % (ok, total, 'PASS' if ok / total >= PASS else 'FAIL') if total else '-'

    say('\nMOVEMENT STARTS (the events the axon analysis would use)')
    say('%-18s' % '' + ''.join('%9s' % a for a in ANSWERS) + '  marked already moving | right')
    for name in list(u.session.unique()) + ['all together']:
        g = u[(u.kind == 'start') & ((u.session == name) | (name == 'all together'))]
        told = g[g.answer != 'unsure']
        right = told.answer.isin(['whiskers', 'nose']) & (told.already_moving == 0)
        say('%-18s' % name.replace('Animal', '') + ''.join('%9d' % (g.answer == a).sum() for a in ANSWERS) +
            '  %21d | %s   (what moves, ignoring the mark: %d of %d)' % (g.already_moving.sum(), verdict(right.sum(), len(told)),
                                                                        told.answer.isin(['whiskers', 'nose']).sum(), len(told)))
    for kind, good, label in (('quiet', ['still'], 'QUIET clips (right = still)'), ('chewing', ['mouth', 'paw'], 'CHEWING clips (right = mouth or paw / grooming)')):
        g = u[u.kind == kind]
        told = g[g.answer != 'unsure']
        say('\n%s: %s' % (label, verdict(told.answer.isin(good).sum(), len(told))))
        say('   your answers: ' + ', '.join('%s %d' % (k, v) for k, v in g.answer.value_counts().items()))
    say('\nClips were picked by what the rule called them: this says how often the rule is right when it makes a call, not how many starts it misses.')
    d.to_csv(os.path.join(out, 'check_answers.csv'), index=False)
    open(os.path.join(out, 'check_score.txt'), 'w', encoding='utf-8').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'make':
        make()
    elif len(sys.argv) > 2 and sys.argv[1] == 'score':
        score(sys.argv[2])
    else:
        print(__doc__)
