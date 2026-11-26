"""Is "whisking" / "snout movement" / "rest" defined correctly?  Blind human rating of short clips, motion heatmaps with the traces underneath, and the comparison.
Read-only on the video and the whisker csv.  Run in the dlc-tf environment.

    python rating_test.py make  <session>                   36 blind clips + rating page (1_blind_test.html)
    python rating_test.py render <session>                  re-encode the clips of an existing key (display changes only)
    python rating_test.py heat  <session>                   heatmap videos, stills and summaries (2_heatmaps.html) -- look at these AFTER rating
    python rating_test.py score <session> <my_ratings.csv>  your ratings against the traces

Output: C:\\Users\\rbondarenko\\DLC\\rating_<session>\\ ; the score goes to ../plots/face_whisk_check/.
Traces: "whisking" = whisk_index (front_top box, 1 = resting level) with its on / off levels; "snout" = motion energy of the pad box (smoothed like the index), which has
no on / off definition in the pipeline.
"""
import argparse
import csv
import glob
import html
import json
import os
import subprocess
import sys

import cv2
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'DLC', 'face_model'))
import face_motion as fm  # noqa: E402

ROOT = r'Z:\Group Members\Rima\preCamera'
WORK = r'C:\Users\rbondarenko\DLC'
SCORE_OUT = os.path.join(HERE, '..', 'plots', 'face_whisk_check')
FPS = 50
CROP = (-340, -290, 420, 330)               # dx0, dy0, dx1, dy1 from the nose anchor
CLIP_N = 150                                # 3 s
N_UNIQUE, N_REPEAT = 32, 4
PLAY_FPS = 25                               # half speed
SEED = 1
# heatmaps
ME_FLOOR = 1.0                              # gray levels / frame below this stay transparent (sensor noise)
ME_MAX = 12.0                               # same colour scale in every video and figure
WHISK_YLIM, SNOUT_YLIM = 5.0, 4.5           # same trace scales everywhere
EX_PRE, EX_POST = 75, 125                   # example window around the event, frames
STILL_OFFS = (-0.5, -0.25, -0.1, 0.0, 0.1, 0.25, 0.5, 0.75, 1.25, 2.0)
VIEW = (-270, -200, 330, 330)               # tighter view (dx0, dy0, dx1, dy1 from the nose) for the stills


class Session:
    def __init__(self, name):
        self.name = name
        d = os.path.join(ROOT, name.split('_')[0], name)
        if not os.path.isdir(d):                                # a few recordings (e.g. RB24_261021_1630) live in ...\Camera
            d = os.path.join(os.path.dirname(ROOT), 'Camera', name)
        self.video = glob.glob(os.path.join(d, '*.mp4'))[0]
        t = pd.read_csv(os.path.join(d, 'whisker_results', name + '_whisker.csv'))
        info = json.load(open(os.path.join(d, 'whisker_results', name + '_whisker.json')))
        self.n = len(t)
        self.index = t.whisk_index.values.astype(float)
        self.on = np.nan_to_num(t.whisk_on.values.astype(float)) > 0.5
        self.art = t.artifact.values > 0
        self.me = {k: t['me_' + k].values.astype(float) for k in fm.BOXES}
        self.snout = gaussian_filter1d(self.me['pad'], fm.SMOOTH_SIGMA_FRAMES)
        self.ax, self.ay = int(t.anchor_x.median()), int(t.anchor_y.median())
        self.codec = info['codec']
        self.rest = info['rest_level']['front_top']
        self.off_below, self.on_above = fm.on_off_for(self.codec)
        self.out = os.path.join(WORK, 'rating_' + name)
        self._cap = None
        self._key = None

    @property
    def key_frames(self):
        if self._key is None:
            k = fm.keyframes(self.video)
            bad = k.copy()
            bad[1:] |= k[:-1]
            self._key = np.resize(bad, self.n)
        return self._key

    def frames(self, start, n):
        """gray frames start .. start+n-1, cropped around the nose"""
        if self._cap is None:
            self._cap = cv2.VideoCapture(self.video)
            if int(self._cap.get(3)) == 0:
                self._cap = cv2.VideoCapture(self.video)
            w, h = int(self._cap.get(3)), int(self._cap.get(4))
            self.x0 = int(np.clip(self.ax + CROP[0], 0, w - (CROP[2] - CROP[0])))
            self.y0 = int(np.clip(self.ay + CROP[1], 0, h - (CROP[3] - CROP[1])))
        self._cap.set(cv2.CAP_PROP_POS_FRAMES, int(start))
        out = np.zeros((n, CROP[3] - CROP[1], CROP[2] - CROP[0]), np.uint8)
        for i in range(n):
            ok, f = self._cap.read()
            if not ok:
                raise RuntimeError('video ended at frame %d' % (start + i))
            out[i] = cv2.cvtColor(f[self.y0:self.y0 + out.shape[1], self.x0:self.x0 + out.shape[2]], cv2.COLOR_BGR2GRAY)
        return out

    def box(self, k):
        """box k in crop coordinates (x0, y0, x1, y1)"""
        b = fm.BOXES[k]
        return (self.ax + b[0] - self.x0, self.ay + b[1] - self.y0, self.ax + b[2] - self.x0, self.ay + b[3] - self.y0)

    def motion(self, start, n):
        """per-pixel motion energy of frames start .. start+n-1, treated like the trace (keyframe pairs interpolated, 60 ms smoothing), and the raw frames"""
        m = 12
        f = self.frames(start - m - 1, n + 2 * m + 1)
        blur = np.stack([cv2.GaussianBlur(x, (0, 0), fm.BLUR_SIGMA_PX).astype(np.float32) if x.dtype == np.float32 else cv2.GaussianBlur(x.astype(np.float32), (0, 0), fm.BLUR_SIGMA_PX) for x in f])
        d = np.abs(np.diff(blur, axis=0))                       # d[i] belongs to frame start - m + i
        bad = self.key_frames[start - m:start - m + len(d)]
        good = np.flatnonzero(~bad)
        for i in np.flatnonzero(bad):
            j = np.searchsorted(good, i)
            a, b = good[max(j - 1, 0)], good[min(j, len(good) - 1)]
            w = 0.0 if a == b else (i - a) / (b - a)
            d[i] = (1 - w) * d[a] + w * d[b]
        d = gaussian_filter1d(d, fm.SMOOTH_SIGMA_FRAMES, axis=0)
        return d[m:m + n], f[m + 1:m + 1 + n]

    def check_alignment(self, start, me):
        """the box mean of the maps must reproduce the csv trace of the same frames (guards against reading the wrong frames)"""
        x0, y0, x1, y1 = self.box('front_top')
        a = me[:, y0:y1, x0:x1].mean((1, 2))
        b = gaussian_filter1d(self.me['front_top'], fm.SMOOTH_SIGMA_FRAMES)[start:start + len(a)]
        return float(np.corrcoef(a, b)[0, 1]), float(np.median(np.abs(a - b) / b))


def show(gray):
    """display only: slight smoothing, unsharp mask and a fixed stretch, so the thin whisker hairs can be seen (the camera image is dim: most pixels 40-110).  The
    smoothing first keeps the camera's compression blocks from being amplified into a flicker that looks like motion.  The same everywhere."""
    g = cv2.GaussianBlur(gray.astype(np.float32), (0, 0), 0.8)
    h = g + 1.5 * (g - cv2.GaussianBlur(g, (0, 0), 4))
    return (np.clip((h - 15) / 135.0, 0, 1) * 255).astype(np.uint8)


def encode(path, frames, fps):
    """frames: iterable of H x W (gray) or H x W x 3 (bgr) uint8 -> browser-playable H.264"""
    frames = iter(frames)
    first = next(frames)
    h, w = first.shape[:2]
    pix = 'gray' if first.ndim == 2 else 'bgr24'
    p = subprocess.Popen([fm.find_tool('ffmpeg'), '-v', 'error', '-y', '-f', 'rawvideo', '-pix_fmt', pix, '-s', '%dx%d' % (w, h), '-r', str(fps), '-i', '-',
                          '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-crf', '18', '-g', '10', '-movflags', '+faststart', path], stdin=subprocess.PIPE)
    p.stdin.write(first.tobytes())
    for f in frames:
        p.stdin.write(f.tobytes())
    p.stdin.close()
    if p.wait() != 0:
        raise RuntimeError('ffmpeg failed for ' + path)


# ============================================================ blind clips
def choose_clips(s, rng):
    starts = np.arange(30 * FPS, s.n - CLIP_N - FPS, 25)
    starts = np.array([a for a in starts if not s.art[a:a + CLIP_N].any()])
    mw = np.array([s.index[a:a + CLIP_N].mean() for a in starts])
    mp = np.array([s.snout[a:a + CLIP_N].mean() for a in starts])
    qw, qp = np.quantile(mw, [1 / 3, 2 / 3]), np.quantile(mp, [1 / 3, 2 / 3])
    cell = np.searchsorted(qw, mw) * 3 + np.searchsorted(qp, mp)
    # how steady the window is: spread of its three 1 s means, in units of the tercile width
    var = np.array([np.std([s.index[a + k:a + k + 50].mean() for k in (0, 50, 100)]) / np.diff(qw)[0] +
                    np.std([s.snout[a + k:a + k + 50].mean() for k in (0, 50, 100)]) / np.diff(qp)[0] for a in starts])
    short = set(rng.choice(9, N_REPEAT, replace=False).tolist())            # these cells get 3 new clips + 1 repeat
    chosen = []
    for c in rng.permutation(9):
        cand = np.flatnonzero(cell == c)
        cand = cand[np.argsort(var[cand])][:max(int(0.3 * len(cand)), 40)]   # the steadiest 30%
        want = 3 if c in short else 4
        got = 0
        for i in rng.permutation(cand):
            if all(abs(starts[i] - x['start']) > 15 * FPS for x in chosen):
                chosen.append(dict(start=int(starts[i]), cell=int(c), whisk=float(mw[i]), snout=float(mp[i]),
                                   on_fraction=float(s.on[starts[i]:starts[i] + CLIP_N].mean()), repeat_of=''))
                got += 1
            if got == want:
                break
        if got < want:
            raise RuntimeError('cell %d: only %d of %d windows' % (c, got, want))
    for i, x in enumerate(chosen):
        x['uid'] = i
    reps = [dict(chosen[rng.choice([i for i, x in enumerate(chosen) if x['cell'] == c])], repeat_of='yes') for c in sorted(short)]
    items = chosen + reps
    while True:                                                             # a repeat is never close to its first showing
        order = rng.permutation(len(items))
        pos = {}
        for p, i in enumerate(order):
            pos.setdefault(items[i]['uid'], []).append(p)
        if all(abs(v[0] - v[1]) >= 8 for v in pos.values() if len(v) == 2):
            break
    return [items[i] for i in order], qw, qp


def make(name):
    s = Session(name)
    os.makedirs(os.path.join(s.out, 'clips'), exist_ok=True)
    os.makedirs(os.path.join(s.out, 'KEY_do_not_open'), exist_ok=True)
    keyfile = os.path.join(s.out, 'KEY_do_not_open', 'answer_key.csv')
    if os.path.exists(keyfile):
        raise SystemExit('%s exists: delete the folder first if you really want new clips (ratings are tied to this key)' % keyfile)
    items, qw, qp = choose_clips(s, np.random.default_rng(SEED))
    rows, checks = [], []
    for k, x in enumerate(items, 1):
        clip = 'clip_%02d' % k
        me, f = s.motion(x['start'], CLIP_N)
        checks.append(s.check_alignment(x['start'], me))
        encode(os.path.join(s.out, 'clips', clip + '.mp4'), (show(x) for x in f), PLAY_FPS)
        rows.append(dict(clip=clip, uid=x['uid'], repeat='yes' if sum(y['uid'] == x['uid'] for y in items) == 2 else '', start_frame=x['start'],
                         start_s=round(x['start'] / FPS, 2), whisk_index=round(x['whisk'], 3), snout_me=round(x['snout'], 3), on_fraction=round(x['on_fraction'], 2),
                         whisk_level=x['cell'] // 3, snout_level=x['cell'] % 3))
        print(clip, 'done', flush=True)
    pd.DataFrame(rows).to_csv(keyfile, index=False)
    json.dump(dict(whisk_tercile_edges=qw.tolist(), snout_tercile_edges=qp.tolist(), on_above=s.on_above, off_below=s.off_below),
              open(os.path.join(s.out, 'KEY_do_not_open', 'bins.json'), 'w'))
    rating_page(s, [r['clip'] for r in rows])
    c = np.array(checks)
    print('\nframe alignment (clip frames vs csv trace): r min %.3f, median %.3f; median relative difference max %.3f' % (c[:, 0].min(), np.median(c[:, 0]), c[:, 1].max()))
    print('open', os.path.join(s.out, '1_blind_test.html'))


PAGE = """<!doctype html><html><head><meta charset="utf-8"><title>Blind rating __SESSION__</title>
<style>
body{font-family:Segoe UI,Arial,sans-serif;background:#16181c;color:#e8e8e8;margin:0 auto;max-width:900px;padding:16px}
h1{font-size:19px;margin:4px 0} p,li{font-size:14px;line-height:1.45;color:#c9c9c9}
video{width:100%;max-width:760px;display:block;margin:8px auto;background:#000}
.row{display:flex;gap:8px;align-items:center;margin:8px 0;flex-wrap:wrap}
.row .lab{width:150px;font-weight:600}
button{background:#2a2e35;color:#eee;border:1px solid #444;border-radius:6px;padding:8px 12px;font-size:14px;cursor:pointer}
button.sel{background:#2563eb;border-color:#60a5fa}
.nav button{min-width:90px} #done{color:#86efac} textarea,input[type=text]{background:#202329;color:#eee;border:1px solid #444;border-radius:6px;padding:6px;width:420px}
details{background:#1e2127;border-radius:8px;padding:6px 12px}
</style></head><body>
<h1>Blind rating, __SESSION__</h1>
<details open><summary><b>How to score</b> (read once)</summary>
<p>Score what you see in the 3 s clip. Clips loop and already play at half speed. Judge the two things separately.</p>
<ul>
<li><b>Whiskers</b> (the hairs): 0 = still &middot; 1 = small or slow movements, or only a brief twitch &middot; 2 = clear whisking &middot; 3 = large, fast sweeps</li>
<li><b>Snout / face</b> (nose, whisker-pad skin, face, head; not the hairs): 0 = still &middot; 1 = slight twitch or sniff &middot; 2 = clear movement &middot; 3 = large movement of the whole snout or head</li>
<li><b>Rest</b> is both = 0.</li>
<li>If the clip changes half way, score how it looks for most of the clip and tick "changes within clip".</li>
</ul>
<p>Keys: &larr; &rarr; previous / next clip &middot; space pause &middot; , and . one frame back / forward. Answers are saved in this browser as you click. Press <b>Download</b> at the end.</p>
</details>
<div class="row"><b id="title"></b><span id="done"></span></div>
<video id="v" autoplay loop muted playsinline></video>
<div class="row"><span class="lab">Playback</span><button data-rate="1">half speed</button><button data-rate="0.5">quarter speed</button><button data-rate="2">real time</button></div>
<div class="row" id="whisk"><span class="lab">Whiskers</span></div>
<div class="row" id="snout"><span class="lab">Snout / face</span></div>
<div class="row" id="flags"><span class="lab">Also (optional)</span></div>
<div class="row"><span class="lab">Note (optional)</span><input type="text" id="note"></div>
<div class="row nav"><button id="prev">&larr; back</button><button id="next">next &rarr;</button><button id="dl">Download my_ratings.csv</button></div>
<script>
const SESSION="__SESSION__", CLIPS=__CLIPS__, KEY="rating_"+SESSION;
const FLAGS=[["changes","changes within clip"],["groom","paw at face / grooming"],["lick","licking / chewing"],["cant","cannot judge"]];
let A={}; try{A=JSON.parse(localStorage.getItem(KEY))||{}}catch(e){}
let i=0, rate=1; const v=document.getElementById("v");
function save(){try{localStorage.setItem(KEY,JSON.stringify(A))}catch(e){}}
function cur(){return A[CLIPS[i]]||(A[CLIPS[i]]={})}
function complete(c){const a=A[c]||{}; return a.cant || (a.whisk!==undefined && a.snout!==undefined)}
for(const id of ["whisk","snout"]) for(let k=0;k<4;k++){const b=document.createElement("button"); b.textContent=k; b.dataset.k=k;
  b.onclick=()=>{cur()[id]=k; save(); draw(false); b.blur()}; document.getElementById(id).appendChild(b)}
for(const [f,t] of FLAGS){const b=document.createElement("button"); b.textContent=t; b.dataset.f=f;
  b.onclick=()=>{cur()[f]=!cur()[f]; save(); draw(false); b.blur()}; document.getElementById("flags").appendChild(b)}
document.querySelectorAll("[data-rate]").forEach(b=>b.onclick=()=>{rate=+b.dataset.rate; v.playbackRate=rate; draw(false); b.blur()});
document.getElementById("note").oninput=e=>{cur().note=e.target.value; save()};
function draw(load){const c=CLIPS[i], a=A[c]||{};
  if(load){v.src="clips/"+c+".mp4"; v.playbackRate=rate; v.defaultPlaybackRate=rate; v.play().catch(()=>{})}
  document.getElementById("title").textContent="Clip "+(i+1)+" of "+CLIPS.length;
  document.getElementById("done").textContent=CLIPS.filter(complete).length+" scored";
  for(const id of ["whisk","snout"]) document.querySelectorAll("#"+id+" button").forEach(b=>b.classList.toggle("sel",a[id]===+b.dataset.k));
  document.querySelectorAll("#flags button").forEach(b=>b.classList.toggle("sel",!!a[b.dataset.f]));
  document.querySelectorAll("[data-rate]").forEach(b=>b.classList.toggle("sel",+b.dataset.rate===rate));
  document.getElementById("note").value=a.note||""}
function go(d){i=Math.min(CLIPS.length-1,Math.max(0,i+d)); draw(true)}
document.getElementById("prev").onclick=e=>{go(-1); e.target.blur()};
document.getElementById("next").onclick=e=>{go(1); e.target.blur()};
document.addEventListener("keydown",e=>{if(e.target.id==="note")return;
  if(e.key==="ArrowRight")go(1); else if(e.key==="ArrowLeft")go(-1);
  else if(e.key===" "){e.preventDefault(); v.paused?v.play():v.pause()}
  else if(e.key===","||e.key==="."){v.pause(); v.currentTime+=(e.key===","?-1:1)/25}});
document.getElementById("dl").onclick=()=>{const n=CLIPS.filter(c=>!complete(c)).length;
  if(n && !confirm(n+" clips are not scored yet. Download anyway?"))return;
  const q=s=>'"'+String(s||"").replace(/"/g,'""')+'"';
  let t="clip,whisk,snout,changes,groom,lick,cant,note\\n";
  for(const c of CLIPS){const a=A[c]||{}; t+=[c,a.whisk??"",a.snout??"",a.changes?1:0,a.groom?1:0,a.lick?1:0,a.cant?1:0,q(a.note)].join(",")+"\\n"}
  const l=document.createElement("a"); l.href=URL.createObjectURL(new Blob([t],{type:"text/csv"})); l.download="my_ratings.csv"; document.body.appendChild(l); l.click(); l.remove()};
i=Math.max(0,CLIPS.findIndex(c=>!complete(c))); draw(true);
</script></body></html>"""


def rating_page(s, clips):
    with open(os.path.join(s.out, '1_blind_test.html'), 'w', encoding='utf-8') as f:
        f.write(PAGE.replace('__SESSION__', s.name).replace('__CLIPS__', json.dumps(clips)))


def render_clips(name):
    s = Session(name)
    key = pd.read_csv(os.path.join(s.out, 'KEY_do_not_open', 'answer_key.csv'))
    checks = []
    for r in key.itertuples():
        me, f = s.motion(int(r.start_frame), CLIP_N)
        checks.append(s.check_alignment(int(r.start_frame), me))
        encode(os.path.join(s.out, 'clips', r.clip + '.mp4'), (show(x) for x in f), PLAY_FPS)
    c = np.array(checks)
    rating_page(s, key['clip'].tolist())          # key.clip would be the DataFrame method
    print('re-rendered %d clips; frame alignment r min %.3f' % (len(key), c[:, 0].min()))


# ============================================================ heatmaps
def blind_mask(s):
    """frames within 10 s of a blind clip: not used as heatmap examples"""
    m = np.zeros(s.n, bool)
    f = os.path.join(s.out, 'KEY_do_not_open', 'answer_key.csv')
    if os.path.exists(f):
        for a in pd.read_csv(f).start_frame:
            m[max(a - 10 * FPS, 0):a + CLIP_N + 10 * FPS] = True
    return m


def onsets(s, quiet=75):
    """starts of whisking-on periods that follow at least `quiet` frames off"""
    d = np.flatnonzero(s.on[1:] & ~s.on[:-1]) + 1
    return np.array([i for i in d if i > 40 * FPS and i < s.n - 40 * FPS and not s.on[i - quiet:i].any()])


def choose_examples(s, rng):
    blocked = blind_mask(s)
    taken = []

    def free(c):
        a, b = c - EX_PRE - 20, c + EX_POST + 20
        return a > 30 * FPS and b < s.n - 30 * FPS and not s.art[a:b].any() and not blocked[a:b].any() and all(abs(c - t) > 10 * FPS for t in taken)

    def pick(cands, n, kind, label):
        out = []
        for c in rng.permutation(np.asarray(cands, int)):
            if free(c):
                taken.append(c)
                out.append(dict(c=int(c), kind=kind, label=label))
            if len(out) == n:
                break
        return out

    on = onsets(s)
    peak = np.array([s.index[i:i + 75].max() for i in on])
    ex = []
    ex += pick(on[peak < 2.3], 2, 'onset_small', 'whisking onset, small (peak index < 2.3)')
    ex += pick(on[(peak >= 2.3) & (peak < 3.2)], 2, 'onset_medium', 'whisking onset, medium (peak index 2.3 - 3.2)')
    ex += pick(on[peak >= 3.2], 2, 'onset_large', 'whisking onset, large (peak index > 3.2)')
    grid = np.arange(40 * FPS, s.n - 40 * FPS, 5)
    off = np.array([not s.on[c - EX_PRE:c + EX_POST].any() for c in grid])
    bump = [c for c, o in zip(grid, off) if o and 1.55 <= s.index[c - 12:c + 13].max() < s.on_above and abs(s.index[c] - s.index[c - 12:c + 13].max()) < 0.02]
    ex += pick(bump, 2, 'below_threshold', 'small bump that stays BELOW the on level: whisking missed?')
    mean_snout = np.array([s.snout[c - 50:c + 100].mean() for c in grid])
    ex += pick(grid[off & (mean_snout > np.percentile(mean_snout, 80))], 2, 'snout_no_whisk', 'snout trace high while whisking is "off"')
    ex += pick(grid[off & (mean_snout < np.percentile(mean_snout, 20))], 1, 'rest', 'both traces low ("rest")')
    return ex


def colour(gray, me):
    """heat overlay (bgr uint8): motion energy above the noise floor, common scale"""
    base = np.repeat(show(gray)[..., None], 3, 2).astype(np.float32)
    x = np.clip((me - ME_FLOOR) / (ME_MAX - ME_FLOOR), 0, 1)
    heat = cv2.applyColorMap((55 + 200 * np.sqrt(x)).astype(np.uint8), cv2.COLORMAP_INFERNO).astype(np.float32)
    a = (np.clip((me - ME_FLOOR) / 2.0, 0, 1) * 0.8)[..., None]
    return (base * (1 - a) + heat * a).astype(np.uint8)


def draw_boxes(s, img):
    for k, col in (('front_top', (80, 255, 80)), ('pad', (0, 165, 255))):
        x0, y0, x1, y1 = s.box(k)
        cv2.rectangle(img, (x0, y0), (x1, y1), col, 2)


def view(s, img):
    x0, y0 = s.ax - s.x0 + VIEW[0], s.ay - s.y0 + VIEW[1]
    return img[max(y0, 0):y0 + VIEW[3] - VIEW[1], max(x0, 0):x0 + VIEW[2] - VIEW[0]]


def trace_panel(s, a, n, cur, width):
    """the two traces of frames a .. a+n-1 with a cursor at frame cur"""
    h1, h2 = 120, 90
    img = np.full((h1 + h2, width, 3), 24, np.uint8)
    x = (np.arange(n) / (n - 1) * (width - 11) + 5).astype(np.int32)

    def line(v, top, height, ylim, col):
        y = (top + height - 6 - np.clip(v / ylim, 0, 1) * (height - 22)).astype(np.int32)
        cv2.polylines(img, [np.stack([x, y], 1)], False, col, 2, cv2.LINE_AA)

    for i in np.flatnonzero(s.on[a:a + n]):
        cv2.line(img, (x[i], 18), (x[i], h1 - 6), (35, 70, 35), 2)
    for lev in (s.off_below, s.on_above, 1.0):
        y = int(h1 - 6 - lev / WHISK_YLIM * (h1 - 22))
        cv2.line(img, (0, y), (width - 1, y), (90, 90, 90) if lev == 1.0 else (0, 140, 255), 1)
    line(s.index[a:a + n], 0, h1, WHISK_YLIM, (120, 255, 120))
    line(s.snout[a:a + n], h1, h2, SNOUT_YLIM, (80, 190, 255))
    cv2.line(img, (x[cur], 0), (x[cur], h1 + h2 - 1), (255, 255, 255), 1)
    cv2.line(img, (0, h1), (width - 1, h1), (70, 70, 70), 1)
    cv2.putText(img, 'whisking index (green box). orange lines = on / off, grey = rest, green shade = "on"', (6, 13), cv2.FONT_HERSHEY_SIMPLEX, 0.4, (210, 210, 210), 1, cv2.LINE_AA)
    cv2.putText(img, 'snout motion (orange box)', (6, h1 + 13), cv2.FONT_HERSHEY_SIMPLEX, 0.4, (210, 210, 210), 1, cv2.LINE_AA)
    return img


def example_video(s, ex, a, me, f, path):
    n = EX_PRE + EX_POST

    def gen():
        for i in range(n):
            raw = cv2.cvtColor(show(f[i]), cv2.COLOR_GRAY2BGR)
            heatimg = colour(f[i], me[i])
            draw_boxes(s, heatimg)
            img = np.hstack([raw, heatimg])
            txt = 't %+.2f s   whisking %.1f (%s)   snout %.1f' % ((i - EX_PRE) / FPS, s.index[a + i], 'ON' if s.on[a + i] else 'off', s.snout[a + i])
            cv2.rectangle(img, (0, 0), (img.shape[1], 30), (0, 0, 0), -1)
            cv2.putText(img, txt, (8, 21), cv2.FONT_HERSHEY_SIMPLEX, 0.6, (255, 255, 255), 1, cv2.LINE_AA)
            yield np.vstack([img, trace_panel(s, a, n, i, img.shape[1])])

    encode(path, gen(), PLAY_FPS // 2)


def example_still(s, ex, a, me, f, path, title):
    n = EX_PRE + EX_POST
    t = (np.arange(n) - EX_PRE) / FPS
    fig = plt.figure(figsize=(18, 12.5))
    gs = fig.add_gridspec(4, 5, height_ratios=[3.1, 3.1, 1.4, 1.0], hspace=0.22, wspace=0.03)
    for k, off in enumerate(STILL_OFFS):
        i = EX_PRE + int(round(off * FPS))
        i = min(max(i, 0), n - 1)
        img = colour(f[i], me[i])
        draw_boxes(s, img)
        ax = fig.add_subplot(gs[k // 5, k % 5])
        ax.imshow(view(s, img)[:, :, ::-1])
        ax.set_title('%d:  %+.2f s   whisk %.1f   snout %.1f' % (k + 1, off, s.index[a + i], s.snout[a + i]), fontsize=10)
        ax.axis('off')
    for row, (v, ylim, lab, col) in enumerate(((s.index[a:a + n], WHISK_YLIM, 'whisking index', '#2E8B57'), (s.snout[a:a + n], SNOUT_YLIM, 'snout motion', '#D97706')), 1):
        ax = fig.add_subplot(gs[row + 1, :])
        ax.plot(t, v, color=col, lw=1.6)
        ax.set_xlim(t[0], t[-1])
        ax.set_ylim(0, ylim)
        ax.set_ylabel(lab)
        for k, off in enumerate(STILL_OFFS):
            ax.axvline(off, color='gray', lw=0.7, ls=':')
            if row == 1:
                ax.text(off, ylim * 0.98, str(k + 1), ha='center', va='top', fontsize=9, color='gray')
        if row == 1:
            for lev in (s.off_below, s.on_above):
                ax.axhline(lev, color='#F59E0B', lw=0.9, ls='--')
            ax.axhline(1, color='gray', lw=0.8)
            ax.fill_between(t, 0, ylim, where=s.on[a:a + n], color='#2E8B57', alpha=0.12, lw=0)
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel('time from the event (s)')
    fig.suptitle(title, fontsize=14, y=0.93)
    fig.savefig(path, dpi=100, bbox_inches='tight')
    plt.close(fig)


def ladder(s, rng, path, n_seg=30, seg=10):
    """average motion map at increasing trace values: what a given number looks like in the picture"""
    blocked = blind_mask(s)
    snout_edges = np.percentile(s.snout[~s.art], [0, 10, 30, 50, 70, 90, 100])
    rows = (('whisking index', s.index, np.array([0, 1.2, s.off_below, s.on_above, 2.3, 3.0, np.inf])), ('snout motion', s.snout, snout_edges + np.r_[-1, 0, 0, 0, 0, 0, 1]))
    fig, axs = plt.subplots(2, 6, figsize=(20, 6.6))
    starts = np.arange(40 * FPS, s.n - 40 * FPS, seg)
    for r, (lab, v, edges) in enumerate(rows):
        for b in range(6):
            lo, hi = edges[b], edges[b + 1]
            cand = [a for a in starts if v[a:a + seg].min() >= lo and v[a:a + seg].max() < hi and not s.art[a:a + seg].any() and not blocked[a:a + seg].any()]
            ax = axs[r, b]
            ax.axis('off')
            if not cand:
                continue
            use = rng.choice(cand, min(n_seg, len(cand)), replace=False)
            acc = img = 0
            val = []
            for a in sorted(use):
                me, f = s.motion(int(a), seg)
                acc = acc + me.mean(0)
                img = img + f[seg // 2].astype(np.float32)
                val.append(v[a:a + seg].mean())
            out = colour((img / len(use)).astype(np.uint8), acc / len(use))
            draw_boxes(s, out)
            ax.imshow(out[:, :, ::-1])
            rng_txt = ('< %.2f' % hi) if b == 0 else ('> %.2f' % lo) if b == 5 else '%.2f - %.2f' % (lo, hi)
            ax.set_title('%s %s\n(mean %.2f, %d x 0.2 s)' % (lab, rng_txt, np.mean(val), len(use)), fontsize=10)
        print('ladder', lab, 'done', flush=True)
    fig.suptitle('%s: average motion map at increasing trace values (green box = whisking, orange box = snout)' % s.name, fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=85)
    plt.close(fig)


def onset_average(s, rng, path, n_max=60):
    on = onsets(s)
    blocked = blind_mask(s)
    on = np.array([i for i in on if not s.art[i - 75:i + 125].any() and not blocked[i - 75:i + 125].any()])
    use = np.sort(rng.choice(on, min(n_max, len(on)), replace=False))
    offs = (-0.5, -0.2, -0.06, 0.06, 0.2, 0.4, 0.8)
    pre, n = 30, 76
    acc = img = 0
    for i in use:
        me, f = s.motion(int(i) - pre, n)
        acc = acc + me
        img = img + f.astype(np.float32)
    acc, img = acc / len(use), img / len(use)
    lag = np.arange(-75, 126)
    stack = lambda v: np.stack([v[i + lag] for i in on])
    fig = plt.figure(figsize=(18, 12))
    gs = fig.add_gridspec(4, 4, height_ratios=[3.1, 3.1, 1.2, 1.0], hspace=0.22, wspace=0.03)
    for k, off in enumerate(offs):
        j = pre + int(round(off * FPS))
        out = colour(img[j].astype(np.uint8), acc[j])
        draw_boxes(s, out)
        ax = fig.add_subplot(gs[k // 4, k % 4])
        ax.imshow(view(s, out)[:, :, ::-1])
        ax.set_title('%d:  %+.2f s' % (k + 1, off), fontsize=10)
        ax.axis('off')
    for row, (v, lab, col) in enumerate(((s.index, 'whisking index', '#2E8B57'), (s.snout, 'snout motion', '#D97706')), 1):
        m = stack(v)
        ax = fig.add_subplot(gs[row + 1, :])
        q = np.percentile(m, [25, 50, 75], axis=0)
        ax.fill_between(lag / FPS, q[0], q[2], color=col, alpha=0.2, lw=0)
        ax.plot(lag / FPS, q[1], color=col, lw=1.8)
        ax.set_xlim(-1.5, 2.5)
        ax.set_ylabel(lab)
        for k, off in enumerate(offs):
            ax.axvline(off, color='gray', lw=0.7, ls=':')
            if row == 1:
                ax.text(off, ax.get_ylim()[1], str(k + 1), ha='center', va='top', fontsize=9, color='gray')
        ax.axvline(0, color='black', lw=0.8)
        if row == 1:
            ax.axhline(s.on_above, color='#F59E0B', lw=0.9, ls='--')
        else:
            ax.set_xlabel('time from the moment the code calls "whisking on" (s)')
    fig.suptitle('%s: average of whisking onsets (maps: %d onsets; traces: median and quartiles of %d onsets)' % (s.name, len(use), len(on)), fontsize=14, y=0.93)
    fig.savefig(path, dpi=100, bbox_inches='tight')
    plt.close(fig)


def heat(name):
    s = Session(name)
    out = os.path.join(s.out, '2_heatmaps')
    os.makedirs(out, exist_ok=True)
    rng = np.random.default_rng(SEED + 1)
    examples = choose_examples(s, rng)
    checks, cards = [], []
    for k, ex in enumerate(examples, 1):
        a = ex['c'] - EX_PRE
        me, f = s.motion(a, EX_PRE + EX_POST)
        checks.append(s.check_alignment(a, me))
        stem = '%02d_%s' % (k, ex['kind'])
        title = 'Example %d: %s   (%.1f s into the video)' % (k, ex['label'], ex['c'] / FPS)
        example_video(s, ex, a, me, f, os.path.join(out, stem + '.mp4'))
        example_still(s, ex, a, me, f, os.path.join(out, stem + '.png'), title)
        cards.append((title, stem))
        print(stem, 'done', flush=True)
    c = np.array(checks)
    print('frame alignment (map box mean vs csv trace): r min %.3f; median relative difference max %.3f' % (c[:, 0].min(), c[:, 1].max()))
    ladder(s, rng, os.path.join(out, '00_levels.png'))
    onset_average(s, rng, os.path.join(out, '00_onset_average.png'))
    body = ['<!doctype html><meta charset="utf-8"><title>Heatmaps %s</title><style>body{font-family:Segoe UI,Arial;background:#16181c;color:#e8e8e8;margin:16px}'
            'img{max-width:100%%;background:#fff}video{max-width:1520px;width:100%%;display:block;margin:6px 0}p{color:#bbb;max-width:1000px}</style>' % s.name,
            '<h2>Motion heatmaps, %s</h2><p><b>Look at these after the blind test.</b> Colour = how much each pixel changes from frame to frame (the same quantity the traces are '
            'built from; colour scale and trace scales are the same everywhere). So the maps show <i>where</i> a trace value comes from and what the boxes miss; they are not an independent '
            'measurement. Green box = whisking index, orange box = snout. Videos play at quarter speed: camera picture on the left, motion colour on the right.</p>' % s.name,
            '<h3>What a given trace value looks like</h3><img src="2_heatmaps/00_levels.png">', '<h3>Average whisking onset</h3><img src="2_heatmaps/00_onset_average.png">']
    for title, stem in cards:
        body.append('<h3>%s</h3><video src="2_heatmaps/%s.mp4" controls loop muted></video><img src="2_heatmaps/%s.png">' % (html.escape(title), stem, stem))
    open(os.path.join(s.out, '2_heatmaps.html'), 'w', encoding='utf-8').write('\n'.join(body))
    print('open', os.path.join(s.out, '2_heatmaps.html'))


# ============================================================ score
def best_cut(x, y):
    """threshold on x that best separates y True / False (balanced accuracy); returns cut, balanced accuracy, wrong count"""
    if y.all() or (~y).all():
        return np.nan, np.nan, np.nan
    u = np.unique(x)
    cuts = (u[1:] + u[:-1]) / 2
    ba = np.array([((x[y] > c).mean() + (x[~y] <= c).mean()) / 2 for c in cuts])
    i = int(np.argmax(ba))
    return float(cuts[i]), float(ba[i]), int(((x > cuts[i]) != y).sum())


def score(name, ratings, out=None):
    out = out or SCORE_OUT
    os.makedirs(out, exist_ok=True)
    folder = os.path.join(WORK, 'rating_' + name)
    key = pd.read_csv(os.path.join(folder, 'KEY_do_not_open', 'answer_key.csv'))
    r = pd.read_csv(ratings)
    d = key.merge(r, on='clip', how='left')
    extra = []                                              # other boxes of the whisker csv: would one of them match the scores better?
    try:
        ses = Session(name)
        for k, lab in (('fan_front', 'box: whole front fan, incl. below the nose'), ('fan_down', 'box: below the snout (jaw + lower whiskers)')):
            d['alt_' + k] = [ses.me[k][a:a + CLIP_N].mean() for a in d.start_frame]
            extra.append(('alt_' + k, lab))
    except (OSError, IndexError):
        print('whisker csv not readable: other boxes not compared')
    lines = []
    say = lambda t='': (lines.append(t), print(t))
    ok = d[(d.cant != 1) & d.whisk.notna() & d.snout.notna()]
    say('%s: %d of %d clips scored (%d "cannot judge" or empty)' % (name, len(ok), len(d), len(d) - len(ok)))
    rep = ok.groupby('uid').filter(lambda g: len(g) == 2)
    if len(rep):
        diff = rep.groupby('uid')[['whisk', 'snout']].agg(lambda v: abs(v.iloc[0] - v.iloc[1]))
        say('your repeatability (%d clips shown twice): same score on %d (whiskers), %d (snout); largest difference %d / %d' %
            (len(diff), (diff.whisk == 0).sum(), (diff.snout == 0).sum(), diff.whisk.max(), diff.snout.max()))
    u = ok.groupby('uid').agg(dict({'whisk': 'mean', 'snout': 'mean', 'whisk_index': 'first', 'snout_me': 'first', 'on_fraction': 'first', 'clip': 'first', 'start_s': 'first'},
                                   **{c: 'first' for c, _ in extra}))
    rng = np.random.default_rng(0)

    def rho(a, b):
        v = spearmanr(a, b)[0]
        boot = []
        for _ in range(2000):
            i = rng.integers(0, len(a), len(a))
            boot.append(spearmanr(a.values[i], b.values[i])[0])
        return v, np.nanpercentile(boot, 2.5), np.nanpercentile(boot, 97.5)

    say('\nrank agreement (Spearman rho, 95%% bootstrap interval), %d different clips' % len(u))
    for rat, lab in (('whisk', 'your WHISKER score'), ('snout', 'your SNOUT score')):
        for col, tl in (('whisk_index', 'whisking index'), ('snout_me', 'snout trace')):
            say('  %-20s vs %-15s %+.2f  [%+.2f, %+.2f]' % ((lab, tl) + rho(u[rat], u[col])))
    for col, lab in extra:
        say('  %-20s vs %-45s %+.2f  [%+.2f, %+.2f]' % (('your WHISKER score', lab) + rho(u['whisk'], u[col])))

    say('\ntrace values by your score (median, lowest - highest)')
    for rat, col, tl in (('whisk', 'whisk_index', 'whisking index'), ('snout', 'snout_me', 'snout trace')):
        for k in range(4):
            v = u[(u[rat].round() == k)][col]
            if len(v):
                say('  %-8s score %d: n=%2d  %s %.2f (%.2f - %.2f)' % (rat, k, len(v), tl, v.median(), v.min(), v.max()))

    say('\non / off definitions')
    code_on = u.on_fraction > 0.5
    for level in (1, 2):
        truth = (u.whisk >= level).values
        cut, ba, wrong = best_cut(u.whisk_index.values, truth)
        say('  "whisking" = your score >= %d (%d of %d clips): current rule wrong on %d (%d missed, %d false); best cut on the clip-mean index %.2f -> %s wrong' %
            (level, truth.sum(), len(u), (code_on.values != truth).sum(), (truth & ~code_on.values).sum(), (~truth & code_on.values).sum(), cut, wrong))
    for level in (1, 2):
        truth = (u.snout >= level).values
        cut, ba, wrong = best_cut(u.snout_me.values, truth)
        say('  "snout moving" = your score >= %d (%d of %d): best cut on the snout trace %.2f -> %s wrong, balanced accuracy %.2f' % (level, truth.sum(), len(u), cut, wrong, ba))
    yr = (u.whisk == 0) & (u.snout == 0)
    cr = ~code_on
    say('  rest: you scored %d clips as rest (both 0); the code calls %d clips "not whisking"; of those, you saw whiskers moving in %d and the snout moving in %d' %
        (yr.sum(), cr.sum(), (u.whisk[cr] > 0).sum(), (u.snout[cr] > 0).sum()))
    say('\nThe cuts are fitted to these clips, so their error counts are optimistic; check them on new clips before using them.')

    say('\nclips to look at again (current whisking rule disagrees with score >= 2 or score = 0)')
    for _, q in u.iterrows():
        c = q.on_fraction > 0.5
        if (c and q.whisk == 0) or (not c and q.whisk >= 2):
            say('  %s: you whiskers %.0f snout %.0f | index %.2f (%s) snout trace %.2f | at %.0f s' % (q['clip'], q.whisk, q.snout, q.whisk_index, 'on' if c else 'off', q.snout_me, q.start_s))

    fig, axs = plt.subplots(2, 2, figsize=(11, 9))
    for i, (rat, lab) in enumerate((('whisk', 'your whisker score'), ('snout', 'your snout score'))):
        for j, (col, tl) in enumerate((('whisk_index', 'whisking index'), ('snout_me', 'snout trace'))):
            ax = axs[i, j]
            ax.scatter(u[rat] + rng.uniform(-0.12, 0.12, len(u)), u[col], c=u.on_fraction, cmap='viridis', s=40, vmin=0, vmax=1)
            ax.set_xlabel(lab)
            ax.set_ylabel(tl)
            ax.set_xticks(range(4))
            ax.set_title('rho %+.2f%s' % (spearmanr(u[rat], u[col])[0], '  (matching pair)' if i == j else '  (other trace)'), fontsize=10)
            if col == 'whisk_index':
                ax.axhline(json.load(open(os.path.join(folder, 'KEY_do_not_open', 'bins.json')))['on_above'], color='orange', ls='--', lw=1)
    fig.suptitle('%s: blind scores against the traces (colour = share of the clip the code calls "on")' % name)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'rating_%s.png' % name), dpi=120)
    plt.close(fig)
    d.to_csv(os.path.join(out, 'rating_%s.csv' % name), index=False)
    open(os.path.join(out, 'rating_%s.txt' % name), 'w', encoding='utf-8').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('command', choices=['make', 'render', 'heat', 'score'])
    ap.add_argument('session')
    ap.add_argument('ratings', nargs='?')
    ap.add_argument('--out', help='score: other output folder')
    a = ap.parse_args()
    if a.command == 'score':
        score(a.session, a.ratings, a.out)
    else:
        {'make': make, 'render': render_clips, 'heat': heat}[a.command](a.session)
