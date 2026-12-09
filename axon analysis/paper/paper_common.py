"""Shared by every paper figure: the recording list, the behaviour sources and the style.  (axon analysis/paper)

    miniforge3\\python.exe -B make_all.py            every figure, numbers and legend into plots/paper/

RECORDINGS  pool = yes in Recordings_DB/notes.csv (the user's choice, 2026-12-08), re-read at every run.  A panel uses fewer only when a recording lacks what
            the panel needs (enough running starts, enough quiet time, a stimulus ...); the reason is written next to the numbers.  Never because of the result.
SIGNAL      all accepted ROIs, F - 0.5 Fneu in % of the local brightness, ROIs of one fibre averaged first, then the fibres (state_by_field/within.py).
STATES      running = forepaw motion in the body video (state_by_field/running.py, checked against the ball); face quiet / moving = state_trends/quiet_cut.py.
Z: is only read.
"""
import os, sys, csv, glob
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); AX = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(AX, 'state_by_field'))
import sbf                      # puts the other analysis folders on the path
import sets as SS
import running as RUN
import paw_motion

OUT = os.path.join(AX, 'plots', 'paper')
CACHE = r'C:\Users\rbondarenko\2P_cache\paper'
for _d in (OUT, CACHE): os.makedirs(_d, exist_ok=True)
CAMERA_ROOT = r'Z:\Group Members\Rima\Camera'

MOUSE_C = {'RB24': '#257de0', 'RB22': '#f47230', 'RB23': '#00b894'}
MICE = ('RB24', 'RB22', 'RB23')
INK, INK2, GRID_C, BAND_C = '#191919', '#666666', '#e7e7e7', '#efefef'
ROI_C = '#f2a600'
# running from the video could not be confirmed against the ball for these mice (state_by_field/replicate)
NO_RUN_MOUSE = {'RB23': 'running from the video is not confirmed against the ball in this mouse'}


def mouse(name): return RUN.mouse(name)


def label(name): return '%s %s' % (mouse(name), SS.label(name))


def recordings():
    rows = csv.DictReader(open(os.path.join(SS.DB, 'notes.csv'), encoding='utf-8-sig'))
    names = [r['session'] for r in rows if (r.get('pool') or '').strip().lower() == 'yes']
    return sorted(names, key=lambda s: (MICE.index(mouse(s)), s))


def ensure_paw(name):
    """the paw-motion trace of paw_motion.py; the body video of 10-21 sits in the Camera folder, which paw_motion.py does not search"""
    path = paw_motion.cache_path(name)
    if os.path.isfile(path) and len(np.load(path)): return True
    tail = os.path.join('body_results', name + '_body_0000?.mp4')
    vids = sorted(glob.glob(os.path.join(paw_motion.ROOT, 'Animal' + mouse(name), name, tail))) or sorted(glob.glob(os.path.join(CAMERA_ROOT, name, tail)))
    if not vids: return False
    import cv2
    y0, y1, x0, x1 = paw_motion.BOX; out, prev = [], None
    for v in vids:
        cap = cv2.VideoCapture(v)
        while True:
            ok, f = cap.read()
            if not ok: break
            g = f[y0:y1, x0:x1, 0].astype(np.int16)
            out.append(np.nan if prev is None else float(np.abs(g - prev).mean())); prev = g
        cap.release()
    np.save(path, np.array(out, np.float32))
    return True


# ------------------------------------------------------------------------------------------------ spontaneous time and running switches
AFTER_STIM_S = 10.0          # time left out after a stimulus block ends, and after each square


def spontaneous(name, t, mode='free'):
    """True where no stimulus is shown.  t = s from the first imaging frame.
    Every stimulus block (flash, loom, bar, full-field flash, corridor) is left out, and AFTER_STIM_S after it.  Task and passive-square recordings are one block
    for the whole session:  mode 'free' keeps the waits between squares (from AFTER_STIM_S after each square onset);  mode 'grey' keeps dedicated grey only."""
    X = sbf.xs_vars(name, ['tca', 'on_t', 'blk_type', 'blk_span'])
    t0 = float(np.atleast_1d(X['tca'])[0])
    typ = [str(s).strip() for s in np.atleast_1d(X.get('blk_type', []))]
    span = np.atleast_2d(np.asarray(X.get('blk_span', []), float)) - t0
    on = np.atleast_1d(np.asarray(X.get('on_t', []), float)) - t0
    t = np.asarray(t, float); ok = np.ones(len(t), bool)
    for ty, (a, b) in zip(typ, span):
        if ty == 'spontaneous' or (ty == 'training' and mode == 'free'): continue
        ok &= ~((t >= a) & (t < b + AFTER_STIM_S))
    if 'training' in typ and mode == 'free':
        for o in on[np.isfinite(on)]: ok &= ~((t >= o) & (t < o + AFTER_STIM_S))
    return ok


def running_switches(B, bad5, rec_end, ok_cam, kind, still_s, run_s, lo=0.1, hi=0.8):
    """times at which running starts (kind 'start') or stops ('stop').  A start: at most `lo` of the frames running in the still_s before and at least `hi`
    in the run_s after; a stop is the reverse.  The whole of that window must be stimulus-free (ok_cam, one value per camera frame).
    -> (switch times, times anywhere in the recording at which the same window is stimulus-free: the pool for the chance level)"""
    tc, run = B['tc'], B['run'].astype(bool); fps = 1.0 / np.median(np.diff(tc))
    ks, kr = int(round(still_s * fps)), int(round(run_s * fps))
    before_n, after_n = (ks, kr) if kind == 'start' else (kr, ks)
    cr = np.r_[0.0, np.cumsum(run)]; cm = np.r_[0.0, np.cumsum(ok_cam)]

    def inside(i):
        t = tc[i]
        return (t >= 60.0 and t <= rec_end - 10.0 and not bad5[min(int(t // 300), len(bad5) - 1)]
                and cm[i + after_n] - cm[i - before_n] >= before_n + after_n)

    edge = np.flatnonzero(run[1:] != run[:-1]) + 1
    out, last = [], -1e9
    for i in edge[run[edge] == (kind == 'start')]:
        if i - before_n < 0 or i + after_n > len(tc) or not inside(i) or tc[i] - last < still_s + run_s: continue
        before = (cr[i] - cr[i - before_n]) / before_n; after = (cr[i + after_n] - cr[i]) / after_n
        if kind == 'start' and not (before <= lo and after >= hi): continue
        if kind == 'stop' and not (before >= hi and after <= lo): continue
        out.append(tc[i]); last = tc[i]
    pool = [tc[i] for i in range(before_n, len(tc) - after_n, int(round(0.5 * fps))) if inside(i)]
    return np.array(out), np.array(pool)


# ------------------------------------------------------------------------------------------------ per mouse
def by_mouse(pairs, n=2000, seed=7):
    """pairs = [(mouse, value of one recording)] -> {mouse: dict(mean, lo, hi, n, values)}; the interval resamples recordings (none for a single recording)"""
    rng = np.random.default_rng(seed); out = {}
    for m in MICE:
        v = np.array([x for mm, x in pairs if mm == m and np.isfinite(x)], float)
        if not len(v): continue
        lo, hi = (np.percentile(v[rng.integers(0, len(v), (n, len(v)))].mean(1), [2.5, 97.5]) if len(v) > 1 else (np.nan, np.nan))
        out[m] = dict(mean=float(v.mean()), lo=float(lo), hi=float(hi), n=len(v), values=v)
    return out


def dots(ax, x, S, width=0.5, seed=1):
    """one column of a dot plot: recordings as dots, the mouse mean as a diamond with its interval.  S from by_mouse"""
    rng = np.random.default_rng(seed); mice = [m for m in MICE if m in S]
    for i, m in enumerate(mice):
        at = x + (i - (len(mice) - 1) / 2) * width / max(len(mice), 1); s = S[m]
        if s['n'] > 1: ax.plot(at - 0.05 + rng.uniform(-0.05, 0.05, s['n']), s['values'], 'o', ms=2.4, color=MOUSE_C[m], alpha=0.45, mew=0)
        if np.isfinite(s['lo']): ax.plot([at + 0.07] * 2, [s['lo'], s['hi']], color=MOUSE_C[m], lw=1.2)
        ax.plot(at + 0.07, s['mean'], 'D', ms=3.6, color=MOUSE_C[m], mec='white', mew=0.5)


def mouse_legend(fig, y, mice, extra=()):
    h = [plt.Line2D([], [], color=MOUSE_C[m], lw=1.8, label=m) for m in mice] + list(extra)
    fig.legend(handles=h, loc='center', bbox_to_anchor=(0.5, y), ncol=len(h), handlelength=1.8, columnspacing=1.6)


# ------------------------------------------------------------------------------------------------ style
def style():
    plt.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'], 'font.size': 7,
        'axes.titlesize': 7.5, 'axes.labelsize': 7, 'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5, 'legend.fontsize': 6,
        'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
        'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'text.color': INK,
        'xtick.color': INK2, 'ytick.color': INK2, 'legend.frameon': False, 'pdf.fonttype': 42, 'ps.fonttype': 42, 'lines.solid_capstyle': 'round'})


def letter(fig, ax, s, dx=0.0, dy=0.0):
    """panel letter above the top-left corner of the axes (dx, dy in inches)"""
    box = ax.get_position(); w, h = fig.get_size_inches()
    fig.text(box.x0 - dx / w, box.y1 + dy / h, s, fontsize=10, fontweight='bold', ha='left', va='bottom')


def title(ax, text, sub=None):
    """the panel's answer as its title, the numbers underneath"""
    ax.set_title(text, loc='left', fontweight='bold', pad=16 if sub else 5)
    if sub: ax.annotate(sub, xy=(0, 1), xycoords='axes fraction', xytext=(0, 4), textcoords='offset points', fontsize=6, color=INK2)


def save(fig, stem):
    fig.savefig(os.path.join(OUT, stem + '.pdf'))
    fig.savefig(os.path.join(OUT, stem + '.png'), dpi=300)
    plt.close(fig)
    print('written', os.path.join(OUT, stem + '.png'))
