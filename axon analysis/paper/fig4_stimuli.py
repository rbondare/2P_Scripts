"""Figure 4: flashes and looming discs.  Three questions: does the signal rise; is it more than the movement predicts; is it about approach?

    miniforge3\\python.exe -B fig4_stimuli.py            compute, then figure, numbers, legend
    miniforge3\\python.exe -B fig4_stimuli.py figure     redraw from the saved results

TRIALS  every pooled recording with these stimuli; interrupted blocks and 11-06 15:55 block 1 (another loom version) left out.
CHANGE  axon mean (fibres), response window minus baseline: flash 0..2 minus -1..0 s; looms 0..4 minus -2..0 s; bar 0.5..4 minus -1..0 s.
GREY MOMENTS  your rule: the spontaneous block at the start; in recordings without one, the 2 min of grey before each expanding-loom block.
MATCHING  matching.py: whisker-pad motion and forepaw motion in time bins from -2 to +4 s.  For looms a second version also matches the pupil's change (not for
  flashes or the bar: the light itself moves the pupil).
LAYOUT  a: every trial, sorted by peak response (0.6 s mean in the response window) and by pad movement; b, c: mean against the same movement, and the movement itself;
  d: paired bars of what is left, e: the same recordings against the diagonal.  Supplement: trials against the movement curve, per-trial left-over against a no-stimulus null, the control.
CONTROL  starts of whisker-pad movement in stimulus-free time of every pooled recording (every other start; the rest stay available as comparison moments),
  treated exactly like stimulus trials: nothing extra should come out.
"""
import os, sys, csv, pickle
import numpy as np
import paper_common as pc
from paper_common import plt, INK, INK2, MOUSE_C, MICE
import within as W
import bundle as bd
import matching as mm

DT = bd.DT
KINDS = [('loom_expand', 'expanding\nloom'), ('loom_recede', 'receding\nloom'), ('flash', 'flash'), ('bar', 'moving\nbar')]
WINDOWS = {'flash': ((-1, 0), (0, 2)), 'loom_expand': ((-2, 0), (0, 4)), 'loom_recede': ((-2, 0), (0, 4)), 'bar': ((-1, 0), (0.5, 4)), 'fff': ((0, 2), (2, 32))}
SKIP_BLOCKS = {'AnimalRB24_261106_1555': [1]}
GREY_BEFORE_LOOM_S = 120.0
T = np.arange(-3.0, 8.0 + DT / 2, DT)
SAVED = os.path.join(pc.CACHE, 'fig4_results.pkl')


def grey_time(D):
    """the grey screen allowed for comparisons"""
    t = D['t']; typ, span = D['blk_type'], D['blk_span']
    spont = [i for i, ty in enumerate(typ) if ty == 'spontaneous']
    ok = np.zeros(len(t), bool)
    if spont:
        for i in spont: ok |= (t >= span[i, 0]) & (t < span[i, 1])
    else:
        for i in range(len(typ)):
            keys = set(D['stim_key'][D['stim_blk'] == i + 1])
            if 'loom_expand' in keys: ok |= (t >= span[i, 0] - GREY_BEFORE_LOOM_S) & (t < span[i, 0])
    return ok & D['spont']


def onsets(D, key):
    keep = D['stim_key'] == key
    blk = D['stim_blk']
    for b in SKIP_BLOCKS.get(D['name'], []): keep &= blk != b
    if len(D['blk_interrupted']): keep &= ~D['blk_interrupted'][np.clip(blk, 1, len(D['blk_interrupted'])) - 1]
    on = D['stim_t'][keep]
    return np.floor(on[np.isfinite(on)] / DT).astype(int)


def around(x, idx, base=None):
    """events x T, baseline subtracted"""
    k = np.round(T / DT).astype(int); ii = idx[:, None] + k[None, :]
    out = np.full(ii.shape, np.nan); v = (ii >= 0) & (ii < len(x)); out[v] = x[ii[v]]
    if base is not None:
        b = (T >= base[0]) & (T < base[1]); out = out - np.nanmean(out[:, b], 1, keepdims=True)
    return out


def pupil_rise(pupil, got):
    '''pupil change (SD, 0.4..2.4 s after, minus the second before) at the matched events and at their grey moments'''
    rise = lambda i: mm.change(pupil, i, (-1, 0), (0.4, 2.4))
    return float(np.nanmean(rise(got['matched_events']))), float(np.mean([np.nanmean(rise(m)) for m in got['moments']]))


def pad_starts(D, allowed):
    """the whisker pad starts moving after >= 2 s of stillness, inside the allowed time"""
    m = np.nan_to_num(D['moving']); k = int(2 / DT); out = []; last = -10 ** 9
    for i in range(k, len(m) - int(4 / DT)):
        if m[i] >= 0.5 and m[i - k:i].max() < 0.2 and allowed[i - k:i + int(4 / DT)].all() and i - last > int(6 / DT):
            out.append(i); last = i
    return np.array(out, int)


def analyse(name):
    D = bd.load(name)
    y = np.nanmean(bd.fibre_mean(D['roi_raw'], D['fib']), 0)
    ref = D['spont']
    series = [mm.scaled(D['pad'], ref), mm.scaled(D['paw'], ref)]
    pupil = mm.scaled(D['pupil'], ref)
    grey = grey_time(D); every = D['spont']
    pools = {'grey': mm.positions(grey, -2, 4), 'all': mm.positions(every, -2, 4)}
    out = dict(name=name, mouse=D['mouse'], grey_s=float(grey.sum() * DT), kinds={})
    for key in WINDOWS:
        ev = onsets(D, key)
        if len(ev) < 3: continue
        base, resp = WINDOWS[key]
        raw = mm.change(y, ev, base, resp); raw = raw[np.isfinite(raw)]
        d = dict(n=len(raw), raw=raw, np_raw=float(np.nanmean(mm.change(D['np_raw'], ev, base, resp))),
                 trials=around(y, ev, base).astype(np.float32), trial_pad=mm.change(series[0], ev, base, resp))
        if key != 'fff':
            for tag, pool in pools.items():
                got = mm.compare(y, series, ev, pool, base, resp, calibrate=(tag == 'grey')) if len(pool) >= 10 else None
                if got is None or 'extra' not in got or got['n_matched'] < 3: continue
                d[tag] = dict(extra=got['extra'], n_matched=got['n_matched'], raw=got['raw_matched'], at=got['at_moments'], calibration=got.get('calibration', np.nan))
                if tag == 'grey':
                    d[tag]['null'] = got.get('null_extra', np.array([]))
                    g_ = pool[::int(1 / DT)]                         # grey moments, one a second: what this movement gives without a stimulus (this stimulus's windows)
                    d[tag]['cloud'] = (mm.change(series[0], g_, base, resp), mm.change(y, g_, base, resp))
                    d[tag]['pupil_rise'] = pupil_rise(pupil, got)
                    E = got['matched_events']
                    for who, x, b in (('axon', y, base), ('pad', series[0], base), ('paw', series[1], base), ('pupil', pupil, base)):
                        d[tag][who + '_ev'] = np.nanmean(around(x, E, b), 0)
                        d[tag][who + '_at'] = np.nanmean([np.nanmean(around(x, m, b), 0) for m in got['moments']], 0)
                    d[tag]['pad_change'] = mm.change(series[0], E, base, resp); d[tag]['axon_change'] = mm.change(y, E, base, resp)
            if key.startswith('loom') and len(pools['grey']) >= 10:
                got = mm.compare(y, series + [pupil], ev, pools['grey'], base, resp, calibrate=False, relative=(2,))
                if got is not None and 'extra' in got and got['n_matched'] >= 3:
                    d['pupil'] = dict(extra=got['extra'], n_matched=got['n_matched'], raw=got['raw_matched'], pupil_rise=pupil_rise(pupil, got))
        out['kinds'][key] = d
    # control: starts of pad movement, no stimulus anywhere near
    st = pad_starts(D, every)[::2]
    if len(st) >= 3:
        free = every.copy()
        for s in st: free[max(0, s - int(4 / DT)):s + int(4 / DT)] = False
        pool = mm.positions(free, -2, 4)
        if len(pool) >= 10:
            got = mm.compare(y, series, st, pool, (-2, 0), (0, 4), calibrate=False)
            if got is not None and 'extra' in got and got['n_matched'] >= 3:
                out['control'] = dict(extra=got['extra'], n_matched=got['n_matched'], raw=got['raw_matched'])
    return out


# ------------------------------------------------------------------------------------------------ over recordings
def have(res, key, field='grey', mouse=None):
    return [r for r in res if key in r['kinds'] and (field is None or field in r['kinds'][key]) and (mouse is None or r['mouse'] == mouse)]


def pooled(values_draws_mouse):
    """mean per mouse over recordings; interval resampling recordings and trials"""
    rng = np.random.default_rng(5); out = {}
    for m in MICE:
        vs = [np.asarray(v, float) for v, mm_ in values_draws_mouse if mm_ == m]
        if not vs: continue
        means = np.array([v.mean() for v in vs])
        draws = [v[rng.integers(0, len(v), (2000, len(v)))].mean(1) for v in vs]
        mean, lo, hi = (means[0], *np.percentile(draws[0], [2.5, 97.5])) if len(vs) == 1 else W.pooled(means, draws, rng)
        out[m] = dict(mean=float(mean), lo=float(lo), hi=float(hi), n=len(vs), values=means)
    return out


def summary(res):
    S = {}
    for key, _ in KINDS:
        S[key] = dict(raw=pooled([(r['kinds'][key]['raw'], r['mouse']) for r in have(res, key, None)]),
                      raw_matched=pooled([([r['kinds'][key]['grey']['raw']], r['mouse']) for r in have(res, key)]),
                      extra=pooled([(r['kinds'][key]['grey']['extra'], r['mouse']) for r in have(res, key)]),
                      pupil=pooled([(r['kinds'][key]['pupil']['extra'], r['mouse']) for r in have(res, key, 'pupil')]),
                      extra_all=pooled([(r['kinds'][key]['all']['extra'], r['mouse']) for r in have(res, key, 'all')]))
    S['control'] = pooled([(r['control']['extra'], r['mouse']) for r in res if 'control' in r])
    S['control_raw'] = pooled([([r['control']['raw']], r['mouse']) for r in res if 'control' in r])
    both = [r for r in have(res, 'loom_expand') if 'grey' in r['kinds'].get('loom_recede', {})]
    S['diff_raw'] = pooled([([r['kinds']['loom_expand']['raw'].mean() - r['kinds']['loom_recede']['raw'].mean()], r['mouse']) for r in both])
    S['diff_extra'] = pooled([([r['kinds']['loom_expand']['grey']['extra'].mean() - r['kinds']['loom_recede']['grey']['extra'].mean()], r['mouse']) for r in both])
    S['both'] = both
    S['diff_pupil'] = pooled([([r['kinds']['loom_expand']['pupil']['extra'].mean() - r['kinds']['loom_recede']['pupil']['extra'].mean()], r['mouse'])
                              for r in both if 'pupil' in r['kinds']['loom_expand'] and 'pupil' in r['kinds']['loom_recede']])
    S['rise'] = {tag: np.mean([r['kinds']['loom_expand'][tag]['pupil_rise'] for r in have(res, 'loom_expand', tag) if r['mouse'] != 'RB23'], 0) for tag in ('grey', 'pupil')}
    S['coverage'] = {k: (sum(r['kinds'][k]['grey']['n_matched'] for r in have(res, k)), sum(r['kinds'][k]['n'] for r in have(res, k))) for k, _ in KINDS}
    S['coverage_pupil'] = {k: (sum(r['kinds'][k]['pupil']['n_matched'] for r in have(res, k, 'pupil')), sum(r['kinds'][k]['n'] for r in have(res, k, 'pupil'))) for k, _ in KINDS}
    return S


def fmt(s): return '%+.1f %% [%+.1f, %+.1f]' % (s['mean'], s['lo'], s['hi']) if np.isfinite(s['lo']) else '%+.1f %%' % s['mean']


def write(res, S):
    with open(os.path.join(pc.OUT, 'Figure4_numbers.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['mouse', 'recording', 'stimulus', 'trials', 'raw_change_pct', 'neuropil_change_pct', 'trials_matched', 'raw_of_matched', 'at_grey_moments', 'extra', 'calibration_bias', 'extra_all_grey_time', 'grey_s', 'extra_movement_and_pupil', 'trials_matched_with_pupil'])
        for r in res:
            for key, d in r['kinds'].items():
                g = d.get('grey'); a = d.get('all')
                w.writerow([r['mouse'], pc.label(r['name']), key, d['n'], '%.3f' % d['raw'].mean(), '%.3f' % d['np_raw']] +
                           (['%d' % g['n_matched'], '%.3f' % g['raw'], '%.3f' % g['at'], '%.3f' % g['extra'].mean(), '%.3f' % g['calibration']] if g else [''] * 5) +
                           ['%.3f' % a['extra'].mean() if a else '', '%.0f' % r['grey_s']] + (['%.3f' % d['pupil']['extra'].mean(), d['pupil']['n_matched']] if 'pupil' in d else ['', '']))
            if 'control' in r: w.writerow([r['mouse'], pc.label(r['name']), 'control: pad starts', '', '', '', r['control']['n_matched'], '%.3f' % r['control']['raw'], '', '%.3f' % r['control']['extra'].mean()])
    lines = []
    for key, word in KINDS:
        for m, s in S[key]['raw'].items():
            e = S[key]['extra'].get(m); a = S[key]['extra_all'].get(m); q = S[key]['pupil'].get(m)
            lines.append('- %s, %s: raw %s (%d rec.); beyond movement %s%s.' % (word.replace('\n', ' ').capitalize(), m, fmt(s), s['n'],
                         '%s (%d rec.)' % (fmt(e), e['n']) if e else 'not testable', ('; with the pupil change matched too %s' % fmt(q) if q else '') + ('; with all grey time %s' % fmt(a) if a else '')))
    text = """# Figure 4. Expanding looms and flashes raise the signal by more than the same movement does; the pupil is only partly controlled

Columns: flash, expanding loom, receding loom, moving bar.
**a**, Every trial of every recording (axon change from the time before the stimulus).  Top row sorted by the size of the peak in the response window (0.6 s running
mean; window 0..2 s flash, 0..4 s looms, 0.5..4 s bar), highest on top; bottom row sorted by how much the whisker-pad motion changed, most on top.  Each row is set
to zero over its baseline window (-1..0 s flash and bar, -2..0 s looms), so colours are pale there.  Sorting by the peak puts red on top and blue below even in
noise; what counts is whether the rise starts at 0.  A recording with too little grey screen for a comparison appears here but not in d.
**b**, Mean over recordings of all mice at the stimulus (black) and at grey-screen moments of the same recordings in which the mouse moved the same way (grey);
the difference is shaded.  **c**, Whisker-pad and forepaw motion (both matched) and pupil change (not matched) for the same, in SD.  The flash pupil has its
own scale.
**d**, What is left beyond movement.  Black bar, the response at the stimulus; grey bar, the response at grey-screen moments in which the mouse moved the same way;
for looms a hatched bar, the stimulus bar minus what is left when the pupil change is matched too (the bar the pupil would explain).  Bars are the RB24 mean of recordings,
dots every recording (colour = mouse).  Bold, the difference of black and grey in RB24 with its 95 %% interval below; for looms in grey the same with the pupil matched too.
The pupil is not matched for flashes and the bar: the light itself moves the pupil.  Right-most group: the same analysis at starts of whisker-pad movement without any stimulus.
**e**, The same recordings, one marker each: response at the stimulus against the response at the same movement without it.  Above the dashed line, more than the movement
predicts.  Hollow markers, pupil matched too; faint crosses, no stimulus.  Expanding minus receding loom is in the numbers below.

%s
- Control (pad starts, no stimulus): raw %s; left over %s.
- Expanding minus receding: raw %s; beyond movement %s; with the pupil matched %s.
- Trials that found grey moments: %s.

A loom also dilates the pupil. Pupil rise at expanding looms (RB24 and RB22): %.2f SD; at the grey moments matched on movement %.2f SD; at those also matched on
the pupil %.2f against %.2f SD. The pupil is therefore only partly matched, and what is left would be smaller still if it could be matched fully (an earlier analysis
that forced an equally large pupil rise found little left). Whether the dilation belongs to the response or is what drives it cannot be told from these data. Forepaw and whisker-pad motion cannot see every movement, and depth movement of the brain is not
measured. Trials are few (about 90 expanding and 35 receding looms), so "no difference" means none was detected.
""" % ('\n'.join(lines), '; '.join('%s %s' % (m, fmt(v)) for m, v in S['control_raw'].items()), '; '.join('%s %s' % (m, fmt(v)) for m, v in S['control'].items()),
       '; '.join('%s %s' % (m, fmt(v)) for m, v in S['diff_raw'].items()), '; '.join('%s %s' % (m, fmt(v)) for m, v in S['diff_extra'].items()),
       '; '.join('%s %s' % (m, fmt(v)) for m, v in S['diff_pupil'].items()) or 'not testable',
       ', '.join('%s %d of %d (with pupil %d of %d)' % (w.replace('\n', ' '), *S['coverage'][k], *S['coverage_pupil'][k]) if k.startswith('loom') else '%s %d of %d' % (w.replace('\n', ' '), *S['coverage'][k]) for k, w in KINDS), *S['rise']['grey'], *S['rise']['pupil'])
    open(os.path.join(pc.OUT, 'Figure4_legend.md'), 'w', encoding='utf-8').write(text)
    open(os.path.join(pc.OUT, 'Figure4_legend.md'), 'a', encoding='utf-8').write("""
## Figure 4, supplement
**a**, Each stimulus trial (coloured by mouse) against the change in whisker-pad motion in it (x) and its axon change (y); grey dots, moments of grey screen of the same
recordings, one per second; line, their mean in ten equal bins: what that movement gives without a stimulus.  Trials above the line have more than the movement predicts.
**b**, Per-trial left-over beyond movement of the matched stimulus trials (black outline, mean as a black line) against the same procedure with grey-screen moments standing
in for the stimulus (grey fill, mean dashed): what the method gives when nothing was shown.  Trials of all mice pooled, so these means weigh the mice by their trials and
differ from the mouse means of d.  Trials of one recording are not independent; the intervals are in d.
**c**, Starts of whisker-pad movement in stimulus-free time treated like stimulus trials: raw change and what is left beyond movement, per recording and as mouse means (95 %%).
""".replace('%%', '%'))


# ------------------------------------------------------------------------------------------------ figure
COLS = [('flash', 'Flash'), ('loom_expand', 'Expanding loom'), ('loom_recede', 'Receding loom'), ('bar', 'Moving bar')]
LEFT, WIDTH, GAP = 0.095, 0.186, 0.036
GREY_C, FILL_C, DASH = '#9a9a9a', '#f6cf7a', (0, (3, 2))


def col_axes(fig, c, y0, y1, span=1, **kw): return fig.add_axes([LEFT + c * (WIDTH + GAP), y0, span * WIDTH + (span - 1) * GAP, y1 - y0], **kw)


def smooth3(X):
    """0.6 s running mean (3 bins); a bin needs at least 2 of its 3"""
    k = np.ones(3); fin = np.isfinite(X)
    num = np.apply_along_axis(lambda r: np.convolve(r, k, 'same'), 1, np.where(fin, X, 0.0))
    den = np.apply_along_axis(lambda r: np.convolve(r, k, 'same'), 1, fin.astype(float))
    return np.where(den >= 2, num / np.maximum(den, 1), np.nan)


def peak_response(X, key):
    """the highest 0.6 s mean inside the response window, of the baseline-subtracted trial"""
    resp = WINDOWS[key][1]; inside = (T >= resp[0]) & (T < resp[1])
    p = np.where(inside[None, :], np.nan_to_num(smooth3(X), nan=-np.inf), -np.inf).max(1)
    return np.where(np.isfinite(p), p, np.nan)


def by_size(v):
    """order that puts the largest first, missing values last"""
    return np.argsort(np.where(np.isfinite(v), -v, np.inf), kind='stable')


BAR_GROUPS = [('flash', 'Flash'), ('loom_expand', 'Expanding\nloom'), ('loom_recede', 'Receding\nloom'), ('bar', 'Moving\nbar'), ('control', 'No stimulus\n(pad starts)')]
MARK = {'flash': 'o', 'loom_expand': '^', 'loom_recede': 'v', 'bar': 's', 'control': 'P'}


def left_pairs(res, key):
    """per recording: (mouse, at the stimulus, same movement without it, same movement and pupil or None), all in axon %.
    The pupil value is the stimulus value minus what is left when the pupil change is matched too, so the gap to the stimulus is exactly that number"""
    if key == 'control':
        return [(r['mouse'], r['control']['raw'], r['control']['raw'] - r['control']['extra'].mean(), None) for r in res if 'control' in r]
    out = []
    for r in have(res, key):
        g = r['kinds'][key]['grey']; p = r['kinds'][key].get('pupil')
        out.append((r['mouse'], g['raw'], g['at'], g['raw'] - p['extra'].mean() if p is not None else None))
    return out


def paired_bars(ax, res, S):
    """per stimulus: black = at the stimulus, grey = the same movement without it, hatched (looms) = same movement and pupil.  Bars = RB24 mean of recordings, dots = every
    recording, bold = what is left (RB24, 95 % interval); the right-most group is the same analysis without any stimulus"""
    rng = np.random.default_rng(3); x = 0.0; prev = 0.0; xs_group = []; hi = []

    def say(xx, top, s, strong):
        if s is None: return
        if np.isfinite(s['lo']): ax.annotate('[%+.1f, %+.1f]' % (s['lo'], s['hi']), xy=(xx, top), xytext=(0, 2), textcoords='offset points', ha='center', va='bottom', fontsize=5.2, color=INK2)
        ax.annotate('%+.1f %%' % s['mean'], xy=(xx, top), xytext=(0, 8.5), textcoords='offset points', ha='center', va='bottom', fontsize=7 if strong else 6.3,
                    fontweight='bold' if strong else 'normal', color=INK if strong else INK2)

    for key, word in BAR_GROUPS:
        v = left_pairs(res, key); loom = key.startswith('loom') and any(t[3] is not None for t in v)
        offs = (-1.0, 0.0, 1.0) if loom else (-0.475, 0.475); half = 1.43 if loom else 0.9
        x = 0.0 if not xs_group else x + prev + 0.55 + half + (0.6 if key == 'control' else 0.0)
        xs_group.append(x); prev = half; tops = []
        for j, off in enumerate(offs):
            vals = [(t[0], t[1 + j]) for t in v if t[1 + j] is not None]; rb = [a for m, a in vals if m == 'RB24']; xx = x + off
            if rb:
                if j == 2: ax.bar(xx, np.mean(rb), width=0.85, facecolor='white', edgecolor=GREY_C, hatch='//////', lw=0.6, zorder=1)
                else: ax.bar(xx, np.mean(rb), width=0.85, color=(INK, GREY_C)[j], lw=0, zorder=1, alpha=0.55 if key == 'control' else 0.95)
            for m, a in vals: ax.plot(xx + rng.uniform(-0.22, 0.22), a, 'o', ms=3.2, color=MOUSE_C[m], mec='white', mew=0.5, zorder=3)
            tops.append(max([np.mean(rb) if rb else -np.inf] + [a for _, a in vals]))
        hi += tops
        say(x + (offs[0] + offs[1]) / 2, max(tops[:2]), S['control'].get('RB24') if key == 'control' else S[key]['extra'].get('RB24'), True)
        if loom: say(x + offs[2] + 0.12, tops[2], S[key]['pupil'].get('RB24'), False)
    ax.axvline((xs_group[-2] + xs_group[-1]) / 2, color='#d4d4d4', lw=0.6, ls=(0, (1, 2)), zorder=0)
    ax.axhline(0, color=INK2, lw=0.6)
    ax.set_xticks(xs_group); ax.set_xticklabels([w for _, w in BAR_GROUPS], fontsize=6.5); ax.set_xlim(-1.5, xs_group[-1] + 1.5)
    ax.set_ylim(ax.get_ylim()[0], max(hi) + 3.2); ax.set_ylabel('axon change (%)', labelpad=1)


def unity(ax, res):
    """one dot per recording: response at the stimulus against the response at the same movement without it; above the dashed line = more than the movement predicts.
    Hollow markers: with the pupil change matched too (looms)"""
    pts = []
    for key, _ in BAR_GROUPS:
        for m, a, b, c in left_pairs(res, key):
            ax.plot(b, a, MARK[key], ms=4.2, color=MOUSE_C[m], mec='white', mew=0.5, alpha=0.5 if key == 'control' else 0.95, zorder=3); pts += [a, b]
            if c is not None: ax.plot(c, a, MARK[key], ms=4.2, mfc='none', mec=MOUSE_C[m], mew=0.9, zorder=3); pts.append(c)
    lo, hi = min(pts) - 1, max(pts) + 1
    ax.axhline(0, color=INK2, lw=0.4, zorder=0); ax.axvline(0, color=INK2, lw=0.4, zorder=0)
    ax.plot([lo, hi], [lo, hi], color=INK2, lw=0.7, ls=DASH, zorder=1); ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect('equal', adjustable='box', anchor='SW')
    ax.set_xticks([0, 5, 10]); ax.set_yticks([0, 5, 10]); ax.tick_params(labelsize=6)
    ax.set_xlabel('same movement, no stimulus (%)', labelpad=1); ax.set_ylabel('at the stimulus (%)', labelpad=1)
    h = [plt.Line2D([], [], marker=MARK[k], ls='', ms=4, color=INK2, label=w.replace('\n', ' ')) for k, w in BAR_GROUPS] + [
        plt.Line2D([], [], marker='^', ls='', ms=4, mfc='none', mec=INK2, label='pupil matched too')]
    ax.legend(handles=h, loc='upper left', bbox_to_anchor=(-0.05, -0.27), ncol=2, fontsize=5.6, handletextpad=0.2, columnspacing=0.8, labelspacing=0.3, borderaxespad=0)


def time_axis(ax, label):
    ax.set_xlim(T[0], T[-1]); ax.tick_params(labelsize=5.5)
    if label: ax.set_xticks([0, 4, 8]); ax.set_xlabel('s from onset', labelpad=1)
    else: ax.set_xticks([]); ax.spines['bottom'].set_visible(False)


def at_and_event(ax, res, key, who):
    """mean over recordings at the stimulus (black) and at the matched grey moments (grey) -> (stimulus, moments)"""
    ev, at = [np.nanmean([r['kinds'][key]['grey'][who + s] for r in have(res, key)], 0) for s in ('_ev', '_at')]
    ax.axvline(0, color=INK2, lw=0.6, ls=DASH); ax.axhline(0, color=INK2, lw=0.4)
    ax.plot(T, at, color=GREY_C, lw=1.2); ax.plot(T, ev, color=INK, lw=1.2)
    return ev, at


def answer(S, key):
    s = S[key]['extra'].get('RB24')
    if s is None or not np.isfinite(s['lo']): return 'not testable'
    if s['lo'] > 0: return '%+.1f %% beyond movement' % s['mean']
    if s['hi'] < 0: return '%+.1f %% below the same movement' % s['mean']
    return 'no clear rise (%+.1f %%)' % s['mean']


def all_trials(res, key):
    """every trial of every recording: trials x T, change in pad motion, peak response; and the number of recordings"""
    rs = [r for r in res if key in r['kinds']]
    X = np.concatenate([r['kinds'][key]['trials'] for r in rs]); P = np.concatenate([r['kinds'][key]['trial_pad'] for r in rs])
    ok = np.isfinite(X).mean(1) > 0.8; X, P = X[ok], P[ok]
    return X, P, peak_response(X, key), len(rs)


def figure(res):
    S = summary(res); pc.style()
    H = 12.0
    fig = plt.figure(figsize=(7.2, H))
    rows = lambda top, bottom: (1 - bottom / H, 1 - top / H)      # inches from the top of the figure -> figure fractions (y0, y1)
    trials = {k: all_trials(res, k) for k, _ in COLS}
    lim = float(np.ceil(np.nanpercentile(np.abs(np.concatenate([trials[k][0].ravel() for k, _ in COLS])), 95)))
    cmap = plt.get_cmap('RdBu_r').copy(); cmap.set_bad('#dddddd')
    pupil = {k: np.array([np.nanmean([r['kinds'][k]['grey']['pupil' + s] for r in have(res, k)], 0) for s in ('_ev', '_at')]) for k, _ in COLS}
    others = np.concatenate([pupil[k].ravel() for k, _ in COLS[1:]])
    first = {}
    for c, (key, word) in enumerate(COLS):
        # a: every trial, sorted two ways
        X, P, peak, nrec = trials[key]
        for r_, (top, bottom, order, label) in enumerate(((0.95, 2.45, by_size(peak), 'sorted by peak response\n(highest on top)'),
                                                          (2.52, 4.0, by_size(P), 'sorted by pad movement\n(most on top)'))):
            ax = col_axes(fig, c, *rows(top, bottom))
            im = ax.imshow(X[order], aspect='auto', cmap=cmap, vmin=-lim, vmax=lim, extent=(T[0], T[-1], len(X), 0), interpolation='nearest')
            ax.axvline(0, color=INK, lw=0.7, ls=DASH); ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]
            if r_ == 0: pc.title(ax, word, answer(S, key))
            else: ax.annotate('%d trials, %d rec.' % (len(X), nrec), xy=(0.5, 0), xycoords='axes fraction', xytext=(0, -3), textcoords='offset points', ha='center', va='top', fontsize=6, color=INK2)
            if c == 0: ax.set_ylabel(label, fontsize=5.5, labelpad=3)
        # b: average against the same movement
        axb = col_axes(fig, c, *rows(4.65, 5.7), sharey=first.get('axon')); first.setdefault('axon', axb)
        ev, at = at_and_event(axb, res, key, 'axon'); axb.fill_between(T, at, ev, color=FILL_C, lw=0, zorder=0); time_axis(axb, False)
        # c: movement and pupil
        for who, top, bottom in (('pad', 5.78, 6.2), ('paw', 6.26, 6.68), ('pupil', 6.76, 7.34)):
            share = first.get(who) if who != 'pupil' else first.get('pupil') if c > 0 else None
            axm = col_axes(fig, c, *rows(top, bottom), sharey=share)
            if who != 'pupil': first.setdefault(who, axm)
            elif c > 0: first.setdefault(who, axm)
            at_and_event(axm, res, key, who); time_axis(axm, who == 'pupil')
            if who == 'pupil':
                span = pupil[key] if c == 0 else others
                axm.set_ylim(np.nanmin(span) * 1.15 - 0.05, np.nanmax(span) * 1.15 + 0.05)
                if c == 0: axm.annotate('own scale', xy=(0.98, 0.05), xycoords='axes fraction', ha='right', va='bottom', fontsize=5.5, color=INK2)
                if c > 1: plt.setp(axm.get_yticklabels(), visible=False)
            elif c: plt.setp(axm.get_yticklabels(), visible=False)
            if c == 0: axm.set_ylabel({'pad': 'pad', 'paw': 'forepaw', 'pupil': 'pupil'}[who], fontsize=6, labelpad=1)
        if c: plt.setp(first['axon'].get_yticklabels(), visible=True); plt.setp(axb.get_yticklabels(), visible=False)
        else: axb.set_ylabel('axons (%)', labelpad=1)
    y0, y1 = rows(1.75, 3.0); cax = fig.add_axes([0.955, y0, 0.011, y1 - y0]); cb = fig.colorbar(im, cax=cax); cb.outline.set_visible(False)
    cax.tick_params(labelsize=5.5, length=1.5); cax.set_title('%', fontsize=6, pad=2)
    # d: what is left, paired bars; e: the same recordings against the diagonal
    y0, y1 = rows(8.85, 11.15); axd = fig.add_axes([LEFT, y0, 0.55, y1 - y0]); paired_bars(axd, res, S)
    y0, y1 = rows(8.85, 10.5); axe = fig.add_axes([0.745, y0, 0.2, y1 - y0]); unity(axe, res)
    axe.set_title('Above the line:' + chr(10) + 'more than the movement', loc='left', fontsize=7, fontweight='bold', pad=4)
    # titles: the answers
    def above(k): s_ = S[k]['extra'].get('RB24'); return bool(s_ and np.isfinite(s_['lo']) and s_['lo'] > 0)
    names = {'flash': 'flashes', 'loom_expand': 'expanding looms', 'loom_recede': 'receding looms', 'bar': 'moving bars'}
    yes = [names[k] for k, _ in COLS if above(k)]; no = [names[k] for k, _ in COLS if not above(k)]
    head = '%s raise the signal beyond movement' % ' and '.join(yes) if yes else 'No stimulus clearly raises the signal beyond movement'
    if yes and no: head += '; %s do not clearly' % ' and '.join(no)
    fig.text(0.095, 1 - 0.28 / H, head[0].upper() + head[1:], fontsize=8, fontweight='bold')
    fig.text(0.095, 1 - 4.5 / H, 'At the stimulus (black) against the same movement without it (grey)', fontsize=7.5, fontweight='bold')
    fig.text(0.095, 1 - 8.0 / H, 'What is left after the same movement', fontsize=7.5, fontweight='bold')
    d, dq, c_ = S['diff_extra'].get('RB24'), S['diff_pupil'].get('RB24'), S['control'].get('RB24')
    sub = 'bars: RB24 mean of recordings; dots: every recording; bold: what is left (RB24, 95 % interval); hatched: pupil matched too; right: no stimulus at all'
    fig.text(0.095, 1 - 8.22 / H, sub, fontsize=6, color=INK2)
    if d is not None:
        word = 'expanding > receding' if d['lo'] > 0 else ('receding > expanding' if d['hi'] < 0 else 'no clear difference between expanding and receding')
        fig.text(0.095, 1 - 8.4 / H, 'RB24, %s: expanding minus receding %+.1f %% beyond movement%s' % (word, d['mean'], ', %+.1f %% with the pupil' % dq['mean'] if dq else ''), fontsize=6, color=INK2)
    handles = [plt.Line2D([], [], color=MOUSE_C[m], lw=1.8, label=m) for m in MICE if any(r['mouse'] == m for r in res)] + [
        plt.Line2D([], [], color=INK2, marker='o', ls='', ms=2.8, alpha=0.5, label='recording'),
        plt.Rectangle((0, 0), 1, 1, color=INK, label='stimulus'), plt.Rectangle((0, 0), 1, 1, color=GREY_C, label='same movement, no stimulus'),
        plt.Rectangle((0, 0), 1, 1, facecolor='white', edgecolor=GREY_C, hatch='//////', label='+ pupil matched'), plt.Rectangle((0, 0), 1, 1, color=FILL_C, label='difference (b)')]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.5, 0.004), ncol=4, fontsize=6, handlelength=1.4, labelspacing=0.4, columnspacing=1.6)
    for y, ch in ((0.73, 'a'), (4.5, 'b'), (5.78, 'c'), (8.0, 'd')): fig.text(0.012, 1 - y / H, ch, fontsize=10, fontweight='bold', va='baseline')
    fig.text(0.70, 1 - 8.88 / H, 'e', fontsize=10, fontweight='bold', va='baseline')
    pc.save(fig, 'Figure4_stimuli')
    supplement(res, S)
    write(res, S)
    for key, _ in KINDS:
        print('%-12s raw %s | matched raw %s | beyond movement %s | all grey %s' % (key, *[' / '.join('%s %s n%d' % (m, fmt(v), v['n']) for m, v in S[key][f].items()) for f in ('raw', 'raw_matched', 'extra', 'extra_all')]))
    for k in ('loom_expand', 'loom_recede'):
        print('%-12s movement+pupil %s' % (k, ' / '.join('%s %s n%d' % (m, fmt(v), v['n']) for m, v in S[k]['pupil'].items())))
    print('expanding - receding with pupil', {m: fmt(v) for m, v in S['diff_pupil'].items()})
    print('control raw', {m: fmt(v) for m, v in S['control_raw'].items()}, 'extra', {m: fmt(v) for m, v in S['control'].items()})
    print('calibration bias per recording (loom_expand):', [round(r['kinds']['loom_expand']['grey']['calibration'], 2) for r in have(res, 'loom_expand')])


def supplement(res, S):
    """three checks behind panel d: every trial against the movement in it (a), per-trial left-over against what no stimulus gives (b), the no-stimulus control (c)"""
    pc.style()
    H = 8.7
    fig = plt.figure(figsize=(7.2, H))
    rows = lambda top, bottom: (1 - bottom / H, 1 - top / H)
    names = dict(COLS)
    fig.text(0.095, 1 - 0.3 / H, 'Each trial against the movement in it: grey dots are grey-screen moments, the line what that movement gives without a stimulus', fontsize=7.5, fontweight='bold')
    fig.text(0.095, 1 - 3.2 / H, 'What is left of each trial beyond movement, against the same analysis with grey-screen moments standing in for the stimulus', fontsize=7.5, fontweight='bold')
    fig.text(0.095, 1 - 6.45 / H, 'Without a stimulus at all, a little is still left', fontsize=7.5, fontweight='bold')
    for y, ch in ((0.3, 'a'), (3.2, 'b'), (6.45, 'c')): fig.text(0.012, 1 - y / H, ch, fontsize=10, fontweight='bold', va='baseline')
    for c, (key, word) in enumerate(COLS):
        rs = have(res, key)
        # a: scatter with the grey-screen curve
        ax = col_axes(fig, c, *rows(0.95, 2.65))
        cx = np.concatenate([r['kinds'][key]['grey']['cloud'][0] for r in rs]); cy = np.concatenate([r['kinds'][key]['grey']['cloud'][1] for r in rs])
        ok = np.isfinite(cx) & np.isfinite(cy); cx, cy = cx[ok], cy[ok]
        ax.plot(cx, cy, 'o', ms=1.2, color='#c4c4c4', mew=0, rasterized=True)
        edges = np.quantile(cx, np.linspace(0, 1, 11)); mids = [np.median(cx[(cx >= a) & (cx <= b)]) for a, b in zip(edges[:-1], edges[1:])]
        ax.plot(mids, [cy[(cx >= a) & (cx <= b)].mean() for a, b in zip(edges[:-1], edges[1:])], color='#6f6f6f', lw=1.6, zorder=3)
        for r in rs:
            g = r['kinds'][key]['grey']
            ax.plot(g['pad_change'], g['axon_change'], 'o', ms=2.6, color=MOUSE_C[r['mouse']], mew=0, alpha=0.85, zorder=4)
        ax.axhline(0, color=INK2, lw=0.4); ax.axvline(0, color=INK2, lw=0.4)
        ax.set_ylim(np.percentile(cy, 0.5), np.percentile(cy, 99.5) * 1.3); ax.set_xlabel('change in pad motion (SD)', labelpad=1)
        ax.set_ylabel('axon change (%)', labelpad=0)
        pc.title(ax, word, answer(S, key))
        # b: per-trial left-over against the no-stimulus null
        ax = col_axes(fig, c, *rows(3.95, 5.4))
        ex = np.concatenate([r['kinds'][key]['grey']['extra'] for r in rs]); nu = np.concatenate([r['kinds'][key]['grey']['null'] for r in rs])
        nu = nu[np.isfinite(nu)]
        lo, hi = np.percentile(np.r_[ex, nu], [1, 99]); bins = np.linspace(lo, hi, 27)
        hn = ax.hist(nu, bins, density=True, color='#dcdcdc', lw=0)[0]; he = ax.hist(ex, bins, density=True, histtype='step', color=INK, lw=1.2)[0]
        ax.set_ylim(0, 1.15 * max(hn.max(), he.max()))
        ax.axvline(0, color=INK2, lw=0.5); ax.axvline(nu.mean(), color=GREY_C, lw=1.0, ls=DASH); ax.axvline(ex.mean(), color=INK, lw=1.0)
        ax.set_yticks([]); ax.spines['left'].set_visible(False); ax.set_xlabel('left over (%)', labelpad=1)
        pc.title(ax, word, 'mean %+.1f %% (no stimulus %+.1f %%)' % (ex.mean(), nu.mean()))
    handles = [plt.Line2D([], [], marker='o', ls='', ms=3, color=MOUSE_C[m], label='%s trial' % m) for m in MICE] + [
        plt.Line2D([], [], color='#6f6f6f', lw=1.6, label='grey-screen mean'), plt.Rectangle((0, 0), 1, 1, color='#dcdcdc', label='no-stimulus null'),
        plt.Line2D([], [], color=INK, lw=1.2, label='stimulus trials')]
    fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(0.095, 1 - 5.85 / H), ncol=6, fontsize=6, handlelength=1.4, columnspacing=1.4, handletextpad=0.4)
    # c: the control
    ax = col_axes(fig, 0, *rows(7.0, 8.4), span=2); ax.axhline(0, color=INK2, lw=0.6); rng = np.random.default_rng(2)
    for r in res:
        if 'control' not in r: continue
        ax.plot(np.arange(2) - 0.1 + rng.uniform(-0.04, 0.04), [r['control']['raw'], r['control']['extra'].mean()], color=MOUSE_C[r['mouse']], lw=0.5, alpha=0.45, marker='o', ms=2.8, mew=0)
    for i, (m, s) in enumerate(S['control'].items()):
        at = 1.1 + 0.1 * i
        if np.isfinite(s['lo']): ax.plot([at, at], [s['lo'], s['hi']], color=MOUSE_C[m], lw=1.3)
        ax.plot(at, s['mean'], 'D', ms=3.8, color=MOUSE_C[m], mec='white', mew=0.5, zorder=4)
    ax.set_xlim(-0.4, 1.45); ax.set_xticks([0, 1]); ax.set_xticklabels(['raw', 'beyond movement']); ax.set_ylabel('axon change (%)', labelpad=1)
    c_ = S['control'].get('RB24'); cr = S['control_raw'].get('RB24')
    fig.text(0.095 + 2 * WIDTH + 2 * GAP, 1 - 7.15 / H, 'Starts of whisker-pad movement in stimulus-free time, treated like stimulus trials.' + (
        '\nRB24: raw %s, left over %s.' % (fmt(cr), fmt(c_)) if c_ is not None and cr is not None else ''), fontsize=6.5, color=INK2, va='top')
    pc.save(fig, 'Figure4_supplement')


def main():
    if sys.argv[1:] == ['figure']: figure(pickle.load(open(SAVED, 'rb'))); return
    res = [analyse(n) for n in bd.ensure()]
    pickle.dump(res, open(SAVED, 'wb'))
    figure(res)


if __name__ == '__main__':
    main()
