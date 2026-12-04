"""ONE PAGE PER USABLE RECORDING (RB22 / RB23 / RB24): calcium activity + correlations + event-locked dF/F; lick-task recordings carry the lick-category panel instead of the stimulus panel.
usage: python fig_recording.py [session ...]   (default: every recording with a cache pickle and no EXCL flag)
Output: plots/recording_pages/<animal>_<date>_<time>.png/.pdf, all_recordings.pdf, INDEX.md (usable + not usable with reasons)

Page layout (same conventions as the summary figures: signal-like axons blue, noise-like amber, rejected suite2p ROIs grey, behaviours their own hue):
  header      tags (group, spout, codec, level, planes), counts, FLAGS (red = probably should not enter an average, amber = caveat, grey = information)
  a  raster of ALL accepted ROIs (signal-like on top) on the session clock + stimulus blocks / onsets, mean trace, face / whisking / jaw / pupil / ball (/ licks)
  b  ROI x ROI correlation (band-passed 1-30 s, clustered order)
  c  axon mean vs behaviour cross-correlation (peak r, circular-shift null, rejected-ROI control)
  d  per-ROI coupling (r at the population lag) of signal-like / noise-like / rejected ROIs
  e  event-locked dF/F.  Non-task recordings: every stimulus type (blue = raw, teal dashed = after removing face / whisking / ball movement; strip = behaviour z).  Lick-task recordings: spontaneous lick in the
     wait, spontaneous lick in the grey break, hit (square onset and first lick), miss (square onset): raw dF/F + behaviour + lick rate + the movement-matched difference (lick_classes.py)
"""
import sys, os, pickle, glob, zlib, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rb24_common as _rc           # adds the paper_figures folder to sys.path
from fig_common import *            # style + colours (paper_figures)
from rb24_common import *
import flags as fl
from matplotlib.patches import Rectangle

AX_ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PAGES = os.path.join(AX_, 'plots', 'recording_pages')
LICK_CACHE = os.path.join(AX_, 'plots', 'lick_classes', 'cache')
LICK_NA = {'AnimalRB22_261028_1539': 'lick sensor stuck (every inter-lick interval exactly 101 ms, 1 bout): the lick log carries no licking information',
           'AnimalRB22_261029_1516': 'aggregated file has no stimulus / behaviour data'}

N_FLAG_SHOWN = 8
C_JAW = '#7E57C2'; C_TEAL = '#0F766E'; C_ALERT = '#B91C1C'; C_WARN = '#B45309'
SEV_COL = {'EXCL': C_ALERT, 'WARN': C_WARN, 'INFO': MUTED}
BLK_COL = {'flash': '#C7D2E6', 'fff': '#D2E0C4', 'bar': '#E3D6C2', 'loom_expand': '#E6C6C6', 'loom_recede': '#D4C9E6', 'square': '#DADADA', 'spont': '#F1F1F1'}
BLK_LAB = {'flash': 'flash', 'fff': 'fff', 'bar': 'bar', 'loom_expand': 'loom exp', 'loom_recede': 'loom rec', 'square': 'square', 'spont': 'spont'}
EV_LAB = {'flash': 'flash', 'fff': 'full-field flash', 'bar': 'moving bar', 'loom_expand': 'expanding loom', 'loom_recede': 'receding loom', 'square': 'square onset',
          'lick_bout': 'lick-bout onset', 'pump': 'pump (reward)', 'collect': 'reward collected'}
BEH_Z = [('face', C_BEH['face'], 'face'), ('jaw', C_JAW, 'jaw'), ('whisk', C_BEH['whisk'], 'whisk'), ('pupil', C_BEH['pupil'], 'pupil'), ('loco', C_BEH['ball'], 'ball')]


def sem(X): return np.nanstd(X, 0) / np.sqrt(np.maximum(np.isfinite(X).sum(0), 1))


# ------------------------------------------------------------------ header
def header(ax, R, F, extra=None):
    m = R['meta']; ax.axis('off'); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.text(0, 1.0, '%s   %s' % (short(R['name']), m['group']), fontsize=10.5, fontweight='bold', va='top', ha='left')
    cod = m['codec'].upper().replace('MPEG4', 'MPEG-4').replace('H264', 'H.264')
    ax.text(1.0, 1.0, cod, fontsize=9, fontweight='bold', va='top', ha='right', color='white', bbox=dict(boxstyle='round,pad=0.25', fc=CODEC_COL[m['codec']], ec='none'))
    lv = ''
    if m['spout'] == 'yes': lv = ' | level %s%s' % (m['task_level'], ' (adaptive)' if m['task_level'] == '2.5' else '')
    pop = 'mean of the signal-like ROIs' if R['population'].startswith('signal') else 'mean of ALL accepted ROIs (fewer than 3 signal-like)'
    line = '%s | spout: %s%s | %s | %.1f min%s | accepted ROIs %d: %d signal-like, %d noise-like, %d Fc<=0%s' % (
        'passive square' if m['group'].startswith('passive') else m['task_type'], m['spout'] or 'n/a', lv, '5 planes summed, 5 Hz' if m['planes'] > 1 else '1 plane, 30 Hz', R['dur_min'],
        '' if not R.get('crop') else ' (valid part of %.0f)' % (R['crop'][2] / R['fs'] / 60), R['n_roi'], R['n_sig'], R['n_noise'], R['n_neuropil'], '' if R['population'].startswith('signal') else ' | population = mean of ALL accepted ROIs (< 3 signal-like)')
    def put(txt, dy, x=0.0, **kw): ax.annotate(txt, (x, 1.0), xytext=(0, -dy), textcoords='offset points', va='top', ha='left', annotation_clip=False, **kw)
    put(line, 17, fontsize=6.0, color=INK); put(m['stimuli'], 26, fontsize=5.8, color=MUTED)
    dy = 38
    for txt, col in (extra or []): put(txt, dy, fontsize=5.8, color=col, fontweight='bold'); dy += 8.6
    if not F: put('no flags', dy, fontsize=6.0, color=MUTED)
    for f in F[:N_FLAG_SHOWN]:
        put({'EXCL': '■ PROBABLY EXCLUDE', 'WARN': '▲ CAVEAT', 'INFO': '● info'}[f['sev']], dy, fontsize=5.6, color=SEV_COL[f['sev']], fontweight='bold')
        put(f['text'], dy, x=0.15, fontsize=5.6, color=SEV_COL[f['sev']]); dy += 8.2
    if len(F) > N_FLAG_SHOWN: put('… + %d more (see rb24_flags.csv)' % (len(F) - N_FLAG_SHOWN), dy, fontsize=5.4, color=MUTED)


# ------------------------------------------------------------------ a: traces
def traces(fig, spec, R, vmax):
    t = R['t']; dur = t[-1]; st = R['stim']; B = R['beh']; task = R.get('lick_rate') is not None
    rows = [('stim', 0.9), ('raster', 7.0), ('P', 2.0), ('face', 1.15), ('whisk', 1.15), ('jaw', 1.0), ('pupil', 1.15), ('ball', 1.15)] + ([('lick', 1.0)] if task else [])
    gs = spec.subgridspec(len(rows), 1, height_ratios=[r[1] for r in rows], hspace=0.10); ax = {}
    for i, (k, _) in enumerate(rows): ax[k] = fig.add_subplot(gs[i], sharex=ax['stim'] if i else None)
    # stimulus strip
    a = ax['stim']; a.set_xlim(0, dur); a.set_ylim(0, 1); a.axis('off')
    for key, sp, it in zip(st['blk_key'], st['blk_span'], st['blk_int']):
        if not np.all(np.isfinite(sp)): continue
        a.add_patch(Rectangle((sp[0], 0), sp[1] - sp[0], 1, fc=BLK_COL.get(key, '#E5E5E5'), ec='white', lw=0.4, hatch='////' if it else None))
        if sp[1] - sp[0] > 0.045 * dur: a.text((sp[0] + sp[1]) / 2, 0.5, BLK_LAB.get(key, key) + (' (interrupted)' if it else ''), fontsize=4.8, ha='center', va='center', color=INK)
    on = np.asarray(st['on_t'], float); on = on[(on >= 0) & (on <= dur)]
    for o in on: a.plot([o, o], [0, 0.33], color=INK, lw=0.35)
    a.text(-0.006 * dur, 0.5, 'stimuli\nn = %d' % len(on), fontsize=5.2, ha='right', va='center', color=MUTED)
    # raster
    a = ax['raster']; M = R['raster']; ns = R['n_raster_sig']; n = len(M)
    im = a.imshow(M, aspect='auto', cmap='Blues', vmin=-0.05, vmax=vmax, extent=(0, dur, n, 0), interpolation='nearest')
    if ns and ns < n: a.axhline(ns, color=INK, lw=0.5)
    a.set_yticks([ns / 2] + ([ns + (n - ns) / 2] if n > ns else [])); a.set_yticklabels(['signal-like\n(%d)' % ns] + (['other\n(%d)' % (n - ns)] if n > ns else []), fontsize=5.4); a.tick_params(axis='y', length=0)
    if ns == 0: a.set_yticklabels(['all accepted\n(%d)' % n][:1] if False else ['other\n(%d)' % n])
    a.tick_params(axis='x', labelbottom=False, bottom=False); a.spines['bottom'].set_visible(False)
    cax = a.inset_axes([1.004, 0.55, 0.007, 0.42]); cb = fig.colorbar(im, cax=cax); cb.ax.tick_params(labelsize=4.8, length=1.2, pad=1); cb.set_label('dF/F', fontsize=5, labelpad=1)
    plabel(a, 'a', dx=-30, dy=-4)
    # mean trace
    a = ax['P']; P = xc.nsmooth(R['P'].astype(float), 1.0 / DT); a.plot(t, P, color=C_SIG if R['population'].startswith('signal') else C_NOISE, lw=0.6)
    a.set_ylabel('mean\ndF/F', fontsize=5.4, rotation=0, ha='right', va='center', labelpad=3); a.tick_params(axis='x', labelbottom=False, bottom=False); a.spines['bottom'].set_visible(False)
    a.tick_params(axis='y', labelsize=5)
    # behaviours
    def beh_row(k, key, lab, col, use_raw=False):
        a = ax[k]; y = B.get(key)
        if y is None or not np.isfinite(y).any(): a.text(0.5, 0.5, 'no %s channel' % lab.split('\n')[0], transform=a.transAxes, ha='center', va='center', fontsize=5.2, color=MUTED)
        else:
            a.plot(t, y, color=col, lw=0.5); lo, hi = np.nanpercentile(y, [0.3, 99.9]); a.set_ylim(lo - 0.05 * (hi - lo), hi + 0.05 * (hi - lo))
        a.set_ylabel(lab, fontsize=5.2, rotation=0, ha='right', va='center', labelpad=3); a.set_yticks([]); a.spines['left'].set_visible(False)
        a.tick_params(axis='x', labelbottom=False, bottom=False); a.spines['bottom'].set_visible(False)
    beh_row('face', 'face', 'face motion\n(log)', C_BEH['face']); beh_row('whisk', 'whisk', 'whisking\n(log index)', C_BEH['whisk']); beh_row('jaw', 'jaw', 'jaw / chin\n(log)', C_JAW); beh_row('pupil', 'pupil', 'pupil area', C_BEH['pupil'])
    a = ax['ball']
    if R['loco_ok'] and 'loco' in B: a.plot(t, B['loco'], color=C_BEH['ball'], lw=0.5); lab = 'ball speed\n(log)'
    elif 'loco_raw' in B and np.isfinite(B['loco_raw']).any():
        a.plot(t, B['loco_raw'], color=FAINT, lw=0.5); lab = 'ball (not used)\n%s' % R['loco_note'].replace('coverage', 'cov.').replace(', running', '\nrunning').replace(' of covered time', '')
    else: a.text(0.5, 0.5, 'no ball readings', transform=a.transAxes, ha='center', va='center', fontsize=5.2, color=MUTED); lab = 'ball'
    a.set_ylabel(lab, fontsize=5.0, rotation=0, ha='right', va='center', labelpad=3); a.set_yticks([]); a.spines['left'].set_visible(False)
    last = 'lick' if task else 'ball'
    if task:
        a.tick_params(axis='x', labelbottom=False, bottom=False); a.spines['bottom'].set_visible(False)
        a = ax['lick']; a.plot(t, R['lick_rate'], color='#7A5C00', lw=0.5); a.set_ylabel('licks / s\n(%d licks)' % R['n_licks'], fontsize=5.2, rotation=0, ha='right', va='center', labelpad=3); a.set_yticks([]); a.spines['left'].set_visible(False)
    ax[last].set_xlabel('time in recording (s)', fontsize=5.6, labelpad=1); ax[last].set_xlim(0, dur)
    return ax


# ------------------------------------------------------------------ b, c, d: correlations
N_SHIFT, MIN_SHIFT_S = 1000, 120.0


def lag_pearson(x, y):
    """Pearson r of x[t] with y[t + k] for every circular offset k, each over the samples where both are finite (one set of FFTs instead of one corrcoef per offset)"""
    n = len(x); mx, my = np.isfinite(x), np.isfinite(y)
    x0 = np.where(mx, x - np.mean(x[mx]), 0.0); y0 = np.where(my, y - np.mean(y[my]), 0.0)
    cc = lambda a, b: np.fft.irfft(np.conj(np.fft.rfft(a)) * np.fft.rfft(b), n)          # sum_t a[t] b[t + k]
    N = np.maximum(np.round(cc(mx * 1.0, my * 1.0)), 1); sx, sy = cc(x0, my * 1.0), cc(mx * 1.0, y0)
    cov = cc(x0, y0) - sx * sy / N; vx = cc(x0 ** 2, my * 1.0) - sx ** 2 / N; vy = cc(mx * 1.0, y0 ** 2) - sy ** 2 / N
    return cov / np.sqrt(np.maximum(vx * vy, 1e-30))


def shift_control(R, b, d):
    """chance level of panel c: the axon mean against the behaviour circularly shifted by >= MIN_SHIFT_S (N_SHIFT random shifts), same band-pass and lags as the observed curve.
    -> lo / mid / hi (2.5 / 50 / 97.5 % of the shifted r at every lag), peak95 and p of the observed peak |r| against the highest |r| (over all lags) of every shift.
    The observed peak of that test is computed exactly like the shifted ones (the drawn blue curve, from state_signal, normalises a little differently: <= 0.04).
    Recordings under 4 x MIN_SHIFT_S use a quarter of their length as the smallest shift (the rule of v4_defaults)."""
    full = lag_pearson(xc.bandpass(R['P'].astype(float)), xc.bandpass(R['beh'][b].astype(float))); n = len(full)
    lags = np.round(np.asarray(d['lags_s']) / DT).astype(int); sep = int(round(min(MIN_SHIFT_S, n * DT / 4) / DT)) + int(np.abs(lags).max())        # no lag of the window comes closer than that
    rng = np.random.default_rng(zlib.crc32((R['name'] + b).encode()))
    null = full[(rng.integers(sep, n - sep, N_SHIFT)[:, None] + lags[None, :]) % n]                     # shifts x lags
    lo, mid, hi = np.percentile(null, [2.5, 50, 97.5], axis=0); peak = np.abs(null).max(1)
    return dict(lo=lo, mid=mid, hi=hi, peak95=float(np.percentile(peak, 95)), p=float((1 + (peak >= np.abs(full[lags % n]).max()).sum()) / (1 + N_SHIFT)))


def lag_curve(a, R, b, d, control, mark_col):
    """one axon-behaviour cross-correlation: grey = control, amber = noise-like ROIs, blue = the axon mean, dot = its peak, dashed = 95% of the null peak -> (95% null peak, p)"""
    lg = d['lags_s']
    null95, p = d['null95'], d['p']
    if control == 'shift':
        sc = shift_control(R, b, d); null95, p = sc['peak95'], sc['p']
        a.fill_between(lg, sc['lo'], sc['hi'], color=C_REJ, alpha=0.35, lw=0); a.plot(lg, sc['mid'], color=C_REJ, lw=0.7)
    elif d.get('r_rej_curves') is not None:
        Rc = np.asarray(d['r_rej_curves']); m = Rc.mean(0); s = Rc.std(0); a.fill_between(lg, m - 2 * s, m + 2 * s, color=C_REJ, alpha=0.35, lw=0); a.plot(lg, m, color=C_REJ, lw=0.7)
    if d.get('r_noise') is not None: a.plot(lg, d['r_noise'], color=C_NOISE, lw=0.7)
    a.plot(lg, d['r'], color=C_SIG, lw=1.2); a.axhline(null95, color=MUTED, lw=0.4, ls='--'); a.axhline(0, color=MUTED, lw=0.4); a.axvline(0, color=MUTED, lw=0.4, ls=':')
    a.plot([d['peak_lag_s']], [d['peak_r']], 'o', ms=2.8, mfc=mark_col, mec='white', mew=0.4, zorder=5)
    a.set_xlim(-10, 10); a.set_ylim(-0.45, 1.0)
    return null95, p


def corr_matrix(fig, a, R):
    """ROI x ROI correlation of all accepted ROIs (clustered order) with the coherence summary underneath"""
    K = R['corr']; C = K['C']; n = len(C)
    im = a.imshow(C, cmap='RdBu_r', vmin=-1, vmax=1, interpolation='nearest', aspect='equal'); a.set_xticks([]); a.set_yticks([])
    for sp in a.spines.values(): sp.set_visible(False)
    sg = np.asarray(K['sig_ordered'], bool)
    for i in range(n):                                    # class strip left of the matrix
        a.add_patch(Rectangle((-0.045 * n, i - 0.5), 0.035 * n, 1, fc=C_SIG if sg[i] else C_NOISE, ec='none', clip_on=False))
    coh = R['state'].get('coh') or {}; cs = coh.get('sig'); rej = coh.get('rej') or []
    rr = [c['r_med'] for c in rej if c]; pc = [c['pc1'] for c in rej if c]
    txt = 'median r %.2f (signal-like), %.2f (all)' % (K['r_med_sig'], K['r_med_all']) if np.isfinite(K['r_med_sig']) else 'median r %.2f (all accepted)' % K['r_med_all']
    if cs: txt += '\nPC1 %.0f%%, same sign %.0f%%' % (100 * cs['pc1'], 100 * cs['same_sign'])
    if rr: txt += '\nrejected-ROI sets: r %.2f, PC1 %.0f%%' % (np.median(rr), 100 * np.median(pc))
    a.set_title('ROI x ROI correlation\n(%d accepted ROIs, clustered)' % n, fontsize=6.0, loc='left'); a.text(0, -0.03, txt, transform=a.transAxes, fontsize=5.2, va='top', ha='left', color=INK)
    cax = a.inset_axes([1.03, 0.0, 0.035, 0.45]); cb = fig.colorbar(im, cax=cax); cb.ax.tick_params(labelsize=4.8, length=1.2, pad=1); cb.set_label('r', fontsize=5, labelpad=1)


def roi_sign_hist(a, R, b, lab, col_title, counts=True):
    """histogram of the per-ROI r with one behaviour: signal-like (filled), noise-like, rejected ROIs.
    counts=False leaves out the shares of significant ROIs (for recordings too short for that test to reach its level)"""
    rr_ = (R['state'].get('roi') or {}).get(b)
    a.set_title('per-ROI r: ' + lab, fontsize=6.0, loc='left', color=col_title, fontweight='bold')
    if not rr_: a.text(0.5, 0.5, 'not available', transform=a.transAxes, ha='center', fontsize=5.4, color=MUTED); return
    bins = np.linspace(-1.0, 1.0, 41); txt = []
    for g, col in (('rej', C_REJ), ('noise', C_NOISE), ('sig', C_SIG)):
        if g not in rr_ or rr_[g]['n'] < 3: continue
        h, _ = np.histogram(rr_[g]['r'], bins=bins); a.stairs(h / h.sum(), bins, color=col, lw=0.9, fill=(g == 'sig'), alpha=0.45 if g == 'sig' else 1.0)
        if g in ('sig', 'rej'):
            who = '%s n=%d' % ('axons' if g == 'sig' else 'rejected', rr_[g]['n'])
            txt.append((col, '%s: +%.0f%% / -%.0f%%' % (who, 100 * rr_[g]['pos'] / rr_[g]['n'], 100 * rr_[g]['neg'] / rr_[g]['n']) if counts else who))
    if not counts: a.text(0.98, 0.98, 'too short to test\nsingle ROIs', transform=a.transAxes, fontsize=4.9, color=MUTED, va='top', ha='right')
    a.axvline(0, color=MUTED, lw=0.4); a.set_xlim(-1.0, 1.0); a.set_yticks([]); a.spines['left'].set_visible(False); a.tick_params(labelsize=5)
    for i, (col, s_) in enumerate(txt[::-1]): a.text(0.02, 0.98 - 0.16 * i, s_, transform=a.transAxes, fontsize=4.9, color=col, va='top', ha='left')


def corr_panels(fig, spec, R, control='rejected'):
    """control = the grey of panel c: 'rejected' (mean +- 2 SD of random sets of rejected ROIs) or 'shift' (the same axon mean against time-shifted behaviour)"""
    gs = spec.subgridspec(1, 3, width_ratios=[1.0, 2.15, 1.0], wspace=0.34)
    # b
    a = fig.add_subplot(gs[0]); corr_matrix(fig, a, R)
    plabel(a, 'b', dx=-8, dy=18)
    # c
    sub = gs[1].subgridspec(2, 3, wspace=0.30, hspace=0.62); X = R['state'].get('xc') or {}; order = [('face', 'face motion'), ('whisk', 'whisking'), ('jaw', 'jaw / chin'), ('pupil', 'pupil area'), ('loco', 'ball speed')]
    cmap = {'face': C_BEH['face'], 'whisk': C_BEH['whisk'], 'jaw': C_JAW, 'pupil': C_BEH['pupil'], 'loco': C_BEH['ball']}
    for j, (b, lab) in enumerate(order):
        a = fig.add_subplot(sub[j // 3, j % 3]); d = X.get(b)
        if j == 0: plabel(a, 'c', dx=-22, dy=10)
        a.set_title(lab, fontsize=6.0, loc='left', color=cmap[b], fontweight='bold')
        if d is None:
            a.text(0.5, 0.5, 'not available' + ('\n(ball not used)' if b == 'loco' else ''), transform=a.transAxes, ha='center', va='center', fontsize=5.4, color=MUTED); a.set_xticks([]); a.set_yticks([]); continue
        _, p = lag_curve(a, R, b, d, control, cmap[b])
        a.text(0.97, 0.97, 'peak r %.2f\nat %+.1f s%s' % (d['peak_r'], d['peak_lag_s'], '' if p < 0.01 else '  (n.s.)'), transform=a.transAxes, fontsize=5.2, ha='right', va='top', color=INK)
        if j // 3 == 1 or True: a.tick_params(labelsize=5)
        if j % 3: a.tick_params(labelleft=False)
        else: a.set_ylabel('r', fontsize=5.5, labelpad=1)
        if j // 3: a.set_xlabel('lag (s), behaviour later  →', fontsize=5.2, labelpad=1)
    a = fig.add_subplot(sub[1, 2]); a.axis('off')
    grey = ['grey: behaviour shifted', '(95%% of %d shifts' % N_SHIFT, 'at every lag)', 'dashed: 95% of the', 'highest |r| of a shift'] if control == 'shift' else ['grey: rejected-ROI sets', '(mean ± 2 SD)', 'dashed: 95% of shift null']
    rg = R['state'].get('ridge'); lines = ['blue: axon mean (%d ROIs)' % R['n_pop'], 'amber: noise-like ROIs'] + grey
    if rg and rg.get('sig'):
        rj = [v for v in rg.get('rej', []) if np.isfinite(v)]
        lines += ['', 'ridge R²: %.2f' % rg['sig']['full']] + (['(rejected sets %.2f)' % np.median(rj)] if rj else [])
    a.text(0, 1.0, '\n'.join(lines), fontsize=5.0, va='top', ha='left', color=INK, linespacing=1.5)
    # d
    sub = gs[2].subgridspec(2, 1, hspace=0.75)
    for j, (b, lab) in enumerate((('face', 'face motion'), ('whisk', 'whisking'))):
        a = fig.add_subplot(sub[j])
        if j == 0: plabel(a, 'd', dx=-18, dy=10)
        roi_sign_hist(a, R, b, lab, cmap[b])
        if j == 1 and (R['state'].get('roi') or {}).get(b): a.set_xlabel('r at the population lag', fontsize=5.4, labelpad=1)
    return gs


# ------------------------------------------------------------------ e: event-locked
def event_panels(fig, spec, R):
    sk = R['stim_resp'].get('keys', {}) if R.get('stim_resp') else {}
    ev = [('stim', k, sk[k]) for k in ('flash', 'fff', 'bar', 'loom_expand', 'loom_recede', 'square') if k in sk]
    if R.get('task'): ev += [('task', k, R['task'][k]) for k in ('lick_bout', 'pump', 'collect') if k in R['task']]
    ev = ev[:6]
    if not ev:
        a = fig.add_subplot(spec); a.axis('off')
        why = (R.get('stim_resp') or {}).get('why', '') or 'no stimulus onsets in non-interrupted blocks'
        a.text(0.0, 0.9, 'e  event-locked averages: none (%s)' % why, fontsize=6.5, va='top', color=MUTED); return
    n = len(ev); gs = spec.subgridspec(2, max(n, 4), height_ratios=[3.0, 1.25], hspace=0.12, wspace=0.34)
    for j, (kind, k, d) in enumerate(ev):
        a = fig.add_subplot(gs[0, j]); b = fig.add_subplot(gs[1, j], sharex=a); rel = d['rel']
        P = d['P']; m = np.nanmean(P, 0); s = sem(P)
        a.fill_between(rel, m - s, m + s, color=C_SIG, alpha=0.25, lw=0); a.plot(rel, m, color=C_SIG, lw=1.1)
        if kind == 'stim' and 'res_mv' in d:
            Rm = d['res_mv']; a.plot(rel, np.nanmean(Rm, 0), color=C_TEAL, lw=0.9, ls='--')
        a.axvline(0, color=INK, lw=0.5); a.axhline(0, color=MUTED, lw=0.4); a.tick_params(labelbottom=False, labelsize=5)
        if j == 0: a.set_ylabel('dF/F (30 s high-pass)', fontsize=5.4, labelpad=1); plabel(a, 'e', dx=-26, dy=10)
        z = d['z']; zz = 'z raw %+.1f' % z['P'] + ('  |  movement removed %+.1f' % z['res_mv'] if kind == 'stim' and 'res_mv' in z else '')
        a.set_title('%s  (n = %d)' % (EV_LAB[k], d['n']), fontsize=6.0, loc='left', fontweight='bold'); a.text(0.0, 1.0, '', transform=a.transAxes)
        a.text(0.02, 0.97, zz, transform=a.transAxes, fontsize=4.9, va='top', ha='left', color=INK)
        for bk, col, lab in BEH_Z:
            Bm = d['beh'].get(bk if bk != 'loco' else 'loco') if 'beh' in d else None
            if Bm is None: continue
            b.plot(rel, np.nanmean(Bm, 0), color=col, lw=0.8, label=lab)
        b.axvline(0, color=INK, lw=0.5); b.axhline(0, color=MUTED, lw=0.4); b.tick_params(labelsize=5); b.set_xlabel('time from onset (s)', fontsize=5.4, labelpad=1)
        if j == 0: b.set_ylabel('behaviour (z)', fontsize=5.0, labelpad=1)


# ------------------------------------------------------------------ e (lick-task recordings): the four lick categories
LICK_CLS = ['spont', 'grey', 'hit_on', 'hit_lick', 'miss_on']
LICK_TITLE = {'spont': 'spontaneous lick\n(pre-square wait)', 'grey': 'spontaneous lick\n(grey break)', 'hit_on': 'square -> hit\n(aligned to onset)', 'hit_lick': 'hit\n(aligned to first lick)', 'miss_on': 'square -> miss\n(aligned to onset)'}
C_LICK = '#B8860B'


def load_lick(name):
    f = os.path.join(LICK_CACHE, name + '.pkl')
    if not os.path.exists(f): return None
    L = pickle.load(open(f, 'rb'))
    return L if (L.get('error') is None and 'raw' in L) else None


def lick_block(fig, spec, name, L):
    if L is None:
        a = fig.add_subplot(spec); a.axis('off')
        a.text(0.0, 0.9, 'e  lick categories (spontaneous lick, hit, miss): not available - %s' % LICK_NA.get(name, 'no lick-class analysis for this recording'), fontsize=6.5, va='top', color=MUTED); return
    gs = spec.subgridspec(4, 5, height_ratios=[3.0, 1.3, 0.9, 1.9], hspace=0.16, wspace=0.30); raw = L['raw']; mt = L['matched'].get('P', {}); mc = L['matched'].get('control', {})
    for j, c in enumerate(LICK_CLS):
        d = raw[c]; t = d['tau']; ok = d['n'] >= 5
        a1 = fig.add_subplot(gs[0, j]); a2 = fig.add_subplot(gs[1, j], sharex=a1); a3 = fig.add_subplot(gs[2, j], sharex=a1); a4 = fig.add_subplot(gs[3, j])
        a1.set_title('%s\nn = %d' % (LICK_TITLE[c], d['n']), fontsize=6.0, loc='left', fontweight='bold', pad=2)
        if ok:
            P, s_ = d['P'], d['P_sem']; a1.fill_between(t, P - s_, P + s_, color=C_SIG, alpha=0.25, lw=0); a1.plot(t, P, color=C_SIG, lw=1.1, label='signal-like')
            if 'ctl' in d: a1.plot(t, d['ctl'], color=C_NOISE, lw=0.7, label='noise-like')
            for bk, col, lab in BEH_Z:
                if bk in d: a2.plot(t, d[bk], color=col, lw=0.8, label=lab)
            if 'lick_rate' in d: a3.plot(t, d['lick_rate'], color=C_LICK, lw=0.9)
        else: a1.text(0.5, 0.5, 'too few events', transform=a1.transAxes, ha='center', fontsize=6, color=MUTED)
        for a in (a1, a2, a3): a.axvline(0, color=INK, lw=0.5)
        a1.axhline(0, color=MUTED, lw=0.4); a2.axhline(0, color=MUTED, lw=0.4)
        a1.tick_params(labelbottom=False, labelsize=5.2); a2.tick_params(labelbottom=False, labelsize=5.2); a3.tick_params(labelbottom=False, labelsize=5.2); a3.set_ylim(bottom=0)
        if j == 0:
            plabel(a1, 'e', dx=-30, dy=14); a1.set_ylabel('dF/F (raw, +- SEM)', fontsize=5.4, labelpad=1); a2.set_ylabel('behaviour (z)', fontsize=5.4, labelpad=1); a3.set_ylabel('licks/s', fontsize=5.4, labelpad=1)
            a1.legend(frameon=False, fontsize=4.4, loc='upper left', handlelength=1.0, borderpad=0.1, labelspacing=0.12)
        if j == 1 and ok: a2.legend(frameon=False, fontsize=4.2, ncol=5, loc='upper center', handlelength=0.8, borderpad=0.05, labelspacing=0.1, columnspacing=0.5, bbox_to_anchor=(0.5, 1.0)) if False else None
        v = mt.get(c); a4.set_title('event - movement-matched controls', fontsize=5.0, loc='left', color=MUTED, pad=1)
        if v and v.get('traces'):
            tau = v['tau']; tr = v['traces']['P']; dm_, ds_ = np.asarray(tr['diff_mean'], float), np.asarray(tr['diff_sem'], float)
            a4.fill_between(tau, dm_ - ds_, dm_ + ds_, color=C_SIG, alpha=0.25, lw=0); a4.plot(tau, dm_, color=C_SIG, lw=1.0)
            a4.axvspan(0, 3, color='#FFF2CC', alpha=0.5, lw=0, zorder=0); a4.axvline(0, color=INK, lw=0.5); a4.axhline(0, color=MUTED, lw=0.4)
            ss = v['stats']['matched']; o = v['obs']; ctl = mc.get(c, {}).get('obs', {})
            a4.text(0.02, 0.98, 'matched %+.3f (z %+.1f)\nraw %+.3f | n %d/%d' % (o['matched'], ss['z'], o['naive'], o['n_matched'], v['n_events']), transform=a4.transAxes, fontsize=4.7, va='top', ha='left')
            if ctl and 'matched' in ctl: a4.text(0.98, 0.02, 'noise-like %+.3f' % ctl['matched'], transform=a4.transAxes, fontsize=4.4, va='bottom', ha='right', color=C_NOISE)
        else:
            a4.text(0.5, 0.5, 'not matched:\n' + ('fewer than 8 events' if not (v and v.get('note')) else v['note']), transform=a4.transAxes, ha='center', va='center', fontsize=5.0, color=MUTED)
        a4.tick_params(labelsize=5.2); a4.set_xlabel('time from event (s)', fontsize=5.4, labelpad=1)
        if j == 0: a4.set_ylabel('dF/F', fontsize=5.4, labelpad=1)


# ------------------------------------------------------------------ page
def page(R, F, vmax, out_base, L=None, sel=None):
    name = R['name']; task = R['meta']['group'].startswith('lick'); extra = []
    if task and L is not None:
        pm = L['pump_miss']; extra.append(('lick categories: %d trials (%d hit, %d miss), misses with a pump %.0f%%, rig lick-count check %.0f%%%s' % (L['n_trials'], L['n_hit'], L['n_trials'] - L['n_hit'], 100 * pm if np.isfinite(pm) else np.nan, 100 * L['seg_check']['count_within1'],
                                                                                                                                                      ('  |  selection: ' + sel['verdict_text']) if sel else ''), sel_col(sel)))
    elif task: extra.append(('lick categories not available: %s' % LICK_NA.get(name, 'no lick-class analysis'), C_ALERT))
    nfl = min(len(F), N_FLAG_SHOWN) + (1 if len(F) > N_FLAG_SHOWN else 0) + len(extra); hdr_h = 14 + 3.4 * nfl
    fig = plt.figure(figsize=(W2, (296 if task else 262) * MM))
    gs = fig.add_gridspec(6, 1, height_ratios=[hdr_h, 92 if task else 103, 9, 50 if task else 55, 10, 66 if task else 42], hspace=0.04, left=0.085, right=0.955, top=0.985, bottom=0.060)
    header(fig.add_subplot(gs[0]), R, F, extra)
    traces(fig, gs[1], R, vmax)
    corr_panels(fig, gs[3], R)
    if task: lick_block(fig, gs[5], name, L)
    else: event_panels(fig, gs[5], R)
    fig.text(0.085, 0.004, 'dF/F = BestDFF recipe (Fc = F - 0.5 Fneu, running 10th-percentile baseline +-60 s); signal-like = V3 criterion; correlations on a 0.2 s grid; null = circular shifts; whisking = continuous index (codec-calibrated).\n'
             'Event-locked: baseline-subtracted per event, 30 s high-pass.  Behaviour colours: face black, jaw purple, whisking green, pupil magenta, ball brown, licks gold.  Video gaps (10-16 s at block ends) are blank in the behaviour rows.\n' +
             ('Lick categories: spontaneous = lick bout in the wait (> 3 s before the square) or >= 20 s into a grey break; hit = lick in the response window after the square onset, miss = none; yellow = 0-3 s test window of the matched difference\n(controls = equal face / whisking / jaw / lick-rate windows of the same recording outside square periods).'
              if task else 'Blue = raw axon mean, teal dashed = after removing face / whisking / ball movement; z vs onsets shifted inside the recording.'), fontsize=4.6, color=MUTED, va='bottom', linespacing=1.4)
    for ext in ('png', 'pdf'): fig.savefig(out_base + '.' + ext, facecolor='white')
    plt.close(fig)


def sel_col(sel):
    return {'include': '#2E7D32', 'caveat': C_WARN, 'exclude': C_ALERT}.get(sel['verdict'], MUTED) if sel else MUTED


def common_vmax(Rs):
    v = []
    for R in Rs:
        M = R['raster'][:max(R['n_raster_sig'], 1)]
        if np.isfinite(M).any(): v.append(np.nanpercentile(M, 99.5))
    return float(np.median(v)) if v else 0.5


def load_all():
    Rs = {}
    for n in ALL_SESSIONS:
        f = os.path.join(CACHE, n + '.pkl')
        if os.path.exists(f):
            R = pickle.load(open(f, 'rb'))
            if R.get('error') is None: Rs[n] = R
    return Rs


def ordered(Rs): return sorted(Rs)


def write_index(Rs, F, usable, missing):
    """INDEX.md: which recordings have a page, which do not and why"""
    with open(os.path.join(PAGES, 'INDEX.md'), 'w', encoding='utf-8') as fh:
        fh.write('# One page per usable recording (RB22 / RB23 / RB24), 2026-11-19\n\nUsable = analysed and no EXCL flag (rb24_recordings/flags.py: short, partial, interrupted, < 3 signal-like ROIs, ROIs unusable, no camera behaviour).  CAVEAT / info flags are printed on every page.\n\n')
        fh.write('## Pages (%d)\n\n| recording | group | codec | flags |\n|---|---|---|---|\n' % len(usable))
        for n in usable:
            fl_ = ', '.join('%s:%s' % (f['sev'][0], f['code']) for f in F[n] if f['sev'] != 'INFO') or '-'
            fh.write('| [%s](%s.png) | %s | %s | %s |\n' % (n.replace('Animal', ''), n.replace('Animal', ''), Rs[n]['meta']['group'], Rs[n]['meta']['codec'], fl_))
        fh.write('\n## No page\n\n')
        for n in sorted(set(Rs) - set(usable)):
            fh.write('- **%s**: %s\n' % (n.replace('Animal', ''), '; '.join(f['text'] for f in F[n] if f['sev'] == 'EXCL')))
        for n, why in missing.items(): fh.write('- **%s**: %s\n' % (n.replace('Animal', ''), why))


if __name__ == '__main__':
    Rs = load_all(); allF = fl.compute_flags(Rs)
    usable = [n for n in ordered(Rs) if not any(f['sev'] == 'EXCL' for f in allF[n])]
    missing = {n: 'no analysis result (%s)' % ('not analysed' if not os.path.exists(os.path.join(CACHE, n + '.pkl')) else pickle.load(open(os.path.join(CACHE, n + '.pkl'), 'rb')).get('error')) for n in ALL_SESSIONS if n not in Rs}
    vmax = common_vmax([Rs[n] for n in usable])
    sys.path.insert(0, os.path.join(AX_, 'lick_classes')); import select_lick as sl
    Ls = {n: load_lick(n) for n in usable if Rs[n]['meta']['group'].startswith('lick')}
    Sel = sl.select({n: L for n, L in Ls.items() if L is not None})
    names = [a for a in sys.argv[1:] if not a.startswith('--')] or usable
    os.makedirs(PAGES, exist_ok=True)
    print('%d usable of %d analysed; common raster vmax = %.2f dF/F' % (len(usable), len(Rs), vmax))
    for n in usable:
        if n not in names: continue
        page(Rs[n], allF[n], vmax, os.path.join(PAGES, n.replace('Animal', '')), Ls.get(n), Sel.get(n)); print('page', n, flush=True)
    write_index(Rs, allF, usable, missing)
    if not [a for a in sys.argv[1:] if not a.startswith('--')]:
        from PIL import Image
        ims = []
        for n in usable:
            im = Image.open(os.path.join(PAGES, n.replace('Animal', '') + '.png')).convert('RGB'); ims.append(im.resize((1500, int(im.height * 1500 / im.width)), Image.LANCZOS))
        ims[0].save(os.path.join(PAGES, 'all_recordings.pdf'), save_all=True, append_images=ims[1:], resolution=130); print('combined pdf', len(ims), 'pages')
