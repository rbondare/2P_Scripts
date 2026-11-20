"""Figures of the lick-class analysis (lick_classes.py): one page per recording, an all-recordings overview, forest plots (can I average?) and the include / exclude table.
usage: python fig_lick_classes.py      ->  plots/lick_classes/  Lick_A_overview.png, Lick_B_forest.png, Lick_C_selection.png, lick_selection.csv, SELECTION.md   (the one-page-per-recording figures live in plots/recording_pages)
"""
import sys, os, pickle, csv, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'rb24_recordings'))
import rb24_common as _rc0            # puts the paper_figures folder on sys.path
from fig_common import *              # style (matplotlib, colours, plabel ...)
import lick_classes as lc
from lick_classes import *            # after fig_common: OUT / CACHE / short / animal are the lick-class ones
import select_lick as sl

C_JAW = '#7E57C2'; C_LICK = '#B8860B'; C_ANI = {'RB22': '#2E7D32', 'RB23': '#7B1FA2', 'RB24': '#1565C0'}
CLS_LAB = {'spont': 'spontaneous lick\n(pre-square wait)', 'grey': 'spontaneous lick\n(grey break)', 'hit_on': 'square -> hit\n(aligned to onset)', 'hit_lick': 'hit\n(aligned to first lick)', 'miss_on': 'square -> miss\n(aligned to onset)'}
CLS_SHORT = {'spont': 'spontaneous (wait)', 'grey': 'spontaneous (grey break)', 'hit_on': 'hit (onset)', 'hit_lick': 'hit (first lick)', 'miss_on': 'miss (onset)'}
BEHS = [('face', C_BEH['face'], 'face'), ('jaw', C_JAW, 'jaw'), ('whisk', C_BEH['whisk'], 'whisk'), ('pupil', C_BEH['pupil'], 'pupil'), ('loco', C_BEH['ball'], 'ball')]


def load_all():
    out = {}
    for n in SESSIONS:
        f = os.path.join(CACHE, n + '.pkl')
        if os.path.exists(f):
            R = pickle.load(open(f, 'rb'))
            if R.get('error') is None and 'raw' in R: out[n] = R
    return out


def order_sessions(Rs): return sorted(Rs, key=lambda n: (animal(n), n))


# ------------------------------------------------------------------ one page per recording
def page(R, sel, path):
    fig = plt.figure(figsize=(W2, 235 * MM)); m = R['meta']
    gs = fig.add_gridspec(6, 5, height_ratios=[10, 30, 15, 11, 26, 15], hspace=0.40, wspace=0.28, left=0.085, right=0.985, top=0.985, bottom=0.065)
    ax0 = fig.add_subplot(gs[0, :]); ax0.axis('off')
    cod = m['codec'].upper().replace('MPEG4', 'MPEG-4').replace('H264', 'H.264')
    ax0.annotate('%s   lick task, level %s' % (short(R['name']), m['task_level'] or '?'), (0, 1), va='top', fontsize=10.5, fontweight='bold', annotation_clip=False)
    ax0.annotate(cod, (1, 1), va='top', ha='right', fontsize=9, fontweight='bold', color='white', bbox=dict(boxstyle='round,pad=0.25', fc=rc.CODEC_COL[m['codec']], ec='none'))
    ax0.annotate('%d trials (%d hit, %d miss) | levels %s | miss trials with a pump: %.0f%% | %d signal-like ROIs of %d | %.0f min | rig lick-count check: %.0f%% within +-1 lick' % (
        R['n_trials'], R['n_hit'], R['n_trials'] - R['n_hit'], R['level_counts'], 100 * R['pump_miss'] if np.isfinite(R['pump_miss']) else np.nan, R['n_sig'], R['n_roi'], R['dur_min'], 100 * R['seg_check']['count_within1']),
        (0, 1), xytext=(0, -17), textcoords='offset points', va='top', fontsize=6.0, annotation_clip=False)
    y = 28
    ax0.annotate('selection: %s' % sel['verdict_text'], (0, 1), xytext=(0, -y), textcoords='offset points', va='top', fontsize=6.2, fontweight='bold', color=sl.COL[sel['verdict']], annotation_clip=False); y += 9
    for t in sel['reasons'][:3]:
        ax0.annotate('- ' + t, (0, 1), xytext=(0, -y), textcoords='offset points', va='top', fontsize=5.6, color=MUTED, annotation_clip=False); y += 8
    rawk = R['raw']; mt = R['matched'].get('P', {}); mc = R['matched'].get('control', {})
    for j, c in enumerate(CLASSES):
        d = rawk[c]; ok = d['n'] >= 5
        a1 = fig.add_subplot(gs[1, j]); a2 = fig.add_subplot(gs[2, j], sharex=a1); a3 = fig.add_subplot(gs[3, j], sharex=a1); a4 = fig.add_subplot(gs[4, j]); a5 = fig.add_subplot(gs[5, j], sharex=a4)
        a1.set_title('%s\nn = %d' % (CLS_LAB[c], d['n']), fontsize=6.0, loc='left', fontweight='bold', pad=2)
        t = d['tau']
        if ok:
            P, s = d['P'], d['P_sem']; a1.fill_between(t, P - s, P + s, color=C_SIG, alpha=0.25, lw=0); a1.plot(t, P, color=C_SIG, lw=1.1, label='signal-like')
            if 'ctl' in d: a1.plot(t, d['ctl'], color=C_NOISE, lw=0.7, label='noise-like')
            for bk, col, lab in BEHS:
                if bk in d: a2.plot(t, d[bk], color=col, lw=0.8)
            if 'lick_rate' in d: a3.plot(t, d['lick_rate'], color=C_LICK, lw=0.9)
        else: a1.text(0.5, 0.5, 'too few events', transform=a1.transAxes, ha='center', fontsize=6, color=MUTED)
        for a in (a1, a2, a3): a.axvline(0, color=INK, lw=0.5); a.axhline(0, color=MUTED, lw=0.4) if a is not a3 else None
        a1.tick_params(labelbottom=False, labelsize=5.5); a2.tick_params(labelbottom=False, labelsize=5.5); a3.tick_params(labelsize=5.5); a3.set_xlabel('time from event (s)', fontsize=5.6, labelpad=1)
        a3.set_ylim(bottom=0)
        if j == 0:
            a1.set_ylabel('population dF/F\n(raw, mean +- SEM)', fontsize=5.6, labelpad=1); a2.set_ylabel('behaviour (z)', fontsize=5.6, labelpad=1); a3.set_ylabel('licks/s', fontsize=5.6, labelpad=1)
            a1.legend(frameon=False, fontsize=4.6, loc='upper left', handlelength=1.0, borderpad=0.1, labelspacing=0.15)
        # matched
        v = mt.get(c); a4.set_title('event - matched controls', fontsize=5.4, loc='left', color=MUTED, pad=1)
        if v and v.get('traces'):
            tau = v['tau']; tr = v['traces']['P']; dm_, ds_ = np.asarray(tr['diff_mean'], float), np.asarray(tr['diff_sem'], float)
            a4.fill_between(tau, dm_ - ds_, dm_ + ds_, color=C_SIG, alpha=0.25, lw=0); a4.plot(tau, dm_, color=C_SIG, lw=1.1)       # paired difference event - its matched controls
            a4.axvspan(0, 3, color='#FFF2CC', alpha=0.5, lw=0, zorder=0); a4.axvline(0, color=INK, lw=0.5); a4.axhline(0, color=MUTED, lw=0.4)
            ss = v['stats']['matched']; o = v['obs']; cz = mc.get(c, {}).get('stats', {}).get('matched', {}); ctl = mc.get(c, {}).get('obs', {})
            a4.text(0.02, 0.98, 'matched %+.3f (z %+.1f, p %.2f)\nraw %+.3f | n %d/%d' % (o['matched'], ss['z'], ss['p'], o['naive'], o['n_matched'], v['n_events']), transform=a4.transAxes, fontsize=4.9, va='top', ha='left')
            if ctl and 'matched' in ctl: a4.text(0.98, 0.02, 'noise-like %+.3f' % ctl['matched'], transform=a4.transAxes, fontsize=4.6, va='bottom', ha='right', color=C_NOISE)
            for bk, col, lab in BEHS[:2] + [('lick', C_LICK, 'lick')]:
                tb = v['traces'].get(bk)
                if tb is not None: a5.plot(tau, tb['focal'], color=col, lw=0.8); a5.plot(tau, tb['ref'], color=col, lw=0.8, ls='--')
            a5.axvline(0, color=INK, lw=0.5); a5.axhline(0, color=MUTED, lw=0.4)
        else:
            why = (v or {}).get('note', 'fewer than %d events' % MIN_EV) if v is not None else 'fewer than %d events' % MIN_EV
            a4.text(0.5, 0.5, 'not matched:\n' + why, transform=a4.transAxes, ha='center', va='center', fontsize=5.4, color=MUTED)
        a4.tick_params(labelbottom=False, labelsize=5.5); a5.tick_params(labelsize=5.5); a5.set_xlabel('time from event (s)', fontsize=5.6, labelpad=1)
        if j == 0: a4.set_ylabel('population dF/F\n(event - matched controls, +-SEM)', fontsize=5.0, labelpad=1); a5.set_ylabel('movement of the pairs (z)\nsolid events, dashed controls', fontsize=4.8, labelpad=1); plabel(a1, 'a', dx=-30, dy=12)
    fig.text(0.085, 0.006, 'Population = mean best dF/F of the signal-like ROIs, 30 s high-passed; event baseline -3..-0.5 s (raw rows); controls = equal face / whisking / jaw / lick-rate windows of the same session outside square periods (yellow = 0-3 s test window).\n'
             'Behaviour colours: face black, jaw purple, whisking green, pupil magenta, ball brown, licks gold.  hit = lick in the response window after the square onset; hit (onset) and hit (first lick) are the same trials aligned differently.', fontsize=4.6, color=MUTED, va='bottom', linespacing=1.4)
    for ext in ('png', 'pdf'): fig.savefig(path + '.' + ext, facecolor='white')
    plt.close(fig)


# ------------------------------------------------------------------ overview: every recording, one line each
def overview(Rs, S):
    names = order_sessions(Rs); fig, axs = plt.subplots(3, 5, figsize=(W2, 175 * MM), gridspec_kw=dict(hspace=0.5, wspace=0.30, left=0.07, right=0.985, top=0.90, bottom=0.10))
    for j, c in enumerate(CLASSES):
        for n in names:
            R = Rs[n]; d = R['raw'][c]; ok = S[n]['class_ok'].get(c, False); col = C_ANI[animal(n)]; st = dict(color=col, lw=1.0 if ok else 0.8, ls='-' if ok else ':', alpha=0.9 if ok else 0.7)
            if d['n'] >= 5: axs[0, j].plot(d['tau'], d['P'], **st)
            v = R['matched'].get('P', {}).get(c)
            if v and v.get('traces'):
                tr = v['traces']['P']; axs[1, j].plot(v['tau'], tr['diff_mean'], **st)
            if v and v.get('obs'): axs[2, j].plot(0, 0, alpha=0)
        for r in range(2):
            axs[r, j].axvline(0, color=INK, lw=0.5); axs[r, j].axhline(0, color=MUTED, lw=0.4); axs[r, j].tick_params(labelsize=5.5)
        axs[0, j].set_title(CLS_LAB[c], fontsize=6.4, loc='left', fontweight='bold'); axs[1, j].set_xlabel('time from event (s)', fontsize=5.8)
        # window means per recording (dots)
        a = axs[2, j]; ys = []
        for i, n in enumerate(names):
            R = Rs[n]; v = R['matched'].get('P', {}).get(c); ok = S[n]['class_ok'].get(c, False); col = C_ANI[animal(n)]
            if v and v.get('obs'):
                e = v['obs']['matched']; sd = v['stats']['matched']['nsd']
                a.errorbar(i, e, yerr=1.96 * sd, fmt='o', ms=3.4, mfc=col if ok else 'white', mec=col, ecolor=col, elinewidth=0.7, capsize=0)
        a.axhline(0, color=MUTED, lw=0.4); a.set_xticks(range(len(names))); a.set_xticklabels([n.replace('Animal', '')[:4] + n[-9:-5] for n in names], rotation=90, fontsize=4.6); a.tick_params(axis='y', labelsize=5.5)
        if j == 0: axs[0, j].set_ylabel('raw population dF/F', fontsize=5.8); axs[1, j].set_ylabel('matched: events - controls', fontsize=5.8); a.set_ylabel('matched effect 0-3 s\n(+-1.96 null SD)', fontsize=5.8)
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([], [], color=c, lw=1.5, label=a) for a, c in C_ANI.items()] + [Line2D([], [], color=MUTED, lw=1.0, ls=':', label='dotted / hollow = not recommended for this class')], loc='lower center', ncol=4, frameon=False, fontsize=6, bbox_to_anchor=(0.5, 0.0))
    fig.text(0.07, 0.975, 'Every lick-task recording, one line each (colour = animal); no averaging', fontsize=8, fontweight='bold', va='top')
    for ext in ('png', 'pdf'): fig.savefig(os.path.join(OUT, 'Lick_A_overview.' + ext), facecolor='white')
    plt.close(fig)


# ------------------------------------------------------------------ forest plots: can the recordings be averaged?
def forest(Rs, S):
    names = order_sessions(Rs); n = len(names); H = {}
    fig, axs = plt.subplots(2, 5, figsize=(W2, 215 * MM), gridspec_kw=dict(hspace=0.22, wspace=0.12, left=0.19, right=0.985, top=0.92, bottom=0.075))
    for j, c in enumerate(CLASSES):
        for r, kind in enumerate(('raw', 'matched')):
            a = axs[r, j]; est = []; se = []; keep = []
            for i, nm in enumerate(names):
                R = Rs[nm]; ok = S[nm]['class_ok'].get(c, False); col = C_ANI[animal(nm)]
                if kind == 'raw':
                    d = R['raw'][c]
                    if d['n'] < 5: continue
                    Pt = np.asarray(d['P_trials'], float); t = d['tau']; amp = np.nanmean(Pt[:, (t >= 0) & (t <= 3)], 1) - 0.0     # baseline already subtracted per event
                    amp = amp[np.isfinite(amp)]
                    if len(amp) < 5: continue
                    e, s_ = float(amp.mean()), float(amp.std(ddof=1) / np.sqrt(len(amp)))
                else:
                    v = R['matched'].get('P', {}).get(c)
                    if not (v and v.get('obs')): continue
                    e, s_ = v['obs']['matched'], v['stats']['matched']['nsd']
                a.errorbar(e, n - 1 - i, xerr=1.96 * s_, fmt='o', ms=3.6, mfc=col if ok else 'white', mec=col, ecolor=col, elinewidth=0.8, capsize=0)
                if ok: est.append(e); se.append(max(s_, 1e-6)); keep.append(nm)
            a.axvline(0, color=MUTED, lw=0.5); a.set_yticks(range(n)); a.tick_params(labelsize=5.4)
            if j == 0: a.set_yticklabels([short(nm) + (' ' if S[nm]['regime'] == 'A' else ' (B)') for nm in names[::-1]], fontsize=5.4)
            else: a.set_yticklabels([])
            for yy, nm in enumerate(names[::-1]): a.axhspan(yy - 0.5, yy + 0.5, color='#F5F5F6' if yy % 2 == 0 else 'white', lw=0, zorder=0)
            txts = []
            for grp, pick in (('A', [k_ for k_, nm_ in enumerate(keep) if S[nm_]['regime'] == 'A']), ('all', list(range(len(keep))))):
                if len(pick) < 3: continue
                e_ = np.array(est)[pick]; w = 1 / np.array(se)[pick] ** 2; m = (w * e_).sum() / w.sum(); Q = float((w * (e_ - m) ** 2).sum()); k = len(e_); I2 = max(0.0, (Q - (k - 1)) / Q) if Q > 0 else 0.0
                from scipy.stats import chi2
                p = float(1 - chi2.cdf(Q, k - 1)); H[(c, kind, grp)] = dict(k=k, mean=float(m), Q=Q, I2=I2, p=p, names=[keep[q] for q in pick])
                txts.append('%s: k=%d p=%s I2=%.0f%%' % (grp, k, ('%.3f' % p) if p >= 0.001 else '<.001', 100 * I2))
            if txts: a.text(0.98, 0.02, '\n'.join(txts), transform=a.transAxes, fontsize=4.6, ha='right', va='bottom')
            if r == 0: a.set_title(CLS_SHORT[c], fontsize=6.4, loc='left', fontweight='bold')
            if r == 1: a.set_xlabel('effect 0-3 s (dF/F)', fontsize=5.6)
        axs[0, 0].set_ylabel('')
    fig.text(0.012, 0.70, 'raw: event - baseline (mean +- 1.96 SEM)', rotation=90, fontsize=6.4, ha='center', va='center', fontweight='bold')
    fig.text(0.012, 0.28, 'movement-matched: events - controls (+-1.96 null SD)', rotation=90, fontsize=6.4, ha='center', va='center', fontweight='bold')
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([], [], marker='o', color='w', mfc=c, mec=c, ms=5, label=a) for a, c in C_ANI.items()] + [Line2D([], [], marker='o', color='w', mfc='white', mec=MUTED, ms=5, label='hollow = not recommended for this class (not in the heterogeneity test; A = regime-A recordings only, all = every recommended one)')], loc='lower center', ncol=4, frameon=False, fontsize=6, bbox_to_anchor=(0.55, 0.0))
    fig.text(0.03, 0.975, 'Do the recordings agree?  One estimate per recording; Q p / I2 = heterogeneity of the recommended ones (p < 0.05 or I2 > 50%: not safe to average)', fontsize=6.6, fontweight='bold', va='top')
    for ext in ('png', 'pdf'): fig.savefig(os.path.join(OUT, 'Lick_B_forest.' + ext), facecolor='white')
    plt.close(fig); return H


# ------------------------------------------------------------------ selection table
def selection_table(Rs, S):
    names = order_sessions(Rs); cols = [('trials', 'trials'), ('n_spont', 'spont'), ('n_grey', 'grey'), ('n_hit', 'hit'), ('n_miss', 'miss'), ('jaw_lag', 'jaw peak lag (s)'), ('jaw_amp', 'jaw peak (z)'), ('seg', 'lick count ok'),
                                       ('r_face', 'axon-face r'), ('face_range', 'face range'), ('n_sig', 'signal-like')]
    fig = plt.figure(figsize=(W2, 150 * MM)); a = fig.add_axes([0.17, 0.07, 0.60, 0.80]); n = len(names)
    for i, nm in enumerate(names):
        s = S[nm]
        for j, (k, lab) in enumerate(cols):
            v = s['vals'].get(k); txt = '' if v is None or (isinstance(v, float) and not np.isfinite(v)) else ('%d' % v if isinstance(v, (int, np.integer)) else '%.2f' % v)
            bad = s['bad'].get(k, False); a.add_patch(plt.Rectangle((j, i), 1, 1, fc='#FBE3E3' if bad else '#F2F2F2' if v is None else 'white', ec='#DDDDDD', lw=0.5)); a.text(j + 0.5, i + 0.5, txt, ha='center', va='center', fontsize=5.4)
        for jj, c in enumerate(CLASSES):
            j = len(cols) + jj; ok = s['class_ok'].get(c); sym = 'yes' if ok else 'no' if ok is False else ''
            a.add_patch(plt.Rectangle((j, i), 1, 1, fc='#E6F4E6' if ok else '#FBE3E3', ec='white', lw=0.8)); a.text(j + 0.5, i + 0.5, sym, ha='center', va='center', fontsize=5.6, color='#2E7D32' if ok else '#B91C1C', fontweight='bold')
        a.text(len(cols) + len(CLASSES) + 0.3, i + 0.5, s['verdict_text'], fontsize=5.6, va='center', color=sl.COL[s['verdict']], fontweight='bold')
    a.set_xlim(0, len(cols) + len(CLASSES)); a.set_ylim(n, 0); a.xaxis.tick_top()
    a.set_xticks(np.arange(len(cols) + len(CLASSES)) + 0.5); a.set_xticklabels([c[1] for c in cols] + [CLS_SHORT[c] for c in CLASSES], rotation=60, ha='left', fontsize=5.4)
    a.set_yticks(np.arange(n) + 0.5); a.set_yticklabels([short(nm) for nm in names], fontsize=5.8)
    for lab, nm in zip(a.get_yticklabels(), names): lab.set_color(C_ANI[animal(nm)])
    for sp in a.spines.values(): sp.set_visible(False)
    a.tick_params(length=0)
    for i in range(1, n):
        if animal(names[i]) != animal(names[i - 1]): a.axhline(i, color=INK, lw=0.9)
    fig.text(0.02, 0.985, 'Which recordings to include (green yes = class recommended for pooling; red = failed check).  Rules in select_lick.py / SELECTION.md', fontsize=7, fontweight='bold', va='top')
    for q, (k, v) in enumerate(sl.NOT_ANALYSED.items()):
        import textwrap
        fig.text(0.02, 0.045 - 0.03 * q, textwrap.fill('not analysable: %s - %s' % (k.replace('Animal', ''), v), 200), fontsize=5.4, color='#B91C1C', va='top')
    for ext in ('png', 'pdf'): fig.savefig(os.path.join(OUT, 'Lick_C_selection.' + ext), facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    # the per-recording pages are now the one-page summaries of rb24_recordings/fig_recording.py (plots/recording_pages); this script only makes the cross-recording figures + the selection table
    Rs = load_all(); S = sl.select(Rs)
    overview(Rs, S); H = forest(Rs, S); selection_table(Rs, S); sl.write_outputs(Rs, S, H, OUT)
    print('FIG_DONE')
