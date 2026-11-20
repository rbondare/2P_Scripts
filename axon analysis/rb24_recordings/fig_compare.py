"""Side-by-side views of the RB24 recordings WITHOUT averaging them (every recording keeps its own line / dot).   usage: python fig_compare.py
  Compare_A_agreement.png   per group: axon-behaviour cross-correlation of every recording (face / whisking / pupil), peak r, ROI x ROI correlation, share of coupled ROIs
  Compare_B_events.png      per group: event-locked average of every recording (square / flash / loom / bar / lick-bout / pump)
  Compare_C_table.png       recordings x metrics heat table incl. flags (the numbers behind A and B)
Colour = codec (blue MPEG-4, orange H.264: a technical marker, never mixed with the data colours); dashed / hollow = flagged 'probably exclude' (flags.py).
"""
import sys, os, pickle, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rb24_common as _rc
from fig_common import *
from rb24_common import *
import flags as fl
from fig_recording import sem, EV_LAB, C_JAW


def load_all():           # RB24 only (this comparison figure is the RB24 one)
    import fig_recording as fr
    return {n: R for n, R in fr.load_all().items() if n in SESSIONS}


def ordered(Rs): return sorted(Rs, key=lambda n: (GROUPS.index(Rs[n]['meta']['group']), n))

CBEH = {'face': C_BEH['face'], 'whisk': C_BEH['whisk'], 'jaw': C_JAW, 'pupil': C_BEH['pupil'], 'loco': C_BEH['ball']}
LAB = {'face': 'face motion', 'whisk': 'whisking', 'jaw': 'jaw / chin', 'pupil': 'pupil area', 'loco': 'ball speed'}


def style(R, F):
    excl = any(f['sev'] == 'EXCL' for f in F); return dict(color=CODEC_COL[R['meta']['codec']], ls='--' if excl else '-', lw=0.8 if excl else 1.0, alpha=0.75 if excl else 0.95)


def fig_A(Rs, F):
    names = ordered(Rs); fig = plt.figure(figsize=(W2, 250 * MM))
    gs = fig.add_gridspec(6, 3, height_ratios=[1, 1, 1, 1.15, 1.15, 1.15], hspace=0.55, wspace=0.22, left=0.075, right=0.985, top=0.93, bottom=0.085)
    for j, g in enumerate(GROUPS):
        ns = [n for n in names if Rs[n]['meta']['group'] == g]
        fig.text(0.075 + (0.985 - 0.075) * (j + 0.5) / 3 - 0.02, 0.962, '%s  (n = %d)' % (g, len(ns)), fontsize=8.5, fontweight='bold', ha='center')
        for i, b in enumerate(('face', 'whisk', 'pupil')):
            a = fig.add_subplot(gs[i, j])
            for n in ns:
                d = (Rs[n]['state'].get('xc') or {}).get(b)
                if d is None: continue
                a.plot(d['lags_s'], d['r'], **style(Rs[n], F[n]))
            a.axhline(0, color=MUTED, lw=0.4); a.axvline(0, color=MUTED, lw=0.4, ls=':'); a.set_xlim(-10, 10); a.set_ylim(-0.3, 1.0); a.tick_params(labelsize=5.5)
            if j == 0: a.set_ylabel('r  (axon mean vs %s)' % LAB[b], fontsize=5.8, color=CBEH[b])
            if i == 2: a.set_xlabel('lag (s), behaviour later →', fontsize=5.8)
            else: a.tick_params(labelbottom=False)
            if j == 0 and i == 0: plabel(a, 'a', dx=-28, dy=2)
        # peak r per recording
        a = fig.add_subplot(gs[3, j]); x = np.arange(len(ns))
        for k, b in enumerate(('face', 'whisk', 'jaw', 'pupil', 'loco')):
            for xi, n in enumerate(ns):
                d = (Rs[n]['state'].get('xc') or {}).get(b)
                if d is None: continue
                excl = any(f['sev'] == 'EXCL' for f in F[n]); a.plot(xi + (k - 2) * 0.15, d['peak_r'], 'o', ms=3.2, mfc='white' if excl else CBEH[b], mec=CBEH[b], mew=0.7)
                a.plot([xi + (k - 2) * 0.15] * 2, [d['null95'], d['null95']], '_', color=MUTED, ms=3, mew=0.5)
        a.set_xticks(x); a.set_xticklabels([tag(n) + ('*' if Rs[n]['meta']['codec'] == 'h264' else '') for n in ns], rotation=90, fontsize=5.2); a.set_ylim(-0.1, 1.0); a.tick_params(axis='y', labelsize=5.5)
        for xi, n in enumerate(ns): a.get_xticklabels()[xi].set_color(CODEC_COL[Rs[n]['meta']['codec']])
        if j == 0: a.set_ylabel('peak r with behaviour', fontsize=5.8); plabel(a, 'b', dx=-28, dy=2)
        # ROI x ROI
        a = fig.add_subplot(gs[4, j])
        for xi, n in enumerate(ns):
            m = fl.compute_flags.metrics[n]; excl = any(f['sev'] == 'EXCL' for f in F[n]); c = CODEC_COL[Rs[n]['meta']['codec']]
            a.plot(xi - 0.1, m['r_med_sig'] if np.isfinite(m['r_med_sig']) else m['r_med_all'], 's', ms=3.4, mfc='white' if excl else c, mec=c, mew=0.7)
            a.plot(xi + 0.1, m['pc1'], 'D', ms=3.0, mfc='white' if excl else '#555555', mec='#555555', mew=0.7)
            if np.isfinite(m['r_med_rejected_sets']): a.plot(xi - 0.1, m['r_med_rejected_sets'], '_', color=C_REJ, ms=6, mew=1.0)
        a.set_xticks(x); a.set_xticklabels([tag(n) for n in ns], rotation=90, fontsize=5.2); a.set_ylim(-0.1, 1.0); a.tick_params(axis='y', labelsize=5.5)
        for xi, n in enumerate(ns): a.get_xticklabels()[xi].set_color(CODEC_COL[Rs[n]['meta']['codec']])
        if j == 0: a.set_ylabel('square: median ROI-ROI r\ndiamond: PC1 share\ngrey bar: rejected-ROI sets', fontsize=5.2); plabel(a, 'c', dx=-28, dy=2)
        # coupled share
        a = fig.add_subplot(gs[5, j])
        for xi, n in enumerate(ns):
            m = fl.compute_flags.metrics[n]; excl = any(f['sev'] == 'EXCL' for f in F[n])
            for k, b, mk in ((-0.12, 'face', 'o'), (0.12, 'whisk', 'o')):
                a.plot(xi + k, m['frac_pos_' + b], mk, ms=3.2, mfc='white' if excl else CBEH[b], mec=CBEH[b], mew=0.7); a.plot(xi + k, m['rej_frac_pos_' + b], '_', color=C_REJ, ms=6, mew=1.0)
        a.set_xticks(x); a.set_xticklabels([tag(n) for n in ns], rotation=90, fontsize=5.2); a.set_ylim(-0.05, 1.05); a.tick_params(axis='y', labelsize=5.5)
        for xi, n in enumerate(ns): a.get_xticklabels()[xi].set_color(CODEC_COL[Rs[n]['meta']['codec']])
        if j == 0: a.set_ylabel('share of ROIs with significant\n+ coupling (grey bar: rejected)', fontsize=5.2); plabel(a, 'd', dx=-28, dy=2)
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([], [], color=CODEC_COL['mpeg4'], lw=1.2, label='MPEG-4 (until 10-29)'), Line2D([], [], color=CODEC_COL['h264'], lw=1.2, label='H.264 (from 10-30, x-labels also orange)'),
                        Line2D([], [], color=MUTED, lw=1.0, ls='--', label='dashed / hollow = flagged "probably exclude"'), Line2D([], [], marker='o', color='w', mfc=C_REJ, label='')][:3], loc='lower center', ncol=3, frameon=False, fontsize=6, bbox_to_anchor=(0.5, 0.0))
    for ext in ('png', 'pdf'): fig.savefig(os.path.join(OUT, 'Compare_A_agreement.' + ext), facecolor='white')
    plt.close(fig)


def fig_B(Rs, F):
    names = ordered(Rs); rows = [('lick task (spout)', [('stim', 'square'), ('task', 'lick_bout'), ('task', 'pump')]), ('passive square (no spout)', [('stim', 'square')]),
                                 ('open-loop visual', [('stim', 'flash'), ('stim', 'loom_expand'), ('stim', 'loom_recede'), ('stim', 'bar'), ('stim', 'fff')])]
    ncol = 5; fig = plt.figure(figsize=(W2, 215 * MM)); gs = fig.add_gridspec(3, ncol, hspace=0.42, wspace=0.85, left=0.07, right=0.965, top=0.94, bottom=0.07)
    for i, (g, evs) in enumerate(rows):
        ns = [n for n in names if Rs[n]['meta']['group'] == g]
        for j in range(ncol):
            if j >= len(evs): continue
            kind, k = evs[j]; a = fig.add_subplot(gs[i, j]); cnt = 0; ends = []
            for n in ns:
                R = Rs[n]; d = (R['stim_resp'].get('keys', {}) if kind == 'stim' else (R.get('task') or {})).get(k)
                if d is None or d['n'] < 5: continue
                m = np.nanmean(d['P'], 0); st = style(R, F[n]); a.plot(d['rel'], m, **st); cnt += 1; ends.append((m[-1], tag(n), st['color']))
            a.axvline(0, color=INK, lw=0.5); a.axhline(0, color=MUTED, lw=0.4); a.tick_params(labelsize=5.5)
            a.set_title('%s  (%d recordings)' % (EV_LAB[k], cnt), fontsize=6.4, loc='left', fontweight='bold'); a.set_xlabel('time from onset (s)', fontsize=5.8)
            if j == 0: a.set_ylabel('%s\ndF/F (30 s high-pass)' % g.split(' (')[0], fontsize=5.8)
            if i == 0 and j == 0: plabel(a, 'a', dx=-28, dy=2)
            if cnt == 0: a.text(0.5, 0.5, 'no recording with\nenough onsets', transform=a.transAxes, ha='center', va='center', fontsize=5.6, color=MUTED)
            if ends:       # tag labels at the right end of the lines, pushed apart on the y axis so that they stay readable
                lo_, hi_ = a.get_ylim(); fr = sorted([((y - lo_) / (hi_ - lo_), t, c) for y, t, c in ends]); pos = [f[0] for f in fr]; gap = 0.055
                for _ in range(60):
                    moved = False
                    for q in range(1, len(pos)):
                        if pos[q] - pos[q - 1] < gap: d_ = (gap - (pos[q] - pos[q - 1])) / 2; pos[q - 1] -= d_; pos[q] += d_; moved = True
                    if not moved: break
                for yy, (_, t, c) in zip(pos, fr): a.text(1.02, yy, t, transform=a.transAxes, fontsize=4.3, color=c, va='center', ha='left', clip_on=False)
    fig.text(0.07, 0.975, 'Event-locked population signal of every recording (mean over trials; no averaging across recordings). Right-hand labels = recording tag (date_time).', fontsize=6.5, fontweight='bold', va='top')
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([], [], color=CODEC_COL['mpeg4'], lw=1.2, label='MPEG-4'), Line2D([], [], color=CODEC_COL['h264'], lw=1.2, label='H.264'), Line2D([], [], color=MUTED, lw=1.0, ls='--', label='flagged "probably exclude"')],
               loc='lower center', ncol=3, frameon=False, fontsize=6, bbox_to_anchor=(0.5, 0.0))
    for ext in ('png', 'pdf'): fig.savefig(os.path.join(OUT, 'Compare_B_events.' + ext), facecolor='white')
    plt.close(fig)


def fig_C(Rs, F):
    names = ordered(Rs); M = fl.compute_flags.metrics
    cols = [('dur_min', 'min', None), ('n_roi', 'ROIs', None), ('n_sig', 'signal-like', None), ('peak_r_face', 'r face', (0, 1)), ('peak_r_whisk', 'r whisk', (0, 1)), ('peak_r_jaw', 'r jaw', (0, 1)), ('peak_r_pupil', 'r pupil', (0, 1)),
            ('peak_r_loco', 'r ball', (0, 1)), ('face_range', 'face range', (0, 2.2)), ('r_med_sig', 'ROI-ROI r', (0, 1)), ('pc1', 'PC1', (0, 1)), ('frac_pos_face', '% ROIs + face', (0, 1)), ('ridge_r2', 'ridge R²', (0, 1)),
            ('z_square', 'z square', (-3, 6)), ('z_flash', 'z flash', (-3, 6)), ('z_loom_expand', 'z loom exp', (-3, 6)), ('z_loom_recede', 'z loom rec', (-3, 6)), ('z_bar', 'z bar', (-3, 6)),
            ('z_lick_bout', 'z lick bout', (-3, 14)), ('z_pump', 'z pump', (-3, 14))]
    fig = plt.figure(figsize=(W2, 195 * MM)); a = fig.add_axes([0.24, 0.05, 0.61, 0.80]); n = len(names)
    for i, nm in enumerate(names):
        for j, (k, lab, rng_) in enumerate(cols):
            v = M[nm].get(k, np.nan)
            if not np.isfinite(v): a.add_patch(plt.Rectangle((j, i), 1, 1, fc='#F5F5F5', ec='white', lw=0.5)); continue
            if rng_ is None: c = '#FFFFFF'; tc = INK
            else:
                u = np.clip((v - rng_[0]) / (rng_[1] - rng_[0]), 0, 1); c = plt.cm.Blues(0.08 + 0.85 * u); tc = 'white' if u > 0.6 else INK
            a.add_patch(plt.Rectangle((j, i), 1, 1, fc=c, ec='white', lw=0.5))
            a.text(j + 0.5, i + 0.5, ('%.0f' % v) if k in ('dur_min', 'n_roi', 'n_sig') else ('%.2f' % v if abs(v) < 10 else '%.1f' % v), ha='center', va='center', fontsize=5.2, color=tc)
    a.set_xlim(0, len(cols)); a.set_ylim(n, 0); a.set_xticks(np.arange(len(cols)) + 0.5); a.set_xticklabels([c[1] for c in cols], rotation=60, ha='left', fontsize=5.6); a.xaxis.tick_top()
    a.set_yticks(np.arange(n) + 0.5); a.set_yticklabels([short(nm) for nm in names], fontsize=5.8)
    for lab, nm in zip(a.get_yticklabels(), names): lab.set_color(CODEC_COL[Rs[nm]['meta']['codec']])
    for sp in a.spines.values(): sp.set_visible(False)
    a.tick_params(length=0)
    prev = None
    for i, nm in enumerate(names):
        g = Rs[nm]['meta']['group']
        if g != prev:
            a.axhline(i, color=INK, lw=0.9); g0 = i; prev = g
    for g in GROUPS:                         # group names, vertical, left of the recording labels
        ix = [i for i, nm in enumerate(names) if Rs[nm]['meta']['group'] == g]
        if ix: a.text(-0.345, (min(ix) + max(ix) + 1) / 2, g, transform=a.get_yaxis_transform(), rotation=90, ha='center', va='center', fontsize=6.4, fontweight='bold')
    for i, nm in enumerate(names):          # suggestion + flag codes
        sg = fl.suggest(F[nm]); c = {'exclude?': C_ALERT_, 'caveats': C_WARN_, 'ok': '#2E7D32'}[sg]
        a.text(len(cols) + 0.3, i + 0.5, sg, fontsize=5.6, color=c, fontweight='bold', va='center'); a.text(len(cols) + 2.6, i + 0.5, ', '.join(sorted({f['code'] for f in F[nm] if f['sev'] != 'INFO' and not f['code'].startswith('outlier')})[:2]), fontsize=4.4, color=MUTED, va='center')
    fig.text(0.02, 0.992, 'RB24 recordings: metrics per recording (blank = not available / not present; z = event amplitude vs shifted-onset null)', fontsize=6.5, fontweight='bold', va='top')
    for ext in ('png', 'pdf'): fig.savefig(os.path.join(OUT, 'Compare_C_table.' + ext), facecolor='white')
    plt.close(fig)


C_ALERT_ = '#B91C1C'; C_WARN_ = '#B45309'
GMARK = {'lick task (spout)': 'o', 'passive square (no spout)': 's', 'open-loop visual': '^'}


def fig_D(Rs, F):
    """what separates the recordings: date and behavioural range, NOT task tag or codec"""
    import datetime
    M = fl.compute_flags.metrics; names = ordered(Rs)
    dt = {n: datetime.date(2000 + int(n[11:13]), int(n[13:15]), int(n[15:17])) for n in names}      # AnimalRB24_YYMMDD_HHMM
    d0 = min(dt.values()); X = {n: (dt[n] - d0).days for n in names}
    fig, axs = plt.subplots(2, 3, figsize=(W2, 150 * MM), gridspec_kw=dict(hspace=0.5, wspace=0.34, left=0.075, right=0.985, top=0.90, bottom=0.10))
    spec = [(axs[0, 0], lambda n: X[n], 'date (days since %s)' % d0.strftime('%m-%d'), 'peak_r_face', 'peak r  axon mean vs face motion'),
            (axs[0, 1], lambda n: M[n]['face_range'], 'behavioural range: 5-95% span of log face motion', 'peak_r_face', 'peak r  axon mean vs face motion'),
            (axs[0, 2], lambda n: M[n]['face_range'], 'behavioural range: 5-95% span of log face motion', 'frac_pos_face', 'share of signal-like ROIs with significant + coupling'),
            (axs[1, 0], lambda n: X[n], 'date (days since %s)' % d0.strftime('%m-%d'), 'face_range', 'behavioural range (log face motion)'),
            (axs[1, 1], lambda n: X[n], 'date (days since %s)' % d0.strftime('%m-%d'), 'r_med_sig', 'median ROI-ROI r (signal-like)'),
            (axs[1, 2], lambda n: X[n], 'date (days since %s)' % d0.strftime('%m-%d'), 'sd_P', 'SD of the band-passed axon mean (dF/F)')]
    for k, (a, fx, xl, ky, yl) in enumerate(spec):
        for n in names:
            x, y = fx(n), M[n][ky]
            if not (np.isfinite(x) and np.isfinite(y)): continue
            excl = any(f['sev'] == 'EXCL' for f in F[n]); c = CODEC_COL[Rs[n]['meta']['codec']]
            a.plot(x, y, GMARK[Rs[n]['meta']['group']], ms=5.0, mfc='white' if excl else c, mec=c, mew=0.9)
            a.annotate(tag(n)[5:] if False else tag(n)[:4] + tag(n)[4:], (x, y), xytext=(3, 2), textcoords='offset points', fontsize=4.2, color=MUTED)
        a.set_xlabel(xl, fontsize=5.8); a.set_ylabel(yl, fontsize=5.6); a.tick_params(labelsize=5.5)
        if ky.startswith('peak_r') or ky == 'frac_pos_face': a.axhline(0, color=MUTED, lw=0.4)
        if k == 0: plabel(a, 'a', dx=-26, dy=4)
        if k == 1: plabel(a, 'b', dx=-22, dy=4)
        if k == 2: plabel(a, 'c', dx=-22, dy=4)
        if k == 3: plabel(a, 'd', dx=-26, dy=4)
    for a in (axs[0, 1], axs[0, 2]): a.axvline(1.0, color=MUTED, lw=0.5, ls='--')
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], marker=m_, color='w', mfc='#888888', mec='#888888', ms=5, label=g) for g, m_ in GMARK.items()] + [Line2D([], [], marker='o', color='w', mfc=CODEC_COL['mpeg4'], mec=CODEC_COL['mpeg4'], ms=5, label='MPEG-4'),
          Line2D([], [], marker='o', color='w', mfc=CODEC_COL['h264'], mec=CODEC_COL['h264'], ms=5, label='H.264'), Line2D([], [], marker='o', color='w', mfc='white', mec=MUTED, ms=5, label='hollow = flagged "probably exclude"')]
    fig.legend(handles=hs, loc='lower center', ncol=6, frameon=False, fontsize=5.8, bbox_to_anchor=(0.5, 0.0))
    fig.text(0.075, 0.975, 'What separates the RB24 recordings: date / behavioural range (one point per recording, label = date_time)', fontsize=7.5, fontweight='bold', va='top')
    for ext in ('png', 'pdf'): fig.savefig(os.path.join(OUT, 'Compare_D_date_and_range.' + ext), facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    Rs = load_all(); F = fl.compute_flags(Rs)
    fig_A(Rs, F); print('A'); fig_B(Rs, F); print('B'); fig_C(Rs, F); print('C'); fig_D(Rs, F); print('D')
