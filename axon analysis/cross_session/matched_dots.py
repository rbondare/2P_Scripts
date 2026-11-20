"""Dot-and-histogram view of the behaviour-matched comparison (2026-11-19): does the axon carry anything beyond behaviour once the behaviour is matched?

usage: MB_XS=C:\\Users\\rbondarenko\\2P_cache\\xs_v2  python matched_dots.py   -> plots/matched_behaviour/M6_dots_visual, M7_dots_task, M8_effect_vs_null (pdf + png), matched_dots_windows.csv

Reads the pickles of matched_behaviour.py (cache/: matched pairs, null, behaviour-only benchmark) and re-computes the axon value of EVERY window with the same engine (Rec.table), so the individual
windows can be drawn as dots (no averaging).  Check: the mean of (event - matched controls) recomputed here must equal the stored estimate (asserted).

M6 / M7  per contrast, left = BEFORE matching (event windows vs ALL control windows of the session), right = AFTER matching (matched event windows vs their matched control windows).
         x = axon activity of a window (30 s high-passed best dF/F of the signal-like mean, mean over the response window) in SD of the control windows of that recording.
         One lane per recording: every dot is one window (blue = event, grey = control), ticks = lane means.  Top = histogram of all windows of the unflagged, testable recordings.
         If the axon only follows behaviour the blue and grey histograms overlap on the right (and not necessarily on the left).
M8       per contrast, dots = observed per-recording effect (open grey = naive, filled = matched), histogram on top = what a purely behaviour-driven axon would give for ONE recording
         (behaviour-only benchmark, black) and the shift null (grey), same SD units.
"""
import os, sys, csv, pickle, textwrap, numpy as np
os.environ.setdefault('MB_XS', r'C:\Users\rbondarenko\2P_cache\xs_v2')
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import matched_pool as mp
import matched_behaviour as mb
from fig_common import plt, W1, W2, C_SIG, INK, MUTED, FAINT, MARK, animal, short, is_flagged
DT = mb.DT; OUTD = mb.OUT
C_CTRL = '#8D97A8'; C_EV = C_SIG
rng = np.random.default_rng(11)

VISUAL_KEYS = [('flash', 'flash (0-2 s)'), ('loom_expand', 'expanding loom (0-4 s)'), ('loom_recede', 'receding loom (0-4 s)'), ('bar', 'moving bar (0.5-4 s)')]
TASK_KEYS = [('cue', 'square cue, spout + reward (0-3 s)'), ('cue_passive', 'square cue, no spout (0-3 s)'), ('rew_vs_spont', 'rewarded vs spontaneous lick bout (0-4 s)')]


def rebuild(res):
    """per session x contrast: windows of events and controls (bins + dF/F values), before and after matching"""
    out = {}; recs = {}
    for s in sorted(res):
        if not res[s].get('contrasts'): continue
        try: R = mb.Rec(s)
        except Exception as e: print('Rec failed', s, e); continue
        cons = {c['key']: c for c in mb.get_contrasts(R)}
        for key, st in res[s]['contrasts'].items():
            c = mp.get(res, s, key)
            if c is None or key not in cons: continue
            cc = cons[key]; F, y, ok = R.table(cc['spec']); nb = R.nb
            if cc['kind'] == 'vs_pool':
                fa = cc['focal'][(cc['focal'] >= 0) & (cc['focal'] < nb)]; fa = fa[ok[fa]]
            else:
                fa = cc['focal'][(cc['focal'] >= 0) & (cc['focal'] < nb)]; fa = fa[ok[fa]]
            pool = np.asarray(c['pool_bins']); fm = np.asarray(c['focal_bins']); refs = [np.asarray(r) for r in c['ref_bins']]
            pair = np.array([y[fm[i]] - np.mean(y[refs[i]]) for i in range(len(fm))])
            assert np.isclose(pair.mean(), c['obs']['matched'], atol=1e-4), (s, key, pair.mean(), c['obs']['matched'])
            assert np.isclose(y[fa].mean() - y[pool].mean(), c['obs']['naive'], atol=1e-4), (s, key, 'naive')
            sd = float(np.nanstd(y[pool]))
            out[(s, key)] = dict(sd=sd, ev_all=y[fa] / sd, ctrl_all=y[pool] / sd, ev_m=y[fm] / sd, ctrl_m=np.concatenate([y[r] for r in refs]) / sd, pair=pair / sd, nf=len(fa), nm=len(fm),
                                 testable=mp.testable(c), flagged=is_flagged(s), c=c)
    return out


def lane_panel(ax_h, ax_d, data, sessions, mode, xlim, bins):
    """histogram (top) + dot lanes (bottom) for one contrast and one mode ('before' | 'after')"""
    pe, pc = [], []
    n = len(sessions)
    for i, s in enumerate(sessions):
        d = data[s]
        ev, ct = (d['ev_all'], d['ctrl_all']) if mode == 'before' else (d['ev_m'], d['ctrl_m'])
        y = n - 1 - i; a = 1.0 if d['testable'] else 0.4
        cs = ct if len(ct) <= 300 else rng.choice(ct, 300, replace=False)
        ax_d.plot(cs, y + 0.12 + rng.uniform(-0.2, 0.2, len(cs)), '.', color=C_CTRL, ms=1.6, alpha=0.35 * a, mew=0, zorder=2)
        m = MARK[animal(s)]
        if d['flagged']: ax_d.plot(ev, y - 0.14 + rng.uniform(-0.14, 0.14, len(ev)), m, mfc='white', mec=C_EV, mew=0.5, ms=2.8, alpha=a, zorder=4)
        else: ax_d.plot(ev, y - 0.14 + rng.uniform(-0.14, 0.14, len(ev)), m, mfc=C_EV, mec='white', mew=0.15, ms=3.2, alpha=0.9 * a, zorder=4)
        ax_d.plot([np.mean(ct)] * 2, [y + 0.02, y + 0.42], color=C_CTRL, lw=1.4, zorder=3, alpha=a); ax_d.plot([np.mean(ev)] * 2, [y - 0.42, y - 0.02], color=C_EV, lw=1.4, zorder=5, alpha=a)
        ax_d.text(1.0, y, '%+.2f' % (np.mean(ev) - np.mean(ct)), transform=ax_d.get_yaxis_transform(), fontsize=5, color=MUTED if d['testable'] else '#C0392B', va='center', ha='left')
        if d['testable'] and not d['flagged']: pe.append(ev); pc.append(ct)
    ax_d.set_yticks(range(n)); ax_d.set_yticklabels([short(s) + '  %d/%d' % (data[s]['nm'], data[s]['nf']) for s in sessions[::-1]], fontsize=5)
    for t, s in zip(ax_d.get_yticklabels(), sessions[::-1]): t.set_color(MUTED if is_flagged(s) else INK)
    ax_d.set_ylim(-0.7, n - 0.3); ax_d.set_xlim(xlim); ax_d.axvline(0, color=FAINT, lw=0.6, zorder=0)
    for sp in ('left',): ax_d.spines[sp].set_visible(False)
    ax_d.tick_params(axis='y', length=0)
    if pe:
        e, c = np.concatenate(pe), np.concatenate(pc)
        ax_h.hist(c, bins=bins, density=True, histtype='stepfilled', color=C_CTRL, alpha=0.45, lw=0); ax_h.hist(c, bins=bins, density=True, histtype='step', color=C_CTRL, lw=0.8)
        ax_h.hist(e, bins=bins, density=True, histtype='stepfilled', color=C_EV, alpha=0.35, lw=0); ax_h.hist(e, bins=bins, density=True, histtype='step', color=C_EV, lw=0.9)
        ax_h.axvline(np.mean(c), color=C_CTRL, lw=1.0, ls=(0, (2, 1.5))); ax_h.axvline(np.mean(e), color=C_EV, lw=1.0, ls=(0, (2, 1.5)))
        stats = dict(diff=float(np.mean(e) - np.mean(c)), ne=len(e), nc=len(c))
    else: stats = None
    ax_h.set_xlim(xlim); ax_h.set_xticks([]); ax_h.set_yticks([]); ax_h.spines['left'].set_visible(False); ax_h.spines['bottom'].set_visible(False)
    return stats


def make_dots(data, keys, name, title, sessions_of, sub):
    rows = []
    for key, lab in keys:
        ss = [s for s in sessions_of(key) if (s, key) in data] if callable(sessions_of) else sessions_of
        rows.append((key, lab, ss))
    rows = [r for r in rows if r[2]]
    hr = []
    for key, lab, ss in rows: hr += [0.85, 0.9, max(1.2, 0.34 * len(ss)), 0.3]
    fig = plt.figure(figsize=(W2 * 1.05, 1.0 + 0.62 * sum(hr)))
    gs = fig.add_gridspec(4 * len(rows), 2, height_ratios=hr, hspace=0.05, wspace=0.52, left=0.2, right=0.93, top=0.915, bottom=0.075)
    allv = np.concatenate([np.concatenate([data[(s, key)]['ev_all'], data[(s, key)]['ctrl_all']]) for key, lab, ss in rows for s in ss])
    lo, hi = np.nanpercentile(allv, [0.5, 99.5]); xlim = (max(-3.2, np.floor(lo * 2) / 2), min(5.0, np.ceil(hi * 2) / 2)); bins = np.linspace(xlim[0], xlim[1], 36)
    for r, (key, lab, ss) in enumerate(rows):
        d = {s: data[(s, key)] for s in ss}
        for j, mode in enumerate(('before', 'after')):
            al = fig.add_subplot(gs[4 * r, j]); al.axis('off')
            ah = fig.add_subplot(gs[4 * r + 1, j]); ad = fig.add_subplot(gs[4 * r + 2, j])
            stt = lane_panel(ah, ad, d, ss, mode, xlim, bins)
            head = ('BEFORE matching: events vs ALL control windows' if mode == 'before' else 'AFTER matching: events vs behaviour-matched controls')
            al.text(0.0, 0.34, head, fontsize=6.2, color=INK, ha='left', va='bottom', transform=al.transAxes)
            if stt: al.text(0.0, 0.0, 'pooled event - control %+.2f SD  (%d event, %d control windows)' % (stt['diff'], stt['ne'], stt['nc']), fontsize=5.6, color=C_EV, ha='left', va='bottom', transform=al.transAxes)
            if j == 0: al.text(-0.58, 0.82, lab, transform=al.transAxes, fontsize=7.6, fontweight='bold', color=INK, ha='left', va='bottom')
            if r == len(rows) - 1: ad.set_xlabel('axon activity of the window (SD of the control windows)')
            else: ad.set_xlabel('')
    fig.text(0.02, 0.965, title, fontsize=9, fontweight='bold', color=INK); fig.text(0.02, 0.945, sub, fontsize=6, color=MUTED)
    fig.text(0.02, 0.008, 'Each dot = one window (blue = event, grey = control; o RB24, s RB23, ^ RB22; hollow = flagged recording, not in the histogram). Ticks = lane means; number at the right = lane mean difference (SD);\n'
             'lane label = matched / valid event windows. Histogram = unflagged recordings with >= 50% of the event windows matched and >= 10 pairs (others faded, red number).\n'
             'Window value = mean of the 30 s high-passed best dF/F of the signal-like ROIs over the response window.', fontsize=5.2, color=MUTED)
    for ext in ('pdf', 'png'): fig.savefig(os.path.join(OUTD, name + '.' + ext), facecolor='white')
    plt.close(fig); print('saved', name, flush=True)


def make_effect(data, res, keys_all, name):
    keys = [(k, l) for k, l in keys_all if any((s, k) in data for s in res)]
    fig, axs = plt.subplots(2 * len(keys), 1, figsize=(W2 * 0.95, 0.7 + 1.25 * len(keys)), gridspec_kw=dict(height_ratios=[0.8, 0.8] * len(keys), hspace=0.05, left=0.3, right=0.96, top=0.93, bottom=0.07))
    xlim = (-1.6, 2.2); bins = np.linspace(*xlim, 55)
    for r, (key, lab) in enumerate(keys):
        ah, ad = axs[2 * r], axs[2 * r + 1]
        ss = [s for s in sorted(res) if (s, key) in data]
        nul, ben = [], []
        for s in ss:
            d = data[(s, key)]; c = d['c']
            if not d['testable'] or d['flagged']: continue
            nul.append(c['null']['matched'] / d['sd']);
            if 'bench' in c: ben.append(c['bench']['matched'] / d['sd'])
        if nul: ah.hist(np.concatenate(nul), bins=bins, density=True, histtype='stepfilled', color=C_CTRL, alpha=0.45, lw=0)
        if ben: ah.hist(np.concatenate(ben), bins=bins, density=True, histtype='step', color='#111111', lw=0.9)
        ah.axvline(0, color=FAINT, lw=0.6); ah.set_xlim(xlim); ah.set_xticks([]); ah.set_yticks([]); ah.spines['left'].set_visible(False); ah.spines['bottom'].set_visible(False)
        ah.text(-0.01, 0.5, chr(10).join(textwrap.wrap(lab, 26)), transform=ah.transAxes, ha='right', va='center', fontsize=6.4, fontweight='bold', color=INK)
        if r == 0:
            ah.text(0.995, 0.97, 'grey = shift null (one recording), black = behaviour-only benchmark', transform=ah.transAxes, ha='right', va='top', fontsize=5.2, color=MUTED)
        n = len(ss)
        for i, s in enumerate(ss):
            d = data[(s, key)]; c = d['c']; y = n - 1 - i; a = 1.0 if d['testable'] else 0.4
            ad.plot(c['obs']['naive'] / d['sd'], y, 'o', mfc='white', mec=C_CTRL, mew=0.8, ms=3.4, alpha=a, zorder=3)
            ad.plot([np.mean(c['pair_d']) / d['sd']] * 1, y, MARK[animal(s)], mfc=C_EV if not d['flagged'] else 'white', mec='white' if not d['flagged'] else C_EV, mew=0.3 if not d['flagged'] else 0.9, ms=4.4, alpha=a, zorder=4)
            ad.plot([c['obs']['naive'] / d['sd'], c['obs']['matched'] / d['sd']], [y, y], color=FAINT, lw=0.8, zorder=1)
            st = c.get('stats', {}).get('matched', {});
            ad.text(1.0, y, 'p %s' % ('%.2f' % st['p'] if st else '-'), transform=ad.get_yaxis_transform(), fontsize=4.8, color=MUTED, va='center', ha='left')
        ad.set_yticks(range(n)); ad.set_yticklabels([short(s) for s in ss[::-1]], fontsize=5)
        for t, s in zip(ad.get_yticklabels(), ss[::-1]): t.set_color(MUTED if is_flagged(s) else INK)
        ad.set_ylim(-0.7, n - 0.3); ad.set_xlim(xlim); ad.axvline(0, color=FAINT, lw=0.6, zorder=0); ad.spines['left'].set_visible(False); ad.tick_params(axis='y', length=0)
        if r < len(keys) - 1: ad.set_xticklabels([])
        else: ad.set_xlabel('event minus control (SD of the control windows of that recording)')
    fig.text(0.02, 0.965, 'How far is each recording from what behaviour alone would give?', fontsize=9, fontweight='bold', color=INK)
    fig.text(0.02, 0.945, 'open grey circle = naive (event - all controls), filled = matched (event - behaviour-matched controls); line joins them; p = shift-null p-value of the matched estimate', fontsize=5.8, color=MUTED)
    for ext in ('pdf', 'png'): fig.savefig(os.path.join(OUTD, name + '.' + ext), facecolor='white')
    plt.close(fig); print('saved', name, flush=True)


def main():
    res = mp.load(); cache = os.path.join(OUTD, 'dots_data.pkl')
    data = rebuild(res); pickle.dump({k: {kk: vv for kk, vv in v.items() if kk != 'c'} for k, v in data.items()}, open(cache, 'wb'))
    # task passive cue = the 'cue' contrast of the sessions without a spout
    for (s, key), d in list(data.items()):
        if key == 'cue' and s in mp.PASSIVE: data[(s, 'cue_passive')] = d; del data[(s, 'cue')]
    with open(os.path.join(OUTD, 'matched_dots_windows.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['session', 'contrast', 'role', 'value_SD_of_controls'])
        for (s, key), d in sorted(data.items()):
            for role, v in (('event_all', d['ev_all']), ('control_all', d['ctrl_all']), ('event_matched', d['ev_m']), ('control_matched', d['ctrl_m'])):
                for x in v: w.writerow([s, key, role, round(float(x), 4)])
    vis = lambda key: sorted(s for s in res if (s, key) in data)
    make_dots(data, VISUAL_KEYS, 'M6_dots_visual', 'Visual stimuli: axon activity of every window, before and after behaviour matching', vis, 'one panel per contrast; the histogram compares the event windows with the control windows')
    make_dots(data, TASK_KEYS, 'M7_dots_task', 'Square cue and lick bouts: axon activity of every window, before and after behaviour matching', vis, 'cue = 0-3 s after square onset; the lick contrast compares rewarded with spontaneous bouts (controls = spontaneous bouts)')
    make_effect(data, res, VISUAL_KEYS + TASK_KEYS, 'M8_effect_vs_null')


if __name__ == '__main__':
    main()
