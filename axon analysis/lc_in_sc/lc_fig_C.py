"""Figure C: saccade-like eye movements and LC axon activity, behaviour-matched.   usage: python lc_fig_C.py   (reads cache/sacc_<session>.pkl from lc_saccade.py)"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lc_common import *
from matplotlib.gridspec import GridSpec
FL = fc.FLAG


def pooled_flag(n): return (not is_late(n)) and (n not in FL)


def sdot(ax, x, y, n, ms=4.2, color=INK, **kw):
    mk = MARK[animal(n)]
    if pooled_flag(n): return ax.plot(x, y, mk, mfc=color, mec='white', mew=0.3, ms=ms, zorder=3, **kw)
    return ax.plot(x, y, mk, mfc='white', mec=color, mew=0.8, ms=ms, zorder=3, **kw)


def load():
    out = {}
    for n in usable():
        f = os.path.join(CACHE, 'sacc_%s.pkl' % n)
        if os.path.exists(f):
            R = pickle.load(open(f, 'rb'))
            if R.get('error') is None and R.get('res'): out[n] = R
    return out


def eff(R, key):
    rr = R['res'].get(key); o = (rr or {}).get('obs')
    if not o or not np.isfinite(o.get('matched', np.nan)) or o.get('n_matched', 0) < 8: return None
    s = rr.get('stats', {}).get('matched', {}); nul = rr.get('null', {}).get('matched')
    return dict(m=o['matched'] / R['sd_P'], naive=o['naive'] / R['sd_P'], reg=o['reg'] / R['sd_P'], z=s.get('z', np.nan), p=s.get('p', np.nan), nm=o['n_matched'], n=o['n_focal'],
                lo=np.percentile(nul, 2.5) / R['sd_P'] if nul is not None and len(nul) > 20 else np.nan, hi=np.percentile(nul, 97.5) / R['sd_P'] if nul is not None and len(nul) > 20 else np.nan,
                sim_z=rr.get('stats_sim', {}).get('matched', {}).get('z', np.nan))


def main():
    D = load(); print('sessions', len(D))
    fig = plt.figure(figsize=(W2, 150 * MM)); gs = GridSpec(2, 13, figure=fig, left=0.06, right=0.99, top=0.93, bottom=0.095, hspace=0.55, wspace=2.6)
    # ---------------- a: 1630 triggered traces
    ex = 'AnimalRB24_261021_1630'; rr = D[ex]['res']['all_post']; tr = rr['traces']; tau = rr['tau']
    ax = fig.add_subplot(gs[0, 0:4]); plabel(ax, 'a')
    P = tr['P']; ax.plot(tau, P['focal'], color=C_SIG, lw=1.1, label='axon, saccade windows'); ax.plot(tau, P['ref'], color=MUTED, lw=1.0, label='axon, matched controls')
    ax.fill_between(tau, P['diff_mean'] * 0 + np.minimum(P['focal'], P['ref']), np.maximum(P['focal'], P['ref']), color=C_SIG, alpha=0.12, lw=0)
    ax.axvline(0, color=INK, lw=0.5, ls='--'); ax.set_xlabel('time from saccade onset (s)'); ax.set_ylabel('axon mean (dF/F, 30 s high-passed)'); ax.set_title('RB24 10-21 1630, %d saccades (%d matched)' % (rr['n_focal'], rr['n_matched']), loc='left', fontsize=6.5)
    ax.legend(frameon=False, fontsize=5, loc='upper left')
    ax2 = fig.add_subplot(gs[0, 4:6]); plabel(ax2, 'b')
    for b, col, lb in (('face', C_BEH['face'], 'face'), ('whisk', C_BEH['whisk'], 'whisking'), ('loco', C_BEH['ball'], 'ball')):
        if b in tr: ax2.plot(tau, tr[b]['focal'], color=col, lw=1.0, label=lb + ' saccade'); ax2.plot(tau, tr[b]['ref'], color=col, lw=0.8, ls=':')
    ax2.axvline(0, color=INK, lw=0.5, ls='--'); ax2.axhline(0, color=MUTED, lw=0.4); ax2.set_xlabel('time from saccade (s)'); ax2.set_ylabel('behaviour (z)'); ax2.set_title('Matched on:', loc='left', fontsize=6.5); ax2.legend(frameon=False, fontsize=4.6, loc='upper left')
    ax2.text(0.98, 0.03, 'dotted = controls', transform=ax2.transAxes, ha='right', fontsize=4.8, color=MUTED)
    # ---------------- c: per-session forest, all saccades, post window (SD units)
    ax = fig.add_subplot(gs[0, 7:10]); plabel(ax, 'c'); rows = []
    for n, R in D.items():
        e = eff(R, 'all_post')
        if e: rows.append((n, e))
    rows.sort(key=lambda r: (animal(r[0])[::-1], r[0]))
    for i, (n, e) in enumerate(rows):
        ax.plot([e['lo'], e['hi']], [i, i], '-', color=FAINT, lw=3.5, solid_capstyle='butt', zorder=1); sdot(ax, e['m'], i, n, color=C_SIG)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([n.replace('Animal', '')[:4] + ' ' + date_of(n)[2:] + ' ' + n[-4:] for n, _ in rows], fontsize=4.0); ax.invert_yaxis(); ax.axvline(0, color=MUTED, lw=0.5)
    ax.set_xlabel('matched effect, 0-1.6 s after onset (SD of axon mean)', fontsize=5.8); ax.set_title('All saccades', loc='left', fontsize=6.5); ax.text(0.98, 0.02, 'grey band = shift null 95%', transform=ax.transAxes, ha='right', fontsize=4.8, color=MUTED)
    h_all = hboot([e['m'] for n, e in rows if pooled_flag(n)], [n for n, e in rows if pooled_flag(n)]); print('ALL post pooled %.3f [%.3f, %.3f] (SD units) %d sessions, positive in %d' % (h_all['est'], h_all['lo'], h_all['hi'], h_all['n_sessions'], h_all['k_pos']))
    # ---------------- d: pre vs post
    ax = fig.add_subplot(gs[0, 10:13]); plabel(ax, 'd'); pp = []
    for n, R in D.items():
        a, b = eff(R, 'all_post'), eff(R, 'all_pre')
        if a and b: sdot(ax, b['m'], a['m'], n, color=C_SIG); pp.append((n, b['m'], a['m']))
    lim = max(0.05, max([abs(v) for _, x, y in pp for v in (x, y)] + [0.05])) * 1.1; ax.plot([-lim, lim], [-lim, lim], color=MUTED, lw=0.5, ls=':'); ax.axhline(0, color=MUTED, lw=0.4); ax.axvline(0, color=MUTED, lw=0.4)
    ax.set_xlabel('before the saccade (-1.6..0 s)'); ax.set_ylabel('after (0..1.6 s)'); ax.set_title('Pre vs post, matched', loc='left', fontsize=6.5); ax.text(0.03, 0.97, 'above line: locked to the saccade;\non line: a state around it', transform=ax.transAxes, va='top', fontsize=4.8, color=MUTED)
    pb = [(y - x) for n, x, y in pp if pooled_flag(n)]; hd = hboot(pb, [n for n, x, y in pp if pooled_flag(n)]); print('post - pre pooled %.3f [%.3f, %.3f] %d sessions' % (hd['est'], hd['lo'], hd['hi'], hd['n_sessions']))
    # ---------------- e: strata (post)
    ax = fig.add_subplot(gs[1, 0:5]); plabel(ax, 'e'); strata = [('all', 'all'), ('quiet', 'quiet\n(face, whisk\nbelow median)'), ('moving', 'moving'), ('small', 'small\nhalf'), ('large', 'large\nhalf'), ('dir_pos', 'azimuth\n+'), ('dir_neg', 'azimuth\n-')]
    pools = {}
    for j, (sk, lb) in enumerate(strata):
        vals = []
        for n, R in D.items():
            e = eff(R, sk + '_post')
            if e: sdot(ax, j + (hash(n) % 9 - 4) * 0.05, e['m'], n, color=C_SIG, ms=3.6); vals.append((n, e['m']))
        pv = [(n, v) for n, v in vals if pooled_flag(n)]
        if len(pv) >= 3:
            h = hboot([v for _, v in pv], [n for n, _ in pv], n_boot=4000); pools[sk] = h; ax.hlines(h['est'], j - 0.3, j + 0.3, color=INK, lw=1.3, zorder=4); ax.plot([j, j], [h['lo'], h['hi']], color=INK, lw=0.8, zorder=4)
            print('stratum %-8s pooled %.3f [%.3f, %.3f] sessions %d positive %d' % (sk, h['est'], h['lo'], h['hi'], h['n_sessions'], h['k_pos']))
    ax.axhline(0, color=MUTED, lw=0.4); ax.set_xticks(range(len(strata))); ax.set_xticklabels([s[1] for s in strata], fontsize=5); ax.set_ylabel('matched effect (SD of axon mean)'); ax.set_title('By saccade type (0-1.6 s)', loc='left', fontsize=6.5)
    ax.text(0.99, 0.97, 'black = pooled unflagged clean recordings, 95% bootstrap', transform=ax.transAxes, ha='right', va='top', fontsize=4.8, color=MUTED)
    # ---------------- f: raw vs reg vs matched
    ax = fig.add_subplot(gs[1, 5:8]); plabel(ax, 'f'); lab = [('naive', 'raw'), ('reg', 'regression'), ('m', 'matched')]
    for n, R in D.items():
        e = eff(R, 'all_post')
        if not e: continue
        xs = [0, 1, 2]; ys = [e['naive'], e['reg'], e['m']]; ax.plot(xs, ys, '-', color=FAINT if not pooled_flag(n) else '#B8C4D8', lw=0.6, zorder=1)
        for x, y in zip(xs, ys): sdot(ax, x, y, n, color=C_SIG, ms=3.4)
    ax.axhline(0, color=MUTED, lw=0.4); ax.set_xticks(range(3)); ax.set_xticklabels([l[1] for l in lab]); ax.set_ylabel('effect (SD of axon mean)'); ax.set_title('How much is behaviour?', loc='left', fontsize=6.5)
    # ---------------- g: robustness across matching variants (pooled unflagged clean recordings present in every variant shown)
    ax = fig.add_subplot(gs[1, 9:13]); plabel(ax, 'g')
    VARS = [('', 'post', 'default'), ('', 'pre', 'default, before'), ('pupilin_dyn', 'post', '+ pupil, dynamics'),
            ('shiftm', 'post', '+ brain shift'), ('shiftm', 'pre', '+ shift, before')]
    def load_var(vn):
        out = {}
        for n in D:
            f = os.path.join(CACHE, 'sacc%s_%s.pkl' % (('_' + vn) if vn else '', n))
            if os.path.exists(f):
                v = pickle.load(open(f, 'rb'))
                if v.get('error') is None and v.get('res'): out[n] = v
        return out
    cache_v = {vn: load_var(vn) for vn in sorted({v[0] for v in VARS})}
    base = [n for n in cache_v['shiftm'] if pooled_flag(n) and eff(cache_v['shiftm'][n], 'all_post') and eff(D[n], 'all_post')]
    print('robustness: %d clean unflagged recordings with the shift-matched variant' % len(base))
    for j, (vn, win, lab) in enumerate(VARS):
        vals = []
        for n in base:
            src = D[n] if vn == '' else cache_v[vn].get(n)
            e = eff(src, 'all_' + win) if src else None
            if e: vals.append((n, e['m'], e['nm'] / e['n']))
        if len(vals) < 3: continue
        for n, v, c in vals: ax.plot(v, j + np.random.default_rng(hash(n) % 1000).uniform(-0.18, 0.18), '.', color=FAINT, ms=3, zorder=1)
        h = hboot([v for _, v, _ in vals], [n for n, _, _ in vals], n_boot=4000)
        ax.plot([h['lo'], h['hi']], [j, j], color=C_SIG, lw=1.6, zorder=3); ax.plot(h['est'], j, 'o', color=C_SIG, mec='white', mew=0.4, ms=5, zorder=4)
        ax.text(1.0, j, '%.0f %% matched' % (100 * np.median([c for _, _, c in vals])), transform=ax.get_yaxis_transform(), fontsize=4.4, color=MUTED, va='center', ha='right')
        print('variant %-12s %-4s pooled %+.3f [%+.3f, %+.3f] SD, %d recordings, positive %d, median matched share %.2f' % (vn or 'default', win, h['est'], h['lo'], h['hi'], h['n_sessions'], h['k_pos'], np.median([c for _, _, c in vals])))
    ax.axvline(0, color=MUTED, lw=0.5); ax.set_yticks(range(len(VARS))); ax.set_yticklabels([v[2] for v in VARS], fontsize=4.8); ax.invert_yaxis(); ax.set_xlabel('matched effect (SD of axon mean), pooled'); ax.set_title('Does it survive stricter matching?', loc='left', fontsize=6.5)
    fig.text(0.09, 0.012, 'Filled = clean recordings up to 11-05, unflagged (pooled); hollow = 11-06 or later / flagged.  Circle RB24, square RB23, triangle RB22.  Saccade = eye displacement > 4 deg in 100 ms (detection-limited).  Matched = same face motion, whisking, ball, pupil state, no saccade / stimulus in the control window.', fontsize=5.2, color=MUTED, ha='left')
    savefig(fig, 'C_saccades')
    # table
    print('\nsession | n sacc | all post m(SD) z | pre m | quiet n / m | rate')
    for n, R in sorted(D.items()):
        a, b, q = eff(R, 'all_post'), eff(R, 'all_pre'), eff(R, 'quiet_post')
        print('%s | %d | %s | %s | %s | %.1f' % (short(n), R['n_sacc'], ('%+.2f z %.1f' % (a['m'], a['z'])) if a else '-', ('%+.2f' % b['m']) if b else '-', ('%d / %+.2f' % (R['strata_n'].get('quiet', 0), q['m'])) if q else '%d / -' % R['strata_n'].get('quiet', 0), R['rate_per_min']))


if __name__ == '__main__':
    main()
