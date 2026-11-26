"""Figures S1-S4 and the summary table of the saccade analyses (needs sv_run.py).   usage: python sv_figs.py
Per animal = equal-weight mean over that animal's recordings; chance = the same mean computed on circularly shifted saccade times (2.5-97.5 percentile, point by point)."""
import sys, os, csv, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sv_common import *
from sv_run import MIN_EVENTS

C_A, C_B, C_CH = C_SIG, C_NOISE, '#9CA3AF'
R = {n: pickle.load(open(os.path.join(CDIR, n + '.pkl'), 'rb')) for n in valid_recordings()}
tau = next(iter(R.values()))['tau']
IB = (tau >= -1.0 - 1e-6) & (tau <= -0.2 + 1e-6); IA = (tau >= 0.2 - 1e-6) & (tau <= 1.4 + 1e-6)
MEAS = ('before', 'after', 'change')
ROWS = []


def meas(y):
    """before (-1..-0.2 s), after (+0.2..+1.4 s), change = after - before; works on one trace or a stack of traces"""
    b = np.nanmean(y[..., IB], -1); a = np.nanmean(y[..., IA], -1)
    return dict(before=b, after=a, change=a - b)


def recs(animal, groups=None):
    """recordings of an animal that have at least MIN_EVENTS saccades in every one of the groups"""
    out = [n for n, o in R.items() if o['animal'] == animal]
    if groups: out = [n for n in out if all(o_n >= MIN_EVENTS for o_n in (R[n]['groups'][g]['n'] for g in groups))]
    return sorted(out)


def animal_group(names, g):
    obs = np.stack([R[n]['groups'][g]['obs'] for n in names]); nul = np.stack([R[n]['groups'][g]['null'] for n in names])
    return np.nanmean(obs, 0), np.nanmean(nul, 0), obs, int(sum(R[n]['groups'][g]['n'] for n in names))


def pval(obs, nul):
    nul = nul[np.isfinite(nul)]
    if len(nul) < 50 or not np.isfinite(obs): return np.nan
    m = nul.mean(); return float((1 + (np.abs(nul - m) >= abs(obs - m)).sum()) / (1 + len(nul)))


def add_row(analysis, quantity, animal, nrec, nev, obs, nul=None, npos=None, extra=None):
    mo = meas(obs); mn = meas(nul) if nul is not None else None
    for m in MEAS:
        row = dict(analysis=analysis, quantity=quantity, animal=animal, measure=m, n_recordings=nrec, n_saccades=nev, value=round(float(mo[m]), 4))
        if mn is not None:
            row.update(chance_mean=round(float(np.nanmean(mn[m])), 4), chance_lo=round(float(np.nanpercentile(mn[m], 2.5)), 4), chance_hi=round(float(np.nanpercentile(mn[m], 97.5)), 4), p=round(pval(mo[m], mn[m]), 4))
        if npos is not None: row['recordings_positive'] = npos[m]
        ROWS.append(row)


def positives(per_rec, ref=None):
    mp = meas(per_rec); mr = meas(ref) if ref is not None else None
    return {m: '%d of %d' % (int(np.sum((mp[m] - (mr[m] if mr is not None else 0)) > 0)), len(per_rec)) for m in MEAS}


def frame(ax):
    ax.axvline(0, color=INK, lw=0.5, ls='--'); ax.axhline(0, color=MUTED, lw=0.4); ax.set_xlim(tau[0], tau[-1]); ax.set_xticks([-2, 0, 2, 4])


def chance_band(ax, nul, label=None, color=C_CH):
    ax.fill_between(tau, np.nanpercentile(nul, 2.5, 0), np.nanpercentile(nul, 97.5, 0), color=color, alpha=0.28, lw=0, label=label)


def empty(ax, text):
    ax.text(0.5, 0.5, text, transform=ax.transAxes, ha='center', va='center', color=MUTED, fontsize=6); ax.set_axis_off()


def grid(nrows, height_mm, title, foot, sharey_rows=True):
    fig, axs = plt.subplots(nrows, 3, figsize=(W2, height_mm * MM), squeeze=False, sharey='row' if sharey_rows else False)
    top = 1 - 13.0 / height_mm; bottom = (24.0 if foot.count('\n') >= 3 else 17.0) / height_mm
    fig.subplots_adjust(left=0.085, right=0.985, top=top, bottom=bottom, hspace=0.5, wspace=0.12)
    fig.text(0.085, 1 - 4.0 / height_mm, title, fontsize=7.5, weight='bold', color=INK)
    fig.text(0.085, 3.0 / height_mm, foot, fontsize=5.2, color=MUTED, linespacing=1.4)
    return fig, axs


def row_title(ax, text): ax.annotate(text, xy=(0, 1), xycoords='axes fraction', xytext=(0, 9), textcoords='offset points', fontsize=6.5, color=INK, va='bottom', annotation_clip=False)
def col_title(ax, animal, names, extra=''): ax.set_title('%s  (%d recording%s%s)' % (animal, len(names), '' if len(names) == 1 else 's', extra), fontsize=6.3, loc='left', fontweight='normal')


def save(fig, name):
    for ext in ('png', 'pdf'): fig.savefig(os.path.join(OUTDIR, name + '.' + ext), facecolor='white', dpi=220)
    plt.close(fig); print('saved', name)


# ================================================================================================ S1  all saccades
def fig1():
    fig, axs = grid(2, 105, '1. LC-axon activity at saccade onset, per animal', 'Axon = mean of the signal-like axon ROIs, 30 s high-passed, in SD of each recording. Saccades near stimuli excluded. Grey band: 95 % of the same average on circularly shifted\nsaccade times (chance, point by point). Thin blue lines: single recordings. Behaviour traces: z units, same saccades.')
    for j, a in enumerate(ANIMALS):
        names = recs(a); obs, nul, per, nev = animal_group(names, 'all')
        ax = axs[0, j]; chance_band(ax, nul, 'chance')
        if len(names) > 1:
            for y in per: ax.plot(tau, y, color=C_A, lw=0.4, alpha=0.35)
        ax.plot(tau, obs, color=C_A, lw=1.6, label='at saccades'); frame(ax); col_title(ax, a, names, ', %d saccades' % nev)
        add_row('1 all saccades', 'axon', a, len(names), nev, obs, nul, positives(per))
        _, nul2, per2, nev2 = animal_group(names, 'all')
        o2 = np.nanmean([R[n]['groups']['all_incl_stim']['obs'] for n in names], 0); n2 = np.nanmean([R[n]['groups']['all_incl_stim']['null'] for n in names], 0)
        add_row('1 all saccades', 'axon, saccades near stimuli included', a, len(names), int(sum(R[n]['groups']['all_incl_stim']['n'] for n in names)), o2, n2)
        ax = axs[1, j]
        for b, col, lab in (('face', C_BEH['face'], 'face motion'), ('whisk', C_BEH['whisk'], 'whisking'), ('pupil', C_BEH['pupil'], 'pupil'), ('body_all', '#8C6D31', 'body movement (video)')):
            ax.plot(tau, np.nanmean([R[n]['groups']['all']['beh'][b] for n in names], 0), color=col, lw=0.9, label=lab)
        frame(ax); ax.set_xlabel('time from saccade onset (s)')
    axs[0, 0].set_ylabel('axon (SD)'); axs[1, 0].set_ylabel('behaviour (z)'); axs[0, 0].legend(frameon=False, loc='upper left', fontsize=5.3); axs[1, 0].legend(frameon=False, loc='upper left', fontsize=5.0, ncol=1)
    row_title(axs[0, 0], 'Axons'); row_title(axs[1, 0], 'What the animal does at the same time')
    save(fig, 'S1_saccade_average_per_animal')


# ================================================================================================ S2a / S2b / S3  split by state
def split_figure(fname, title, foot, ga, gb, laba, labb, analysis, beh, beh_label, beh_title):
    fig, axs = grid(4, 200, title, foot)
    for j, a in enumerate(ANIMALS):
        names = recs(a, (ga, gb))
        if not names:
            tot = {g: int(sum(R[n]['groups'][g]['n'] for n in recs(a))) for g in (ga, gb)}
            empty(axs[0, j], '%s: not enough saccades\n%s: %d\n%s: %d' % (a, laba, tot[ga], labb, tot[gb]))
            for r in (1, 2, 3): empty(axs[r, j], '')
            continue
        ax, ax2, ax3, ax4 = axs[:, j]
        contrib, nulc = {}, {}
        for g, col, lab in ((ga, C_A, laba), (gb, C_B, labb)):
            obs, nul, per, nev = animal_group(names, g); ref = np.nanmean(nul, 0)
            ax.plot(tau, obs, color=col, lw=1.4, label='saccade, %s' % lab); ax.plot(tau, ref, color=col, lw=0.9, ls=(0, (2, 1.5)), label='no regard to saccades, %s' % lab)
            contrib[g], nulc[g] = obs - ref, nul - ref
            chance_band(ax2, nulc[g], color=col); ax2.plot(tau, contrib[g], color=col, lw=1.4, label=lab)
            add_row(analysis, 'axon at saccades, %s' % lab, a, len(names), nev, obs, nul)
            add_row(analysis, 'saccade part (minus same-state moments), %s' % lab, a, len(names), nev, contrib[g], nulc[g], positives(per, np.stack([np.nanmean(R[n]['groups'][g]['null'], 0) for n in names])))
            y = np.nanmean([R[n]['groups'][g]['beh'][beh] for n in names], 0)
            ax3.plot(tau, y - (np.nanmean(y[IB]) if beh == 'diam' else 0), color=col, lw=1.4, label=lab)
        nev = [int(sum(R[n]['groups'][g]['n'] for n in names)) for g in (ga, gb)]
        add_row(analysis, 'difference of the saccade part: %s minus %s' % (laba, labb), a, len(names), sum(nev), contrib[ga] - contrib[gb], nulc[ga] - nulc[gb])
        # fully matched: saccades of each state against moments with the same behaviour time course
        mn = [n for n in recs(a) if R[n]['match'].get('full') and all(R[n]['match']['full']['by_group'][g]['n'] >= MIN_EVENTS for g in (ga, gb))]
        if not mn:
            empty(ax4, 'too few matched saccades')
        else:
            md, mnul = {}, {}
            for g, col, lab in ((ga, C_A, laba), (gb, C_B, labb)):
                o = np.stack([R[n]['match']['full']['by_group'][g]['obs'] for n in mn]); nl = np.nanmean([R[n]['match']['full']['by_group'][g]['null'] for n in mn], 0)
                md[g], mnul[g] = np.nanmean(o, 0), nl
                chance_band(ax4, nl, color=col); ax4.plot(tau, md[g], color=col, lw=1.4, label=lab); ax4.plot(tau, np.nanmean(nl, 0), color=col, lw=0.7, ls=':')
                n_p = int(sum(R[n]['match']['full']['by_group'][g]['n'] for n in mn))
                add_row(analysis, 'FULLY MATCHED saccade minus matched moment, %s' % lab, a, len(mn), n_p, md[g], mnul[g], positives(o, np.stack([np.nanmean(R[n]['match']['full']['by_group'][g]['null'], 0) for n in mn])))
            add_row(analysis, 'FULLY MATCHED difference: %s minus %s' % (laba, labb), a, len(mn), 0, md[ga] - md[gb], mnul[ga] - mnul[gb])
            frame(ax4); ax4.text(0.98, 0.96, '%d rec.' % len(mn), transform=ax4.transAxes, ha='right', va='top', fontsize=5, color=MUTED); ax4.set_xlabel('time from saccade onset (s)')
        for x in (ax, ax2, ax3): frame(x)
        col_title(ax, a, names, ', %d / %d saccades' % tuple(nev))
    for r, lab, t in ((0, 'axon (SD)', 'Axons'), (1, 'saccade part (SD)', 'What the saccade adds over moments in the same state'), (2, beh_label, beh_title),
                      (3, 'difference (SD)', 'Fully matched behaviour: saccade minus matched moment (shaded: chance; dotted: its centre)')):
        axs[r, 0].set_ylabel(lab); row_title(axs[r, 0], t)
    lo, hi = axs[0, 0].get_ylim(); axs[0, 0].set_ylim(lo, hi + 0.45 * (hi - lo))
    axs[0, 0].legend(frameon=False, loc='upper left', fontsize=4.6, ncol=2)
    save(fig, fname)


def fig2():
    note = 'Solid: axon activity around saccades. Dashed: all moments in the same state, with or without a saccade. "Saccade part" = solid minus dashed; shaded = 95 % chance range.\n'
    split_figure('S2a_saccade_whisking_on_off', '2a. Saccades while whisking vs while not whisking', note +
                 'Whisking: classed on in >= 80 %% of -0.4..+0.4 s; not whisking: <= 20 %%. Only recordings with at least %d saccades in both states (saccades rarely occur without whisking).' % MIN_EVENTS,
                 'whisk_on', 'whisk_off', 'whisking', 'not whisking', '2a whisking on/off', 'whisk', 'whisker index (z)', 'Whisking around these saccades')
    split_figure('S2b_saccade_whisking_thirds', '2b. Saccades in the most- vs least-whisking third', note +
                 'Relative split within each recording (continuous whisker index, -0.4..+0.4 s), so every animal can be compared. RB23: its whisker index is not reliable.',
                 'whisk_high', 'whisk_low', 'most-whisking third', 'least-whisking third', '2b whisking thirds', 'whisk', 'whisker index (z)', 'Whisking around these saccades')


def fig3():
    split_figure('S3_saccade_pupil', '3. Saccades with pupil dilation vs with a steady pupil',
                 'Dilating: diameter at +1..+2 s minus -1..-0.2 s above +0.5 SD of that difference over the recording; same: within +-0.5 SD (constricting saccades are in the table only).\n'
                 'Dashed: all moments classed the same way, with or without a saccade. "Saccade part" = solid minus dashed; shaded = 95 % chance range.',
                 'pupil_dil', 'pupil_same', 'pupil dilating', 'pupil same', '3 pupil', 'diam', '% of median diameter', 'Pupil diameter, relative to -1..-0.2 s (check of the split)')
    for a in ANIMALS:
        names = recs(a, ('pupil_dil', 'pupil_same'))
        if names:
            obs, nul, _, nev = animal_group(names, 'pupil_con'); add_row('3 pupil', 'axon at saccades, pupil constricting', a, len(names), nev, obs, nul)


# ================================================================================================ S4  fully matched
def mrecs(animal, key=None):
    out = [n for n in recs(animal) if R[n]['match'].get('full') is not None]
    return [n for n in out if key is None or key in R[n]['match']['full']]


def fig4():
    fig, axs = grid(6, 262, '4. Saccades vs moments without a saccade that have the same behaviour',
                    'Matched on face motion, whisking, pupil, body-video motion (whole frame, chest, ear, ball surface), brain shift and, where usable, ball speed,\n'
                    'in three windows from -1.4 to +1.6 s (pupil also +1.8..+2.6 s). Grey band: 95 % of the same difference with circularly shifted saccade times.\n'
                    'Dashed black: what an axon that only follows behaviour would give with the same pairs. Dotted blue: leftover behaviour difference removed.\n'
                    'Bottom row: the same matching applied to movement starts that have no saccade; the matched difference should stay near zero.')
    for j, a in enumerate(ANIMALS):
        names = mrecs(a); g = lambda k, mode='full': np.stack([R[n]['match'][mode][k] for n in names])
        nev = int(sum(R[n]['match']['full']['n'] for n in names)); ntot = int(sum(R[n]['match']['full']['n_focal'] for n in names))
        ax = axs[0, j]; ax.plot(tau, np.nanmean(g('focal'), 0), color=C_A, lw=1.4, label='saccade'); ax.plot(tau, np.nanmean(g('ref'), 0), color=C_CH, lw=1.4, label='matched moment, no saccade'); frame(ax)
        col_title(ax, a, names, ', %d of %d matched' % (nev, ntot))
        ax = axs[1, j]; obs = np.nanmean(g('obs'), 0); nul = np.nanmean(g('null'), 0); chance_band(ax, nul, 'chance')
        if len(names) > 1:
            for y in g('obs'): ax.plot(tau, y, color=C_A, lw=0.4, alpha=0.35)
        ax.plot(tau, obs, color=C_A, lw=1.6, label='difference'); ax.plot(tau, np.nanmean(g('adj'), 0), color=C_A, lw=0.9, ls=':', label='leftover behaviour removed')
        ax.plot(tau, np.nanmean(g('behonly'), 0), color=INK, lw=0.8, ls=(0, (3, 1.5)), label='behaviour-only axon'); frame(ax)
        ax.plot(tau, np.nanmean(nul, 0), color=MUTED, lw=0.7, ls=':', label='centre of chance')
        add_row('4 fully matched', 'saccade minus matched moment', a, len(names), nev, obs, nul, positives(g('obs'), np.nanmean(g('null'), 1)))
        add_row('4 fully matched', 'same, leftover behaviour difference removed', a, len(names), nev, np.nanmean(g('adj'), 0), npos=None)
        add_row('4 fully matched', 'expected from behaviour alone (same pairs)', a, len(names), nev, np.nanmean(g('behonly'), 0))
        pp = [n for n in names if R[n]['match'].get('pre_pupil') is not None]
        add_row('4 fully matched', 'pupil matched only before the saccade', a, len(pp), int(sum(R[n]['match']['pre_pupil']['n'] for n in pp)), np.nanmean([R[n]['match']['pre_pupil']['obs'] for n in pp], 0),
                np.nanmean([R[n]['match']['pre_pupil']['null'] for n in pp], 0),
                positives(np.stack([R[n]['match']['pre_pupil']['obs'] for n in pp]), np.stack([np.nanmean(R[n]['match']['pre_pupil']['null'], 0) for n in pp])))
        for r, b in ((2, 'body_all'), (3, 'whisk'), (4, 'pupil')):
            ax = axs[r, j]
            ax.plot(tau, np.nanmean([R[n]['match']['full']['beh'][b][2] for n in names], 0), color=C_A, lw=0.7, alpha=0.45, label='all saccades')
            ax.plot(tau, np.nanmean([R[n]['match']['full']['beh'][b][0] for n in names], 0), color=C_A, lw=1.4, label='matched saccades')
            ax.plot(tau, np.nanmean([R[n]['match']['full']['beh'][b][1] for n in names], 0), color=INK, lw=0.9, ls=(0, (2, 1.5)), label='their matched moments'); frame(ax)
        ax = axs[5, j]; bn = mrecs(a, 'burst')
        if not bn: empty(ax, 'too few movement starts'); continue
        gb = lambda k: np.stack([R[n]['match']['full']['burst'][k] for n in bn])
        nb_ = int(sum(R[n]['match']['full']['burst']['n'] for n in bn))
        ax.plot(tau, np.nanmean(gb('unmatched'), 0), color=C_CH, lw=1.2, label='movement start, plain average'); ax.plot(tau, np.nanmean(gb('obs'), 0), color=C_B, lw=1.4, label='after matching')
        frame(ax); ax.text(0.98, 0.96, '%d starts, %d rec.' % (nb_, len(bn)), transform=ax.transAxes, ha='right', va='top', fontsize=5, color=MUTED); ax.set_xlabel('time from onset (s)')
        add_row('4 check: movement starts without a saccade', 'plain average', a, len(bn), nb_, np.nanmean(gb('unmatched'), 0))
        add_row('4 check: movement starts without a saccade', 'after matching', a, len(bn), nb_, np.nanmean(gb('obs'), 0), npos=positives(gb('obs')))
    for r, lab, title in ((0, 'axon (SD)', 'Axons'), (1, 'difference (SD)', 'Saccade minus matched moment'), (2, 'z', 'Check: body movement (video)'), (3, 'z', 'Check: whisking'), (4, 'z', 'Check: pupil'), (5, 'axon (SD)', 'Check: movement starts WITHOUT a saccade')):
        axs[r, 0].set_ylabel(lab); row_title(axs[r, 0], title)
    for r in (0, 1, 2, 5): axs[r, 0].legend(frameon=False, loc='upper left', fontsize=4.6)
    save(fig, 'S4_saccade_fully_matched')


def main():
    fig1(); fig2(); fig3(); fig4()
    keys = ['analysis', 'quantity', 'animal', 'measure', 'n_recordings', 'n_saccades', 'value', 'chance_mean', 'chance_lo', 'chance_hi', 'p', 'recordings_positive']
    with open(os.path.join(OUTDIR, 'saccade_valid_summary.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, keys); w.writeheader(); w.writerows(ROWS)
    last = None
    for r in ROWS:
        h = (r['analysis'], r['quantity'])
        if h != last: print('\n[%s] %s' % h); last = h
        print('   %s %-7s %+.3f %s%s  (%d rec, %d sacc)' % (r['animal'], r['measure'], r['value'], '' if 'p' not in r else '[chance %+.3f..%+.3f, p %.4f]' % (r['chance_lo'], r['chance_hi'], r['p']),
              '' if 'recordings_positive' not in r else '  above chance (or 0) ' + r['recordings_positive'], r['n_recordings'], r['n_saccades']))
    # balance and per-recording facts
    sb = np.concatenate([np.abs(o['match']['full']['smd_before']) for o in R.values() if o['match'].get('full')]); sa = np.concatenate([np.abs(o['match']['full']['smd_after']) for o in R.values() if o['match'].get('full')])
    print('\nmatching balance over all features and recordings: |difference| in SD before %.3f (95th pct %.3f) -> after %.3f (95th pct %.3f)' % (sb.mean(), np.percentile(sb, 95), sa.mean(), np.percentile(sa, 95)))
    for n, o in R.items():
        m = o['match'].get('full'); print('  %-24s ROIs %3d | saccades %4d | matched %s | held-out R2 %s' % (n, o['n_sig'], o['n_sacc'], '-' if m is None else '%d/%d' % (m['n'], m['n_focal']), '-' if m is None else '%.2f' % m['r2']))
    print('per recording, matched difference (before / after / change):')
    for n, o in R.items():
        m = o['match'].get('full')
        if m: x = meas(m['obs']); y = meas(o['groups']['all']['obs']); print('  %-24s raw %+.3f %+.3f %+.3f | matched %+.3f %+.3f %+.3f' % (n, y['before'], y['after'], y['change'], x['before'], x['after'], x['change']))


if __name__ == '__main__':
    main()
