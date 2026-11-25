"""One figure from the shift_null.py cache: signal-like and rejected ROIs against the circular-shift chance level, face / whisking / pupil / ball.

usage: python fig_shift_null.py   -> plots/shift_null/shift_null.png / .pdf, shift_null_pooled.csv
Pooled values = mean over animals of the per-animal mean over recordings (same convention as the summary figures); CI = hierarchical bootstrap (fig_common.hboot).
"""
import os, csv, pickle
import numpy as np
import shift_null as sn
from fig_common import plt, MM, W2, C_SIG, C_REJ, INK, MUTED, FAINT, hboot, animal, short

LAB = dict(face='face motion', whisk='whisking', pupil='pupil area (1.2 s later)', loco='ball speed')
C_BAND = '#D5D8DD'
CENTRES = (sn.BINS[:-1] + sn.BINS[1:]) / 2
CENTRES2 = CENTRES.reshape(-1, 2).mean(1)                   # panel a is drawn with 0.05 wide bins (pairs of the stored 0.025 ones)


def load():
    recs = sn.recordings()
    R = {r['name']: pickle.load(open(os.path.join(sn.CACHE, r['name'] + '.pkl'), 'rb')) for r in recs}
    order = sorted(recs, key=lambda r: r['name'])
    return order, R


def have(order, R, b, test=lambda d: True):
    return [r['name'] for r in order if 'skip' not in R[r['name']]['beh'][b] and test(R[r['name']]['beh'][b])]


def pooled(vals, names):
    return hboot(vals, names) if names else dict(est=np.nan, lo=np.nan, hi=np.nan, n_sessions=0, n_animals=0, per_animal={})


def by_animal_mean(arrs, names):
    an = np.array([animal(n) for n in names])
    return np.mean([np.mean([a for a, x in zip(arrs, an) if x == u], axis=0) for u in sorted(set(an))], axis=0)


def summary(order, R):
    rows = []
    caveat = {r['name']: r['caveat'] for r in order}
    for b in sn.BEHS:
        for set_name, keep in (('all usable', lambda n: True), ('no behaviour caveat', lambda n: not caveat[n])):
            D = {n: R[n]['beh'][b] for n in have(order, R, b) if keep(n)}
            row = dict(behaviour=b, recordings_set=set_name, n_recordings=len(D), n_animals=len({animal(n) for n in D}))
            st = lambda n, g: D[n]['stats'].get(g)
            both = [n for n in D if st(n, 'sig') and st(n, 'rej')]
            for key, f in (('sig_median_r', lambda n: st(n, 'sig')['med']), ('rej_median_r', lambda n: st(n, 'rej')['med']),
                           ('sig_minus_rej', lambda n: st(n, 'sig')['med'] - st(n, 'rej')['med']),
                           ('sig_mean_trace_r', lambda n: D[n]['pop']['sig']['r']), ('rej_mean_trace_r', lambda n: D[n]['pop']['rej']['r'])):
                p = pooled([f(n) for n in both], both); row[key] = p['est']; row[key + '_lo'] = p['lo']; row[key + '_hi'] = p['hi']
            sig = [n for n in D if st(n, 'sig')]
            row['k_sig_above_chance'] = sum(st(n, 'sig')['med'] > st(n, 'sig')['null_hi'] for n in sig); row['k_sig'] = len(sig)
            row['k_sig_below_chance'] = sum(st(n, 'sig')['med'] < st(n, 'sig')['null_lo'] for n in sig)
            rej = [n for n in D if st(n, 'rej')]
            row['k_rej_outside_chance'] = sum(not st(n, 'rej')['null_lo'] <= st(n, 'rej')['med'] <= st(n, 'rej')['null_hi'] for n in rej); row['k_rej'] = len(rej)
            row['k_sig_gt_rej'] = sum(st(n, 'sig')['med'] > st(n, 'rej')['med'] for n in both); row['k_both'] = len(both)
            lab = [n for n in D if 'label' in D[n]]
            row['k_sig_beats_random_rejected_sets'] = sum(D[n]['label']['p'] < 0.05 for n in lab); row['k_label'] = len(lab)
            for g in ('sig', 'rej', 'near', 'far'):
                ns = [n for n in D if st(n, g)]
                row[g + '_n_recordings'] = len(ns)
                for c in ('pos', 'neg'):
                    row['%s_frac_%s' % (g, c)] = pooled([st(n, g)[c] for n in ns], ns)['est']
                for i, c in enumerate(('pos', 'neg')):
                    row['%s_other_rec_%s' % (g, c)] = pooled([D[n]['donor'][g][i] for n in ns], ns)['est']
            nf = [n for n in D if st(n, 'near') and st(n, 'far')]                       # paired: same recordings
            for key, f in (('near_minus_far_passing', lambda n: st(n, 'near')['pos'] + st(n, 'near')['neg'] - st(n, 'far')['pos'] - st(n, 'far')['neg']),
                           ('near_minus_far_median_r', lambda n: st(n, 'near')['med'] - st(n, 'far')['med'])):
                p = pooled([f(n) for n in nf], nf); row[key] = p['est']; row[key + '_lo'] = p['lo']; row[key + '_hi'] = p['hi']
            row['near_far_n_recordings'] = len(nf)
            rows.append(row)
    with open(os.path.join(sn.OUT, 'shift_null_pooled.csv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader()
        for r in rows: w.writerow({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    return {(r['behaviour'], r['recordings_set']): r for r in rows}


def main():
    order, R = load(); S = summary(order, R)
    names = [r['name'] for r in order]; caveat = {r['name']: r['caveat'] for r in order}
    H = 285 * MM
    fig = plt.figure(figsize=(W2, H))
    left, right, gap = 0.135, 0.985, 0.022
    w = (right - left - 3 * gap) / 4
    xs = [left + j * (w + gap) for j in range(4)]
    box = lambda j, top_mm, h_mm: fig.add_axes([xs[j], 1 - (top_mm + h_mm) * MM / H, w, h_mm * MM / H])
    head = lambda y_mm, text: fig.text(0.012, 1 - y_mm * MM / H, text, fontsize=7, fontweight='bold', color=INK, va='top')

    # ---------------- a: distribution of single-ROI r
    head(9, 'a   r of single ROIs with each behaviour, and the r the same ROIs get when the behaviour is shifted in time')
    for j, b in enumerate(sn.BEHS):
        ax = box(j, 17, 36)
        for g, style in (('sig', dict(color=C_SIG, lw=1.3, label='signal-like ROIs', zorder=3)), ('rej', dict(color=C_REJ, lw=1.3, label='rejected ROIs', zorder=2)),
                         ('null_sig', dict(color=INK, lw=0.8, ls=(0, (3, 1.5)), label='signal-like, behaviour shifted (chance)', zorder=4))):
            base = g.replace('null_', '')
            ns = have(order, R, b, lambda d: base in d['hist'])
            if not ns: continue
            h = by_animal_mean([100 * R[n]['beh'][b]['hist'][g] / R[n]['beh'][b]['hist'][g].sum() for n in ns], ns)
            h = h.reshape(-1, 2).sum(1)
            ax.plot(CENTRES2, h, **style)
            if g == 'sig': ax.fill_between(CENTRES2, 0, h, color=C_SIG, alpha=0.14, lw=0, zorder=1)
        ax.axvline(0, color=MUTED, lw=0.5, zorder=0)
        ax.set_xlim(-0.9, 0.95); ax.set_xticks([-0.5, 0, 0.5]); ax.set_ylim(0, 45); ax.set_yticks([0, 10, 20, 30, 40])
        if j: ax.set_yticklabels([])
        s = S[(b, 'all usable')]
        ax.set_title('%s\n%d recordings, %d %s' % (LAB[b], s['n_recordings'], s['n_animals'], 'mice' if s['n_animals'] > 1 else 'mouse'), fontsize=6.2, fontweight='normal', color=INK)
        ax.set_xlabel('r', labelpad=1)
        if j == 0: ax.set_ylabel('% of ROIs per 0.05 of r'); handles = ax.get_legend_handles_labels()
    fig.legend(*handles, loc='upper left', bbox_to_anchor=(left - 0.01, 1 - 60.5 * MM / H), ncol=3, frameon=False, fontsize=6)

    # ---------------- b: share of ROIs beyond chance
    head(68, 'b   % of ROIs with p < 0.01 against their own 1000 shifts: positive r upwards, negative r downwards')
    cats = [('sig', 'signal-like', C_SIG), ('rej', 'rejected, all', C_REJ), ('near', 'rejected ≤ 2 µm', '#5F646D'), ('far', 'rejected ≥ 10 µm', '#B9BDC4'), ('mis', 'mismatched', 'white')]
    for j, b in enumerate(sn.BEHS):
        ax = box(j, 76, 34); s = S[(b, 'all usable')]
        for i, (g, lab, col) in enumerate(cats):
            if g == 'mis': up, dn = s['sig_other_rec_pos'], s['sig_other_rec_neg']
            else: up, dn = s[g + '_frac_pos'], s[g + '_frac_neg']
            kw = dict(color=col, edgecolor=C_SIG if g == 'mis' else 'none', linewidth=0.9 if g == 'mis' else 0, width=0.72)
            ax.bar(i, 100 * up, **kw); ax.bar(i, -100 * dn, **kw)
            for v, y, va in ((up, 100 * up, 'bottom'), (dn, -100 * dn, 'top')):
                if np.isfinite(v): ax.text(i, y + (2 if va == 'bottom' else -2), '%.0f' % (100 * v), ha='center', va=va, fontsize=5, color=INK)
        ax.axhline(0, color=INK, lw=0.6)
        ax.set_ylim(-68, 105); ax.set_yticks([-50, 0, 50, 100]); ax.set_yticklabels(['50', '0', '50', '100'])
        ax.set_xticks(range(len(cats))); ax.set_xticklabels([c[1] for c in cats], rotation=55, ha='right', fontsize=5.4)
        ax.tick_params(axis='x', length=0); ax.spines['bottom'].set_visible(False)
        ax.set_title(LAB[b], fontsize=6.2, fontweight='normal', color=INK)
        if j == 0: ax.set_ylabel('% of ROIs   (negative  |  positive)')
        else: ax.set_yticklabels([])

    # ---------------- c: every recording
    head(130, 'c   every recording: median ROI r of the two groups against the chance range of the signal-like median')
    n = len(names); ypos = []; y = 0; prev = None
    for nm in names:
        if prev and animal(nm) != prev: y += 0.7
        ypos.append(y); y += 1; prev = animal(nm)
    for j, b in enumerate(sn.BEHS):
        ax = box(j, 143, 122)
        for k, nm in enumerate(names):
            d = R[nm]['beh'][b]; yy = ypos[k]
            if 'skip' in d or d['stats'].get('sig') is None:
                ax.text(0.15, yy, '–', ha='center', va='center', fontsize=5.5, color=MUTED); continue
            s = d['stats']['sig']; q = d['stats'].get('rej')
            ax.fill_betweenx([yy - 0.36, yy + 0.36], s['null_lo'], s['null_hi'], color=C_BAND, lw=0, zorder=1)
            if q: ax.plot(q['med'], yy, 'D', ms=3.0, mfc=C_REJ, mec=INK, mew=0.35, zorder=3)
            ax.plot(s['med'], yy, 'o', ms=3.8, mfc='white' if caveat[nm] else C_SIG, mec=C_SIG, mew=0.8, zorder=4)
        for k in range(1, n):
            if animal(names[k]) != animal(names[k - 1]): ax.axhline((ypos[k] + ypos[k - 1]) / 2, color=FAINT, lw=0.6)
        ax.axvline(0, color=MUTED, lw=0.5, zorder=2)
        ax.set_xlim(-0.4, 0.9); ax.set_xticks([0, 0.4, 0.8]); ax.set_ylim(ypos[-1] + 0.8, -0.8)
        ax.set_yticks(ypos); ax.tick_params(axis='y', length=0)
        ax.set_yticklabels([short(nm) + (' *' if caveat[nm] else '  ') for nm in names] if j == 0 else [], fontsize=5)
        ax.spines['left'].set_visible(False); ax.set_xlabel('median r', labelpad=1)
        s = S[(b, 'all usable')]; c = S[(b, 'no behaviour caveat')]
        ax.set_title('%s\nabove chance %d/%d  (no caveat %d/%d)\nsignal − rejected %+.2f [%.2f, %.2f]' % (
            LAB[b], s['k_sig_above_chance'], s['k_sig'], c['k_sig_above_chance'], c['k_sig'], s['sig_minus_rej'], s['sig_minus_rej_lo'], s['sig_minus_rej_hi']),
            fontsize=5.4, fontweight='normal', color=INK)
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    hh = [Line2D([], [], ls='', marker='o', ms=4, mfc=C_SIG, mec=C_SIG, label='signal-like'),
          Line2D([], [], ls='', marker='o', ms=4, mfc='white', mec=C_SIG, label='signal-like, behaviour caveat (*)'),
          Line2D([], [], ls='', marker='D', ms=3.2, mfc=C_REJ, mec=INK, mew=0.35, label='rejected'),
          Patch(color=C_BAND, label='95% of 1000 shifts (signal-like median)')]
    fig.legend(handles=hh, loc='upper left', bbox_to_anchor=(left - 0.01, 1 - 270.5 * MM / H), ncol=4, frameon=False, fontsize=5.8)
    foot = ('Signal-like = accepted ROIs passing the V3 activity criterion. Rejected = suite2p iscell 0, pieces of merged ROIs removed; ≤ 2 / ≥ 10 µm = gap to the closest accepted ROI.\n'
            'Traces and behaviour band-passed 1–30 s; r at one fixed lag. Chance = 1000 circular shifts of the behaviour by ≥ 120 s. Mismatched = signal-like ROIs against behaviour of another recording.')
    fig.text(0.012, 1 - 277 * MM / H, foot, fontsize=5.2, color=MUTED, va='top')
    for ext in ('png', 'pdf'): fig.savefig(os.path.join(sn.OUT, 'shift_null.' + ext), facecolor='white', dpi=300)
    plt.close(fig)
    for b in sn.BEHS:
        for st in ('all usable', 'no behaviour caveat'):
            r = S[(b, st)]
            print('%-6s %-19s n=%2d (%d mice) | median r sig %+.3f rej %+.3f diff %+.3f [%+.3f, %+.3f] | above chance %d/%d, below %d | rej median outside chance %d/%d | sig>rej %d/%d | beats random rejected sets %d/%d'
                  % (b, st, r['n_recordings'], r['n_animals'], r['sig_median_r'], r['rej_median_r'], r['sig_minus_rej'], r['sig_minus_rej_lo'], r['sig_minus_rej_hi'],
                     r['k_sig_above_chance'], r['k_sig'], r['k_sig_below_chance'], r['k_rej_outside_chance'], r['k_rej'], r['k_sig_gt_rej'], r['k_both'], r['k_sig_beats_random_rejected_sets'], r['k_label']))
            print('       %% passing (pos/neg): sig %.0f/%.0f  rej %.0f/%.0f  near %.0f/%.0f (%d rec)  far %.0f/%.0f (%d rec)  mismatched sig %.1f/%.1f rej %.1f/%.1f | mean trace r sig %+.2f rej %+.2f | near-far paired (%d rec): passing %+.2f [%+.2f, %+.2f], median r %+.3f [%+.3f, %+.3f]'
                  % (100 * r['sig_frac_pos'], 100 * r['sig_frac_neg'], 100 * r['rej_frac_pos'], 100 * r['rej_frac_neg'], 100 * r['near_frac_pos'], 100 * r['near_frac_neg'], r['near_n_recordings'],
                     100 * r['far_frac_pos'], 100 * r['far_frac_neg'], r['far_n_recordings'], 100 * r['sig_other_rec_pos'], 100 * r['sig_other_rec_neg'], 100 * r['rej_other_rec_pos'], 100 * r['rej_other_rec_neg'],
                     r['sig_mean_trace_r'], r['rej_mean_trace_r'], r['near_far_n_recordings'], r['near_minus_far_passing'], r['near_minus_far_passing_lo'], r['near_minus_far_passing_hi'],
                     r['near_minus_far_median_r'], r['near_minus_far_median_r_lo'], r['near_minus_far_median_r_hi']))


if __name__ == '__main__':
    main()
