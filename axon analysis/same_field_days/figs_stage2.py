"""Stage 2 figures: signal of the shared axons vs brightness, drift inside recordings, scorecard  (axon analysis/same_field_days)
    miniforge3\\envs\\suite2p_venv\\python.exe -B figs_stage2.py [set ...]      (after signal_drift.py)
A ratio to the reference recording counts as different only if its 95 % interval from the bootstrap over fibres excludes 1."""
import os, sys, math, pickle, textwrap, argparse
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import sets as SS, match as mt

INK, INK2, GRID_C, BLUE, ORANGE = '#0b0b0b', '#52514e', '#d8d7d0', '#2a78d6', '#eb6834'
DIV = LinearSegmentedColormap.from_list('bgr', ['#104281', '#2a78d6', '#e8e7e2', '#e34948', '#8f1d1d'])
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9.5, 'axes.titleweight': 'bold', 'axes.edgecolor': INK2, 'axes.labelcolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.spines.top': False, 'axes.spines.right': False, 'savefig.dpi': 130})
MARK = ['o', 's', '^', 'D']


def load(key):
    R = mt.load_set(key); R['key'] = key; return R, pickle.load(open(os.path.join(SS.CACHE, key + '_stage2.pkl'), 'rb'))


def fig_signal(R, S2):
    names = R['names']; ref = R['ref']; rows = [r for r in S2['wrows'] if r['n_events'] >= 5 and r['level'] > 0]; expo = S2['expo']; c, a0 = S2['snr_curve']
    fig, axs = plt.subplots(2, 2, figsize=(12.5, 9.2))
    for ax_, key, ttl, yl in ((axs[0, 0], 'size', 'Event size (counts)', 'mean event height (counts)'), (axs[0, 1], 'noise', 'Frame noise (counts)', 'frame noise of the trace (counts)'), (axs[1, 0], 'snr', 'Signal-to-noise', 'event size / noise')):
        for i, n in enumerate(names):
            rr = [r for r in rows if r['session'] == n]
            if not rr: continue
            ax_.plot([r['level'] for r in rr], [r[key] for r in rr], '-' + MARK[i % 4], color=INK if i % 2 == 0 else BLUE, ms=4, lw=0.9, alpha=0.9)
            ax_.annotate(SS.label(n)[6:], (rr[0]['level'], rr[0][key]), fontsize=7, color=INK2, xytext=(4, 3), textcoords='offset points')
        ax_.set_xscale('log'); ax_.set_yscale('log'); ax_.set_xlabel('trace brightness above dark (counts)'); ax_.set_ylabel(yl); ax_.grid(color=GRID_C, lw=0.5, which='both')
    x = np.array([r['level'] for r in rows]); xs = np.linspace(x.min(), x.max(), 20); ym = np.median([r['size'] / r['level'] ** expo['size'] for r in rows]); yn = np.median([r['noise'] / r['level'] ** 0.5 for r in rows])
    axs[0, 0].plot(xs, ym * xs ** expo['size'], color=ORANGE, ls='--', lw=1.3); axs[0, 0].plot(xs, np.median([r['size'] / r['level'] for r in rows]) * xs, color=INK2, ls=':', lw=1.0)
    axs[0, 1].plot(xs, yn * xs ** 0.5, color=ORANGE, ls='--', lw=1.3)
    axs[1, 0].plot(xs, math.exp(a0) * xs ** c, color=ORANGE, ls='--', lw=1.3)
    axs[0, 0].set_title(textwrap.fill('Events shrink with the brightness: size ~ brightness^%.2f (1 = in proportion, 0 = unchanged)' % expo['size'], 48), fontsize=9)
    axs[0, 1].set_title(textwrap.fill('Noise follows photon statistics: noise ~ brightness^%.2f (0.5 expected)' % expo['noise'], 48), fontsize=9)
    axs[1, 0].set_title(textwrap.fill('SNR ~ brightness^%.2f over all windows (dots = 10-min windows, one line per recording)' % c, 48), fontsize=9)
    # ratios with fibre bootstrap
    ax = axs[1, 1]; others = [n for n in names if n != ref]; ms = [('size', 'event size (counts)'), ('rate', 'event rate'), ('snr', 'SNR'), ('dff', 'event size / brightness (dF/F)')]
    S = {(s['session'], s['part']): s for s in S2['summ']}; y = 0; ticks = []
    for k, lab in ms:
        for i, n in enumerate(others):
            s = S[(n, 'all')]
            if (k + '_ratio') not in s or not np.isfinite(s.get(k + '_lo', np.nan)): continue
            lo, hi, r_ = s[k + '_lo'], s[k + '_hi'], s[k + '_ratio']; sig = lo > 1 or hi < 1
            ax.plot([lo, hi], [y, y], color=ORANGE if sig else GRID_C, lw=2.2); ax.plot([r_], [y], MARK[i % 4], color=INK, ms=5); ticks.append((y, '%s  %s' % (SS.label(n), lab))); y -= 1
        y -= 0.6
    ax.axvline(1, color=INK2, lw=0.8); ax.set_xscale('log'); ax.set_yticks([t[0] for t in ticks]); ax.set_yticklabels([t[1] for t in ticks], fontsize=7.5); ax.grid(color=GRID_C, lw=0.5, axis='x')
    ax.set_xlabel('ratio to %s, 95 %% interval over fibres (orange = excludes 1)' % SS.label(ref))
    nsig = sum(1 for s in S2['summ'] if s['part'] == 'all' and any(s.get(k + '_lo', np.nan) > 1 or s.get(k + '_hi', np.nan) < 1 for k, _ in ms))
    ax.set_title('Whole-recording ratios to the reference (%d fibres, so wide intervals)' % len({a['fibre'] for a in R['axons']}), fontsize=9)
    fig.suptitle('%s: does the signal shrink with the brightness, and does a day differ beyond that?' % R['title'], fontsize=11, fontweight='bold', color=INK, x=0.02, ha='left', y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    p = os.path.join(SS.OUT, R['key'], '4_signal_vs_brightness.png'); fig.savefig(p); plt.close(fig); print('written', p)


def fig_drift(R, S2):
    names = R['names']; DR = S2['DR']
    fig, axs = plt.subplots(3, 1, figsize=(9.5, 8.4), sharex=True)
    for i, n in enumerate(names):
        d = DR[n]; col = INK if i % 2 == 0 else BLUE
        axs[0].plot(d['t_min'], d['field'], '-' + MARK[i % 4], color=col, ms=3, lw=1, label=SS.label(n)); axs[1].plot(d['t_min'], d['sim'], '-' + MARK[i % 4], color=col, ms=3, lw=1); axs[2].plot(d['t_min'], d['jitter'], '-' + MARK[i % 4], color=col, ms=3, lw=1)
    axs[0].set_ylabel('field brightness\n(counts above dark)'); axs[1].set_ylabel('structure similarity\nto the first window'); axs[2].set_ylabel('registration jitter\n(px, SD in window)'); axs[2].set_xlabel('minutes from the start of each recording')
    sim_end = {SS.label(n): DR[n]['sim'][-3:].mean() for n in names}; sim_min = min(sim_end.values()); fall = {SS.label(n): 1 - DR[n]['sim'][-3:].mean() for n in names}
    axs[0].legend(frameon=False, fontsize=8, ncol=2)
    axs[0].set_title('Brightness falls in the recordings that start above the floor');axs[1].set_title('Structure similarity to the first window: lowest at the end %.2f (%s)\n(1 = as similar as two halves of the first window)' % (min(sim_end.values()), min(sim_end, key=sim_end.get)), fontsize=9)
    axs[2].set_title('Registration jitter', fontsize=9)
    for a in axs: a.grid(color=GRID_C, lw=0.5)
    fig.suptitle('%s: drift inside each recording (5-min windows of data.bin)' % R['title'], fontsize=11, fontweight='bold', color=INK, x=0.02, ha='left', y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.96)); p = os.path.join(SS.OUT, R['key'], '5_drift.png'); fig.savefig(p); plt.close(fig); print('written', p)


def fig_scorecard2(R, S2):
    names = R['names']; ref = R['ref']; S = {(s['session'], s['part']): s for s in S2['summ']}
    rowsdef = [('all', 'event size (counts)', 'size', '%.1f'), ('all', 'event size / brightness (dF/F)', 'dff', '%.3f'), ('all', 'event rate (per axon-min)', 'rate', '%.1f'), ('all', 'SNR (event size / noise)', 'snr', '%.1f'),
               ('first 20 min', '  SNR, first 20 min', 'snr', '%.1f'), ('last 20 min', '  SNR, last 20 min', 'snr', '%.1f'), ('all', 'SNR corrected for brightness', 'snr_corr', '%.2f')]
    fig, ax = plt.subplots(figsize=(1.9 * len(names) + 3.6, 0.55 * len(rowsdef) + 2.2)); ax.set_xlim(0, len(names)); ax.set_ylim(len(rowsdef) + 1, 0); ax.axis('off')
    flagged = []
    for j, n in enumerate(names):
        ax.text(j + 0.5, 0.3, SS.label(n) + ('\nreference' if n == ref else ''), ha='center', va='center', fontsize=9, fontweight='bold', color=INK)
    for k, (part, name, key, fmt) in enumerate(rowsdef):
        y = k + 1; ax.text(-0.02, y + 0.5, name, ha='right', va='center', fontsize=8.5, color=INK2)
        for j, n in enumerate(names):
            s = S[(n, part)]; v = s.get(key, np.nan); face = 'white'; txt2 = ''; bold = False
            if n != ref and key != 'snr_corr' and np.isfinite(s.get(key + '_lo', np.nan)):
                r_ = s[key + '_ratio']; sig = s[key + '_lo'] > 1 or s[key + '_hi'] < 1; txt2 = '%+.0f %%%s' % (100 * (r_ - 1), ' *' if sig else '')
                if sig: face = DIV(0.5 + 0.5 * np.clip(math.log2(r_) / 0.6, -1, 1)); bold = True; flagged.append((name.strip(), SS.label(n), r_))
            ax.add_patch(plt.Rectangle((j + 0.02, y + 0.04), 0.96, 0.9, facecolor=face, edgecolor=GRID_C, lw=0.8))
            ax.text(j + 0.5, y + (0.34 if txt2 else 0.5), (fmt % v) if np.isfinite(v) else '-', ha='center', va='center', fontsize=9, color=INK)
            if txt2: ax.text(j + 0.5, y + 0.72, txt2, ha='center', va='center', fontsize=8, color=INK2, fontweight='bold' if bold else 'normal')
    fl = sorted(flagged, key=lambda f: -abs(math.log(f[2])))[:3]
    fig.suptitle('%s: signal of the shared axons, %d comparisons differ beyond the fibre bootstrap' % (R['title'], len(flagged)), fontsize=11, fontweight='bold', color=INK, x=0.02, ha='left', y=0.985)
    fig.text(0.02, 0.945, ('largest: ' + '; '.join('%s %s %+.0f %%' % (a, b, 100 * (c - 1)) for a, b, c in fl) if fl else 'nothing beyond the bootstrap spread') + '.\n* = 95 % interval over fibres excludes the reference; corrected SNR = SNR / set-wide curve at that brightness (1 = as expected).', fontsize=8, color=INK2, ha='left', va='top')
    fig.subplots_adjust(left=0.30, right=0.99, top=0.86, bottom=0.02); p = os.path.join(SS.OUT, R['key'], 'scorecard_stage2.png'); fig.savefig(p); plt.close(fig); print('written', p)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('sets', nargs='*'); args = ap.parse_args()
    for key in args.sets or list(SS.SETS):
        R, S2 = load(key); fig_signal(R, S2); fig_drift(R, S2); fig_scorecard2(R, S2)


if __name__ == '__main__':
    main()
