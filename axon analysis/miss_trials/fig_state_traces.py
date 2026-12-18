"""First-look traces: hit vs ignore, ABSOLUTE levels around the square onset (nothing baseline-subtracted), to see what the pre-onset state difference looks like.

    miniforge3\\python.exe -B fig_state_traces.py        (needs plots/miss_trials/state_outcome.mat from state_outcome_export.m, state_outcome_results.json from state_outcome_stats.py)
    -> plots/miss_trials/FigureStateTraces.png / .pdf

columns  pooled: the three early recordings (11-04 15:40, 11-05 14:23, 11-05 15:20) and the later five (mean of the recordings' means, +- SEM over recordings), then each recording (mean +- SEM over trials)
rows     axons (signal-like population dF/F, real units; pooled columns centred per recording on the pre-onset level of hit + ignore together) | pupil diameter, face pad, whisking, ball (session SD) | licks / s
hit = lick inside the lick window; ignore = no lick at all on..off the square; mistimed misses left out.  0.2 s grid, no smoothing.  AUC = P(state of a hit > state of an ignore) in -5..-0.5 s.
"""
import os, sys, json
import numpy as np
import scipy.io as sio
sys.path.insert(0, r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\paper')
import paper_common as pc
from paper_common import plt, INK, INK2, BAND_C

ADIR = r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\plots\miss_trials'
HIT, IGN = INK, '#B5341B'
XLIM = (-8, 12)
ROWS = [('axon', 'raw_axon', 'axons\n(dF/F)'), ('pupil', 'tr_pupil', 'pupil\n(SD)'), ('pad', 'tr_pad', 'face pad\n(SD)'), ('whisk', 'tr_whisk', 'whisking\n(SD)'), ('loco', 'tr_loco', 'ball\n(SD)'), ('lick', 'raw_lick', 'licks / s')]
raw = sio.loadmat(os.path.join(ADIR, 'state_outcome.mat'), squeeze_me=True, struct_as_record=False)['OUT']
RES = json.load(open(os.path.join(ADIR, 'state_outcome_results.json')))
pc.style()

REC = []
for key in raw._fieldnames:
    S = getattr(raw, key)
    r = dict(short=str(S.short), rel=np.asarray(S.rel, float), outcome=np.asarray(S.outcome).astype(int), imaged=np.asarray(S.imaged).astype(bool), loco_ok=bool(S.loco_ok), sq=float(S.sq_dur),
             tr={}, n_noise=int(S.n_noise))
    for name, field, _ in ROWS: r['tr'][name] = np.asarray(getattr(S, field), float)
    r['use'] = r['imaged'] & np.isin(r['outcome'], [1, 2])
    REC.append(r)
tsel = lambda r: (r['rel'] >= XLIM[0] - 1e-9) & (r['rel'] <= XLIM[1] + 1e-9)

def usable(r, name):
    if name == 'whisk' and r['short'].startswith('RB23'): return False, 'whisking unreliable in RB23'
    if name == 'loco' and not r['loco_ok']: return False, 'no usable ball'
    return True, ''

def mean_sem(M):
    n = np.isfinite(M).sum(0); m = np.nanmean(M, 0) if M.size else np.full(M.shape[1], np.nan)
    sd = np.nanstd(M, 0, ddof=1) if M.shape[0] > 1 else np.full(M.shape[1], np.nan)
    return m, sd / np.sqrt(np.maximum(n, 1))

def label(r):
    mouse, date, hhmm = r['short'].split(' ')                      # 'RB24 11-04 1540'
    return '%s %s %s:%s' % (mouse, date, hhmm[:2], hhmm[2:])

def auc_text(name, short=None, group=None):
    try:
        if group is not None:
            a = RES['sens'][group][name]['auc']
            return 'AUC %.2f' % a
        for q in RES['auc'][name]['rec']:
            if q['name'] == short: return 'AUC %.2f%s' % (q['auc'], '*' if q['p'] < 0.05 else '')
    except Exception:
        pass
    return ''

early = REC[:3]; late = REC[3:]
cols = [dict(kind='group', title='three early recordings', sub='11-04 15:40, 11-05 14:23, 11-05 15:20', recs=early, gname='three early recordings (1540, 1423, 1520)'),
        dict(kind='group', title='later five recordings', sub='11-06 to 11-12', recs=late, gname='later five recordings')]
cols += [dict(kind='rec', rec=r) for r in REC]
NC = len(cols)

fig = plt.figure(figsize=(25.5, 12.2))
gs = fig.add_gridspec(len(ROWS), NC + 1, width_ratios=[1, 1, 0.12] + [1] * 8, hspace=0.18, wspace=0.28, left=0.045, right=0.995, top=0.865, bottom=0.07)
colmap = [0, 1] + list(range(3, 11))
AX = {}
ylims = {}
# ---- collect the curves first (for shared y-limits of the SD rows over the single recordings)
curves = {}
for ci, c in enumerate(cols):
    for ri, (name, field, yl) in enumerate(ROWS):
        out = {}
        if c['kind'] == 'rec':
            r = c['rec']; ok, why = usable(r, name)
            if not ok: curves[(ci, ri)] = dict(note=why); continue
            m = tsel(r)
            for cls, key in ((1, 'hit'), (2, 'ign')):
                M = r['tr'][name][r['use'] & (r['outcome'] == cls)][:, m]
                out[key] = mean_sem(M); out['n_' + key] = int((r['use'] & (r['outcome'] == cls)).sum())
            out['t'] = r['rel'][m]
        else:
            rs = [r for r in c['recs'] if usable(r, name)[0]]
            if not rs: curves[(ci, ri)] = dict(note='not usable'); continue
            H, I = [], []
            for r in rs:
                m = tsel(r); tr = r['tr'][name]
                h = np.nanmean(tr[r['use'] & (r['outcome'] == 1)][:, m], 0); i = np.nanmean(tr[r['use'] & (r['outcome'] == 2)][:, m], 0)
                if name == 'axon':                             # centre on the pre-onset level of all hit + ignore trials of that recording
                    pre = (r['rel'][m] >= -8) & (r['rel'][m] < -0.5); allm = np.nanmean(tr[r['use']][:, m], 0)
                    off = np.nanmean(allm[pre]); h = h - off; i = i - off
                H.append(h); I.append(i)
            out['hit'] = mean_sem(np.array(H)); out['ign'] = mean_sem(np.array(I)); out['t'] = rs[0]['rel'][tsel(rs[0])]; out['n_rec'] = len(rs)
        curves[(ci, ri)] = out
for ri, (name, field, yl) in enumerate(ROWS):
    if name == 'axon': continue
    lo, hi = [], []
    for ci, c in enumerate(cols):
        o = curves[(ci, ri)]
        if 'hit' not in o or c['kind'] != 'rec': continue
        for k in ('hit', 'ign'):
            m_, s_ = o[k]; lo.append(np.nanmin(m_ - s_)); hi.append(np.nanmax(m_ + s_))
    if lo:
        a, b = min(lo), max(hi); pad = 0.06 * (b - a); ylims[ri] = (a - pad, b + pad)

for ci, c in enumerate(cols):
    for ri, (name, field, yl) in enumerate(ROWS):
        ax = fig.add_subplot(gs[ri, colmap[ci]]); AX[(ci, ri)] = ax
        o = curves[(ci, ri)]
        if 'note' in o:
            ax.text(0.5, 0.5, o['note'], transform=ax.transAxes, ha='center', va='center', fontsize=6.5, color=INK2); ax.set_xlim(*XLIM); ax.set_yticks([])
            for sp in ('left', 'bottom'): ax.spines[sp].set_visible(False)
            ax.set_xticks([])
        else:
            sq = c['rec']['sq'] if c['kind'] == 'rec' else 3.0
            ax.axvspan(0, sq, color=BAND_C, lw=0, zorder=0)
            ax.axvline(0, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1)
            t = o['t']
            for k, col in (('ign', IGN), ('hit', HIT)):
                m_, s_ = o[k]; ax.fill_between(t, m_ - s_, m_ + s_, color=col, alpha=0.18, lw=0, zorder=2); ax.plot(t, m_, color=col, lw=0.8, zorder=3)
            ax.set_xlim(*XLIM)
            if ri in ylims and c['kind'] == 'rec': ax.set_ylim(*ylims[ri])
            if name != 'axon' and name != 'lick': ax.axhline(0, color=INK2, lw=0.35, zorder=1)
            if c['kind'] == 'group' and o.get('n_rec', len(c['recs'])) < len(c['recs']):
                ax.text(0.985, 0.03, 'only %d of %d recordings' % (o['n_rec'], len(c['recs'])), transform=ax.transAxes, ha='right', va='bottom', fontsize=5.8, color=INK2)
            if name in ('pupil', 'pad', 'whisk', 'axon', 'loco'):
                tx = auc_text(name, c['rec']['short']) if c['kind'] == 'rec' else auc_text(name, group=c['gname'])
                if tx: ax.text(0.015, 0.97, tx, transform=ax.transAxes, ha='left', va='top', fontsize=5.8, color=INK2)
        ax.set_xticks([-8, -4, 0, 4, 8, 12])
        if ri < len(ROWS) - 1: ax.tick_params(labelbottom=False)
        else: ax.set_xlabel('s from square onset', labelpad=1)
        if colmap[ci] in (0, 3): ax.set_ylabel(yl, labelpad=1)
        if ri == 0:
            if c['kind'] == 'group':
                nh = sum(int((r['use'] & (r['outcome'] == 1)).sum()) for r in c['recs']); ni = sum(int((r['use'] & (r['outcome'] == 2)).sum()) for r in c['recs'])
                ax.set_title(c['title'] + '\n', fontweight='bold', fontsize=7.5, pad=15)
                ax.annotate('%s\nhit %d  ·  ignore %d trials' % (c['sub'], nh, ni), xy=(0.5, 1), xycoords='axes fraction', xytext=(0, 3), textcoords='offset points', ha='center', va='bottom', fontsize=6, color=INK2)
            else:
                r = c['rec']; nh = int((r['use'] & (r['outcome'] == 1)).sum()); ni = int((r['use'] & (r['outcome'] == 2)).sum())
                ax.set_title(label(r) + '\n', fontweight='bold', fontsize=7.5, pad=15)
                ax.annotate('hit %d  ·  ignore %d' % (nh, ni), xy=(0.5, 1), xycoords='axes fraction', xytext=(0, 3), textcoords='offset points', ha='center', va='bottom', fontsize=6, color=INK2)

fig.text(0.045, 0.975, 'Before a hit or an ignore, is the animal in a different state?  Absolute levels around the square onset (grey band), hit vs ignore', fontsize=11, fontweight='bold', ha='left', va='top')
fig.text(0.045, 0.947, 'hit (black) = lick in the lick window; ignore (red) = no lick at all on..off the square.  mean ± SEM (over trials per recording; over recordings in the two left columns), 0.2 s bins, nothing baseline-subtracted, no smoothing.', fontsize=7.5, color=INK2, ha='left', va='top')
fig.text(0.045, 0.927, 'AUC (top left of each panel) = chance that the state in -5..-0.5 s is higher before a hit than before an ignore (0.5 = no difference; * p < 0.05, label shuffles within recording).  Axons in the two left columns are centred per recording.', fontsize=7.5, color=INK2, ha='left', va='top')
h = [plt.Line2D([], [], color=HIT, lw=1.6, label='hit'), plt.Line2D([], [], color=IGN, lw=1.6, label='ignore')]
fig.legend(handles=h, loc='upper right', bbox_to_anchor=(0.995, 0.975), ncol=2, frameon=False, fontsize=8)
for ext, kw in (('png', dict(dpi=130)), ('pdf', {})):
    fig.savefig(os.path.join(ADIR, 'FigureStateTraces.' + ext), **kw)
print('written', os.path.join(ADIR, 'FigureStateTraces.png'))
